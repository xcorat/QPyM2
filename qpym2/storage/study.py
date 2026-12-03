"""
Study tracking, indexing, and result collection routines for qpym2 storage backend.

Manages:
- <study_name>.sqlite: Central collected index for parameter points and artifact references.
- <study_name>.manifest: Metadata and parameter sweep definition.
- results.csv: Aggregated summary metrics across study points.
"""

import contextlib
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import sqlite3
from typing import Any, Dict, Iterable, List, Optional, Union
import pandas as pd

from qpym2.storage.hasher import canonical_json
from qpym2.storage.paths import atomic_temp_path, ensure_parent_dir, get_study_paths

logger = logging.getLogger(__name__)


def init_study_db(sqlite_path: Union[str, Path]) -> Path:
    """
    Initialize SQLite index database for a study.

    Args:
        sqlite_path: Path to <study_name>.sqlite.

    Returns:
        Path to initialized database.
    """
    p = ensure_parent_dir(sqlite_path)

    with contextlib.closing(sqlite3.connect(p)) as conn, conn:
        cursor = conn.cursor()
        cursor.execute(
            """
            CREATE TABLE IF NOT EXISTS study_points (
                point_id TEXT PRIMARY KEY,
                study_name TEXT NOT NULL,
                task_id INTEGER,
                roi_dir TEXT,
                thr_dir TEXT,
                coord_bin_dir TEXT,
                output_uuid TEXT,
                status TEXT NOT NULL,
                summary_json TEXT,
                created_at TEXT NOT NULL,
                updated_at TEXT NOT NULL
            )
            """
        )
        cursor.execute(
            """
            CREATE INDEX IF NOT EXISTS idx_study_status
            ON study_points (study_name, status)
            """
        )
        cursor.execute(
            """
            CREATE INDEX IF NOT EXISTS idx_output_uuid
            ON study_points (output_uuid)
            """
        )

    return p


def _upsert_study_point(
    cursor: sqlite3.Cursor,
    point_dict: Dict[str, Any],
    now_iso: str,
) -> None:
    raw_pid = point_dict.get("point_id")
    if raw_pid is None or str(raw_pid) == "":
        raw_pid = point_dict.get("output_uuid")
    point_id = "" if raw_pid is None else str(raw_pid)
    if not point_id:
        raise ValueError("point_dict must contain 'point_id' or 'output_uuid'")

    summary_json = point_dict.get("summary_json")
    if summary_json is not None and not isinstance(summary_json, str):
        summary_json = canonical_json(summary_json)

    cursor.execute(
        """
        INSERT INTO study_points (
            point_id, study_name, task_id, roi_dir, thr_dir, coord_bin_dir,
            output_uuid, status, summary_json, created_at, updated_at
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(point_id) DO UPDATE SET
            task_id=excluded.task_id,
            roi_dir=excluded.roi_dir,
            thr_dir=excluded.thr_dir,
            coord_bin_dir=excluded.coord_bin_dir,
            output_uuid=excluded.output_uuid,
            status=excluded.status,
            summary_json=excluded.summary_json,
            updated_at=excluded.updated_at
        """,
        (
            point_id,
            str(point_dict.get("study_name", "")),
            point_dict.get("task_id"),
            point_dict.get("roi_dir"),
            point_dict.get("thr_dir"),
            point_dict.get("coord_bin_dir"),
            point_dict.get("output_uuid"),
            str(point_dict.get("status", "pending")),
            summary_json,
            point_dict.get("created_at", now_iso),
            now_iso,
        ),
    )


def record_study_points(
    sqlite_path: Union[str, Path],
    points: Iterable[Dict[str, Any]],
) -> None:
    """
    Insert or update multiple study point records in a single SQLite transaction.

    Args:
        sqlite_path: Path to <study_name>.sqlite.
        points: Iterable of point field dictionaries.
    """
    point_list = list(points)
    if not point_list:
        return

    p = init_study_db(sqlite_path)
    now_iso = datetime.now(timezone.utc).isoformat()
    with contextlib.closing(sqlite3.connect(p)) as conn, conn:
        cursor = conn.cursor()
        for point_dict in point_list:
            _upsert_study_point(cursor, point_dict, now_iso)


def record_study_point(
    sqlite_path: Union[str, Path],
    point_dict: Dict[str, Any],
) -> None:
    """
    Insert or update a study point record in SQLite index.

    Args:
        sqlite_path: Path to <study_name>.sqlite.
        point_dict: Dictionary containing point fields (point_id, study_name, output_uuid, status, etc.).
    """
    record_study_points(sqlite_path, [point_dict])


def write_study_manifest(
    manifest_path: Union[str, Path],
    manifest_data: Dict[str, Any],
) -> Path:
    """
    Write study specification and sweep definition manifest.

    Args:
        manifest_path: Path to <study_name>.manifest (JSON).
        manifest_data: Dictionary describing the study.

    Returns:
        Path to manifest file.
    """
    p = ensure_parent_dir(manifest_path)
    payload = dict(manifest_data)
    payload.setdefault("created_at", datetime.now(timezone.utc).isoformat())

    with atomic_temp_path(p, suffix=".manifest") as tmp_path:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
        os.replace(tmp_path, p)

    return p


def read_study_manifest(manifest_path: Union[str, Path]) -> Dict[str, Any]:
    """Read study manifest JSON file."""
    p = Path(manifest_path)
    if not p.exists():
        raise FileNotFoundError(f"Study manifest not found: {p}")
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def collect_study_results(
    study_dir: Union[str, Path],
    study_name: str,
    result_csv_paths: Optional[List[Union[str, Path]]] = None,
) -> pd.DataFrame:
    """
    Collect, validate, and merge worker task result CSVs into results.csv.

    Also synchronizes the study SQLite index database.

    Args:
        study_dir: Base study directory (fit_data/studies/<study_name>/).
        study_name: Name of the study.
        result_csv_paths: Optional explicit list of task CSV files to merge.
            If None, scans study_dir / "tasks" for *.csv files.

    Returns:
        Merged results pandas DataFrame.
    """
    paths = get_study_paths(study_dir, study_name)
    sdir = paths["dir"]
    sqlite_path = paths["sqlite"]
    out_csv = ensure_parent_dir(paths["results_csv"])

    csv_files = result_csv_paths
    if csv_files is None:
        tasks_dir = sdir / "tasks"
        csv_files = sorted(tasks_dir.glob("*.csv")) if tasks_dir.exists() else []

    dfs = []
    for f in csv_files:
        fp = Path(f)
        if fp.exists() and fp.stat().st_size > 0:
            try:
                dfs.append(pd.read_csv(fp))
            except Exception as e:
                logger.warning("Could not read task result CSV %s: %s", fp, e)

    merged_df = pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()
    with atomic_temp_path(out_csv, suffix=".csv") as tmp_csv:
        merged_df.to_csv(tmp_csv, index=False)
        os.replace(tmp_csv, out_csv)

    if not merged_df.empty and sqlite_path.exists():
        points_to_record: List[Dict[str, Any]] = []
        for _, row in merged_df.iterrows():
            raw_uuid = row.get("output_uuid")
            raw_task_id = row.get("task_id")
            raw_point_id = row.get("point_id")
            out_uuid = None if pd.isna(raw_uuid) else str(raw_uuid)
            task_id_val = None if pd.isna(raw_task_id) else raw_task_id
            point_id_val = (
                None if raw_point_id is None or pd.isna(raw_point_id) else str(raw_point_id)
            )
            point_id = (
                point_id_val or out_uuid or (str(task_id_val) if task_id_val is not None else "")
            )
            if point_id:
                points_to_record.append(
                    {
                        "point_id": point_id,
                        "study_name": study_name,
                        "task_id": task_id_val,
                        "output_uuid": out_uuid,
                        "status": "completed",
                        "summary_json": row.to_dict(),
                    }
                )
        record_study_points(sqlite_path, points_to_record)

    return merged_df

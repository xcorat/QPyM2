"""CSV and summary output helpers for the minimal runners."""

import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

import numpy as np
import pandas as pd

from qpym2.io.csv import append_csv

from .stats import STAT_NAMES


def resolve_output_path(
    cfg: Any,
    run_key: str,
    *,
    prefix: str = "sens",
    base_dir: Optional[Union[str, Path]] = None,
) -> Path:
    """Return the CSV path under ``base_dir`` (usually the params file directory)."""
    root = Path(base_dir) if base_dir is not None else Path(cfg.paths.toys)
    return root / f"{prefix}_{cfg.model.key}_{run_key}.csv"


def csv_columns(comps: pd.DataFrame, *, toy: bool = True) -> List[str]:
    """Return the stable CSV column order for one run."""
    base = [
        "run_key",
        "toy_id",
        "status",
        "error",
        "type_",
        "model_key",
        "co_cut",
        "ndbd_cutoff",
        "co_shift",
        "ndbd_shift",
        "skip_roi",
        "prior_width",
        "mkchain_samples",
        "seed",
        "chains",
        "draws",
        "tune",
        "target_accept",
        "ndbd_inj_",
        "n_events",
        "n_expected_bkg",
        "logp_mode_",
        "pull",
        "elapsed_s",
    ]
    if not toy:
        base = [name for name in base if name not in {"toy_id", "ndbd_inj_", "pull"}]
    stats = [f"{var}_{stat}" for var in comps.index for stat in STAT_NAMES]
    return base + stats


def append_row(row: Dict[str, Any], path: Path, columns: List[str]) -> None:
    """Append one row to the output CSV using the stable column order."""
    frame = pd.DataFrame([row]).reindex(columns=columns)
    append_csv(frame, str(path))


def write_summary(path: Path, run_key: str, n_requested: int) -> Dict[str, Any]:
    """Write the aggregate sensitivity summary JSON next to the CSV."""
    all_rows = pd.read_csv(path)
    if "run_key" in all_rows.columns:
        all_rows = all_rows[all_rows["run_key"] == run_key]
    frame = all_rows[all_rows["status"] == "ok"] if "status" in all_rows.columns else all_rows
    completed_ids = set(frame["toy_id"].dropna()) if "toy_id" in frame else set()
    failed_rows = (
        all_rows[all_rows["status"] == "failed"]
        if "status" in all_rows.columns
        else all_rows.iloc[0:0]
    )
    if "toy_id" in failed_rows:
        failed_rows = failed_rows[~failed_rows["toy_id"].isin(completed_ids)]
    n_failed = int(len(failed_rows))

    p90 = frame["ndbd_p90"].dropna().to_numpy(dtype=float) if "ndbd_p90" in frame else np.array([])
    mode = frame["ndbd_mode"].dropna().to_numpy(dtype=float) if "ndbd_mode" in frame else np.array([])

    summary: Dict[str, Any] = {
        "run_key": run_key,
        "n_requested": int(n_requested),
        "n_completed": int(len(completed_ids)),
        "n_failed": n_failed,
    }
    if p90.size:
        summary.update(
            {
                "sens_p90_median": float(np.median(p90)),
                "sens_p90_p16": float(np.percentile(p90, 16)),
                "sens_p90_p84": float(np.percentile(p90, 84)),
                "sens_p90_p025": float(np.percentile(p90, 2.5)),
                "sens_p90_p975": float(np.percentile(p90, 97.5)),
            }
        )
    if mode.size:
        summary.update(
            {
                "sens_mode_median": float(np.median(mode)),
                "sens_mode_p16": float(np.percentile(mode, 16)),
                "sens_mode_p84": float(np.percentile(mode, 84)),
            }
        )

    summary_path = path.parent / f"{path.stem}.summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary

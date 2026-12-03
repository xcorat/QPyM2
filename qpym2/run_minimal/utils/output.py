"""CSV and summary output helpers for the minimal runners."""

import fcntl
import json
import os
import re
from pathlib import Path
from typing import Any, Dict, List, NamedTuple, Optional, Union

import numpy as np
import pandas as pd

from qpym2.io.csv import append_csv
from qpym2.storage.paths import atomic_temp_path

from .stats import STAT_NAMES

TOY_PREFIXES = {
    "sens": "toys_sens",
    "bias": "toys_bias",
    "validation": "fit_validation",
}


class RunOutputs(NamedTuple):
    """Resolved output paths for one minimal run."""

    csv_path: Path
    trace_path: Optional[Path]
    study_dir: Optional[Path]
    output_dir: Path
    output_uuid: Optional[str]


def _safe_token(value: Any, default: str) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value or "").strip()).strip("_")
    return token or default


def resolve_point_id(p: Any) -> str:
    """Return a filesystem-safe point identifier from params."""
    return _safe_token(getattr(p, "POINT_ID", None), "nominal")


def _resolve_params_path(p: Any, value: Union[str, Path]) -> Path:
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = Path(p.params_dir) / path
    return path


def resolve_study_root(cfg: Any, p: Any) -> Optional[Path]:
    """Resolve the study root from params, or discover it from the data root."""
    configured = getattr(p, "STUDY_DIR", None)
    if configured:
        return _resolve_params_path(p, configured)

    study_name = getattr(p, "STUDY_NAME", None)
    if not study_name:
        return None

    data_root = getattr(cfg.paths, "data_root", None)
    if data_root is not None:
        return Path(data_root) / "studies" / str(study_name)
    return Path(cfg.paths.fit_data) / "studies" / str(study_name)


def resolve_run_outputs(
    cfg: Any,
    p: Any,
    *,
    mode: str,
    point: Any,
    run: Any,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
) -> RunOutputs:
    """Resolve output paths using the same layout as ``qpym2.studies``.

    Precedence is ``OUTPUT_CSV`` > ``OUTPUT_DIR`` > canonical storage/study
    layout. Regular fits land in the storage ``output/`` directory; toys land in
    ``<study_dir>/tasks/`` (or ``cfg.paths.toys`` when no study is configured).
    """
    point_id = resolve_point_id(p)
    study_dir = resolve_study_root(cfg, p)
    output_uuid: Optional[str] = None

    if mode == "fit":
        from qpym2.storage.fits import resolve_fit_spec

        spec = resolve_fit_spec(
            paths=cfg.paths,
            stage=cfg.stage,
            model=cfg.model,
            point=point,
            run=run,
            prior_width=prior_width,
            mkchain_samples=mkchain_samples,
        )
        output_uuid = str(spec["output_uuid"])
        csv_path = Path(f"{spec['fit_prefix']}.csv")
        trace_path: Optional[Path] = Path(spec["nc_path"])
    elif mode in TOY_PREFIXES:
        root = Path(study_dir) / "tasks" if study_dir is not None else Path(cfg.paths.toys)
        csv_path = root / f"{TOY_PREFIXES[mode]}_{point_id}.csv"
        trace_path = None
    else:
        raise ValueError(
            f"Unknown run mode {mode!r}; expected 'fit' or one of {sorted(TOY_PREFIXES)}."
        )

    explicit_csv = getattr(p, "OUTPUT_CSV", None)
    explicit_dir = getattr(p, "OUTPUT_DIR", None)
    if explicit_csv:
        csv_path = _resolve_params_path(p, explicit_csv)
        trace_path = csv_path.with_suffix(".nc") if mode == "fit" else None
    elif explicit_dir:
        out_dir = _resolve_params_path(p, explicit_dir)
        csv_path = out_dir / csv_path.name
        if trace_path is not None:
            trace_path = out_dir / trace_path.name

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    return RunOutputs(
        csv_path=csv_path,
        trace_path=trace_path,
        study_dir=study_dir,
        output_dir=csv_path.parent,
        output_uuid=output_uuid,
    )


def resolve_output_path(
    cfg: Any,
    run_key: str,
    *,
    prefix: str = "sens",
    base_dir: Optional[Union[str, Path]] = None,
) -> Path:
    """Return a free-form CSV path (legacy helper).

    Runners use :func:`resolve_run_outputs` so outputs follow the study/storage
    layout. This helper remains for external callers that want an explicit path.
    """
    root = Path(base_dir) if base_dir is not None else Path(cfg.paths.toys)
    return root / f"{prefix}_{cfg.model.key}_{run_key}.csv"


def csv_columns(comps: pd.DataFrame, *, toy: bool = True) -> List[str]:
    """Return the stable CSV column order for one run."""
    base = [
        "run_key",
        "toy_id",
        "task_id",
        "point_id",
        "status",
        "error",
        "output_uuid",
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


def _merge_study_json(path: Path, key: str, payload: Dict[str, Any]) -> Path:
    """Merge one entry into a study-level JSON mapping under a file lock."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lock_path = path.parent / f".{path.name}.lock"
    with open(lock_path, "w", encoding="utf-8") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        try:
            existing: Dict[str, Any] = {}
            if path.is_file() and path.stat().st_size > 0:
                try:
                    loaded = json.loads(path.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    loaded = {}
                if isinstance(loaded, dict):
                    existing = loaded
            existing[str(key)] = payload
            with atomic_temp_path(path, suffix=".json") as tmp_path:
                tmp_path.write_text(json.dumps(existing, indent=2), encoding="utf-8")
                os.replace(tmp_path, path)
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)
    return path


def write_summary(
    path: Path,
    run_key: str,
    n_requested: int,
    *,
    study_dir: Optional[Union[str, Path]] = None,
    point_id: str = "nominal",
    task_id: Optional[Any] = None,
) -> Dict[str, Any]:
    """Write the aggregate sensitivity summary JSON for one run."""
    path = Path(path)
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
    mode = (
        frame["ndbd_mode"].dropna().to_numpy(dtype=float) if "ndbd_mode" in frame else np.array([])
    )

    summary: Dict[str, Any] = {
        "point_id": point_id,
        "task_id": task_id,
        "run_key": run_key,
        "n_requested": int(n_requested),
        "n_toys": int(len(completed_ids)),
        "n_completed": int(len(completed_ids)),
        "n_failed": n_failed,
    }
    for key in ("co_shift", "ndbd_shift"):
        if key in frame.columns and len(frame):
            summary[key] = float(frame[key].iloc[0])
    for key in ("co_cut", "ndbd_cutoff", "model_key"):
        if key in frame.columns and len(frame):
            summary[key] = str(frame[key].iloc[0])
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

    if study_dir is not None:
        _merge_study_json(Path(study_dir) / "sens_summary.json", point_id, summary)
    else:
        summary_path = path.parent / f"{path.stem}.summary.json"
        summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def write_bias_calibration(
    path: Path,
    run_key: str,
    xmin: float,
    *,
    study_dir: Optional[Union[str, Path]] = None,
    point_id: str = "nominal",
    task_id: Optional[Any] = None,
    meta: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Fit ``ndbd_mode = a * ndbd_inj + b`` and write the calibration JSON."""
    from qpym2.fit.bias import get_bias_from_fitdf
    from qpym2.io.toys import read_toys_csv

    path = Path(path)
    frame = read_toys_csv(path, type="bias")
    if "run_key" in frame.columns:
        frame = frame[frame["run_key"] == run_key]

    calibration: Dict[str, Any] = {
        "point_id": point_id,
        "task_id": task_id,
        "run_key": run_key,
        "xmin": float(xmin),
        "n_toys": int(len(frame)),
    }
    if meta:
        for key in ("co_shift", "ndbd_shift", "co_cut", "ndbd_cutoff", "model_key"):
            if key in meta:
                calibration[key] = meta[key]
    try:
        if len(frame) < 2:
            raise ValueError("not enough bias toys for a calibration fit")
        popt, pcov = get_bias_from_fitdf(frame, xmin=xmin)
        calibration.update(
            {
                "a": float(popt[0]),
                "b": float(popt[1]),
                "a_err": float(np.sqrt(max(pcov[0, 0], 0.0))),
                "b_err": float(np.sqrt(max(pcov[1, 1], 0.0))),
                "pcov": pcov.tolist(),
                "pcov_00": float(pcov[0, 0]),
                "pcov_01": float(pcov[0, 1]),
                "pcov_10": float(pcov[1, 0]),
                "pcov_11": float(pcov[1, 1]),
            }
        )
    except Exception as exc:
        calibration["error"] = repr(exc)

    if study_dir is not None:
        _merge_study_json(Path(study_dir) / "bias_calibration.json", point_id, calibration)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        output_path = path.parent / f"{path.stem}.bias_calibration.json"
        output_path.write_text(json.dumps(calibration, indent=2), encoding="utf-8")
    return calibration


def write_validation_summary(
    path: Path,
    run_key: str,
    *,
    study_dir: Optional[Union[str, Path]] = None,
    point_id: str = "nominal",
    task_id: Optional[Any] = None,
    meta: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Write pull and recovery summary statistics for validation toys."""
    path = Path(path)
    frame = pd.read_csv(path)
    if "run_key" in frame.columns:
        frame = frame[frame["run_key"] == run_key]
    if "status" in frame.columns:
        frame = frame[frame["status"] == "ok"]

    pulls = frame["pull"].dropna().to_numpy(dtype=float) if "pull" in frame else np.array([])
    summary: Dict[str, Any] = {
        "point_id": point_id,
        "task_id": task_id,
        "run_key": run_key,
        "n_completed": int(len(frame)),
    }
    if meta:
        for key in ("co_shift", "ndbd_shift", "co_cut", "ndbd_cutoff", "model_key"):
            if key in meta:
                summary[key] = meta[key]
    if "ndbd_mode" in frame and "ndbd_inj_" in frame:
        summary.update(
            {
                "ndbd_mode_mean": float(frame["ndbd_mode"].mean()),
                "ndbd_inj_mean": float(frame["ndbd_inj_"].mean()),
                "ndbd_bias_mean": float((frame["ndbd_mode"] - frame["ndbd_inj_"]).mean()),
            }
        )
    if pulls.size:
        summary.update(
            {
                "ndbd_pull_mean": float(np.mean(pulls)),
                "ndbd_pull_std": float(np.std(pulls)),
                "ndbd_pull_p16": float(np.percentile(pulls, 16)),
                "ndbd_pull_p84": float(np.percentile(pulls, 84)),
            }
        )

    if study_dir is not None:
        _merge_study_json(Path(study_dir) / "validation_summary.json", point_id, summary)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        output_path = path.parent / f"{path.stem}.validation_summary.json"
        output_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary

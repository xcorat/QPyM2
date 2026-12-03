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


def write_bias_calibration(path: Path, run_key: str, xmin: float) -> Dict[str, Any]:
    """Fit ``ndbd_mode = a * ndbd_inj + b`` and write the calibration JSON."""
    from qpym2.fit.bias import get_bias_from_fitdf
    from qpym2.io.toys import read_toys_csv

    frame = read_toys_csv(path, type="bias")
    if "run_key" in frame.columns:
        frame = frame[frame["run_key"] == run_key]

    calibration: Dict[str, Any] = {
        "run_key": run_key,
        "xmin": float(xmin),
        "n_toys": int(len(frame)),
    }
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
            }
        )
    except Exception as exc:
        calibration["error"] = repr(exc)

    path.parent.mkdir(parents=True, exist_ok=True)
    output_path = path.parent / f"{path.stem}.bias_calibration.json"
    output_path.write_text(json.dumps(calibration, indent=2), encoding="utf-8")
    return calibration


def write_validation_summary(path: Path, run_key: str) -> Dict[str, Any]:
    """Write pull and recovery summary statistics for validation toys."""
    frame = pd.read_csv(path)
    if "run_key" in frame.columns:
        frame = frame[frame["run_key"] == run_key]
    if "status" in frame.columns:
        frame = frame[frame["status"] == "ok"]

    pulls = frame["pull"].dropna().to_numpy(dtype=float) if "pull" in frame else np.array([])
    summary: Dict[str, Any] = {
        "run_key": run_key,
        "n_completed": int(len(frame)),
    }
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

    path.parent.mkdir(parents=True, exist_ok=True)
    output_path = path.parent / f"{path.stem}.validation_summary.json"
    output_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary

"""Run-level utilities: keys, metadata, and point fitting."""

import hashlib
import json
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from qpym2.fit.fit import sample_m2
from qpym2.models import m2
from qpym2.utils.hists import get_sum_hist

from .stats import logp_mode, posterior_stats


def background_norms(comps: pd.DataFrame) -> np.ndarray:
    """Return component norms with the signal set to zero."""
    norms = comps["integral"].to_numpy(dtype=float).copy()
    norms[list(comps.index).index("ndbd")] = 0.0
    return norms


def sensitivity_hist(comps: pd.DataFrame) -> Tuple[np.ndarray, float]:
    """Return the background-only sum histogram and its expected event count."""
    norms = background_norms(comps)
    hsum = np.clip(get_sum_hist(comps, norms), 0.0, None)
    n_expected = float(hsum.sum())
    if n_expected <= 0:
        raise ValueError("Expected background histogram is empty")
    return hsum, n_expected


def make_seeds(n_fits: int, seed: int) -> List[int]:
    """Derive one reproducible child seed per toy."""
    return [
        int(child.generate_state(1, dtype=np.uint32)[0])
        for child in np.random.SeedSequence(seed).spawn(n_fits)
    ]


def fit_point(
    *,
    comps: pd.DataFrame,
    data: np.ndarray,
    xedges: np.ndarray,
    yedges: np.ndarray,
    run: Any,
    seed: int,
    meta: Dict[str, Any],
    n_expected_bkg: float,
    injected: float = 0.0,
) -> Tuple[Dict[str, Any], Any]:
    """Fit one dataset and return the CSV row and the ArviZ trace."""
    started = time.perf_counter()
    fik = m2.make_fik(comps, data, xedges, yedges)
    pymc_model = m2.m2_model(comps, fik)
    trace = sample_m2(pymc_model, run, seed=int(seed))

    row: Dict[str, Any] = dict(meta)
    row.update(
        {
            "status": "ok",
            "error": "",
            "n_events": int(len(data)),
            "n_expected_bkg": float(n_expected_bkg),
        }
    )

    for var in comps.index:
        if var not in trace.posterior.data_vars:
            continue
        for stat, value in posterior_stats(trace.posterior[var].values).items():
            row[f"{var}_{stat}"] = value

    row["logp_mode_"] = logp_mode(trace)

    mode = float(row.get("ndbd_mode", float("nan")))
    upp34 = float(row.get("ndbd_upp34", float("nan")))
    width = upp34 - mode
    row["pull"] = (
        float((mode - injected) / width) if np.isfinite(width) and abs(width) > 1e-12 else 0.0
    )
    row["elapsed_s"] = float(time.perf_counter() - started)
    return row, trace


def make_run_key(
    *,
    run_type: str = "sens",
    model_key: str,
    co_cut: Any,
    ndbd_cutoff: Any,
    co_shift: float,
    ndbd_shift: float,
    skip_roi: Any,
    prior_width: str,
    mkchain_samples: int,
    n_fits: int,
    seed: int,
    run: Any,
) -> str:
    """Build a short deterministic key for the full run configuration."""
    payload = {
        "run_type": run_type,
        "model_key": model_key,
        "co_cut": co_cut,
        "ndbd_cutoff": ndbd_cutoff,
        "co_shift": co_shift,
        "ndbd_shift": ndbd_shift,
        "skip_roi": skip_roi,
        "prior_width": prior_width,
        "mkchain_samples": mkchain_samples,
        "n_fits": n_fits,
        "seed": seed,
        "chains": run.chains,
        "draws": run.draws,
        "tune": run.tune,
        "target_accept": run.target_accept,
    }
    encoded = json.dumps(payload, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha1(encoded).hexdigest()[:12]


def build_meta(
    *,
    run_key: str,
    run_type: str = "sens",
    model_key: str,
    point: Any,
    prior_width: str,
    mkchain_samples: int,
    seed: int,
    run: Any,
    ndbd_inj: Optional[float] = 0.0,
    task_id: Optional[Any] = None,
    point_id: str = "nominal",
    output_uuid: Optional[str] = None,
) -> Dict[str, Any]:
    """Build the per-row metadata shared by all fits in one run."""
    meta: Dict[str, Any] = {
        "run_key": run_key,
        "task_id": task_id,
        "point_id": point_id,
        "output_uuid": output_uuid,
        "type_": run_type,
        "model_key": model_key,
        "co_cut": str(point.co_cut),
        "ndbd_cutoff": str(point.ndbd_cutoff),
        "co_shift": float(point.co_shift),
        "ndbd_shift": float(point.ndbd_shift),
        "skip_roi": str(point.skip_roi),
        "prior_width": str(prior_width),
        "mkchain_samples": int(mkchain_samples),
        "seed": int(seed),
        "chains": int(run.chains),
        "draws": int(run.draws),
        "tune": int(run.tune),
        "target_accept": float(run.target_accept),
    }
    if ndbd_inj is not None:
        meta["ndbd_inj_"] = float(ndbd_inj)
    return meta

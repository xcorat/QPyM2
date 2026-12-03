"""Toy generation, execution, and resume helpers."""

from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np
import pandas as pd

from qpym2.utils.hists import sample_hist

from .run_utils import fit_point


def run_one_toy(
    toy_id: int,
    *,
    comps: pd.DataFrame,
    hsum: np.ndarray,
    xedges: np.ndarray,
    yedges: np.ndarray,
    run: Any,
    seeds: Sequence[int],
    meta: Dict[str, Any],
    n_expected_bkg: float,
) -> Dict[str, Any]:
    """Generate and fit one background-only toy."""
    toy_seed = int(seeds[toy_id])
    np.random.seed(toy_seed)
    data = sample_hist(hsum, xedges, yedges)
    row, _ = fit_point(
        comps=comps,
        data=data,
        xedges=xedges,
        yedges=yedges,
        run=run,
        seed=toy_seed,
        meta=meta,
        n_expected_bkg=n_expected_bkg,
    )
    row["toy_id"] = int(toy_id)
    return row


def safe_run(toy_id: int, state: Dict[str, Any], fail_fast: bool) -> Dict[str, Any]:
    """Run one toy, optionally converting failures into CSV rows."""
    try:
        return run_one_toy(toy_id, **state)
    except Exception as exc:
        if fail_fast:
            raise
        row = dict(state["meta"])
        row.update(
            {
                "toy_id": int(toy_id),
                "status": "failed",
                "error": repr(exc),
                "n_events": float("nan"),
                "n_expected_bkg": float(state["n_expected_bkg"]),
                "elapsed_s": float("nan"),
            }
        )
        return row


_WORKER_STATE: Dict[str, Any] = {}
_WORKER_FAIL_FAST = False


def worker_init(state: Dict[str, Any], fail_fast: bool) -> None:
    """Initializer for ``multiprocessing.Pool`` workers."""
    global _WORKER_STATE, _WORKER_FAIL_FAST
    _WORKER_STATE = state
    _WORKER_FAIL_FAST = fail_fast


def worker_run(toy_id: int) -> Dict[str, Any]:
    """Pool entry point for one toy."""
    return safe_run(toy_id, _WORKER_STATE, _WORKER_FAIL_FAST)


def pending_toy_ids(
    path: Path,
    run_key: str,
    n_fits: int,
    resume: bool,
) -> List[int]:
    """Return toy IDs not already completed for this run key."""
    completed: set = set()
    if resume and path.is_file() and path.stat().st_size > 0:
        previous = pd.read_csv(path)
        if "run_key" in previous.columns:
            previous = previous[previous["run_key"] == run_key]
        if "status" in previous.columns:
            previous = previous[previous["status"] == "ok"]
        completed = {int(value) for value in previous["toy_id"].dropna().unique()}
    return [toy_id for toy_id in range(n_fits) if toy_id not in completed]

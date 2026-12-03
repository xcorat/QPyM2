"""Toy generation, execution, and resume helpers."""

import multiprocessing as mp
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from qpym2.utils.hists import get_sum_hist, sample_hist

from .output import append_row
from .run_utils import background_norms, fit_point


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
    toy_mode: str = "sens",
    bias_min: float = 5.0,
    bias_max: float = 200.0,
    truth_norms: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Generate and fit one toy for ``sens``, ``bias``, or ``validation``."""
    toy_seed = int(seeds[toy_id])
    np.random.seed(toy_seed)
    signal_index = list(comps.index).index("ndbd")

    if toy_mode == "sens":
        injected = 0.0
        toy_hist = hsum
    elif toy_mode == "bias":
        rng = np.random.default_rng(toy_seed)
        injected = float(rng.uniform(bias_min, bias_max))
        norms = background_norms(comps)
        norms[signal_index] = injected
        toy_hist = np.clip(get_sum_hist(comps, norms), 0.0, None)
    elif toy_mode == "validation":
        if truth_norms is None:
            raise ValueError("validation toys require truth_norms")
        norms = np.asarray(truth_norms, dtype=float).copy()
        injected = float(norms[signal_index])
        toy_hist = np.clip(get_sum_hist(comps, norms), 0.0, None)
    else:
        raise ValueError(f"Unknown toy_mode: {toy_mode!r}")

    data = sample_hist(toy_hist, xedges, yedges)
    row, _ = fit_point(
        comps=comps,
        data=data,
        xedges=xedges,
        yedges=yedges,
        run=run,
        seed=toy_seed,
        meta=meta,
        n_expected_bkg=n_expected_bkg,
        injected=injected,
    )
    row["toy_id"] = int(toy_id)
    row["ndbd_inj_"] = float(injected)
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


def run_toy_batch(
    *,
    label: str,
    output_path: Path,
    columns: List[str],
    state: Dict[str, Any],
    n_fits: int,
    run_key: str,
    workers: int,
    max_tasks_per_child: int,
    fail_fast: bool,
    resume: bool,
) -> Tuple[int, int]:
    """Run all pending toys serially or with a process pool."""
    todo = pending_toy_ids(output_path, run_key, n_fits, resume)
    total = len(todo)
    started = time.perf_counter()
    n_ok = 0
    n_failed = 0

    def _handle(index: int, row: Dict[str, Any]) -> None:
        nonlocal n_ok, n_failed
        append_row(row, output_path, columns)
        if row["status"] == "ok":
            n_ok += 1
            print(
                f"[{index}/{total}] toy={row['toy_id']} "
                f"ndbd_inj={row.get('ndbd_inj_', float('nan')):.2f} "
                f"ndbd_p90={row.get('ndbd_p90', float('nan')):.3f}",
                flush=True,
            )
        else:
            n_failed += 1
            print(f"[{index}/{total}] toy={row['toy_id']} FAILED: {row['error']}", flush=True)

    if workers <= 1:
        for index, toy_id in enumerate(todo, start=1):
            _handle(index, safe_run(toy_id, state, fail_fast))
    else:
        with mp.Pool(
            processes=workers,
            initializer=worker_init,
            initargs=(state, fail_fast),
            maxtasksperchild=max_tasks_per_child,
        ) as pool:
            for index, row in enumerate(
                pool.imap_unordered(worker_run, todo, chunksize=1), start=1
            ):
                _handle(index, row)

    elapsed = time.perf_counter() - started
    print(f"[{label}] done in {elapsed:.1f}s: {n_ok} ok, {n_failed} failed -> {output_path}")
    return n_ok, n_failed

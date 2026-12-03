"""Posterior summary statistics for the minimal runners."""

from typing import Any, Dict

import numpy as np

from qpym2.fit.results import _get_stats
from qpym2.fit.summary import _extract_logp_array
from qpym2.utils.mathy import get_mode


STAT_NAMES = ("mode", "mean", "std", "p16", "p90", "upp34")


def posterior_stats(values: Any) -> Dict[str, float]:
    """Posterior summary stats using the existing ``fit.results._get_stats``."""
    x = np.asarray(values, dtype=float).ravel()
    x = x[np.isfinite(x)]
    if x.size == 0:
        return {name: float("nan") for name in STAT_NAMES}
    if np.allclose(x, x[0]):
        value = float(x[0])
        return {name: value for name in STAT_NAMES}

    stats = _get_stats(x)
    return {
        "mode": float(stats["mode"]),
        "mean": float(stats["mean"]),
        "std": float(np.std(x)),
        "p16": float(stats["p16"]),
        "p90": float(stats["p90"]),
        "upp34": float(stats["upp34"]),
    }


def logp_mode(trace: Any) -> float:
    """Return the mode of the ``pik`` log-likelihood samples, if present."""
    arr = _extract_logp_array(trace)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan")
    try:
        return float(get_mode(arr))
    except Exception:
        return float(np.median(arr))

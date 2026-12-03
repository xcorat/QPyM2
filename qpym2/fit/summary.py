"""Lightweight, PyMC-free posterior summary extraction helpers."""

from typing import Any, Dict, Optional

import numpy as np
import pandas as pd


def _extract_logp_array(trace: Any) -> np.ndarray:
    if not hasattr(trace, "log_likelihood") or trace.log_likelihood is None:
        return np.array([], dtype=float)
    ll = trace.log_likelihood
    if hasattr(ll, "pik"):
        return np.asarray(ll.pik.values, dtype=float).ravel()
    if isinstance(ll, dict) and "pik" in ll:
        return np.asarray(ll["pik"], dtype=float).ravel()
    return np.array([], dtype=float)


def summarize_posterior(
    trace: Optional[Any],
    table: Optional[pd.DataFrame] = None,
) -> Dict[str, Any]:
    """Compute fast vectorized posterior and component-table summary statistics.

    Args:
        trace: Optional ArviZ InferenceData (or duck-typed object with ``posterior``).
        table: Optional fit components DataFrame with ``integral`` column.

    Returns:
        Flat dictionary of scalar summary metrics suitable for CSV/JSON export.
    """
    summary: Dict[str, Any] = {}

    if trace is not None and hasattr(trace, "posterior") and trace.posterior is not None:
        posterior = trace.posterior
        sizes = getattr(posterior, "sizes", None)
        if isinstance(sizes, dict) or hasattr(sizes, "get"):
            if "chain" in sizes:
                summary["n_chains"] = int(sizes["chain"])
            if "draw" in sizes:
                summary["n_draws"] = int(sizes["draw"])

        for var in posterior.data_vars:
            vals = np.asarray(posterior[var].values, dtype=float).ravel()
            if vals.size == 0:
                continue
            q05, q16, q50, q84, q90, q95 = np.percentile(vals, [5, 16, 50, 84, 90, 95])
            summary[f"{var}_mean"] = float(np.mean(vals))
            summary[f"{var}_std"] = float(np.std(vals))
            summary[f"{var}_q05"] = float(q05)
            summary[f"{var}_q16"] = float(q16)
            summary[f"{var}_q50"] = float(q50)
            summary[f"{var}_q84"] = float(q84)
            summary[f"{var}_q90"] = float(q90)
            summary[f"{var}_q95"] = float(q95)

        ll_vals = _extract_logp_array(trace)
        if ll_vals.size > 0:
            summary["logp_mean"] = float(np.mean(ll_vals))
            summary["logp_median"] = float(np.median(ll_vals))
        else:
            summary["logp_mean"] = float("nan")
            summary["logp_median"] = float("nan")

        sample_stats = getattr(trace, "sample_stats", None)
        if sample_stats is not None and "diverging" in sample_stats:
            summary["n_divergences"] = int(np.sum(sample_stats["diverging"].values))

    if table is not None and hasattr(table, "index") and "integral" in table.columns:
        for comp_name in table.index:
            summary[f"{comp_name}_integral"] = float(table.loc[comp_name, "integral"])

    return summary

"""Toy fit-validation simulations for study points."""

import time
from pathlib import Path
from typing import Any, Dict, Optional, Union

import numpy as np
import pandas as pd

from qpym2.cfg.layout import Layout
from qpym2.cfg.model import Model
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging
from qpym2.fit.results import _get_stats
from qpym2.models import m2
from qpym2.storage.backend import read_fit
from qpym2.studies._common import (
    check_task_status,
    extract_logp_mode,
    get_task_paths,
    patch_pymc_parallel,
    write_task_csv_atomic,
)
from qpym2.utils.hists import get_empty_hist, get_sum_hist, sample_hist


def check_fit_validation_toys(
    point: Any, study_dir: Union[str, Path], n_toys: int = 200
) -> Dict[str, Any]:
    """Check completion status for fit-validation toys at one study point."""
    return check_task_status(
        study_dir=study_dir,
        prefix="fit_validation",
        point=point,
        target_count=n_toys,
        target_key="n_toys",
    )


def _sample_validation_fit(
    data: np.ndarray,
    fit_comps: pd.DataFrame,
    xedges: np.ndarray,
    yedges: np.ndarray,
    run: Run,
    seed: int,
) -> Any:
    """Fit one generated validation dataset."""
    patch_pymc_parallel()
    import pymc as pm

    fik = m2.make_fik(fit_comps, data, xedges, yedges)
    pymc_model = m2.m2_model(fit_comps, fik)
    with pymc_model:
        return pm.sample(
            draws=run.draws,
            tune=run.tune,
            chains=run.chains,
            cores=1 if run.single_core else run.chains,
            return_inferencedata=True,
            target_accept=run.target_accept,
            progressbar=False,
            idata_kwargs={"log_likelihood": True},
            random_seed=seed,
        )


def run_fit_validation_toys(
    point: Any,
    paths: Layout,
    stage: Staging,
    model: Model,
    study_dir: Union[str, Path],
    run: Run,
    *,
    n_toys: int = 200,
    seed: int = 42,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    truth_estimator: str = "posterior_mode",
    fit_fn: Optional[Any] = None,
    force: bool = False,
    verbose: bool = True,
    progress_offset: int = 0,
    progress_total: Optional[int] = None,
    progress_started_at: Optional[float] = None,
) -> Path:
    """Generate and refit toy datasets using the reference fit's posterior mode."""
    task_csv, _ = get_task_paths(study_dir, "fit_validation", point.point_id)
    if not force:
        status = check_fit_validation_toys(point, study_dir, n_toys=n_toys)
        if status["is_completed"]:
            if verbose:
                print(
                    f"[{point.point_id}] Fit-validation toys already completed "
                    f"({status['n_toys_completed']} rows). Skipping."
                )
            return task_csv

    if truth_estimator != "posterior_mode":
        raise ValueError("fit_validation.truth_estimator currently supports only 'posterior_mode'.")

    fit_spec = point.get_fit_spec(
        paths,
        stage,
        model,
        run=run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
    )
    fit_comps, reference_trace, _, _ = read_fit(fit_spec["fit_prefix"])
    if reference_trace is None:
        raise FileNotFoundError(
            f"Reference fit trace is missing for {point.point_id}: "
            f"{fit_spec['fit_prefix']}.nc. Run the study fits with --save-trace first."
        )

    component_names = list(fit_comps.index)
    missing = [name for name in component_names if name not in reference_trace.posterior]
    if missing:
        raise ValueError(f"Reference trace is missing fit components: {missing}")
    truth_norms = np.asarray(
        [
            float(_get_stats(reference_trace.posterior[name].values.flatten())["mode"])
            for name in component_names
        ],
        dtype=float,
    )
    if np.any(~np.isfinite(truth_norms)) or np.any(truth_norms < 0):
        raise ValueError(
            f"Reference posterior modes must be finite and non-negative: {truth_norms}"
        )

    _, xedges, yedges = get_empty_hist(model.h2uv)
    xedges = np.asarray(xedges)
    yedges = np.asarray(yedges)
    expected_hist_shape = (len(xedges) - 1, len(yedges) - 1)
    for name, hist in fit_comps["pdf_hist"].items():
        if np.asarray(hist).shape != expected_hist_shape:
            raise ValueError(
                f"Template shape mismatch for component {name!r}: "
                f"{np.asarray(hist).shape} != {expected_hist_shape}."
            )

    sum_hist = get_sum_hist(fit_comps, truth_norms)
    if not np.isfinite(sum_hist.sum()) or sum_hist.sum() <= 0:
        raise ValueError("Reference posterior modes produce an empty or invalid toy spectrum.")

    rows = []
    start = time.monotonic()
    campaign_start = progress_started_at if progress_started_at is not None else start
    for toy_id in range(n_toys):
        toy_seed = int(seed + point.task_id * max(n_toys, 1) + toy_id + 1)
        np.random.seed(toy_seed)
        toy_data = sample_hist(sum_hist, xedges, yedges)
        trace = (
            fit_fn(toy_data, fit_comps, xedges, yedges, run=run, seed=toy_seed)
            if fit_fn is not None
            else _sample_validation_fit(toy_data, fit_comps, xedges, yedges, run, toy_seed)
        )

        row = {
            "toy_id": toy_id,
            "task_id": point.task_id,
            "point_id": point.point_id,
            "model_key": point.model_key,
            "co_shift": point.co_shift,
            "ndbd_shift": point.ndbd_shift,
            "co_cut": str(point.co_cut),
            "ndbd_cutoff": str(point.ndbd_cutoff),
            "logp_mode": extract_logp_mode(trace),
        }
        for name, truth in zip(component_names, truth_norms):
            posterior = trace.posterior[name].values.flatten()
            stats = _get_stats(posterior)
            row[f"{name}_truth"] = float(truth)
            for stat_name, value in stats.items():
                row[f"{name}_{stat_name}"] = float(value)
        rows.append(row)

        if verbose:
            done = toy_id + 1
            campaign_done = progress_offset + done
            campaign_total = progress_total or n_toys
            elapsed = time.monotonic() - campaign_start
            eta = (
                elapsed / campaign_done * (campaign_total - campaign_done) if campaign_done else 0.0
            )
            print(
                f"[{point.point_id}] nfits done: {campaign_done}/{campaign_total} "
                f"({done}/{n_toys} for this point; elapsed {elapsed / 60:.1f} min, "
                f"ETA {eta / 60:.1f} min)",
                flush=True,
            )

    write_task_csv_atomic(pd.DataFrame(rows), task_csv)
    if verbose:
        print(f"[{point.point_id}] Saved {len(rows)} fit-validation toys: {task_csv}")
    return task_csv

"""Regular-fit (``type: fit``) study planning, task execution, and result collection."""

import os
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Tuple, Union

import pandas as pd

from qpym2.cfg.load import Config
from qpym2.cfg.run import Run
from qpym2.fit.summary import summarize_posterior
from qpym2.storage.backend import fit_exists, read_fit
from qpym2.storage.fits import execute_storage_fit, is_fit_cache_valid, resolve_fit_spec
from qpym2.storage.paths import (
    atomic_temp_path,
    format_coord_bin_dir,
    format_roi_dir,
    format_thr_dir,
    get_study_paths,
)
from qpym2.storage.study import record_study_points
from qpym2.studies.config import StudySpec
from qpym2.studies.plan import (
    StudyPlan,
    TaskSpec,
    build_fit_command,
    derive_point_seed,
    plan_inputs,
)


def resolve_fit_run(
    cfg: Config,
    spec: StudySpec,
    cli_run_overrides: Optional[Mapping[str, Any]] = None,
) -> Run:
    """Resolve effective ``Run`` with precedence ``execution_profiles < fit: < CLI``."""
    eff = cfg.run.with_overrides(**spec.fit.run_overrides_dict())
    if cli_run_overrides:
        eff = eff.with_overrides(**dict(cli_run_overrides))
    return eff


def plan_fits(
    cfg: Config,
    spec: StudySpec,
    eff_run: Run,
) -> Tuple[TaskSpec, ...]:
    """Plan regular Bayesian fit tasks across all study points."""
    tasks: List[TaskSpec] = []
    for sp in spec.points:
        model = cfg.get_model(sp.model_key)
        fit_spec = resolve_fit_spec(
            paths=cfg.paths,
            stage=cfg.stage,
            model=model,
            point=sp.point,
            run=eff_run,
            prior_width=spec.fit.prior_width,
            mkchain_samples=spec.fit.mkchain_samples,
            model_name=spec.fit.model_name,
        )
        fit_prefix = Path(fit_spec["fit_prefix"])
        h5_path = Path(fit_spec["h5_path"])
        nc_path = Path(fit_spec["nc_path"])

        is_valid = is_fit_cache_valid(
            fit_prefix,
            draws=eff_run.draws,
            chains=eff_run.chains,
            require_trace=eff_run.save_trace,
        )
        has_h5 = fit_exists(fit_prefix, check_trace=False)
        has_trace = fit_exists(fit_prefix, check_trace=True)
        status = "CACHED" if is_valid else ("STALE" if has_h5 else "PENDING")

        expected = (h5_path, nc_path) if eff_run.save_trace else (h5_path,)
        seed = derive_point_seed(spec.fit.seed, sp.point_id, salt="fit")
        cmd = build_fit_command(
            spec,
            sp.model_key,
            sp.point,
            eff_run,
            prior_width=spec.fit.prior_width,
            mkchain_samples=spec.fit.mkchain_samples,
            model_name=spec.fit.model_name,
            seed=seed,
        )

        tasks.append(
            TaskSpec(
                stage="fits",
                task_id=f"fit:{sp.point_id}",
                point_ids=(sp.point_id,),
                model_key=sp.model_key,
                point=sp.point,
                command=cmd,
                expected_outputs=expected,
                status=status,
                seed=seed,
                metadata={
                    "output_uuid": fit_spec["output_uuid"],
                    "fit_prefix": str(fit_prefix),
                    "h5_path": str(h5_path),
                    "nc_path": str(nc_path),
                    "output_dir": str(fit_spec["output_dir"]),
                    "has_h5": has_h5,
                    "has_trace": has_trace,
                    "prior_width": fit_spec["prior_width"],
                    "mkchain_samples": fit_spec["mkchain_samples"],
                    "model_name": spec.fit.model_name,
                },
            )
        )

    return tuple(tasks)


def build_study_plan(
    cfg: Config,
    spec: StudySpec,
    *,
    cli_run_overrides: Optional[Mapping[str, Any]] = None,
) -> StudyPlan:
    """Build the complete resolved ``StudyPlan`` for a study specification."""
    eff_run = resolve_fit_run(cfg, spec, cli_run_overrides=cli_run_overrides)
    input_tasks = plan_inputs(cfg, spec)
    fit_tasks = plan_fits(cfg, spec, eff_run)
    return StudyPlan(
        study_name=spec.name,
        study_type=spec.study_type,
        description=spec.description,
        study_dir=spec.study_dir,
        effective_run=eff_run,
        points=spec.points,
        input_tasks=input_tasks,
        fit_tasks=fit_tasks,
    )


def run_fit_task(
    cfg: Config,
    spec: StudySpec,
    task: TaskSpec,
    eff_run: Run,
    *,
    force: bool = False,
    sample_fn: Optional[Callable[..., Any]] = None,
) -> Dict[str, Any]:
    """Execute one planned fit task in-process via :func:`execute_storage_fit`."""
    return execute_storage_fit(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.get_model(task.model_key),
        point=task.point,
        run=eff_run,
        prior_width=spec.fit.prior_width,
        mkchain_samples=spec.fit.mkchain_samples,
        model_name=spec.fit.model_name,
        seed=task.seed,
        force=force,
        dry_run=False,
        sample_fn=sample_fn,
    )


def collect_fits(
    cfg: Config,
    plan: StudyPlan,
    *,
    output_csv: Optional[Union[str, Path]] = None,
) -> pd.DataFrame:
    """Collect valid fit artifacts into ``results.csv`` and upsert ``<study>.sqlite``."""
    study_paths = get_study_paths(plan.study_dir, plan.study_name)
    eff_run = plan.effective_run

    rows: List[Dict[str, Any]] = []
    db_records: List[Dict[str, Any]] = []
    for sp, task in zip(plan.points, plan.fit_tasks):
        model = cfg.get_model(sp.model_key)
        roi_dir = format_roi_dir(*model.roi)
        thr_dir = format_thr_dir(model.threshold)
        coord_bin_dir = format_coord_bin_dir(model.coord, model.bin_size)

        fit_prefix = Path(task.metadata["fit_prefix"])
        output_uuid = str(task.metadata["output_uuid"])
        is_valid = is_fit_cache_valid(
            fit_prefix,
            draws=eff_run.draws,
            chains=eff_run.chains,
            require_trace=eff_run.save_trace,
        )

        if not is_valid:
            db_records.append(
                {
                    "point_id": sp.point_id,
                    "study_name": plan.study_name,
                    "task_id": sp.index,
                    "roi_dir": roi_dir,
                    "thr_dir": thr_dir,
                    "coord_bin_dir": coord_bin_dir,
                    "output_uuid": output_uuid,
                    "status": "pending",
                    "summary_json": None,
                }
            )
            continue

        table, trace, _, metadata = read_fit(fit_prefix)
        mcmc_meta = metadata.get("mcmc") if isinstance(metadata.get("mcmc"), dict) else {}
        has_trace = fit_exists(fit_prefix, check_trace=True)

        row: Dict[str, Any] = {
            "point_id": sp.point_id,
            "task_id": sp.index,
            "model_key": sp.model_key,
            "co_cut": sp.point.co_cut,
            "ndbd_cutoff": sp.point.ndbd_cutoff,
            "co_shift": sp.point.co_shift,
            "ndbd_shift": sp.point.ndbd_shift,
            "blinded": sp.point.blinded,
            "skip_roi": (
                f"{sp.point.skip_roi[0]:g},{sp.point.skip_roi[1]:g}"
                if sp.point.skip_roi is not None
                else None
            ),
            "suffix": sp.point.suffix,
            "output_uuid": output_uuid,
            "has_trace": has_trace,
            "chains": mcmc_meta.get("chains", eff_run.chains),
            "draws": mcmc_meta.get("draws", eff_run.draws),
            "tune": mcmc_meta.get("tune", eff_run.tune),
            "h5_path": str(task.metadata["h5_path"]),
            "nc_path": str(task.metadata["nc_path"]) if has_trace else None,
        }
        row.update(summarize_posterior(trace, table))
        rows.append(row)

        db_records.append(
            {
                "point_id": sp.point_id,
                "study_name": plan.study_name,
                "task_id": sp.index,
                "roi_dir": roi_dir,
                "thr_dir": thr_dir,
                "coord_bin_dir": coord_bin_dir,
                "output_uuid": output_uuid,
                "status": "completed",
                "summary_json": row,
            }
        )

    results_df = pd.DataFrame(rows)
    target_csv = Path(output_csv) if output_csv is not None else study_paths["results_csv"]
    with atomic_temp_path(target_csv, suffix=".csv") as tmp_csv:
        results_df.to_csv(tmp_csv, index=False)
        os.replace(tmp_csv, target_csv)

    record_study_points(study_paths["sqlite"], db_records)
    return results_df

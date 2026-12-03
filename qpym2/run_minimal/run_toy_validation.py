"""Minimal QPyM2 validation-toy runner.

Fits pseudo-experiments generated with all component norms set to the posterior
modes of a reference fit, then writes pull/recovery results.  This is the
closure/validation counterpart to ``run_toy_sens.py`` and ``run_toy_bias.py``.

Parameters are loaded into ``p`` from ``PARAMS.py`` next to this file, unless
``QPYM2_PARAMS`` points to another params file.  The reference trace is taken
from ``p.REFERENCE_NC`` when set, otherwise from the canonical storage fit path.

Output:
    - ``<study_dir>/tasks/fit_validation_<point_id>.csv``
    - ``<study_dir>/validation_summary.json`` (or a per-run summary next to the CSV)

Usage:
    python -m qpym2.run_minimal.run_toy_validation
"""

import json
from pathlib import Path

from qpym2.cfg.load import load
from qpym2.cfg.point import Point
from qpym2.run_minimal.utils.output import (
    csv_columns,
    resolve_point_id,
    resolve_run_outputs,
    write_validation_summary,
)
from qpym2.run_minimal.utils.params import load_params, resolve_config_dir
from qpym2.run_minimal.utils.run_utils import (
    build_meta,
    make_run_key,
    make_seeds,
    sensitivity_hist,
)
from qpym2.run_minimal.utils.storage import (
    build_components,
    load_reference_modes,
    resolve_reference_fit,
)
from qpym2.run_minimal.utils.toys import run_toy_batch


def _resolve_reference_nc(cfg, p, point, run, fit_inputs) -> Path:
    if p.REFERENCE_NC:
        path = Path(p.REFERENCE_NC).expanduser()
        if not path.is_absolute():
            path = Path(p.params_dir) / path
    else:
        path = resolve_reference_fit(
            cfg,
            point,
            run,
            prior_width=fit_inputs.prior_width,
            mkchain_samples=fit_inputs.mkchain_samples,
        )["nc_path"]
    if not path.is_file():
        raise FileNotFoundError(f"Reference fit trace not found: {path}")
    return path


def main() -> None:
    p = load_params(default_path=Path(__file__).resolve().with_name("PARAMS.py"))
    config_dir = resolve_config_dir(p)

    cfg = load(
        environment=p.ENVIRONMENT,
        staging=p.STAGING,
        analysis=p.ANALYSIS,
        execution_profile=p.EXECUTION_PROFILE,
        model_key=p.MODEL_KEY,
        overrides=p.OVERRIDES,
        config_dir=config_dir,
    )
    point = Point(
        co_cut=p.CO_CUT,
        ndbd_cutoff=p.NDBD_CUTOFF,
        co_shift=p.CO_SHIFT,
        ndbd_shift=p.NDBD_SHIFT,
        skip_roi=tuple(p.SKIP_ROI) if p.SKIP_ROI else None,
    )
    run = cfg.run.with_overrides(
        chains=p.CHAINS,
        draws=p.DRAWS,
        tune=p.TUNE,
        target_accept=p.TARGET_ACCEPT,
        single_core=p.SINGLE_CORE,
    )
    if p.WORKERS > 1:
        run = run.with_overrides(single_core=True)

    fit_inputs = build_components(
        cfg,
        point,
        prior_width=p.PRIOR_WIDTH,
        mkchain_samples=p.MKCHAIN_SAMPLES,
        seed=p.SEED,
    )
    comps = fit_inputs.comps
    hsum, n_expected_bkg = sensitivity_hist(comps)
    reference_nc = _resolve_reference_nc(cfg, p, point, run, fit_inputs)
    truth_norms = load_reference_modes(reference_nc, comps)

    run_key = make_run_key(
        run_type="validation",
        model_key=cfg.model.key,
        co_cut=point.co_cut,
        ndbd_cutoff=point.ndbd_cutoff,
        co_shift=point.co_shift,
        ndbd_shift=point.ndbd_shift,
        skip_roi=point.skip_roi,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
        n_fits=p.N_FITS,
        seed=p.SEED,
        run=run,
    )
    point_id = resolve_point_id(p)
    outputs = resolve_run_outputs(
        cfg,
        p,
        mode="validation",
        point=point,
        run=run,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
    )
    output_path = outputs.csv_path
    meta = build_meta(
        run_key=run_key,
        run_type="validation",
        model_key=cfg.model.key,
        point=point,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
        seed=p.SEED,
        run=run,
        ndbd_inj=None,
        task_id=p.TASK_ID,
        point_id=point_id,
    )

    if p.DRY_RUN:
        print(f"[dry-run] config_dir={config_dir} data_root={cfg.paths.data_root}")
        print(f"[dry-run] model={cfg.model.key} cuts={point.resolve_cuts(cfg.model)}")
        print(
            f"[dry-run] prior_width={fit_inputs.prior_width} "
            f"mkchain_samples={fit_inputs.mkchain_samples}"
        )
        print(f"[dry-run] sampler={run}")
        print(f"[dry-run] n_fits={p.N_FITS} seed={p.SEED} workers={p.WORKERS}")
        print(f"[dry-run] reference_nc={reference_nc}")
        print(f"[dry-run] truth_norms={dict(zip(comps.index, truth_norms))}")
        print(f"[dry-run] expected background events={n_expected_bkg:.2f}")
        print(f"[dry-run] input_dir={fit_inputs.input_dir}")
        print(f"[dry-run] data_path={fit_inputs.data_path}")
        print(f"[dry-run] study_dir={outputs.study_dir} point_id={point_id}")
        print(f"[dry-run] output_dir={outputs.output_dir}")
        print(f"[dry-run] output={output_path}")
        print(comps[["integral", "prior"]].to_string())
        return

    columns = csv_columns(comps)
    seeds = make_seeds(p.N_FITS, p.SEED)

    state = {
        "comps": comps,
        "hsum": hsum,
        "xedges": fit_inputs.xedges,
        "yedges": fit_inputs.yedges,
        "run": run,
        "seeds": seeds,
        "meta": meta,
        "n_expected_bkg": n_expected_bkg,
        "toy_mode": "validation",
        "truth_norms": truth_norms,
    }

    print(
        f"[validation] model={cfg.model.key} n_fits={p.N_FITS} workers={p.WORKERS} "
        f"output={output_path}"
    )
    run_toy_batch(
        label="validation",
        output_path=output_path,
        columns=columns,
        state=state,
        n_fits=p.N_FITS,
        run_key=run_key,
        workers=p.WORKERS,
        max_tasks_per_child=p.MAX_TASKS_PER_CHILD,
        fail_fast=p.FAIL_FAST,
        resume=p.RESUME,
    )

    if p.SAVE_VALIDATION_SUMMARY:
        summary = write_validation_summary(
            output_path,
            run_key,
            study_dir=outputs.study_dir,
            point_id=point_id,
            task_id=p.TASK_ID,
            meta=meta,
        )
        print(f"[validation] summary: {json.dumps(summary, indent=2)}")


if __name__ == "__main__":
    main()

"""Minimal QPyM2 regular-fit runner.

Fits observed (or blinded) staged data once for one model and writes a one-row
CSV.  It deliberately avoids the storage, study, and CLI layers.

This is the ``fit`` counterpart to ``run_toy_sens.py``:

- ``run_fit.py`` fits the observed data (produces the reference-style fit)
- ``run_toy_sens.py`` fits background-only pseudo-experiments

Parameters are loaded into ``p`` from ``PARAMS.py`` next to this file, unless
``QPYM2_PARAMS`` points to another params file.

Inputs:
    - Hydra config tiers via :func:`qpym2.cfg.load.load`
    - JAGS background table/chain (``cfg.paths.jags``)
    - staged ROOT data and MC files (``cfg.stage.dir``)

Output:
    - ``<fit_data>/<roi>/<thr>/<coord>/output/fit_<UUID>.csv``
    - optional ``fit_<UUID>.nc`` trace when ``p.SAVE_TRACE`` is true

Usage:
    python -m qpym2.run_minimal.run_fit
"""

import json
from pathlib import Path

import arviz as az

from qpym2.cfg.load import load
from qpym2.cfg.point import Point
from qpym2.run_minimal.utils.output import (
    append_row,
    csv_columns,
    resolve_point_id,
    resolve_run_outputs,
)
from qpym2.run_minimal.utils.params import load_params, resolve_config_dir
from qpym2.run_minimal.utils.run_utils import (
    build_meta,
    fit_point,
    make_run_key,
    sensitivity_hist,
)
from qpym2.run_minimal.utils.storage import build_components, load_observed_data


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
        blinded=p.BLINDED,
    )
    run = cfg.run.with_overrides(
        chains=p.CHAINS,
        draws=p.DRAWS,
        tune=p.TUNE,
        target_accept=p.TARGET_ACCEPT,
        single_core=p.SINGLE_CORE,
    )

    fit_inputs = build_components(
        cfg,
        point,
        prior_width=p.PRIOR_WIDTH,
        mkchain_samples=p.MKCHAIN_SAMPLES,
        seed=p.SEED,
    )
    comps = fit_inputs.comps
    data = load_observed_data(cfg, point)
    _, n_expected_bkg = sensitivity_hist(comps)

    run_key = make_run_key(
        run_type="fit",
        model_key=cfg.model.key,
        co_cut=point.co_cut,
        ndbd_cutoff=point.ndbd_cutoff,
        co_shift=point.co_shift,
        ndbd_shift=point.ndbd_shift,
        skip_roi=point.skip_roi,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
        n_fits=1,
        seed=p.SEED,
        run=run,
    )
    point_id = resolve_point_id(p)
    outputs = resolve_run_outputs(
        cfg,
        p,
        mode="fit",
        point=point,
        run=run,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
    )
    output_path = outputs.csv_path
    trace_path = outputs.trace_path
    meta = build_meta(
        run_key=run_key,
        run_type="fit",
        model_key=cfg.model.key,
        point=point,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
        seed=p.SEED,
        run=run,
        ndbd_inj=None,
        task_id=p.TASK_ID,
        point_id=point_id,
        output_uuid=outputs.output_uuid,
    )

    if p.DRY_RUN:
        print(f"[dry-run] config_dir={config_dir} data_root={cfg.paths.data_root}")
        print(f"[dry-run] model={cfg.model.key} cuts={point.resolve_cuts(cfg.model)}")
        print(
            f"[dry-run] prior_width={fit_inputs.prior_width} "
            f"mkchain_samples={fit_inputs.mkchain_samples}"
        )
        print(f"[dry-run] sampler={run}")
        print(f"[dry-run] observed events={len(data)}")
        print(f"[dry-run] expected background events={n_expected_bkg:.2f}")
        print(f"[dry-run] input_dir={fit_inputs.input_dir}")
        print(f"[dry-run] data_path={fit_inputs.data_path}")
        print(f"[dry-run] output_dir={outputs.output_dir}")
        print(f"[dry-run] output={output_path}")
        print(f"[dry-run] save_trace={p.SAVE_TRACE} trace={trace_path}")
        print(comps[["integral", "prior"]].to_string())
        return

    if p.RESUME and output_path.is_file() and output_path.stat().st_size > 0:
        if not p.SAVE_TRACE or (trace_path is not None and trace_path.is_file()):
            print(f"[fit] cached -> {output_path}")
            return

    columns = csv_columns(comps, toy=False)
    print(f"[fit] model={cfg.model.key} events={len(data)} output={output_path}")
    row, trace = fit_point(
        comps=comps,
        data=data,
        xedges=fit_inputs.xedges,
        yedges=fit_inputs.yedges,
        run=run,
        seed=p.SEED,
        meta=meta,
        n_expected_bkg=n_expected_bkg,
    )
    output_path.unlink(missing_ok=True)
    append_row(row, output_path, columns)

    if p.SAVE_TRACE and trace_path is not None:
        trace_path.unlink(missing_ok=True)
        az.to_netcdf(trace, str(trace_path))
        print(f"[fit] trace -> {trace_path}")

    summary = {
        key: row[key]
        for key in ("run_key", "status", "n_events", "ndbd_mode", "ndbd_p90", "ndbd_upp34")
        if key in row
    }
    print(f"[fit] summary: {json.dumps(summary, indent=2)}")


if __name__ == "__main__":
    main()

"""Minimal QPyM2 bias-toy runner.

Fits pseudo-experiments with an injected signal drawn uniformly from
``[p.BIAS_MIN, p.BIAS_MAX]`` and writes one CSV row per toy.  Background norms
come from the HDF5 input components; the signal norm is the injected value.

Parameters are loaded into ``p`` from ``PARAMS.py`` next to this file, unless
``QPYM2_PARAMS`` points to another params file.

Output:
    - ``<study_dir>/tasks/toys_bias_<point_id>.csv``
    - ``<study_dir>/bias_calibration.json`` (or a per-run summary next to the CSV)

Usage:
    python -m qpym2.run_minimal.run_toy_bias
"""

import json
from pathlib import Path

from qpym2.cfg.load import load
from qpym2.cfg.point import Point
from qpym2.run_minimal.utils.output import (
    csv_columns,
    resolve_point_id,
    resolve_run_outputs,
    write_bias_calibration,
)
from qpym2.run_minimal.utils.params import load_params, resolve_config_dir
from qpym2.run_minimal.utils.run_utils import (
    build_meta,
    make_run_key,
    make_seeds,
    sensitivity_hist,
)
from qpym2.run_minimal.utils.storage import build_components
from qpym2.run_minimal.utils.toys import run_toy_batch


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

    run_key = make_run_key(
        run_type="bias",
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
        mode="bias",
        point=point,
        run=run,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
    )
    output_path = outputs.csv_path
    meta = build_meta(
        run_key=run_key,
        run_type="bias",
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
        print(
            f"[dry-run] n_fits={p.N_FITS} seed={p.SEED} workers={p.WORKERS} "
            f"bias=[{p.BIAS_MIN}, {p.BIAS_MAX}] xmin={p.BIAS_XMIN}"
        )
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
        "toy_mode": "bias",
        "bias_min": p.BIAS_MIN,
        "bias_max": p.BIAS_MAX,
    }

    print(
        f"[bias] model={cfg.model.key} n_fits={p.N_FITS} workers={p.WORKERS} "
        f"bias=[{p.BIAS_MIN}, {p.BIAS_MAX}] output={output_path}"
    )
    run_toy_batch(
        label="bias",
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

    if p.SAVE_BIAS_CALIBRATION:
        calibration = write_bias_calibration(
            output_path,
            run_key,
            p.BIAS_XMIN,
            study_dir=outputs.study_dir,
            point_id=point_id,
            task_id=p.TASK_ID,
            meta=meta,
        )
        print(f"[bias] calibration: {json.dumps(calibration, indent=2)}")


if __name__ == "__main__":
    main()

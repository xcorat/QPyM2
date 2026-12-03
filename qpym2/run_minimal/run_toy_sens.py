"""Minimal QPyM2 sensitivity-toy runner.

Runs ``N_FITS`` background-only (H0, ``ndbd = 0``) pseudo-experiments for one
model and writes one CSV row per fit.  It deliberately avoids the storage,
study, and CLI layers.

Parameters are loaded into ``p`` from ``PARAMS.py`` next to this file, unless
``QPYM2_PARAMS`` points to another params file.

Inputs:
    - Hydra config tiers via :func:`qpym2.cfg.load.load`
    - JAGS background table/chain (``cfg.paths.jags``)
    - staged ROOT files (``cfg.stage.dir``)

Output:
    - ``sens_<model>_<run_key>.csv`` next to the selected params file
    - optional ``<stem>.summary.json``

Usage:
    python -m qpym2.run_minimal.run_toy_sens
"""

import json
import multiprocessing as mp
import time
from pathlib import Path

from qpym2.cfg.load import load
from qpym2.cfg.point import Point
from qpym2.run_minimal.utils.output import (
    append_row,
    csv_columns,
    resolve_output_path,
    write_summary,
)
from qpym2.run_minimal.utils.params import load_params, resolve_config_dir
from qpym2.run_minimal.utils.run_utils import (
    build_meta,
    make_run_key,
    make_seeds,
    sensitivity_hist,
)
from qpym2.run_minimal.utils.storage import build_components
from qpym2.run_minimal.utils.toys import (
    pending_toy_ids,
    safe_run,
    worker_init,
    worker_run,
)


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
        run_type="sens",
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
    meta = build_meta(
        run_key=run_key,
        run_type="sens",
        model_key=cfg.model.key,
        point=point,
        prior_width=fit_inputs.prior_width,
        mkchain_samples=fit_inputs.mkchain_samples,
        seed=p.SEED,
        run=run,
        ndbd_inj=0.0,
    )
    output_path = resolve_output_path(cfg, run_key, base_dir=p.params_dir)

    if p.DRY_RUN:
        print(f"[dry-run] config_dir={config_dir} data_root={cfg.paths.data_root}")
        print(f"[dry-run] model={cfg.model.key} cuts={point.resolve_cuts(cfg.model)}")
        print(
            f"[dry-run] prior_width={fit_inputs.prior_width} "
            f"mkchain_samples={fit_inputs.mkchain_samples}"
        )
        print(f"[dry-run] sampler={run}")
        print(f"[dry-run] n_fits={p.N_FITS} seed={p.SEED} workers={p.WORKERS}")
        print(f"[dry-run] expected background events={n_expected_bkg:.2f}")
        print(f"[dry-run] input_dir={fit_inputs.input_dir}")
        print(f"[dry-run] data_path={fit_inputs.data_path}")
        print(f"[dry-run] output={output_path}")
        print(comps[["integral", "prior"]].to_string())
        return

    columns = csv_columns(comps)
    todo = pending_toy_ids(output_path, run_key, p.N_FITS, p.RESUME)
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
    }

    print(
        f"[sensitivity] model={cfg.model.key} n_fits={p.N_FITS} todo={len(todo)} "
        f"workers={p.WORKERS} output={output_path}"
    )
    started = time.perf_counter()
    n_ok = 0
    n_failed = 0
    total = len(todo)

    if p.WORKERS <= 1:
        for index, toy_id in enumerate(todo, start=1):
            row = safe_run(toy_id, state, p.FAIL_FAST)
            append_row(row, output_path, columns)
            if row["status"] == "ok":
                n_ok += 1
                print(
                    f"[{index}/{total}] toy={toy_id} ndbd_p90={row.get('ndbd_p90', float('nan')):.3f}",
                    flush=True,
                )
            else:
                n_failed += 1
                print(f"[{index}/{total}] toy={toy_id} FAILED: {row['error']}", flush=True)
    else:
        with mp.Pool(
            processes=p.WORKERS,
            initializer=worker_init,
            initargs=(state, p.FAIL_FAST),
            maxtasksperchild=p.MAX_TASKS_PER_CHILD,
        ) as pool:
            for index, row in enumerate(pool.imap_unordered(worker_run, todo, chunksize=1), start=1):
                append_row(row, output_path, columns)
                if row["status"] == "ok":
                    n_ok += 1
                    print(
                        f"[{index}/{total}] toy={row['toy_id']} ndbd_p90={row.get('ndbd_p90', float('nan')):.3f}",
                        flush=True,
                    )
                else:
                    n_failed += 1
                    print(f"[{index}/{total}] toy={row['toy_id']} FAILED: {row['error']}", flush=True)

    elapsed = time.perf_counter() - started
    print(f"[sensitivity] done in {elapsed:.1f}s: {n_ok} ok, {n_failed} failed -> {output_path}")

    if p.SAVE_SUMMARY:
        summary = write_summary(output_path, run_key, p.N_FITS)
        print(f"[sensitivity] summary: {json.dumps(summary, indent=2)}")


if __name__ == "__main__":
    main()

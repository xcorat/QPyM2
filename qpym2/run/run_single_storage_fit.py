"""
Atomic PyMC Bayesian fit runner for QPyM2 storage architecture (v0.6).

Runs a single Bayesian fit for one parameter point against the storage layout:
- Reads source-level unsmoothed HDF5 templates from fit_data/<coords>/input/
- Computes canonical deterministic <output_UUID> from parameter set and MCMC options
- Checks cache existence to skip redundant MCMC sampling
- Persists summary fit_<output_UUID>.h5 and optional trace fit_<output_UUID>.nc
- Optionally indexes the point into a study SQLite database

Usage:
    # Dry run preview of output UUID and cache status
    python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 --co-shift 0.8 --dry-run

    # Execute fit with 8 chains, 20000 draws
    python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 --co-shift 0.8

    # Retain full posterior trace (.nc)
    python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 --co-shift 0.8 --save-trace
"""

import argparse
from pathlib import Path
from typing import Any, Dict, Optional, Union

from qpym2.cfg.layout import Layout
from qpym2.cfg.model import Model
from qpym2.cfg.point import Point
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging
from qpym2.fit import fit as fit_module
from qpym2.run._cli import (
    add_config_args,
    add_fit_args,
    add_model_point_args,
    add_sampler_args,
    load_from_args,
    point_from_args,
    resolve_run_args,
)
from qpym2.storage.backend import read_fit, write_fit
from qpym2.storage.fits import setup_storage_fit
from qpym2.storage.study import record_study_point


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run a single Bayesian MCMC fit in QPyM2 storage architecture.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    add_config_args(parser)
    add_fit_args(parser)
    add_model_point_args(parser, model_default="default")

    # Parameter point
    parser.add_argument(
        "--co-shift",
        type=float,
        default=0.0,
        help="Co-60 energy scale shift in keV",
    )
    parser.add_argument(
        "--ndbd-shift",
        type=float,
        default=0.0,
        help="NDBD energy scale shift in keV",
    )
    parser.add_argument(
        "--blinded",
        action="store_true",
        default=False,
        help="Fit blinded observed data",
    )
    parser.add_argument(
        "--skip-roi",
        nargs=2,
        type=float,
        metavar=("MIN", "MAX"),
        default=None,
        help="Exclude energy range from fit (e.g. --skip-roi 2515 2540)",
    )

    add_sampler_args(parser)

    # Storage and Execution
    parser.add_argument(
        "--study-dir",
        default=None,
        help="Optional study directory to register completed point in SQLite DB",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Overwrite existing fit results even if cached",
    )
    parser.add_argument(
        "--suffix",
        default=None,
        help="Optional filename suffix for fit output (e.g. d40k -> fit_<UUID>_d40k.h5)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Inspect parameters, output UUID, and cache status without sampling",
    )

    return parser.parse_args()


def run_single_storage_fit(
    paths: Layout,
    stage: Staging,
    model: Model,
    point: Point,
    run: Optional[Run] = None,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    study_dir: Optional[Union[str, Path]] = None,
    force: bool = False,
    dry_run: bool = False,
    verbose: bool = True,
) -> Dict[str, Any]:
    """
    Execute or reuse a single Bayesian fit within the QPyM2 storage architecture.

    Returns:
        Dictionary with fit setup, execution status, output paths, and posterior results.
    """
    eff_run = run or Run()

    fit_setup = setup_storage_fit(
        paths=paths,
        stage=stage,
        model=model,
        point=point,
        run=eff_run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
        dry_run=dry_run,
    )

    output_uuid = fit_setup["output_uuid"]
    fit_prefix = fit_setup["fit_prefix"]
    h5_path = fit_setup["h5_path"]
    nc_path = fit_setup["nc_path"]
    is_cached = fit_setup["is_cached"]

    if verbose:
        print(
            f"\n[INFO] Storage Fit Point: model={model.key}, co_shift={point.co_shift}, co_cut={point.co_cut}"
        )
        print(
            f"       Parameter-set UUIDs: base={fit_setup['uuid_base']}, co={fit_setup['uuid_co']}, ndbd={fit_setup['uuid_ndbd']}"
        )
        print(f"       Output UUID: {output_uuid}")
        print(f"       Target: {fit_prefix}.h5")
        print(f"       Cached on disk: {is_cached}")

    if dry_run:
        return {
            "status": "dry_run",
            "output_uuid": output_uuid,
            "fit_prefix": fit_prefix,
            "h5_path": h5_path,
            "is_cached": is_cached,
            "setup": fit_setup,
        }

    if is_cached and not force:
        if verbose:
            print(f"[CACHE HIT] Reusing existing fit results from: {h5_path}")
        table, trace, data, metadata = read_fit(fit_prefix)
        return {
            "status": "cached",
            "output_uuid": output_uuid,
            "fit_prefix": fit_prefix,
            "h5_path": h5_path,
            "nc_path": nc_path if nc_path.exists() else None,
            "table": table,
            "trace": trace,
            "data": data,
            "metadata": metadata,
        }

    if verbose:
        print(
            f"[SAMPLING] Running PyMC sampling: chains={eff_run.chains}, draws={eff_run.draws}, single_core={eff_run.single_core}..."
        )

    trace = fit_module.run_fit(
        fit_setup["pymc_model"],
        single_core=eff_run.single_core,
        chains=eff_run.chains,
        draws=eff_run.draws,
        tune=eff_run.tune,
        target_accept=eff_run.target_accept,
    )

    written_h5, written_nc = write_fit(
        path_prefix=fit_prefix,
        table=fit_setup["fit_comps"],
        trace=trace,
        data=fit_setup["data"],
        metadata=fit_setup["fit_params"],
        save_trace=eff_run.save_trace,
        overwrite=force,
    )

    if verbose:
        print(f"[SUCCESS] Wrote fit components table: {written_h5}")
        if written_nc:
            print(f"[SUCCESS] Wrote ArviZ trace: {written_nc}")

    if study_dir is not None:
        sdir = Path(study_dir)
        db_path = sdir / f"{sdir.name}.sqlite"
        if db_path.exists():
            point_record = {
                "point_id": f"shift_{point.co_shift}",
                "model_key": model.key,
                "co_shift": point.co_shift,
                "ndbd_shift": point.ndbd_shift,
                "co_cut": str(point.co_cut),
                "ndbd_cutoff": str(point.ndbd_cutoff),
                "output_uuid": output_uuid,
                "status": "completed",
            }
            record_study_point(db_path, point_record)
            if verbose:
                print(f"[STUDY] Recorded point {point_record['point_id']} into {db_path}")

    return {
        "status": "completed",
        "output_uuid": output_uuid,
        "fit_prefix": fit_prefix,
        "h5_path": written_h5,
        "nc_path": written_nc,
        "table": fit_setup["fit_comps"],
        "trace": trace,
        "data": fit_setup["data"],
        "metadata": fit_setup["fit_params"],
    }


def main():
    args = parse_args()

    cfg = load_from_args(args)
    run = resolve_run_args(args, cfg.run)
    point = point_from_args(args)

    result = run_single_storage_fit(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=point,
        run=run,
        prior_width=args.prior_width,
        mkchain_samples=args.mkchain_samples,
        study_dir=args.study_dir,
        force=args.force,
        dry_run=args.dry_run,
        verbose=True,
    )

    if result.get("trace") is not None:
        trace = result["trace"]
        table = result["table"]
        print("\n--- Posterior Means ---")
        for var in table.index:
            if var in trace.posterior:
                pmean = float(trace.posterior[var].values.mean())
                pstd = float(trace.posterior[var].values.std())
                print(f"  {var:25s}  mean = {pmean:8.2f} ± {pstd:6.2f}")
        print("-----------------------\n")


if __name__ == "__main__":
    main()

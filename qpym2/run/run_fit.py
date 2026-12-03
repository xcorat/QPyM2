"""Atomic PyMC Bayesian fit runner for QPyM2 storage architecture."""

import argparse

from qpym2.run._cli import (
    add_config_args,
    add_fit_args,
    add_model_point_args,
    add_point_args,
    add_sampler_args,
    load_from_args,
    point_from_args,
    resolve_run_args,
)
from qpym2.storage.fits import execute_storage_fit


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Run a single Bayesian MCMC fit in QPyM2 storage architecture.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    add_config_args(parser)
    add_fit_args(parser)
    add_model_point_args(parser, model_default="default")
    add_point_args(parser, include_suffix=True)
    add_sampler_args(parser)
    parser.add_argument(
        "--model-name",
        choices=["m2", "m2_binned"],
        default="m2",
        help="Likelihood model formulation.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Optional random seed passed to PyMC sampling and stored in metadata.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Re-run and overwrite existing fit results even if cached.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        default=False,
        help="Inspect parameters, output UUID, and cache status without sampling.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    """Execute or reuse one storage fit."""
    args = parse_args(argv)
    cfg = load_from_args(args)
    run = resolve_run_args(args, cfg.run)
    point = point_from_args(args)

    result = execute_storage_fit(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=point,
        run=run,
        prior_width=args.prior_width,
        mkchain_samples=args.mkchain_samples,
        model_name=args.model_name,
        seed=args.seed,
        force=args.force,
        dry_run=args.dry_run,
    )

    print(
        f"[{result['status'].upper()}] model={cfg.model.key} co_shift={point.co_shift} "
        f"uuid={result['output_uuid']} h5={result['h5_path']}"
    )
    if result.get("nc_path"):
        print(f"Trace: {result['nc_path']}")

    trace = result.get("trace")
    table = result.get("table")
    if trace is not None and table is not None and hasattr(trace, "posterior"):
        print("\n--- Posterior Means ---")
        for var in table.index:
            if var in trace.posterior:
                vals = trace.posterior[var].values
                print(f"  {var:25s}  mean = {float(vals.mean()):8.2f} ± {float(vals.std()):6.2f}")


if __name__ == "__main__":
    main()

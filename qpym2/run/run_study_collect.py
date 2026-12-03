"""Study collection CLI: merge fit results into results.csv and SQLite."""

import argparse
import sys

from qpym2.run._cli import add_sampler_args, sampler_overrides_from_args
from qpym2.studies import assemble_study


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Collect completed study fit outputs into results.csv and SQLite.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-s",
        "--study-dir",
        "--study-name",
        dest="study_dir",
        required=True,
        help="Path or registered name of the study folder containing study.yaml.",
    )
    parser.add_argument("--config-dir", default=None, help="Optional custom config directory.")
    parser.add_argument("--data-dir", default=None, help="Optional data root directory.")
    parser.add_argument(
        "-o",
        "--override",
        dest="overrides",
        action="append",
        default=None,
        help="Dotlist override for study or Hydra config (repeatable).",
    )
    parser.add_argument(
        "--output-csv",
        default=None,
        help="Optional override path for collected results CSV.",
    )
    parser.add_argument(
        "--save-manifest",
        action="store_true",
        default=False,
        help="Write resolved <study_name>.manifest before collecting.",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        default=False,
        help="Exit with code 1 if any planned fit is incomplete.",
    )
    add_sampler_args(parser)
    return parser.parse_args(argv)


def main(argv=None):
    """Collect study fit summaries."""
    args = parse_args(argv)
    study = assemble_study(
        args.study_dir,
        overrides=args.overrides,
        config_dir=args.config_dir,
        data_dir=args.data_dir,
    )
    run_ov = sampler_overrides_from_args(args)
    plan = study.plan(**run_ov)

    if args.save_manifest:
        mpath = study.save_manifest(**run_ov)
        print(f"Saved manifest: {mpath}")

    df = study.collect(output_csv=args.output_csv, **run_ov)
    dest = args.output_csv or study.paths["results_csv"]
    print(f"Collected {len(df)}/{len(plan.points)} completed fits -> {dest}")

    if args.strict and len(df) < len(plan.points):
        sys.exit(1)


if __name__ == "__main__":
    main()

"""Local study runner: inspect plans or execute study stages in-process."""

import argparse
import logging

from qpym2.run._cli import add_sampler_args, sampler_overrides_from_args
from qpym2.studies import assemble_study


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Inspect or run a QPyM2 study locally in-process.",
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
        "--stage",
        choices=["all", "inputs", "fits"],
        default="all",
        help="Which stage(s) to display or execute.",
    )
    parser.add_argument(
        "--plan",
        "--dry-run",
        dest="plan_only",
        action="store_true",
        default=False,
        help="Preview dependency plan and cache status without running tasks.",
    )
    parser.add_argument(
        "--save-manifest",
        action="store_true",
        default=False,
        help="Write resolved <study_name>.manifest to the study directory.",
    )
    parser.add_argument(
        "--overwrite-inputs",
        action="store_true",
        default=False,
        help="Regenerate cached inputs.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Re-run cached fits.",
    )
    parser.add_argument(
        "--collect",
        action="store_true",
        default=False,
        help="Collect fit results into results.csv and SQLite after execution.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        default=False,
        help="Enable INFO logging for execution progress.",
    )
    add_sampler_args(parser)
    return parser.parse_args(argv)


def main(argv=None):
    """Inspect or execute a study locally."""
    args = parse_args(argv)
    if args.verbose:
        logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")

    study = assemble_study(
        args.study_dir,
        overrides=args.overrides,
        config_dir=args.config_dir,
        data_dir=args.data_dir,
    )
    run_ov = sampler_overrides_from_args(args)
    stages = ("inputs", "fits") if args.stage == "all" else (args.stage,)

    plan = study.plan(**run_ov)
    print(plan.format_status_table(stage=args.stage))

    if args.save_manifest:
        mpath = study.save_manifest(**run_ov)
        print(f"Saved manifest: {mpath}")

    if args.plan_only:
        return

    study.run(
        stages=stages,
        force=args.force,
        overwrite_inputs=args.overwrite_inputs,
        **run_ov,
    )
    print(study.plan(**run_ov).format_status_table(stage=args.stage))

    if args.collect:
        df = study.collect(**run_ov)
        print(f"Collected {len(df)}/{len(plan.points)} points -> {study.paths['results_csv']}")


if __name__ == "__main__":
    main()

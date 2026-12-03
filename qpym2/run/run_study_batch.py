"""SLURM batch study runner: emit task lists, job arrays, and optionally submit."""

import argparse

from qpym2.run._cli import add_sampler_args, sampler_overrides_from_args
from qpym2.studies import assemble_study, submit_slurm_scripts


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Emit (and optionally submit) SLURM job arrays for a QPyM2 study.",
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
        help="Which stage(s) to emit batch scripts for.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Output directory for batch files (default: <study_dir>/batch).",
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
        help="Include cached input tasks and pass --overwrite.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Include cached fit tasks and pass --force.",
    )
    parser.add_argument(
        "--submit",
        action="store_true",
        default=False,
        help="Submit emitted SLURM job arrays with afterok dependencies.",
    )
    add_sampler_args(parser)
    return parser.parse_args(argv)


def main(argv=None):
    """Emit and optionally submit SLURM batch scripts for a study."""
    args = parse_args(argv)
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

    scripts = study.emit_batch(
        stages=stages,
        force=args.force,
        overwrite_inputs=args.overwrite_inputs,
        out_dir=args.out_dir,
        **run_ov,
    )
    if not scripts:
        print("All selected tasks are already cached; nothing to emit.")
        return

    for stage, path in scripts.items():
        print(f"Emitted {stage} SLURM script: {path}")

    if args.submit:
        job_ids = submit_slurm_scripts(scripts)
        for stage, jid in job_ids.items():
            print(f"Submitted {stage}: job {jid}")


if __name__ == "__main__":
    main()

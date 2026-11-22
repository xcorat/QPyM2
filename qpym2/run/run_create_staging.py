"""Plan and create the v0.6 ROOT staging files."""

import argparse
import json

from qpym2.cfg.load import Config, from_cfg, load
from qpym2.io.staging_writer import execute_staging
from qpym2.run.staging_plan import STAGING_ROLES, build_staging_tasks, staging_preview


def parse_args(argv=None):
    """Parse staging preview and execution arguments."""
    parser = argparse.ArgumentParser(
        description="Preview or create the configured ROOT staging files."
    )
    parser.add_argument("-e", "--environment", default="local")
    parser.add_argument("-a", "--analysis", default=None)
    parser.add_argument("--staging", default="default")
    parser.add_argument(
        "--model-key",
        default=None,
        help="Optionally check stage coverage against a requested model threshold.",
    )
    parser.add_argument(
        "--additional-coverage-margin",
        type=float,
        default=0.0,
        help="Extra lower-detector coverage below the model's padded threshold, in keV.",
    )
    parser.add_argument(
        "--roles",
        nargs="+",
        choices=STAGING_ROLES,
        default=None,
        help="Select source roles (default: background MC, NDBD MC, and data).",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="Write staging files; without this flag, only print the no-write preview.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Explicitly rebuild existing outputs, including outputs with another contract.",
    )
    return parser.parse_args(argv)


def _resolve_plan(cfg, roles=None, model_key=None, additional_coverage_margin=0.0):
    typed_cfg = cfg if isinstance(cfg, Config) else from_cfg(cfg, require_staging_contract=True)
    stage = typed_cfg.stage.require_contract()
    staging_cfg = stage.to_legacy_dict()
    tasks = build_staging_tasks(
        staging_cfg=staging_cfg,
        jags_fpath=str(typed_cfg.paths.require("jags")),
        include_roles=roles,
    )
    preview = staging_preview(staging_cfg, tasks)
    if model_key is not None:
        preview["coverage_compatibility"] = stage.check(
            typed_cfg.get_model(model_key),
            additional_margin=additional_coverage_margin,
        )
    elif additional_coverage_margin != 0.0:
        raise ValueError("--model-key is required when requesting additional coverage.")
    return staging_cfg, tasks, preview


def create_preview(cfg, roles=None, model_key=None, additional_coverage_margin=0.0):
    """Resolve the staging contract and tasks without writing any files."""
    _, _, preview = _resolve_plan(cfg, roles, model_key, additional_coverage_margin)
    return preview


def main(argv=None):
    """Print a no-write preview or execute the resolved staging tasks."""
    args = parse_args(argv)
    if args.overwrite and not args.execute:
        raise ValueError("--overwrite requires --execute.")
    cfg = load(
        environment=args.environment,
        staging=args.staging,
        analysis=args.analysis,
        model_key=args.model_key or "default",
        require_staging_contract=True,
    )
    staging_cfg, tasks, preview = _resolve_plan(
        cfg,
        roles=args.roles,
        model_key=args.model_key,
        additional_coverage_margin=args.additional_coverage_margin,
    )
    if args.execute:
        preview["results"] = execute_staging(staging_cfg, tasks, args.overwrite)
        preview["writes_performed"] = True
    print(json.dumps(preview, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

"""Preview the resolved v0.6 ROOT staging source/task plan.

This phase intentionally plans tasks only. It never writes staged files.
"""

import argparse
import json

from qpym2.cfg.config_builders import (
    build_staging_config,
    get_jags_path,
    validate_staging_coverage,
)
from qpym2.cfg.hydra_adapter import get_config
from qpym2.run.staging_plan import STAGING_ROLES, build_staging_tasks, staging_preview


def parse_args(argv=None):
    """Parse preview CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Resolve and preview the ROOT staging plan without writing files."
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
        help="Preview selected source roles (default: background MC, NDBD MC, and data).",
    )
    return parser.parse_args(argv)


def create_preview(cfg, roles=None, model_key=None, additional_coverage_margin=0.0):
    """Resolve the staging contract and all selected source tasks."""
    staging_cfg = build_staging_config(cfg)
    tasks = build_staging_tasks(
        staging_cfg=staging_cfg,
        jags_fpath=get_jags_path(cfg),
        include_roles=roles,
    )
    preview = staging_preview(staging_cfg, tasks)
    if model_key is not None:
        preview["coverage_compatibility"] = validate_staging_coverage(
            cfg, model_key, additional_margin=additional_coverage_margin
        )
    elif additional_coverage_margin != 0.0:
        raise ValueError("--model-key is required when requesting additional coverage.")
    return preview


def main(argv=None):
    """Print a no-write staging preview as JSON."""
    args = parse_args(argv)
    cfg = get_config(
        environment=args.environment,
        staging=args.staging,
        analysis=args.analysis or args.environment,
    )
    print(
        json.dumps(
            create_preview(
                cfg,
                roles=args.roles,
                model_key=args.model_key,
                additional_coverage_margin=args.additional_coverage_margin,
            ),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()

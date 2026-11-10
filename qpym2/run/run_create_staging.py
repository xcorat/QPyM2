"""Preview the resolved v0.6 ROOT staging source/task plan.

This phase intentionally plans tasks only. It never writes staged files.
"""

import argparse
import json

from qpym2.cfg.config_builders import (
    build_data_config,
    build_mc_config,
    build_ndbd_config,
    build_staging_config,
    get_jags_path,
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
        "--roles",
        nargs="+",
        choices=STAGING_ROLES,
        default=None,
        help="Preview selected source roles (default: background MC, NDBD MC, and data).",
    )
    return parser.parse_args(argv)


def create_preview(cfg, roles=None):
    """Resolve the staging contract and all selected source tasks."""
    staging_cfg = build_staging_config(cfg)
    tasks = build_staging_tasks(
        staging_cfg=staging_cfg,
        mc_cfg=build_mc_config(cfg),
        ndbd_cfg=build_ndbd_config(cfg),
        data_cfg=build_data_config(cfg, blinded=False),
        jags_fpath=get_jags_path(cfg),
        include_roles=roles,
    )
    return staging_preview(staging_cfg, tasks)


def main(argv=None):
    """Print a no-write staging preview as JSON."""
    args = parse_args(argv)
    cfg = get_config(
        environment=args.environment,
        staging=args.staging,
        analysis=args.analysis or args.environment,
    )
    print(json.dumps(create_preview(cfg, roles=args.roles), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

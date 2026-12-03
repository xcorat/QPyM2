"""Atomic runner to generate storage inputs from staged ROOT files."""

import argparse
import time
from typing import List

from qpym2.run._cli import (
    add_config_args,
    add_model_point_args,
    add_point_args,
    load_from_args,
    point_from_args,
)
from qpym2.storage.inputs import create_storage_inputs_for_point


def parse_args(argv=None):
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Generate identity-addressed storage inputs from staged ROOT files.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    add_config_args(parser)
    add_model_point_args(
        parser,
        model_default="default",
        co_cut_default="gamma10_v150",
        ndbd_cutoff_default="u1740",
    )
    add_point_args(parser, include_suffix=False)
    parser.add_argument(
        "--co-shifts",
        nargs="+",
        type=float,
        default=None,
        help="Optional list of Co-60 energy shifts in keV (overrides --co-shift).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing templates and data even if cached.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Preview destination paths and UUIDs without reading or writing files.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    """Execute storage input generation."""
    args = parse_args(argv)
    cfg = load_from_args(args)
    co_shifts: List[float] = (
        list(args.co_shifts) if args.co_shifts is not None else [float(args.co_shift)]
    )

    hist_cache = {}
    total_written = 0
    total_cached = 0
    total_pending = 0
    t_start = time.perf_counter()

    for shift in co_shifts:
        point = point_from_args(args, co_shift=shift)
        manifest = create_storage_inputs_for_point(
            paths=cfg.paths,
            stage=cfg.stage,
            model=cfg.model,
            point=point,
            overwrite=args.overwrite,
            dry_run=args.dry_run,
            hist_cache=hist_cache,
        )
        templates = manifest["templates"]
        n_cached = sum(1 for t in templates.values() if t["cached"])
        n_written = sum(1 for t in templates.values() if t.get("written"))
        n_pending = len(templates) - n_cached - n_written
        total_written += n_written
        total_cached += n_cached
        total_pending += n_pending

        data_info = manifest["data"]
        d_status = (
            "cached" if data_info.get("cached") else ("dry-run" if args.dry_run else "written")
        )
        print(
            f"[co_shift={shift:g}] {cfg.model.key}: {n_written} written, {n_cached} cached, "
            f"{n_pending} pending | data={d_status} ({manifest['input_dir']})"
        )

    elapsed = time.perf_counter() - t_start
    print(
        f"Done in {elapsed:.2f}s: {total_written} templates written, "
        f"{total_cached} cached, {total_pending} pending."
    )


if __name__ == "__main__":
    main()

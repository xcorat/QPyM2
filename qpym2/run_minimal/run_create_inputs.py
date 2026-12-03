"""Minimal QPyM2 storage-input runner.

Generates identity-addressed HDF5 inputs from staged ROOT files for one model
point, or for a list of Co-60 shifts.  It uses the same storage input generator
as the canonical runner, but is configured entirely through ``PARAMS.py``.

Parameters are loaded into ``p`` from ``PARAMS.py`` next to this file, unless
``QPYM2_PARAMS`` points to another params file.

Outputs (under ``cfg.paths.fit_data``):
    - ``<source>_<input_uuid>.h5``
    - ``ndbd_<input_uuid>.h5``
    - ``data_<selection_key>.h5`` / ``data_blinded_<selection_key>.h5``

Usage:
    python -m qpym2.run_minimal.run_create_inputs
"""

import time
from pathlib import Path

from qpym2.cfg.load import load
from qpym2.cfg.point import Point
from qpym2.run_minimal.utils.params import load_params, resolve_config_dir
from qpym2.storage.inputs import create_storage_inputs_for_point


def _co_shifts(p) -> list[float]:
    if p.CO_SHIFTS is None:
        return [float(p.CO_SHIFT)]
    if isinstance(p.CO_SHIFTS, (list, tuple)):
        return [float(value) for value in p.CO_SHIFTS]
    return [float(p.CO_SHIFTS)]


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

    co_shifts = _co_shifts(p)
    hist_cache: dict = {}
    total_written = 0
    total_cached = 0
    total_pending = 0
    started = time.perf_counter()

    print(
        f"[inputs] model={cfg.model.key} data_root={cfg.paths.data_root} "
        f"co_shifts={co_shifts} dry_run={p.DRY_RUN} overwrite={p.OVERWRITE}"
    )

    for shift in co_shifts:
        point = Point(
            co_cut=p.CO_CUT,
            ndbd_cutoff=p.NDBD_CUTOFF,
            co_shift=shift,
            ndbd_shift=p.NDBD_SHIFT,
            skip_roi=tuple(p.SKIP_ROI) if p.SKIP_ROI else None,
            blinded=p.BLINDED,
        )
        manifest = create_storage_inputs_for_point(
            paths=cfg.paths,
            stage=cfg.stage,
            model=cfg.model,
            point=point,
            overwrite=p.OVERWRITE,
            dry_run=p.DRY_RUN,
            hist_cache=hist_cache,
        )

        templates = manifest["templates"]
        n_cached = sum(1 for info in templates.values() if info.get("cached"))
        n_written = sum(1 for info in templates.values() if info.get("written"))
        n_pending = len(templates) - n_cached - n_written

        data_info = manifest["data"]
        data_status = (
            "cached" if data_info.get("cached") else ("dry-run" if p.DRY_RUN else "written")
        )

        total_written += n_written
        total_cached += n_cached
        total_pending += n_pending

        print(
            f"[co_shift={shift:g}] {n_written} written, {n_cached} cached, "
            f"{n_pending} pending | data={data_status} ({manifest['input_dir']})"
        )

    elapsed = time.perf_counter() - started
    print(
        f"[inputs] done in {elapsed:.2f}s: {total_written} templates written, "
        f"{total_cached} cached, {total_pending} pending."
    )


if __name__ == "__main__":
    main()

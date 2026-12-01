"""
Input generation routines for QPyM2 storage architecture (v0.6).

Transforms staged ROOT files into identity-addressed HDF5 inputs:
- Source-level background MC templates: <component_name>_<input_UUID>.h5
- Signal template: ndbd_<input_UUID>.h5
- Binned / event observed data: data.h5 and data_blinded.h5

Stored under:
fit_data/roi_<min>_<max>/thr<val>/<coord>_b<bin_size>/input/

Per docs/ai/reviews/2026-10-29-data-storage-review.md:
- Inputs are persisted at source granularity (1-to-1 with staging ROOT files).
- Templates store original, unsmoothed histograms.
- Component grouping and smoothing take place downstream during fit setup.
- Shifts (e.g. co_shift on 60Co) only modify the UUID of the affected source;
  invariant sources are cached and reused across shifts.

Role cuts (``cuts.base_cuts`` / ``data_cuts`` / ``mc_cuts``) are baked into the
staged ROOT files at staging time (see :class:`qpym2.cfg.Staging`). The cuts
applied here are only the histogram-model acceptance and the parameter-point
selections (``co_cut``, ``ndbd_cutoff``).
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np

from qpym2.cfg.layout import Layout
from qpym2.cfg.model import Model
from qpym2.cfg.point import Point
from qpym2.cfg.staging import Staging
from qpym2.fit.transforms import (
    DEFAULT_INVARS,
    DEFAULT_OUTVARS,
    USHIFTP,
    identity_uvdefs,
    uv_defs,
)
from qpym2.io import staging
from qpym2.storage.backend import (
    data_exists,
    read_observed_data,
    template_exists,
    write_observed_data,
    write_template,
)
from qpym2.storage.hasher import compute_input_uuid
from qpym2.storage.paths import get_data_path, get_template_path, observed_data_key
from qpym2.storage.points import (
    NDBDNAME,
    is_co_source,
    resolve_storage_dirs,
    shift_transforms,
    template_params,
)
from qpym2.storage.schema import normalize_cut_string
from qpym2.utils.hist_model import get_hm_cuts
from qpym2.utils.logging import debug


def build_shift_defs(
    shift_val: float,
    shift_type: str = USHIFTP,
    invars: Tuple[str, str] = DEFAULT_INVARS,
    outvars: Tuple[str, str] = DEFAULT_OUTVARS,
) -> List[Tuple[str, str]]:
    """Build RDF branch definition tuples for coordinate transforms."""
    return uv_defs(shift_val, shift_type=shift_type, invars=invars, outvars=outvars)


def build_cut_filters(
    hm: Any,
    cuts: Dict[str, Optional[str]],
    invars: Tuple[str, str] = DEFAULT_INVARS,
) -> List[str]:
    """
    Build the RDF filter list for a histogram: model acceptance plus point cuts.

    Cuts are evaluated on the staging coordinates (``invars``), not on the
    transformed ones, so a coordinate shift does not move the acceptance.

    Args:
        hm: Histogram model (TempConfig).
        cuts: Parameter-point cuts (see :meth:`qpym2.cfg.Point.resolve_cuts`).
        invars: Input coordinate names.

    Returns:
        List of filter expressions.
    """
    filters = [get_hm_cuts(hm, inpars=invars)]
    for cut_val in cuts.values():
        norm = normalize_cut_string(cut_val)
        if norm is not None:
            filters.append(norm)
    return filters


def _cache_key(
    kind: str,
    fpath: Union[str, Path],
    defs: List[Tuple[str, str]],
    filters: List[str],
    histogram_model: Optional[Any] = None,
) -> Tuple[Any, ...]:
    """Build a hashable in-memory cache key for a reader call."""
    key = (kind, str(fpath), tuple(tuple(d) for d in defs), tuple(filters))
    if histogram_model is not None:
        hist_fields = (
            "hist_type",
            "bin_size",
            "binsize",
            "esum_min",
            "esum_max",
            "ediff_min",
            "ediff_max",
            "e1min",
            "e1max",
            "e2min",
            "e2max",
            "umin",
            "umax",
            "vmin",
            "vmax",
        )
        hist_signature = tuple(
            (name, repr(getattr(histogram_model, name, None))) for name in hist_fields
        )
        key += (hist_signature,)
    return key


def read_cached(
    key: Tuple[Any, ...],
    cache: Optional[Dict[Any, Any]],
    reader: Callable,
    *args: Any,
    **kwargs: Any,
) -> Any:
    """Call ``reader`` unless ``key`` is already cached."""
    if cache is not None and key in cache:
        debug(f"[MEM CACHE] Hit for {key[0]}: {key[1]}")
        return cache[key]

    result = reader(*args, **kwargs)
    if cache is not None:
        cache[key] = result
    return result


@dataclass(frozen=True)
class SourceSpec:
    """One staged ROOT source to convert into an input template."""

    name: str
    staging_fpath: Path
    transforms: Optional[Dict[str, Any]] = None


@dataclass
class InputContext:
    """Everything needed to build inputs for one parameter point."""

    treename: str
    hm: Any
    staging_id: str
    input_dir: Path
    cuts: Dict[str, Optional[str]]
    overwrite: bool = False
    dry_run: bool = False
    hist_cache: Optional[Dict[Any, Any]] = None
    read_hist: Callable = staging.read_hist
    read_evlist: Callable = staging.read_evlist

    def __post_init__(self) -> None:
        self.input_dir = Path(self.input_dir)


def generate_source_template(spec: SourceSpec, ctx: InputContext) -> Dict[str, Any]:
    """
    Generate or reuse an unsmoothed source-level template histogram from staging.

    Args:
        spec: Source name, staging path, and coordinate transforms.
        ctx: Input generation context.

    Returns:
        Dictionary with 'path', 'uuid', 'cached', and 'written'.
    """
    cuts = dict(ctx.cuts)
    if spec.name != NDBDNAME:
        cuts.pop("ndbd_cutoff", None)
    filters = build_cut_filters(ctx.hm, cuts)
    tpl_params = template_params(ctx.staging_id, cuts, spec.transforms)
    input_uuid = compute_input_uuid(tpl_params)
    target_path = get_template_path(ctx.input_dir, spec.name, input_uuid)
    result = {"path": str(target_path), "uuid": input_uuid, "cached": False, "written": False}

    if not ctx.overwrite and template_exists(target_path):
        debug(f"[CACHE HIT] Template exists: {target_path.name}")
        return {**result, "cached": True}

    if ctx.dry_run:
        return result

    shift = spec.transforms or {}
    defs = uv_defs(
        float(shift.get("shift_val", 0.0)),
        shift_type=str(shift.get("shift_type", USHIFTP)),
        invars=DEFAULT_INVARS,
        outvars=DEFAULT_OUTVARS,
    )

    key = _cache_key("hist", spec.staging_fpath, defs, filters, histogram_model=ctx.hm)
    read_result = read_cached(
        key,
        ctx.hist_cache,
        ctx.read_hist,
        str(spec.staging_fpath),
        ctx.hm,
        treename=ctx.treename,
        defs=defs,
        filters=filters,
        rtype="numpy",
    )

    hist = np.asarray(read_result[0], dtype=float)
    edges = tuple(np.asarray(e) for e in read_result[1:])
    if np.any(hist < 0):
        debug(f"[WARN] Negative bins in {spec.name}; clamping to 0")
        hist = np.clip(hist, 0.0, None)

    metadata = dict(tpl_params)
    metadata["component"] = spec.name
    write_template(target_path, hist=hist, edges=edges, metadata=metadata, overwrite=ctx.overwrite)

    debug(f"[WRITE] Persisted template: {target_path.name}")
    return {**result, "written": True}


def generate_observed_data(
    ctx: InputContext,
    data_fpath: Union[str, Path],
    blinded: bool = False,
) -> Dict[str, Any]:
    """
    Generate or reuse observed data (data.h5 or data_blinded.h5).

    Args:
        ctx: Input generation context.
        data_fpath: Path to the staged data ROOT file.
        blinded: If True, destination is data_blinded.h5.

    Returns:
        Dictionary with 'path', 'cached', and 'written'.
    """
    cuts = dict(ctx.cuts)
    cuts.pop("ndbd_cutoff", None)
    filters = build_cut_filters(ctx.hm, cuts)
    metadata = {
        "staging_id": str(ctx.staging_id),
        "blinded": bool(blinded),
        "cuts": {k: str(v) for k, v in cuts.items() if v},
    }
    data_key = observed_data_key(metadata["staging_id"], metadata["cuts"])
    target_path = get_data_path(ctx.input_dir, blinded=blinded, data_key=data_key)
    result = {"path": str(target_path), "cached": False, "written": False}

    if not ctx.overwrite and data_exists(target_path):
        try:
            _, _, cached_metadata = read_observed_data(target_path)
        except (OSError, KeyError, ValueError, TypeError):
            cached_metadata = {}
        if cached_metadata == metadata:
            debug(f"[CACHE HIT] Observed data exists: {target_path.name}")
            return {**result, "cached": True}
        if ctx.dry_run:
            return {**result, "stale": True}
        raise ValueError(
            f"Observed data cache metadata does not match the requested cuts: {target_path}. "
            "Regenerate inputs with overwrite=True."
        )

    if ctx.dry_run:
        return result

    defs = identity_uvdefs(DEFAULT_INVARS, DEFAULT_OUTVARS)
    key = _cache_key("evt", data_fpath, defs, filters)
    data = read_cached(
        key,
        ctx.hist_cache,
        ctx.read_evlist,
        str(data_fpath),
        ctx.treename,
        defs=defs,
        filters=filters,
        rtype="numpy",
    )

    write_observed_data(
        target_path, data=np.asarray(data), metadata=metadata, overwrite=ctx.overwrite
    )

    debug(f"[WRITE] Persisted observed data: {target_path.name}")
    return {**result, "written": True}


def build_source_specs(
    paths: Layout,
    stage: Staging,
    point: Point,
    *,
    jags_fpath: Optional[Union[str, Path]] = None,
) -> List[SourceSpec]:
    """
    Build the list of staged sources to convert, each with its own transforms.

    Background sources come from the JAGS component table; the NDBD signal is
    appended with its own (independently shiftable) transforms.
    """
    from qpym2.io import bkg_model

    staging_dir = stage.dir or paths.staging
    resolved_jags = Path(jags_fpath) if jags_fpath is not None else paths.require("jags")

    mctable, _ = bkg_model.read_jagsh5(str(resolved_jags))
    co_transforms = shift_transforms(point.co_shift)

    specs = [
        SourceSpec(
            name=str(name),
            staging_fpath=staging_dir / str(row["fname"]),
            transforms=co_transforms if is_co_source(name) else None,
        )
        for name, row in mctable.iterrows()
    ]
    specs.append(
        SourceSpec(
            name=NDBDNAME,
            staging_fpath=staging_dir / stage.files.ndbd,
            transforms=shift_transforms(point.ndbd_shift),
        )
    )
    return specs


def create_storage_inputs_for_point(
    paths: Layout,
    stage: Staging,
    model: Model,
    point: Point,
    *,
    overwrite: bool = False,
    dry_run: bool = False,
    hist_cache: Optional[Dict[Any, Any]] = None,
    read_hist_fn: Optional[Any] = None,
    read_evlist_fn: Optional[Any] = None,
) -> Dict[str, Any]:
    """
    Orchestrate storage input creation for a single parameter point.

    Discovers all background MC sources from JAGS output, converts each source
    (plus NDBD and the observed data) into an identity-addressed HDF5 input.
    """
    param_dir, input_dir = resolve_storage_dirs(paths.fit_data, model)
    staging_dir = stage.dir or paths.staging
    hm = model.make_h2uv(skip_roi=point.skip_roi) if point.skip_roi is not None else model.h2uv

    ctx = InputContext(
        treename=stage.tree,
        hm=hm,
        staging_id=stage.version,
        input_dir=input_dir,
        cuts=point.resolve_cuts(model),
        overwrite=overwrite,
        dry_run=dry_run,
        hist_cache=hist_cache,
        read_hist=read_hist_fn or staging.read_hist,
        read_evlist=read_evlist_fn or staging.read_evlist,
    )

    manifest: Dict[str, Any] = {
        "coords": dict(model.coords),
        "param_dir": str(param_dir),
        "input_dir": str(input_dir),
        "co_cut": point.co_cut,
        "ndbd_cutoff": point.ndbd_cutoff,
        "co_shift": point.co_shift,
        "ndbd_shift": point.ndbd_shift,
        "blinded": point.blinded,
        "templates": {},
        "data": {},
    }

    for spec in build_source_specs(paths, stage, point):
        manifest["templates"][spec.name] = generate_source_template(spec, ctx)

    data_fname = stage.files.data_blinded if point.blinded else stage.files.data
    manifest["data"] = generate_observed_data(
        ctx, staging_dir / data_fname, blinded=bool(point.blinded)
    )

    return manifest

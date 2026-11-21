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
staged ROOT files at staging time (see
:func:`qpym2.cfg.config_builders.build_staging_config`). The cuts applied here
are only the histogram-model acceptance and the parameter-point selections
(``co_cut``, ``ndbd_cutoff``).
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np
from omegaconf import DictConfig

from qpym2.cfg.config_builders import (
    get_fit_data_dir,
    get_h2uv_model,
    get_jags_path,
    get_model_storage_coords,
    get_staging_dir,
)
from qpym2.fit.transforms import uv_defs
from qpym2.io import staging
from qpym2.io.bkg_model import read_jagsh5
from qpym2.storage.backend import (
    data_exists,
    template_exists,
    write_observed_data,
    write_template,
)
from qpym2.storage.hasher import compute_input_uuid
from qpym2.storage.paths import (
    get_data_path,
    get_input_dir,
    get_parameter_dir,
    get_template_path,
)
from qpym2.storage.points import (
    NDBDNAME,
    is_co_source,
    resolve_point_cuts,
    shift_transforms,
    template_params,
)
from qpym2.utils.hist_model import get_hm_cuts
from qpym2.utils.logging import debug

_INVARS = ('u0', 'v0')
_OUTVARS = ('u', 'v')


def resolve_storage_coords(
    cfg: DictConfig,
    model_key: Optional[str] = None,
) -> Tuple[Dict[str, Any], Any, Path, Path]:
    """
    Resolve model storage coordinates, histogram model, and destination directories.

    Args:
        cfg: Hydra configuration DictConfig.
        model_key: Named model key (e.g. 'tech_note_200').

    Returns:
        Tuple of (coords_dict, h2uv_model, param_dir, input_dir).
    """
    coords = get_model_storage_coords(cfg, model_key=model_key)
    hm = get_h2uv_model(cfg, model_key=model_key)
    fit_data_root = get_fit_data_dir(cfg)

    param_dir = get_parameter_dir(
        fit_data_root,
        roi=coords['roi'],
        threshold=coords['threshold'],
        coord=coords['coord'],
        bin_size=coords['bin_size'],
    )
    input_dir = get_input_dir(param_dir)

    return coords, hm, param_dir, input_dir


def build_shift_defs(
    shift_val: float,
    shift_type: str = 'ushiftp',
    invars: Tuple[str, str] = _INVARS,
    outvars: Tuple[str, str] = _OUTVARS,
) -> List[Tuple[str, str]]:
    """
    Build RDF branch definition tuples for coordinate transforms.

    Args:
        shift_val: Energy shift in keV.
        shift_type: Transform type ('ushiftp' or 'none').
        invars: Input column names ('u0', 'v0').
        outvars: Output column names ('u', 'v').

    Returns:
        List of (alias, definition_string) tuples for RDataFrame.
    """
    return uv_defs(shift_val, shift_type=shift_type, invars=invars, outvars=outvars)


def build_cut_filters(
    hm: Any,
    cuts: Dict[str, Optional[str]],
    invars: Tuple[str, str] = _INVARS,
) -> List[str]:
    """
    Build the RDF filter list for a histogram: model acceptance plus point cuts.

    Cuts are evaluated on the staging coordinates (``invars``), not on the
    transformed ones, so a coordinate shift does not move the acceptance.

    Args:
        hm: Histogram model (TempConfig).
        cuts: Parameter-point cuts (see :func:`resolve_point_cuts`).
        invars: Input coordinate names.

    Returns:
        List of filter expressions.
    """
    filters = [get_hm_cuts(hm, inpars=invars)]
    for cut_val in cuts.values():
        if cut_val is None:
            continue
        cut_str = str(cut_val).strip()
        if cut_str and cut_str.lower() != 'true':
            filters.append(cut_str)
    return filters


def _cache_key(kind: str, fpath: Union[str, Path], defs: List[Tuple[str, str]],
               filters: List[str]) -> Tuple[Any, ...]:
    """
    Build a hashable in-memory cache key for a reader call.

    Args:
        kind: Namespace tag ('hist' or 'evt'); histograms and event lists for
            the same file must not collide.
        fpath: Source file path.
        defs: Branch definitions.
        filters: Filter expressions.

    Returns:
        Hashable key.
    """
    return (kind, str(fpath), tuple(tuple(d) for d in defs), tuple(filters))


def read_cached(key: Tuple[Any, ...], cache: Optional[Dict[Any, Any]], reader: Callable,
                *args: Any, **kwargs: Any) -> Any:
    """
    Call ``reader`` unless ``key`` is already cached.

    Args:
        key: Cache key from :func:`_cache_key`.
        cache: Optional in-memory cache shared across shifts.
        reader: Reader callable.
        *args: Positional reader arguments.
        **kwargs: Keyword reader arguments.

    Returns:
        The cached or freshly read object.
    """
    if cache is not None and key in cache:
        debug(f'[MEM CACHE] Hit for {key[0]}: {key[1]}')
        return cache[key]

    result = reader(*args, **kwargs)
    if cache is not None:
        cache[key] = result
    return result


@dataclass(frozen=True)
class SourceSpec:
    """ One staged ROOT source to convert into an input template. """

    name: str
    staging_fpath: Path
    transforms: Optional[Dict[str, Any]] = None


@dataclass
class InputContext:
    """ Everything needed to build inputs for one parameter point. """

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
    filters: Optional[List[str]] = field(default=None)

    def __post_init__(self) -> None:
        self.input_dir = Path(self.input_dir)
        if self.filters is None:
            self.filters = build_cut_filters(self.hm, self.cuts)


def generate_source_template(spec: SourceSpec, ctx: InputContext) -> Dict[str, Any]:
    """
    Generate or reuse an unsmoothed source-level template histogram from staging.

    Args:
        spec: Source name, staging path, and coordinate transforms.
        ctx: Input generation context.

    Returns:
        Dictionary with 'path', 'uuid', 'cached', and 'written'.
    """
    tpl_params = template_params(ctx.staging_id, ctx.cuts, spec.transforms)
    input_uuid = compute_input_uuid(tpl_params)
    target_path = get_template_path(ctx.input_dir, spec.name, input_uuid)
    result = {'path': str(target_path), 'uuid': input_uuid, 'cached': False, 'written': False}

    if not ctx.overwrite and template_exists(target_path):
        debug(f'[CACHE HIT] Template exists: {target_path.name}')
        return {**result, 'cached': True}

    if ctx.dry_run:
        return result

    shift = spec.transforms or {}
    defs = uv_defs(
        float(shift.get('shift_val', 0.0)),
        shift_type=str(shift.get('shift_type', 'ushiftp')),
        invars=_INVARS,
        outvars=_OUTVARS,
    )

    key = _cache_key('hist', spec.staging_fpath, defs, ctx.filters)
    read_result = read_cached(
        key,
        ctx.hist_cache,
        ctx.read_hist,
        str(spec.staging_fpath),
        ctx.hm,
        treename=ctx.treename,
        defs=defs,
        filters=ctx.filters,
        rtype='numpy',
    )

    hist = np.asarray(read_result[0], dtype=float)
    edges = tuple(np.asarray(e) for e in read_result[1:])
    if np.any(hist < 0):
        debug(f'[WARN] Negative bins in {spec.name}; clamping to 0')
        hist = np.clip(hist, 0.0, None)

    metadata = dict(tpl_params)
    metadata['component'] = spec.name
    write_template(target_path, hist=hist, edges=edges, metadata=metadata, overwrite=ctx.overwrite)

    debug(f'[WRITE] Persisted template: {target_path.name}')
    return {**result, 'written': True}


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
    target_path = get_data_path(ctx.input_dir, blinded=blinded)
    result = {'path': str(target_path), 'cached': False, 'written': False}

    if not ctx.overwrite and data_exists(target_path):
        debug(f'[CACHE HIT] Observed data exists: {target_path.name}')
        return {**result, 'cached': True}

    if ctx.dry_run:
        return result

    defs = [(_OUTVARS[0], _INVARS[0]), (_OUTVARS[1], _INVARS[1])]
    key = _cache_key('evt', data_fpath, defs, ctx.filters)
    data = read_cached(
        key,
        ctx.hist_cache,
        ctx.read_evlist,
        str(data_fpath),
        ctx.treename,
        defs=defs,
        filters=ctx.filters,
        rtype='numpy',
    )

    metadata = {
        'staging_id': str(ctx.staging_id),
        'blinded': bool(blinded),
        'cuts': {k: str(v) for k, v in ctx.cuts.items() if v},
    }
    write_observed_data(target_path, data=np.asarray(data), metadata=metadata,
                        overwrite=ctx.overwrite)

    debug(f'[WRITE] Persisted observed data: {target_path.name}')
    return {**result, 'written': True}


def build_source_specs(
    cfg: DictConfig,
    staging_dir: Union[str, Path],
    co_shift: Optional[float] = 0.0,
    ndbd_shift: Optional[float] = 0.0,
    jags_fpath: Optional[Union[str, Path]] = None,
) -> List[SourceSpec]:
    """
    Build the list of staged sources to convert, each with its own transforms.

    Background sources come from the JAGS component table; the NDBD signal is
    appended with its own (independently shiftable) transforms.

    Args:
        cfg: Hydra configuration DictConfig.
        staging_dir: Directory holding the staged ROOT files.
        co_shift: Co-60 energy shift in keV.
        ndbd_shift: NDBD energy shift in keV.
        jags_fpath: Optional JAGS HDF5 path override.

    Returns:
        List of source specifications.
    """
    staging_dir = Path(staging_dir)
    if jags_fpath is None:
        jags_fpath = get_jags_path(cfg)

    mctable, _ = read_jagsh5(str(jags_fpath))
    co_transforms = shift_transforms(co_shift)

    specs = [
        SourceSpec(
            name=str(name),
            staging_fpath=staging_dir / str(row['fname']),
            transforms=co_transforms if is_co_source(name) else None,
        )
        for name, row in mctable.iterrows()
    ]
    specs.append(SourceSpec(
        name=NDBDNAME,
        staging_fpath=staging_dir / f'{NDBDNAME}.root',
        transforms=shift_transforms(ndbd_shift),
    ))
    return specs


def _get_treename(cfg: DictConfig) -> str:
    """ Resolve the staged ROOT tree name from the configuration. """
    qroot = getattr(cfg, 'qroot', None) or getattr(getattr(cfg, 'staging', None), 'qroot', None)
    return str(getattr(qroot, 'output_tree_name', 'uvtree'))


def create_storage_inputs_for_point(
    cfg: DictConfig,
    model_key: Optional[str] = None,
    co_cut: Optional[str] = 'gamma10_v150',
    ndbd_cutoff: Optional[str] = 'u1740',
    co_shift: float = 0.0,
    ndbd_shift: float = 0.0,
    blinded: bool = False,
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

    Args:
        cfg: Hydra configuration DictConfig.
        model_key: Named model key (e.g. 'tech_note_200').
        co_cut: Co-60 cut key (e.g. 'gamma10_v150').
        ndbd_cutoff: NDBD cutoff key (e.g. 'u1740').
        co_shift: Co-60 energy shift in keV.
        ndbd_shift: NDBD energy shift in keV.
        blinded: If True, process data_blinded.root into data_blinded.h5.
        overwrite: If True, overwrite existing files.
        dry_run: If True, preview paths and UUIDs without reading or writing files.
        hist_cache: In-memory cache shared across shifts.
        read_hist_fn: Custom histogram reader for testing.
        read_evlist_fn: Custom event-list reader for testing.

    Returns:
        Manifest dictionary with point metadata, template paths, UUIDs, and cache statuses.
    """
    coords, hm, param_dir, input_dir = resolve_storage_coords(cfg, model_key=model_key)
    staging_dir = Path(get_staging_dir(cfg))
    staging_id = str(getattr(getattr(cfg, 'staging', None), 'version', 'v1'))

    ctx = InputContext(
        treename=_get_treename(cfg),
        hm=hm,
        staging_id=staging_id,
        input_dir=input_dir,
        cuts=resolve_point_cuts(cfg, co_cut=co_cut, ndbd_cutoff=ndbd_cutoff),
        overwrite=overwrite,
        dry_run=dry_run,
        hist_cache=hist_cache,
        read_hist=read_hist_fn or staging.read_hist,
        read_evlist=read_evlist_fn or staging.read_evlist,
    )

    manifest: Dict[str, Any] = {
        'coords': coords,
        'param_dir': str(param_dir),
        'input_dir': str(input_dir),
        'co_cut': co_cut,
        'ndbd_cutoff': ndbd_cutoff,
        'co_shift': co_shift,
        'ndbd_shift': ndbd_shift,
        'blinded': blinded,
        'templates': {},
        'data': {},
    }

    for spec in build_source_specs(cfg, staging_dir, co_shift=co_shift, ndbd_shift=ndbd_shift):
        manifest['templates'][spec.name] = generate_source_template(spec, ctx)

    data_fname = 'data_blinded.root' if blinded else 'data.root'
    manifest['data'] = generate_observed_data(ctx, staging_dir / data_fname, blinded=blinded)

    return manifest

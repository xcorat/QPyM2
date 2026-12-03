"""
Fit assembly and orchestration routines for QPyM2 storage architecture (v0.6).

Bridges source-level unsmoothed HDF5 templates stored in:
fit_data/roi_<min>_<max>/thr<val>/<coord>_b<bin_size>/input/
into likelihood components, computes canonical <output_UUID>s, and configures
PyMC Bayesian fits.
"""

from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union
import numpy as np
import pandas as pd

from qpym2.cfg.layout import Layout
from qpym2.cfg.model import Model, resolve_prior_width
from qpym2.cfg.point import Point
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging
from qpym2.storage.backend import (
    fit_exists,
    read_fit,
    read_fit_edges,
    read_observed_data,
    read_template,
    write_fit,
)
from qpym2.storage.hasher import compute_output_uuid
from qpym2.storage.metadata import read_hdf5_metadata
from qpym2.storage.paths import (
    fit_artifact_paths,
    get_data_path,
    get_fit_prefix,
    get_output_dir,
    get_template_path,
    observed_data_key,
)
from qpym2.storage.points import (
    NDBDNAME,
    is_co_source,
    parameter_uuid,
    resolve_parameter_uuids,
    resolve_storage_dirs,
    shift_transforms,
)
from qpym2.storage.schema import build_fit_hash_dict
from qpym2.utils.logging import debug


def resolve_fit_template_uuids(
    stage: Staging,
    model: Model,
    point: Point,
) -> Tuple[Dict[str, str], str, str, str]:
    """
    Resolve parameter-set UUIDs (base, co_shift, ndbd_shift) and map
    analysis likelihood components to their parameter-set UUID.
    """
    signal_cuts = point.resolve_cuts(model)
    common_cuts = dict(signal_cuts)
    common_cuts.pop("ndbd_cutoff", None)
    uuids = resolve_parameter_uuids(
        stage.version,
        common_cuts,
        co_shift=point.co_shift,
    )
    uuid_ndbd = parameter_uuid(
        stage.version,
        signal_cuts,
        shift_transforms(point.ndbd_shift),
    )

    comp_cfg = model.component_dicts(require=True)
    component_uuid_map: Dict[str, str] = {}
    for c in comp_cfg:
        cname = c["name"]
        f_regex = c.get("filter_regex", "") or ""
        if is_co_source(f_regex) or is_co_source(cname):
            component_uuid_map[cname] = uuids.co
        else:
            component_uuid_map[cname] = uuids.base

    component_uuid_map[NDBDNAME] = uuid_ndbd

    return component_uuid_map, uuids.base, uuids.co, uuid_ndbd


def _check_edges(
    source_name: str,
    edges: Optional[List[np.ndarray]],
    reference: Optional[List[np.ndarray]],
) -> None:
    """Raise if a template's bin edges disagree with the reference edges."""
    if edges is None or reference is None:
        return
    if len(edges) != len(reference) or any(
        not np.array_equal(e, r) for e, r in zip(edges, reference)
    ):
        raise ValueError(f"Edge mismatch for component '{source_name}'")


def load_fit_templates(
    input_dir: Union[str, Path],
    jags_fpath: Union[str, Path],
    uuid_base: str,
    uuid_co: str,
    uuid_ndbd: str,
    read_jagsh5_fn: Optional[Any] = None,
    read_template_fn: Optional[Any] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Optional[List[np.ndarray]]]:
    """
    Load JAGS source table and unsmoothed source/signal HDF5 templates from storage.
    """
    from qpym2.io import bkg_model

    inp_dir = Path(input_dir)
    jreader = read_jagsh5_fn or bkg_model.read_jagsh5
    treader = read_template_fn or read_template

    mctable_raw, _ = jreader(str(jags_fpath))
    mctable = mctable_raw.copy()

    edges_captured: Optional[List[np.ndarray]] = None
    mchists = []
    for source_name in mctable.index:
        uuid = uuid_co if is_co_source(source_name) else uuid_base
        tpl_path = get_template_path(inp_dir, source_name, uuid)
        if not tpl_path.exists():
            raise FileNotFoundError(f"Missing template for source '{source_name}': {tpl_path}")
        hist, edges, _ = treader(tpl_path)
        _check_edges(str(source_name), edges, edges_captured)
        mchists.append(hist)
        if edges_captured is None and edges is not None:
            edges_captured = edges

    mctable["mchist"] = mchists

    ndbd_path = get_template_path(inp_dir, NDBDNAME, uuid_ndbd)
    if not ndbd_path.exists():
        raise FileNotFoundError(f"Missing signal template: {ndbd_path}")
    sig_hist, sig_edges, _ = treader(ndbd_path)
    _check_edges(NDBDNAME, sig_edges, edges_captured)
    if edges_captured is None and sig_edges is not None:
        edges_captured = sig_edges

    signal_df = pd.DataFrame(
        {
            "mchist": [sig_hist],
            "integral": [float(np.sum(sig_hist))],
            "prior": [None],
        },
        index=[NDBDNAME],
    )

    return mctable, signal_df, edges_captured


def assemble_fit_components(
    input_dir: Union[str, Path],
    jags_fpath: Union[str, Path],
    comp_cfg: List[Dict[str, Any]],
    hm: Any,
    uuid_base: str,
    uuid_co: str,
    uuid_ndbd: str,
    smooth: Optional[Any] = None,
    read_jagsh5_fn: Optional[Any] = None,
    read_template_fn: Optional[Any] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Optional[List[np.ndarray]], pd.DataFrame]:
    """
    Assemble fit components table from source-level unsmoothed HDF5 templates.
    """
    from qpym2.models import m2

    mctable, signal_df, edges_captured = load_fit_templates(
        input_dir=input_dir,
        jags_fpath=jags_fpath,
        uuid_base=uuid_base,
        uuid_co=uuid_co,
        uuid_ndbd=uuid_ndbd,
        read_jagsh5_fn=read_jagsh5_fn,
        read_template_fn=read_template_fn,
    )

    smoothing_param = smooth if smooth is not None else getattr(hm, "smooth", None)
    safe_comp_cfg = [{**c, "std": c.get("std", 0.0)} for c in comp_cfg]

    comps_df = m2.get_comps(
        mctable=mctable,
        signal_df=signal_df,
        comp_cfg=safe_comp_cfg,
        smooth=smoothing_param,
    )

    return mctable, signal_df, edges_captured, comps_df


def build_fit_hash(
    model_name: str,
    data_source: str,
    template_uuids: Dict[str, str],
    smoothing: Optional[Dict[str, Any]] = None,
    priors: Optional[Dict[str, Any]] = None,
    roi_settings: Optional[Dict[str, Any]] = None,
    mcmc: Optional[Dict[str, Any]] = None,
    study_context: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, Any], str]:
    """
    Construct canonical fit hash dictionary and compute deterministic 12-char output UUID.
    """
    fit_params = build_fit_hash_dict(
        model_name=model_name,
        data_source=data_source,
        templates=template_uuids,
        smoothing=smoothing,
        priors=priors,
        roi_settings=roi_settings,
        mcmc=mcmc,
        study_context=study_context,
    )
    output_uuid = compute_output_uuid(fit_params)
    return fit_params, output_uuid


def _build_smoothing_cfg(hm: Any) -> Dict[str, Any]:
    smooth_val = getattr(hm, "smooth", None)
    if isinstance(smooth_val, (list, tuple)):
        normalized_smooth: Any = list(smooth_val)
    elif smooth_val:
        normalized_smooth = smooth_val
    else:
        normalized_smooth = None
    return {
        "enabled": bool(smooth_val),
        "method": "smooth_nph2",
        "smooth": normalized_smooth,
    }


def resolve_fit_spec(
    paths: Layout,
    stage: Staging,
    model: Model,
    point: Point,
    run: Optional[Run] = None,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    study_context: Optional[Dict[str, Any]] = None,
    model_name: str = "m2",
) -> Dict[str, Any]:
    """Resolve canonical fit UUID, artifact paths, and metadata for one point."""
    eff_run = run or Run()
    eff_prior_width = prior_width if prior_width is not None else model.prior_width
    eff_mkchain = mkchain_samples if mkchain_samples is not None else model.mkchain_samples

    hm = model.make_h2uv(skip_roi=point.skip_roi) if point.skip_roi is not None else model.h2uv
    param_dir, input_dir = resolve_storage_dirs(paths.fit_data, model)
    out_dir = get_output_dir(param_dir)
    tpl_uuids, uuid_base, uuid_co, uuid_ndbd = resolve_fit_template_uuids(stage, model, point)

    sigma_scale, use_sample_std = resolve_prior_width(eff_prior_width)
    smoothing_cfg = _build_smoothing_cfg(hm)
    prior_cfg = {
        "prior_width": eff_prior_width,
        "sigma_scale": sigma_scale,
        "use_sample_std": use_sample_std,
        "mkchain_samples": eff_mkchain,
    }
    roi_cfg = {"skip_roi": list(point.skip_roi) if point.skip_roi else None}
    mcmc_cfg = eff_run.mcmc_dict()

    fit_params, output_uuid = build_fit_hash(
        model_name=model_name,
        data_source=point.data_source,
        template_uuids=tpl_uuids,
        smoothing=smoothing_cfg,
        priors=prior_cfg,
        roi_settings=roi_cfg,
        mcmc=mcmc_cfg,
        study_context=study_context,
    )

    metadata = dict(fit_params)
    metadata["mcmc"] = mcmc_cfg
    metadata["output_uuid"] = output_uuid
    if point.suffix:
        metadata["suffix"] = point.suffix

    fit_prefix = get_fit_prefix(out_dir, output_uuid, suffix=point.suffix)
    h5_path, nc_path = fit_artifact_paths(fit_prefix)

    return {
        "coords": dict(model.coords),
        "param_dir": param_dir,
        "input_dir": input_dir,
        "output_dir": out_dir,
        "hm": hm,
        "template_uuids": tpl_uuids,
        "uuid_base": uuid_base,
        "uuid_co": uuid_co,
        "uuid_ndbd": uuid_ndbd,
        "sigma_scale": sigma_scale,
        "use_sample_std": use_sample_std,
        "prior_width": eff_prior_width,
        "mkchain_samples": eff_mkchain,
        "mcmc_cfg": mcmc_cfg,
        "output_uuid": output_uuid,
        "metadata": metadata,
        "fit_prefix": fit_prefix,
        "h5_path": h5_path,
        "nc_path": nc_path,
    }


def is_fit_cache_valid(
    fit_prefix: Union[str, Path],
    *,
    draws: int,
    chains: int,
    require_trace: bool = False,
) -> bool:
    """Return True if cached fit artifacts exist, meet draw/chain requirements, and have traces if required."""
    if not fit_exists(fit_prefix, check_trace=require_trace):
        return False
    h5_path, _ = fit_artifact_paths(fit_prefix)
    try:
        cached_meta = read_hdf5_metadata(h5_path)
    except (OSError, KeyError, ValueError, TypeError) as exc:
        debug(f"[CACHE] Ignoring unreadable cached fit metadata at {h5_path}: {exc}")
        return False
    cached_mcmc = cached_meta.get("mcmc", {})
    if not isinstance(cached_mcmc, dict):
        return False
    return cached_mcmc.get("draws", 0) >= draws and cached_mcmc.get("chains", 0) >= chains


def _sample_prior_chain(
    paths: Layout,
    jags_fpath: Union[str, Path],
    *,
    mkchain_samples: int,
    use_sample_std: bool,
    prior_width: str,
    read_chain_fn: Optional[Any] = None,
) -> pd.DataFrame:
    from qpym2.io import bkg_model

    chain_reader = read_chain_fn or bkg_model.read_mkchain
    chain = chain_reader(str(jags_fpath))
    if use_sample_std:
        corrmat_fpath = paths.corrmat
        if corrmat_fpath is None:
            raise ValueError(
                f"prior_width={prior_width!r} requires infrastructure.data_files.bkg_syst_corrmat "
                "to be configured."
            )
        return bkg_model.get_mcsyst_samples(
            chain, corrmat_fpath=corrmat_fpath, n=mkchain_samples, stat_only=False
        ).T
    return bkg_model.get_mcsyst_samples(
        chain, corrmat_fpath=None, n=mkchain_samples, stat_only=True
    ).T


def setup_storage_fit(
    paths: Layout,
    stage: Staging,
    model: Model,
    point: Point,
    run: Optional[Run] = None,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    study_context: Optional[Dict[str, Any]] = None,
    model_name: str = "m2",
    mksamples: Optional[pd.DataFrame] = None,
    read_jagsh5_fn: Optional[Any] = None,
    read_chain_fn: Optional[Any] = None,
    read_template_fn: Optional[Any] = None,
    read_data_fn: Optional[Any] = None,
    dry_run: bool = False,
) -> Dict[str, Any]:
    """
    Orchestrate full setup for a Bayesian fit in the QPyM2 storage architecture.
    """
    eff_run = run or Run()
    spec = resolve_fit_spec(
        paths,
        stage,
        model,
        point,
        eff_run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
        study_context=study_context,
        model_name=model_name,
    )

    cached = is_fit_cache_valid(
        spec["fit_prefix"],
        draws=spec["mcmc_cfg"]["draws"],
        chains=spec["mcmc_cfg"]["chains"],
        require_trace=eff_run.save_trace,
    )

    result: Dict[str, Any] = {
        "coords": spec["coords"],
        "param_dir": spec["param_dir"],
        "input_dir": spec["input_dir"],
        "output_dir": spec["output_dir"],
        "template_uuids": spec["template_uuids"],
        "uuid_base": spec["uuid_base"],
        "uuid_co": spec["uuid_co"],
        "uuid_ndbd": spec["uuid_ndbd"],
        "output_uuid": spec["output_uuid"],
        "fit_prefix": spec["fit_prefix"],
        "h5_path": spec["h5_path"],
        "nc_path": spec["nc_path"],
        "is_cached": cached,
        "fit_params": spec["metadata"],
        "pymc_model": None,
        "fit_comps": None,
        "data": None,
        "edges": None,
        "mcmc_cfg": spec["mcmc_cfg"],
    }
    if dry_run:
        return result

    jags_fpath = paths.require("jags")
    comp_cfg = model.component_dicts(require=True)

    d_reader = read_data_fn or read_observed_data
    data_cuts = dict(point.resolve_cuts(model))
    data_cuts.pop("ndbd_cutoff", None)
    data_cuts = {key: str(value) for key, value in data_cuts.items() if value}
    data_key = observed_data_key(stage.version, data_cuts)
    data_path = get_data_path(
        spec["input_dir"],
        blinded=bool(point.blinded),
        data_key=data_key,
    )
    if not data_path.exists():
        raise FileNotFoundError(f"Observed data file not found: {data_path}")
    data_events, edges_data, _ = d_reader(data_path)

    mctable, signal_df, edges_tpl = load_fit_templates(
        input_dir=spec["input_dir"],
        jags_fpath=jags_fpath,
        uuid_base=spec["uuid_base"],
        uuid_co=spec["uuid_co"],
        uuid_ndbd=spec["uuid_ndbd"],
        read_jagsh5_fn=read_jagsh5_fn,
        read_template_fn=read_template_fn,
    )
    edges = edges_tpl if edges_tpl is not None else edges_data

    if mksamples is None:
        mksamples = _sample_prior_chain(
            paths,
            jags_fpath,
            mkchain_samples=spec["mkchain_samples"],
            use_sample_std=spec["use_sample_std"],
            prior_width=spec["prior_width"],
            read_chain_fn=read_chain_fn,
        )

    from qpym2.fit import fit as fit_module
    from qpym2.fit.params import make_priors

    comp_cfg_priors = make_priors(
        comp_cfg=comp_cfg,
        mctable=mctable,
        mksamples=mksamples,
        sigma_scale=spec["sigma_scale"],
        use_sample_std=spec["use_sample_std"],
    )

    hm = spec["hm"]
    pymc_model, fit_comps = fit_module.setup_fit(
        mctable=mctable,
        data=data_events,
        signal_df=signal_df,
        hm=hm,
        smooth=getattr(hm, "smooth", None),
        comp_cfg=comp_cfg_priors,
        model_name=model_name,
        edges=edges,
    )

    result.update(
        pymc_model=pymc_model,
        fit_comps=fit_comps,
        data=data_events,
        edges=edges,
    )
    return result


def execute_storage_fit(
    paths: Layout,
    stage: Staging,
    model: Model,
    point: Point,
    run: Optional[Run] = None,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    model_name: str = "m2",
    seed: Optional[int] = None,
    force: bool = False,
    dry_run: bool = False,
    sample_fn: Optional[Callable[..., Any]] = None,
) -> Dict[str, Any]:
    """Execute or reuse a single Bayesian fit in the QPyM2 storage architecture."""
    eff_run = run or Run()
    preview = setup_storage_fit(
        paths=paths,
        stage=stage,
        model=model,
        point=point,
        run=eff_run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
        model_name=model_name,
        dry_run=True,
    )

    output_uuid = preview["output_uuid"]
    fit_prefix = Path(preview["fit_prefix"])
    h5_path = Path(preview["h5_path"])
    nc_path = Path(preview["nc_path"])
    is_cached = bool(preview["is_cached"])

    if dry_run:
        return {
            "status": "dry_run",
            "output_uuid": output_uuid,
            "fit_prefix": fit_prefix,
            "h5_path": h5_path,
            "nc_path": nc_path,
            "is_cached": is_cached,
            "setup": preview,
        }

    if is_cached and not force:
        table, trace, data, metadata = read_fit(fit_prefix)
        return {
            "status": "cached",
            "output_uuid": output_uuid,
            "fit_prefix": fit_prefix,
            "h5_path": h5_path,
            "nc_path": nc_path if nc_path.is_file() else None,
            "table": table,
            "trace": trace,
            "data": data,
            "edges": read_fit_edges(fit_prefix),
            "metadata": metadata,
        }

    fit_setup = setup_storage_fit(
        paths=paths,
        stage=stage,
        model=model,
        point=point,
        run=eff_run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
        model_name=model_name,
        dry_run=False,
    )

    if sample_fn is not None:
        trace = sample_fn(fit_setup["pymc_model"], eff_run, seed=seed)
    else:
        from qpym2.fit import fit as fit_module

        trace = fit_module.sample_m2(fit_setup["pymc_model"], eff_run, seed=seed)

    metadata = dict(fit_setup["fit_params"])
    if seed is not None:
        metadata["seed"] = int(seed)

    written_h5, written_nc = write_fit(
        path_prefix=fit_prefix,
        table=fit_setup["fit_comps"],
        trace=trace,
        data=fit_setup["data"],
        edges=fit_setup["edges"],
        metadata=metadata,
        save_trace=eff_run.save_trace,
        overwrite=True,
    )

    return {
        "status": "completed",
        "output_uuid": output_uuid,
        "fit_prefix": fit_prefix,
        "h5_path": written_h5,
        "nc_path": written_nc,
        "table": fit_setup["fit_comps"],
        "trace": trace,
        "data": fit_setup["data"],
        "edges": fit_setup["edges"],
        "metadata": metadata,
    }

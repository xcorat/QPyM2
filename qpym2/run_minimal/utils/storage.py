"""H5-input path construction and component loading for the minimal runners.

This module uses the existing :mod:`qpym2.storage` path/UUID helpers.  It does
not call ``setup_storage_fit``; it only resolves the HDF5 input layout and
loads the templates/observed data needed by the minimal runners.

Layout::

    <fit_data>/roi_<min>_<max>/thr<thr>/<coord>_b<bin>/
        input/
            <source>_<input_uuid>.h5
            ndbd_<input_uuid>.h5
            data_<selection_key>.h5
            data_blinded_<selection_key>.h5
        output/
            fit_<output_uuid>.h5
            fit_<output_uuid>.nc
"""

from pathlib import Path
from typing import Any, Dict, NamedTuple, Optional, Union

import numpy as np
import pandas as pd

from qpym2.cfg.model import resolve_prior_width
from qpym2.fit.params import make_priors
from qpym2.io.bkg_model import get_mcsyst_samples, read_mkchain
from qpym2.models import m2
from qpym2.storage.backend import read_observed_data
from qpym2.storage.fits import (
    load_fit_templates,
    resolve_fit_spec,
    resolve_fit_template_uuids,
)
from qpym2.storage.paths import get_data_path, observed_data_key
from qpym2.storage.points import resolve_storage_dirs
from qpym2.utils.hists import get_empty_hist
from qpym2.utils.mathy import get_mode


class H5Inputs(NamedTuple):
    """Components and paths loaded from the storage HDF5 input layout."""

    comps: pd.DataFrame
    xedges: np.ndarray
    yedges: np.ndarray
    hm: Any
    prior_width: str
    mkchain_samples: int
    input_dir: Path
    data_path: Path


def resolve_paths(cfg: Any, point: Any) -> Dict[str, Any]:
    """Resolve parameter directory, input directory, UUIDs, and data path."""
    model = cfg.model
    param_dir, input_dir = resolve_storage_dirs(cfg.paths.fit_data, model)
    template_uuids, uuid_base, uuid_co, uuid_ndbd = resolve_fit_template_uuids(
        cfg.stage, model, point
    )

    data_cuts = dict(point.resolve_cuts(model))
    data_cuts.pop("ndbd_cutoff", None)
    data_cuts = {key: str(value) for key, value in data_cuts.items() if value}
    data_key = observed_data_key(cfg.stage.version, data_cuts)
    data_path = get_data_path(
        input_dir,
        blinded=bool(point.blinded),
        data_key=data_key,
    )

    return {
        "param_dir": param_dir,
        "input_dir": input_dir,
        "template_uuids": template_uuids,
        "uuid_base": uuid_base,
        "uuid_co": uuid_co,
        "uuid_ndbd": uuid_ndbd,
        "data_key": data_key,
        "data_path": data_path,
    }


def build_components(
    cfg: Any,
    point: Any,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    seed: int = 42,
) -> H5Inputs:
    """Load components/priors from HDF5 templates instead of staged ROOT."""
    model = cfg.model
    hm = model.make_h2uv(skip_roi=point.skip_roi) if point.skip_roi is not None else model.h2uv
    paths = resolve_paths(cfg, point)

    mctable, signal_df, edges = load_fit_templates(
        input_dir=paths["input_dir"],
        jags_fpath=cfg.paths.require("jags"),
        uuid_base=paths["uuid_base"],
        uuid_co=paths["uuid_co"],
        uuid_ndbd=paths["uuid_ndbd"],
    )

    effective_prior = prior_width or model.prior_width
    sigma_scale, use_sample_std = resolve_prior_width(effective_prior)
    effective_mkchain = mkchain_samples if mkchain_samples is not None else model.mkchain_samples

    chain = read_mkchain(str(cfg.paths.require("jags")))
    if use_sample_std:
        mksamples = get_mcsyst_samples(
            chain,
            corrmat_fpath=str(cfg.paths.require("corrmat")),
            n=effective_mkchain,
            seed=seed,
            stat_only=False,
        ).T
    else:
        mksamples = get_mcsyst_samples(
            chain,
            corrmat_fpath=None,
            n=effective_mkchain,
            seed=seed,
            stat_only=True,
        ).T

    comp_cfg = make_priors(
        model.component_dicts(require=True),
        mctable,
        mksamples,
        sigma_scale=sigma_scale,
        use_sample_std=use_sample_std,
    )
    comps = m2.get_comps(mctable, signal_df, comp_cfg, smooth=hm.smooth)

    if edges is None or len(edges) != 2:
        _, xedges, yedges = get_empty_hist(hm, return_numpy=True)
    else:
        xedges, yedges = edges

    return H5Inputs(
        comps=comps,
        xedges=np.asarray(xedges),
        yedges=np.asarray(yedges),
        hm=hm,
        prior_width=str(effective_prior),
        mkchain_samples=int(effective_mkchain),
        input_dir=paths["input_dir"],
        data_path=paths["data_path"],
    )


def load_observed_data(cfg: Any, point: Any) -> np.ndarray:
    """Load observed (or blinded) events from the storage HDF5 input."""
    paths = resolve_paths(cfg, point)
    data, _, _ = read_observed_data(paths["data_path"])
    return np.asarray(data, dtype=float)


def resolve_reference_fit(
    cfg: Any,
    point: Any,
    run: Any,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
) -> Dict[str, Any]:
    """Resolve the canonical reference-fit artifact paths for one point."""
    spec = resolve_fit_spec(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=point,
        run=run,
        prior_width=prior_width,
        mkchain_samples=mkchain_samples,
    )
    return {
        "fit_prefix": Path(spec["fit_prefix"]),
        "h5_path": Path(spec["h5_path"]),
        "nc_path": Path(spec["nc_path"]),
    }


def load_reference_modes(nc_path: Union[str, Path], comps: pd.DataFrame) -> np.ndarray:
    """Load per-component posterior modes from a reference fit ``.nc`` trace."""
    import arviz as az

    trace = az.from_netcdf(str(nc_path))
    norms = comps["integral"].to_numpy(dtype=float).copy()

    for index, var in enumerate(comps.index):
        if var not in trace.posterior.data_vars:
            raise KeyError(f"Reference fit has no posterior variable {var!r}: {nc_path}")
        values = np.asarray(trace.posterior[var].values, dtype=float).ravel()
        values = values[np.isfinite(values)]
        if values.size == 0:
            raise ValueError(f"Reference posterior {var!r} is empty: {nc_path}")
        norms[index] = float(get_mode(values))

    return norms

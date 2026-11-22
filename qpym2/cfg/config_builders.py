"""Compatibility builder shims over typed ``qpym2.cfg`` objects.

New code should prefer :func:`qpym2.cfg.load` / :func:`qpym2.cfg.from_cfg`
and pass ``Layout``, ``Staging``, ``Model``, ``Point``, and ``Run`` objects.
These wrappers remain for legacy runners, notebooks, and compatibility tests.
"""

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from omegaconf import DictConfig, OmegaConf

from qpym2.cfg.hydra_adapter import resolve_data_path
from qpym2.cfg.layout import Layout
from qpym2.cfg.model import (
    PRIOR_WIDTH_MODES,
    Model,
    _extract_cut_mapping,
    merge_model_defaults,
    resolve_model_key,
    resolve_prior_width,
)
from qpym2.cfg.point import Point
from qpym2.cfg.staging import Staging, _get_qroot, _source_extra_cuts

_get_model_key = resolve_model_key

__all__ = [
    "PRIOR_WIDTH_MODES",
    "resolve_prior_width",
    "_get_model_key",
    "get_staging_treename",
    "get_staging_version",
    "get_staged_filenames",
    "build_staging_config",
    "validate_staging_coverage",
    "build_mc_config",
    "build_ndbd_config",
    "build_data_config",
    "get_jags_path",
    "get_data_names",
    "get_staging_dir",
    "get_bkg_mc_dir",
    "get_ndbd_mc_dir",
    "build_input_config",
    "get_model_cut_dicts",
    "resolve_point_cuts",
    "build_write_config",
    "get_h2uv_model",
    "get_comp_cfg",
    "get_input_fname",
    "get_corrmat_path",
    "get_results_raw_path",
    "get_fit_dir",
    "get_data_dir",
    "get_plots_dir",
    "get_syst_dir",
    "get_toy_results_dir",
    "get_artifact_store_dir",
    "get_fit_data_dir",
    "get_model_storage_coords",
]


def get_staging_treename(cfg: DictConfig, default: str = "uvtree") -> str:
    """Return the staged ROOT output tree name from configuration."""
    qroot = _get_qroot(cfg)
    if qroot is None:
        return default
    name = getattr(qroot, "output_tree_name", None)
    return str(name) if name else default


def get_staging_version(cfg: DictConfig, default: str = "v1") -> str:
    """Return the staging contract version string from configuration."""
    staging_sec = getattr(cfg, "staging", None)
    version = getattr(staging_sec, "version", None) if staging_sec is not None else None
    return str(version) if version is not None else default


def get_staged_filenames(cfg: DictConfig) -> Dict[str, str]:
    """Resolve staged ROOT filenames for signal and observed data."""
    return Staging.from_cfg(cfg).files.as_dict()


def build_staging_config(cfg: DictConfig, model_key: Optional[str] = None) -> Dict[str, Any]:
    """Build staging output configuration dict from Hydra config."""
    return Staging.from_cfg(cfg, require_contract=True).to_legacy_dict()


def validate_staging_coverage(
    cfg: DictConfig,
    model_key: str,
    additional_margin: float = 0.0,
) -> Dict[str, Any]:
    """Check that staging retains the model's padded threshold region."""
    stage = Staging.from_cfg(cfg, require_contract=True)
    model = Model.from_cfg(cfg, model_key=model_key)
    return stage.check(model, additional_margin=additional_margin)


def _legacy_source_dict(cfg: DictConfig, inpath: str, role: str) -> Dict[str, Any]:
    qroot = _get_qroot(cfg)
    return {
        "inpath": inpath,
        "treename": qroot.tree_name,
        "evar": qroot.energy_var,
        "esum_var": qroot.esum_var,
        "ch1": qroot.channel_vars[0],
        "ch2": qroot.channel_vars[1],
        "ds": getattr(qroot, "dataset_var", "Dataset"),
        "t": getattr(qroot, "time_var", "Time"),
        "extra_cuts": _source_extra_cuts(cfg, role),
    }


def build_mc_config(cfg: DictConfig) -> Dict[str, Any]:
    """Build background MC configuration dict from Hydra config."""
    layout = Layout.from_cfg(cfg)
    return _legacy_source_dict(cfg, str(layout.bkg_mc), "bkg_mc")


def build_ndbd_config(cfg: DictConfig, model_key: Optional[str] = None) -> Dict[str, Any]:
    """Build NDBD (0vbb signal) configuration dict from Hydra config."""
    layout = Layout.from_cfg(cfg)
    ndbd = cfg.staging.sources.ndbd_mc
    out = _legacy_source_dict(cfg, str(layout.ndbd_mc), "ndbd_mc")
    out["fname"] = ndbd.pattern
    out["out_fname"] = ndbd.out_fname
    return out


def build_data_config(
    cfg: DictConfig,
    blinded: bool = False,
    model_key: Optional[str] = None,
) -> Dict[str, Any]:
    """Build experimental data configuration dict from Hydra config."""
    layout = Layout.from_cfg(cfg)
    s_data = cfg.staging.sources.data
    out = _legacy_source_dict(cfg, str(layout.bm_dir), "data")
    out["fname"] = cfg.infrastructure.data_files.reduced_data
    out["out_fname"] = s_data.out_blinded_fname if blinded else s_data.out_fname
    return out


def get_jags_path(cfg: DictConfig) -> Optional[str]:
    """Extract JAGS HDF5 file path from Hydra config."""
    jags = Layout.from_cfg(cfg).jags
    return str(jags) if jags is not None else None


def get_data_names(cfg: DictConfig) -> Tuple[str, str]:
    """Get data naming conventions from Hydra config."""
    naming = cfg.infrastructure.naming_conventions
    return (naming.data_name, naming.data_blinded_name)


def get_staging_dir(cfg: DictConfig) -> str:
    """Extract staging directory path from Hydra config."""
    return str(Layout.from_cfg(cfg).staging)


def get_bkg_mc_dir(cfg: DictConfig) -> str:
    """Extract background MC directory from Hydra config."""
    return str(Layout.from_cfg(cfg).bkg_mc)


def get_ndbd_mc_dir(cfg: DictConfig) -> str:
    """Extract NDBD MC directory from Hydra config."""
    return str(Layout.from_cfg(cfg).ndbd_mc)


def build_input_config(cfg: DictConfig, model_key: Optional[str] = "default") -> Dict[str, Any]:
    """Build fit input creation configuration dict from Hydra config."""
    layout = Layout.from_cfg(cfg)
    stage = Staging.from_cfg(cfg, paths=layout)
    resolved_key = resolve_model_key(cfg, model_key)
    raw_model = cfg.models[resolved_key]
    model = merge_model_defaults(cfg, raw_model)
    naming = cfg.infrastructure.naming_conventions
    return {
        "outpath": str(layout.staging),
        "treename": stage.tree,
        "data_fname": f"{naming.data_name}.root",
        "roi": OmegaConf.to_container(model.roi, resolve=True),
        "binning": OmegaConf.to_container(model.binning, resolve=True),
        "data_blinded_name": naming.data_blinded_name,
    }


def get_model_cut_dicts(
    cfg: DictConfig,
) -> Tuple[Optional[Dict[str, str]], Optional[Dict[str, str]]]:
    """Extract model cut mappings from the composed configuration."""
    cuts = getattr(cfg, "cuts", None)
    if cuts is None:
        return None, None
    co_cuts = _extract_cut_mapping(cuts, "co_cuts") or None
    ndbd_cuts = _extract_cut_mapping(cuts, "ndbd_cutoff") or None
    return co_cuts, ndbd_cuts


def resolve_point_cuts(
    cfg: DictConfig,
    co_cut: Optional[str] = None,
    ndbd_cutoff: Optional[str] = None,
) -> Dict[str, Optional[str]]:
    """Resolve the cut dictionary that defines a parameter point."""
    co_cuts_dict, ndbd_cuts_dict = get_model_cut_dicts(cfg)
    pt = Point(co_cut=co_cut, ndbd_cutoff=ndbd_cutoff)
    dummy = Model(
        key="_cuts",
        name="_cuts",
        roi=(0.0, 1.0),
        threshold=0.0,
        bin_size=1.0,
        co_cuts=co_cuts_dict or {},
        ndbd_cutoffs=ndbd_cuts_dict or {},
    )
    return dict(pt.resolve_cuts(dummy))


def build_write_config(cfg: DictConfig, model_key: Optional[str] = None) -> Dict[str, Any]:
    """Build fit output write configuration dict from Hydra config."""
    return {
        "outdir": str(Layout.from_cfg(cfg).fit),
        "overwrite": True,
    }


def get_h2uv_model(
    cfg: DictConfig,
    model_key: Optional[str] = "default",
    smooth: Optional[Any] = None,
    skip_roi: Optional[Any] = None,
):
    """Build a TempConfig histogram model from Hydra config."""
    return Model.from_cfg(cfg, model_key=model_key).make_h2uv(
        smooth=smooth,
        skip_roi=skip_roi,
    )


def get_comp_cfg(cfg: DictConfig, model_key: Optional[str] = "default") -> List[Dict[str, str]]:
    """Read background component grouping configuration from Hydra config."""
    return Model.from_cfg(cfg, model_key=model_key).component_dicts(require=True)


def get_input_fname(cfg: DictConfig, fitdir: str, skip_roi: bool) -> str:
    """Build the fit input HDF5 path from config naming conventions."""
    naming = cfg.infrastructure.naming_conventions
    base = (
        naming.get("input_noroi_name", "input_noroi")
        if skip_roi
        else naming.get("input_name", "input")
    )
    return f"{fitdir}/{base}.h5"


def get_corrmat_path(cfg: DictConfig) -> Optional[str]:
    """Extract background systematic correlation matrix path from Hydra config."""
    val = Layout.from_cfg(cfg).corrmat
    return str(val) if val is not None else None


def get_results_raw_path(cfg: DictConfig) -> Optional[str]:
    """Extract raw background model results HDF5 path (ResultsRaw.h5) from Hydra config."""
    val = Layout.from_cfg(cfg).results_raw
    return str(val) if val is not None else None


def get_fit_dir(cfg: DictConfig) -> str:
    """Extract fit directory from Hydra config."""
    return str(Layout.from_cfg(cfg).fit)


def get_data_dir(cfg: DictConfig) -> Optional[str]:
    """Return the base results data_dir, or None if not set."""
    val = Layout.from_cfg(cfg).data_dir
    return str(val) if val is not None else None


def get_plots_dir(cfg: DictConfig) -> str:
    """Return plots directory."""
    return str(Layout.from_cfg(cfg).plots)


def get_syst_dir(cfg: DictConfig) -> str:
    """Return systematic results directory."""
    layout = Layout.from_cfg(cfg)
    if layout.syst is not None:
        return str(layout.syst)
    raise ValueError(
        "No systematic results directory configured. "
        "Set data_dir or systematic_dir in output_paths."
    )


def get_toy_results_dir(cfg: DictConfig) -> str:
    """Return toy results directory."""
    layout = Layout.from_cfg(cfg)
    if layout.toys is not None:
        return str(layout.toys)
    raise ValueError(
        "No toy results directory configured. "
        "Set data_dir or toy_results_dir in output_paths."
    )


def get_artifact_store_dir(cfg: DictConfig) -> str:
    """Extract artifact store directory path from Hydra config."""
    val = Layout.from_cfg(cfg).artifacts
    if val is not None:
        return str(val)
    return str(resolve_data_path(cfg, "artifact_store"))


def get_fit_data_dir(cfg: DictConfig) -> Path:
    """Return fit_data directory path from Hydra config."""
    return Layout.from_cfg(cfg).fit_data


def get_model_storage_coords(
    cfg: DictConfig,
    model_key: Optional[str] = "default",
) -> Dict[str, Any]:
    """Extract model storage coordinates (ROI, threshold, coord, bin_size) from config."""
    return dict(Model.from_cfg(cfg, model_key=model_key).coords)

"""QPyM2 Configuration System (v0.6).

Provides typed configuration objects (:class:`Config`, :class:`Layout`,
:class:`Staging`, :class:`Model`, :class:`Point`, :class:`Run`) composed once at
entry points via :func:`load` or :func:`from_cfg`, alongside compatibility
shims for legacy callers.
"""

from .config_builders import (
    build_data_config,
    build_input_config,
    build_mc_config,
    build_ndbd_config,
    build_staging_config,
    build_write_config,
    get_artifact_store_dir,
    get_bkg_mc_dir,
    get_comp_cfg,
    get_corrmat_path,
    get_data_dir,
    get_data_names,
    get_fit_data_dir,
    get_fit_dir,
    get_h2uv_model,
    get_input_fname,
    get_jags_path,
    get_model_cut_dicts,
    get_model_storage_coords,
    get_ndbd_mc_dir,
    get_plots_dir,
    get_staged_filenames,
    get_staging_dir,
    get_staging_treename,
    get_staging_version,
    get_syst_dir,
    get_toy_results_dir,
    resolve_point_cuts,
    validate_staging_coverage,
)
from .hydra_adapter import HydraConfigManager, get_config
from .layout import (
    Layout,
    get_cuore_data_root,
    get_data_root,
    get_repo_root,
    resolve_data_path,
    resolve_path,
    resolve_repo_path,
)
from .load import Config, compose_raw, from_cfg, load, resolve_config_dir
from .model import PRIOR_WIDTH_MODES, Model, resolve_model_key, resolve_prior_width
from .model_utils import build_model_grid
from .point import Point
from .run import Batch, Run
from .staging import QRootSchema, StagedFiles, Staging, StagingROI
from .toy_config import load_toy_config

__version__ = "0.6.1"
__all__ = [
    "Batch",
    "Config",
    "Layout",
    "Model",
    "Point",
    "QRootSchema",
    "Run",
    "StagedFiles",
    "Staging",
    "StagingROI",
    "compose_raw",
    "from_cfg",
    "load",
    "resolve_config_dir",
    "resolve_model_key",
    "HydraConfigManager",
    "get_config",
    "resolve_data_path",
    "resolve_path",
    "resolve_repo_path",
    "get_data_root",
    "get_cuore_data_root",
    "get_repo_root",
    "PRIOR_WIDTH_MODES",
    "build_staging_config",
    "validate_staging_coverage",
    "build_input_config",
    "build_mc_config",
    "build_ndbd_config",
    "build_data_config",
    "build_write_config",
    "get_model_cut_dicts",
    "resolve_point_cuts",
    "resolve_prior_width",
    "get_comp_cfg",
    "get_h2uv_model",
    "get_jags_path",
    "get_data_names",
    "get_staging_dir",
    "get_staging_treename",
    "get_staging_version",
    "get_staged_filenames",
    "get_bkg_mc_dir",
    "get_ndbd_mc_dir",
    "get_fit_dir",
    "get_data_dir",
    "get_plots_dir",
    "get_syst_dir",
    "get_toy_results_dir",
    "get_artifact_store_dir",
    "get_fit_data_dir",
    "get_model_storage_coords",
    "get_input_fname",
    "get_corrmat_path",
    "load_toy_config",
    "build_model_grid",
]

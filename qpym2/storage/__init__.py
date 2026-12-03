"""
Storage backend module for qpym2.

Implements the path and deterministic hashing storage architecture described in
docs/ai/reviews/2026-10-29-data-storage-review.md.
"""

import importlib
from typing import Any, Dict, List

_EXPORTS: Dict[str, str] = {
    # Schema
    "normalize_float": "schema",
    "normalize_cut_string": "schema",
    "normalize_mcmc_dict": "schema",
    "build_template_hash_dict": "schema",
    "build_fit_hash_dict": "schema",
    # Hasher
    "canonical_json": "hasher",
    "hash_dict": "hasher",
    "compute_input_uuid": "hasher",
    "compute_output_uuid": "hasher",
    # Paths
    "format_roi_dir": "paths",
    "format_thr_dir": "paths",
    "format_coord_bin_dir": "paths",
    "get_parameter_dir": "paths",
    "get_input_dir": "paths",
    "get_output_dir": "paths",
    "get_template_path": "paths",
    "get_data_path": "paths",
    "get_fit_prefix": "paths",
    "get_fit_path": "paths",
    "observed_data_key": "paths",
    "fit_artifact_paths": "paths",
    "atomic_temp_path": "paths",
    "get_study_dir": "paths",
    "get_study_paths": "paths",
    # Metadata
    "write_hdf5_metadata": "metadata",
    "read_hdf5_metadata": "metadata",
    "write_metadata_attrs": "metadata",
    "read_metadata_attrs": "metadata",
    # Backend
    "write_template": "backend",
    "read_template": "backend",
    "write_observed_data": "backend",
    "read_observed_data": "backend",
    "write_fit": "backend",
    "read_fit": "backend",
    "read_fit_edges": "backend",
    "template_exists": "backend",
    "data_exists": "backend",
    "fit_exists": "backend",
    # Study
    "init_study_db": "study",
    "record_study_point": "study",
    "record_study_points": "study",
    "write_study_manifest": "study",
    "read_study_manifest": "study",
    "collect_study_results": "study",
    # Points
    "ParameterUUIDs": "points",
    "is_co_source": "points",
    "resolve_storage_dirs": "points",
    "shift_transforms": "points",
    "template_params": "points",
    "parameter_uuid": "points",
    "resolve_parameter_uuids": "points",
    # Inputs
    "SourceSpec": "inputs",
    "InputContext": "inputs",
    "build_shift_defs": "inputs",
    "build_cut_filters": "inputs",
    "generate_source_template": "inputs",
    "generate_observed_data": "inputs",
    "build_source_specs": "inputs",
    "create_storage_inputs_for_point": "inputs",
    # Fits
    "resolve_fit_template_uuids": "fits",
    "resolve_fit_spec": "fits",
    "load_fit_templates": "fits",
    "assemble_fit_components": "fits",
    "build_fit_hash": "fits",
    "is_fit_cache_valid": "fits",
    "setup_storage_fit": "fits",
    "execute_storage_fit": "fits",
}

__all__ = list(_EXPORTS)


def __getattr__(name: str) -> Any:
    submod_name = _EXPORTS.get(name)
    if submod_name is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module = importlib.import_module(f"{__name__}.{submod_name}")
    value = getattr(module, name)
    globals()[name] = value
    return value


def __dir__() -> List[str]:
    return sorted(set(globals()) | set(__all__))

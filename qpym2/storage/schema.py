"""
Schema definitions and parameter normalization for qpym2 storage hashing.

Defines standardized, versioned dictionary structures for:
- Template inputs (<component_name>_<input_UUID>.h5)
- Fit outputs (fit_<output_UUID>.h5 / fit_<output_UUID>.nc)
"""

from typing import Dict, Any, Optional, Union


def normalize_float(val: Optional[Union[float, int]], precision: int = 6) -> Optional[float]:
    """Round float to fixed precision to avoid IEEE-754 string serialization discrepancies."""
    if val is None:
        return None
    return round(float(val), precision)


def normalize_cut_string(cut: Optional[str]) -> Optional[str]:
    """Normalize a cut expression by stripping whitespace and standardizing boolean tokens."""
    if cut is None:
        return None
    c = str(cut).strip()
    if not c or c.lower() == 'true':
        return None
    tokens = [part.strip() for part in c.split('&&') if part.strip() and part.strip().lower() != 'true']
    if not tokens:
        return None
    return ' && '.join(tokens)


def _normalize_mapping(
    mapping: Optional[Dict[str, Any]],
    *,
    normalize_numbers: bool = False,
    recurse_sequences: bool = False,
) -> Optional[Dict[str, Any]]:
    """Sort dictionary keys and optionally round numeric entries to fixed precision.

    Note: ``bool`` is preserved as ``int`` subclass when ``normalize_numbers=True``
    to keep v1 ``<output_UUID>`` compatibility with existing on-disk archives.
    """
    if not mapping:
        return None
    normalized: Dict[str, Any] = {}
    for k, v in sorted(mapping.items()):
        if recurse_sequences and isinstance(v, (list, tuple)):
            normalized[k] = [
                normalize_float(x) if (normalize_numbers and isinstance(x, (int, float))) else x
                for x in v
            ]
        elif normalize_numbers and isinstance(v, (int, float)):
            normalized[k] = normalize_float(v)
        else:
            normalized[k] = v
    return normalized


def build_template_hash_dict(
    component: Optional[str] = None,
    staging_id: str = "v1",
    cuts: Optional[Dict[str, Optional[str]]] = None,
    transforms: Optional[Dict[str, Any]] = None,
    grouping: Optional[Dict[str, Any]] = None,
    norm: Optional[str] = None,
    schema_version: int = 1,
) -> Dict[str, Any]:
    """
    Construct canonical dictionary representing template parameter variations.

    The component name is excluded from the hash payload so that all sources
    sharing identical staging, cuts, and coordinate transforms produce the
    exact same parameter-set <input_UUID>.

    Args:
        component: Optional component name (ignored for hashing; retained for backward compatibility).
        staging_id: Identifier or contract version of the staging dataset.
        cuts: Dictionary of cuts affecting this variation (e.g. {'common': 'v>150', 'specific': None}).
        transforms: Dictionary of coordinate/energy transforms (e.g. {'shift_type': 'ushiftp', 'shift_val': 0.8}).
        grouping: Grouping rules (e.g. {'filter_regex': '60Co'}).
        norm: JAGS norm mode used for component weighting ('mode', 'mean', etc.).
        schema_version: Schema version for forward/backward compatibility.

    Returns:
        Canonical parameter dictionary ready for deterministic hashing.
    """
    normalized_cuts: Dict[str, Optional[str]] = (
        {k: normalize_cut_string(v) for k, v in sorted(cuts.items())} if cuts else {}
    )

    return {
        'schema_version': int(schema_version),
        'staging_id': str(staging_id),
        'cuts': normalized_cuts,
        'transforms': _normalize_mapping(transforms, normalize_numbers=True),
        'grouping': _normalize_mapping(grouping),
        'norm': str(norm) if norm is not None else None,
    }


def normalize_mcmc_dict(mcmc: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """Normalize MCMC sampling parameters for execution metadata."""
    return _normalize_mapping(mcmc)


def build_fit_hash_dict(
    model_name: str,
    data_source: str,
    templates: Dict[str, str],
    smoothing: Optional[Dict[str, Any]] = None,
    priors: Optional[Dict[str, Any]] = None,
    roi_settings: Optional[Dict[str, Any]] = None,
    mcmc: Optional[Dict[str, Any]] = None,
    study_context: Optional[Dict[str, Any]] = None,
    schema_version: int = 1,
) -> Dict[str, Any]:
    """
    Construct canonical dictionary representing the mathematical fit problem.

    Sampler parameters (mcmc) are execution details and are intentionally
    excluded from the returned hash dictionary so that changing draws, chains,
    or tuning steps does not invalidate the core fit problem UUID.

    Args:
        model_name: Fit formulation ('m2', 'm2_binned', etc.).
        data_source: Observed data source ('data', 'data_blinded').
        templates: Mapping of component names to their input UUIDs: {'co60': 'a3f8...', ...}.
        smoothing: Smoothing configuration (enabled, method, kernel).
        priors: Prior parameters (sigma_scale, use_sample_std, sample_mkchain).
        roi_settings: Likelihood / ROI exclusion settings (e.g. {'skip_roi': [2515, 2540]}).
        mcmc: Ignored for hashing; retained for backward compatibility.
        study_context: Optional study-specific settings (e.g. {'injected_n': 10, 'seed': 47}).
        schema_version: Schema version.

    Returns:
        Canonical parameter dictionary representing the mathematical target,
        ready for deterministic hashing.
    """
    sorted_templates = {k: str(templates[k]) for k in sorted(templates.keys())}

    return {
        'schema_version': int(schema_version),
        'model_name': str(model_name),
        'data_source': str(data_source),
        'templates': sorted_templates,
        'smoothing': _normalize_mapping(smoothing),
        'priors': _normalize_mapping(priors, normalize_numbers=True),
        'roi_settings': _normalize_mapping(roi_settings, normalize_numbers=True, recurse_sequences=True),
        'study_context': _normalize_mapping(study_context, normalize_numbers=True),
    }

"""Systematics configuration for QPyM2.

Provides LSS systematic sample definitions and path retrieval
for systematic analysis outputs.
"""

from pathlib import Path

from qpym2.cfg.layout import Layout, resolve_data_path

# ---------------------------------------------------------------------------
# Default LSS parameters (fallback when not present in Hydra config)
# ---------------------------------------------------------------------------

DEFAULT_LSS_DATASETS = range(3601, 3616, 1)

DEFAULT_LSS_SYST_SAMPLES = {
    "sscale_1r": {"type": "sscl", "spt": 1},
    "dqres_1r": {"type": "dq", "ptn": "1r"},
    "dqres_1l": {"type": "dq", "ptn": "1l"},
}

# LSS file patterns (used with lss_data_path)
# {ds} is replaced with dataset number, {lss_data_path} with the base path
DEFAULT_LSS_SCALING_PATTERN = "residual_and_width_vs_energy_ds{ds}.root"
DEFAULT_LSS_PEAKSHAPE_PATTERN = "PeakShape_ds*.root"


# ---------------------------------------------------------------------------
# Path helpers
# ---------------------------------------------------------------------------


def get_systematic_dir(cfg):
    """Get systematic output directory from config or ``Layout``."""
    if isinstance(cfg, Layout):
        if cfg.syst is not None:
            return str(cfg.syst)
        raise ValueError(
            "No systematic results directory configured. "
            "Set data_dir or systematic_dir in output_paths."
        )
    from qpym2.cfg.config_builders import get_syst_dir

    return get_syst_dir(cfg)


def get_lss_data_path(cfg):
    """Get LSS data path from a ``Layout`` or Hydra ``DictConfig``."""
    if isinstance(cfg, Layout):
        return str(cfg.require("lss_data"))

    path = None
    try:
        path = cfg.infrastructure.data_files.lss_data_path
    except Exception:
        pass

    if not path:
        try:
            path = cfg.syst.lss_data_path
        except Exception:
            pass

    if not path:
        raise ValueError(
            "LSS data path is not configured. Please configure "
            "infrastructure.data_files.lss_data_path in your environment YAML "
            "or syst.lss_data_path in your study config."
        )

    p = Path(str(path)).expanduser()
    if p.is_absolute():
        return str(p)
    resolved = resolve_data_path(cfg, path)
    return str(resolved) if resolved else str(path)


def get_lss_file_patterns(cfg):
    """Get LSS file patterns from config (or defaults for ``None`` / ``Layout``)."""
    if cfg is None or isinstance(cfg, Layout):
        return DEFAULT_LSS_SCALING_PATTERN, DEFAULT_LSS_PEAKSHAPE_PATTERN
    try:
        patterns = cfg.infrastructure.data_files.lss_file_patterns
        scaling = getattr(patterns, "scaling", DEFAULT_LSS_SCALING_PATTERN)
        peakshape = getattr(patterns, "peakshape", DEFAULT_LSS_PEAKSHAPE_PATTERN)
        return scaling, peakshape
    except AttributeError:
        return DEFAULT_LSS_SCALING_PATTERN, DEFAULT_LSS_PEAKSHAPE_PATTERN


def build_lss_file_paths(lss_data_path, datasets, cfg=None):
    """Build LSS file paths from base path and datasets."""
    import os

    if not lss_data_path:
        raise ValueError(
            f"lss_data_path must be a valid directory path, got {lss_data_path!r}."
        )

    if cfg is not None:
        scaling_pat, peakshape_pat = get_lss_file_patterns(cfg)
    else:
        scaling_pat = DEFAULT_LSS_SCALING_PATTERN
        peakshape_pat = DEFAULT_LSS_PEAKSHAPE_PATTERN

    scaling_fnames = [os.path.join(str(lss_data_path), scaling_pat.format(ds=ds)) for ds in datasets]
    peakshape_glob = os.path.join(str(lss_data_path), peakshape_pat)

    return scaling_fnames, peakshape_glob

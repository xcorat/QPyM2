"""Physics model specification and prior-mode utilities for QPyM2."""

from dataclasses import dataclass, field
from functools import cached_property
import math
from typing import Any, Dict, List, Optional, Tuple

from omegaconf import DictConfig, OmegaConf


PRIOR_WIDTH_MODES: Dict[str, Tuple[float, bool]] = {
    "5sig": (5.0, False),
    "10sig": (10.0, False),
    "syst": (1.0, True),
    "2syst": (2.0, True),
}


def resolve_prior_width(prior_width: str) -> Tuple[float, bool]:
    """Map a prior-width mode name to ``(sigma_scale, use_sample_std)``."""
    if prior_width not in PRIOR_WIDTH_MODES:
        raise ValueError(
            f"Unsupported prior_width {prior_width!r}. "
            f"Expected one of {sorted(PRIOR_WIDTH_MODES)}."
        )
    return PRIOR_WIDTH_MODES[prior_width]


def resolve_model_key(cfg: DictConfig, model_key: Optional[str] = "default") -> str:
    """Resolve model key, supporting ``'default'`` via ``defaults.model_key`` or ``default_model``."""
    if "models" not in cfg or not cfg.models:
        raise ValueError("No models defined in configuration.")

    if model_key in (None, "default"):
        defaults_sec = getattr(cfg, "defaults", None)
        default_from_cfg = getattr(defaults_sec, "model_key", None) if defaults_sec else None
        if default_from_cfg and default_from_cfg in cfg.models:
            return str(default_from_cfg)

        default_model = getattr(cfg, "default_model", None)
        if not default_model and hasattr(cfg, "models"):
            default_model = getattr(cfg.models, "default_model", None)
        if default_model and default_model in cfg.models:
            return str(default_model)

        if "default" in cfg.models:
            target = cfg.models["default"]
            if isinstance(target, str) and target in cfg.models:
                return target
            return "default"

        raise ValueError(
            "model_key 'default' cannot be resolved: no 'default' model, 'default_model', "
            f"or 'defaults.model_key' defined in configuration. Available models: {list(cfg.models.keys())}"
        )

    if model_key not in cfg.models:
        raise KeyError(
            f"model_key '{model_key}' not found in cfg.models. "
            f"Available models: {list(cfg.models.keys())}"
        )
    return str(model_key)


def _normalize_smoothing(model_cfg: Any) -> Any:
    if hasattr(model_cfg, "smoothing"):
        m_smoothing = model_cfg.smoothing
        if isinstance(m_smoothing, bool):
            return (1, "k5b") if m_smoothing else False
        enabled = getattr(m_smoothing, "enabled", True)
        if enabled:
            kernel = getattr(m_smoothing, "kernel", "k5b")
            iterations = getattr(m_smoothing, "iterations", 1)
            return (iterations, kernel)
        return False
    if hasattr(model_cfg, "smooth"):
        val = model_cfg.smooth
        if OmegaConf.is_config(val):
            val = OmegaConf.to_container(val, resolve=True)
        return tuple(val) if isinstance(val, list) else val
    return (1, "k5b")


def _extract_components(cfg: DictConfig, model_cfg: Any) -> Tuple[Dict[str, Any], ...]:
    raw_comps = None
    if getattr(model_cfg, "components", None):
        raw_comps = model_cfg.components
    elif getattr(cfg, "components", None):
        raw_comps = cfg.components
    elif getattr(getattr(cfg, "analysis", None), "components", None):
        raw_comps = cfg.analysis.components

    if not raw_comps:
        return ()

    result = []
    for comp in raw_comps:
        cdict = OmegaConf.to_container(comp, resolve=True) if OmegaConf.is_config(comp) else dict(comp)
        result.append(dict(cdict))
    return tuple(result)


def _extract_cut_mapping(cuts_cfg: Any, attr: str) -> Dict[str, str]:
    if cuts_cfg is None:
        return {}
    raw = getattr(cuts_cfg, attr, None)
    if raw is None:
        return {}
    container = OmegaConf.to_container(raw, resolve=True) if OmegaConf.is_config(raw) else dict(raw)
    return {str(k): str(v) for k, v in container.items()}


def merge_model_defaults(cfg: Any, raw_model: Any) -> Any:
    """Merge optional ``cfg.model_defaults`` with a model block without struct-lock collisions."""
    defaults = getattr(cfg, "model_defaults", None)
    if defaults is None:
        return raw_model
    base_data = OmegaConf.to_container(defaults, resolve=True) if OmegaConf.is_config(defaults) else dict(defaults)
    override_data = (
        OmegaConf.to_container(raw_model, resolve=True)
        if OmegaConf.is_config(raw_model)
        else dict(raw_model)
    )
    return OmegaConf.merge(OmegaConf.create(base_data), OmegaConf.create(override_data))


@dataclass(frozen=True)
class Model:
    """Resolved physics/likelihood model specification (ROI, binning, components, priors)."""

    key: str
    name: str
    roi: Tuple[float, float]
    threshold: float
    bin_size: float
    coord: str = "h2uv"
    smooth: Any = (1, "k5b")
    prior_width: str = "5sig"
    mkchain_samples: int = 100
    components: Tuple[Dict[str, Any], ...] = ()
    co_cuts: Dict[str, str] = field(default_factory=dict)
    ndbd_cutoffs: Dict[str, str] = field(default_factory=dict)
    roi_cuts: Optional[str] = None

    def make_h2uv(self, *, smooth: Any = None, skip_roi: Any = None):
        """Build a ``TempConfig`` histogram model with optional overrides."""
        from qpym2.utils import TempConfig
        from qpym2.utils.hists import HistType

        s2 = math.sqrt(2)
        esum_min, esum_max = self.roi
        eff_smooth = self.smooth if smooth is None else (
            tuple(smooth) if isinstance(smooth, list) else smooth
        )
        return TempConfig(
            esum_min=esum_min,
            esum_max=esum_max,
            threshold=self.threshold,
            bin_size=float(self.bin_size),
            binsize=float(self.bin_size) / s2,
            umin=esum_min / s2,
            umax=esum_max / s2,
            vmin=0,
            vmax=(esum_max - 2 * self.threshold) / s2,
            smooth=eff_smooth,
            skip_roi=skip_roi,
            hist_type=HistType.h2uv,
            name=self.name,
        )

    @cached_property
    def h2uv(self):
        """Lazily constructed default ``TempConfig`` histogram model."""
        return self.make_h2uv()

    @cached_property
    def coords(self) -> Dict[str, Any]:
        """Storage directory coordinate dictionary."""
        return {
            "roi": self.roi,
            "threshold": self.threshold,
            "coord": self.coord,
            "bin_size": self.bin_size,
        }

    def component_dicts(self, *, require: bool = True) -> List[Dict[str, Any]]:
        """Return fresh shallow copies of component definitions safe for in-place mutation."""
        if require and not self.components:
            raise ValueError(
                f"No components configured for model '{self.key}' or in analysis config."
            )
        return [dict(c) for c in self.components]

    def cut_dicts(self) -> Tuple[Optional[Dict[str, str]], Optional[Dict[str, str]]]:
        """Return ``(co_cuts, ndbd_cutoffs)`` dicts (or ``None`` when unconfigured)."""
        return (dict(self.co_cuts) or None, dict(self.ndbd_cutoffs) or None)

    @classmethod
    def from_cfg(cls, cfg: DictConfig, model_key: Optional[str] = "default") -> "Model":
        """Construct a ``Model`` from a composed Hydra ``DictConfig``."""
        resolved_key = resolve_model_key(cfg, model_key)
        raw_model = cfg.models[resolved_key]
        model_cfg = merge_model_defaults(cfg, raw_model)

        if "u_range" in model_cfg.binning or "v_range" in model_cfg.binning:
            raise ValueError(
                f"Model '{resolved_key}' uses deprecated binning.u_range/v_range. "
                "Active h2uv configs derive rotated-axis ranges from roi/esum and threshold. "
                "Please remove u_range/v_range and keep only binning.bin_size (defined in e1/e2 space)."
            )

        esum_min = float(model_cfg.roi.esum_min)
        esum_max = float(model_cfg.roi.esum_max)
        threshold = float(model_cfg.roi.threshold)
        bin_size = float(model_cfg.binning.bin_size)
        coord = str(getattr(model_cfg, "coord", None) or getattr(model_cfg, "coord_type", None) or "h2uv")
        name = str(getattr(model_cfg, "name", None) or f"hmu_{resolved_key}")

        smooth = _normalize_smoothing(model_cfg)
        prior_width = str(getattr(model_cfg, "prior_width", None) or "5sig")
        resolve_prior_width(prior_width)
        raw_samples = getattr(model_cfg, "mkchain_samples", None)
        mkchain_samples = int(raw_samples) if raw_samples is not None else 100

        components = _extract_components(cfg, model_cfg)
        cuts_cfg = getattr(cfg, "cuts", None)
        co_cuts = _extract_cut_mapping(cuts_cfg, "co_cuts")
        ndbd_cutoffs = _extract_cut_mapping(cuts_cfg, "ndbd_cutoff")

        m_cuts = getattr(model_cfg, "cuts", None)
        roi_cuts = getattr(m_cuts, "roi_cuts", None) if m_cuts is not None else None

        return cls(
            key=resolved_key,
            name=name,
            roi=(esum_min, esum_max),
            threshold=threshold,
            bin_size=bin_size,
            coord=coord,
            smooth=smooth,
            prior_width=prior_width,
            mkchain_samples=mkchain_samples,
            components=components,
            co_cuts=co_cuts,
            ndbd_cutoffs=ndbd_cutoffs,
            roi_cuts=str(roi_cuts) if roi_cuts else None,
        )

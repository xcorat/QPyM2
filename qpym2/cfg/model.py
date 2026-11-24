"""Physics model specification and prior-mode utilities for QPyM2."""

from dataclasses import dataclass, field
from functools import cached_property
import math
from typing import Any, Dict, List, Mapping, Optional, Tuple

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


def _normalize_smoothing(spec: Mapping[str, Any]) -> Any:
    if "smoothing" in spec:
        m_smoothing = spec["smoothing"]
        if isinstance(m_smoothing, bool):
            return (1, "k5b") if m_smoothing else False
        if not isinstance(m_smoothing, Mapping):
            return m_smoothing
        if m_smoothing.get("enabled", True):
            return (
                int(m_smoothing.get("iterations", 1)),
                str(m_smoothing.get("kernel", "k5b")),
            )
        return False
    if "smooth" in spec:
        val = spec["smooth"]
        return tuple(val) if isinstance(val, list) else val
    return (1, "k5b")


def _components_from(cfg: DictConfig, spec: Mapping[str, Any]) -> Tuple[Dict[str, Any], ...]:
    raw_comps = spec.get("components")
    if not raw_comps:
        raw_comps = getattr(cfg, "components", None) or getattr(
            getattr(cfg, "analysis", None), "components", None
        )

    if not raw_comps:
        return ()

    result = []
    for comp in raw_comps:
        cdict = OmegaConf.to_container(comp, resolve=True) if OmegaConf.is_config(comp) else dict(comp)
        result.append(dict(cdict))
    return tuple(result)


def build_model_specs(cfg: DictConfig) -> Dict[str, Dict[str, Any]]:
    """Resolve every configured model into a plain dict without validating it.

    Shared ``model_defaults`` and the fallback component grouping are applied
    here, so :meth:`Model.from_spec` only needs the resolved container.
    """
    models = getattr(cfg, "models", None)
    if not models:
        raise ValueError("No models defined in configuration.")

    specs: Dict[str, Dict[str, Any]] = {}
    for key in models.keys():
        raw_model = models[key]
        if isinstance(raw_model, str):
            continue
        merged = merge_model_defaults(cfg, raw_model)
        spec = (
            OmegaConf.to_container(merged, resolve=True)
            if OmegaConf.is_config(merged)
            else dict(merged)
        )
        spec = dict(spec)
        components = _components_from(cfg, spec)
        if components:
            spec["components"] = [dict(c) for c in components]
        specs[str(key)] = spec
    return specs


def global_cut_maps(cfg: DictConfig) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Return the shared ``(co_cuts, ndbd_cutoffs)`` name-to-expression maps."""
    cuts_cfg = getattr(cfg, "cuts", None)
    return (
        _extract_cut_mapping(cuts_cfg, "co_cuts"),
        _extract_cut_mapping(cuts_cfg, "ndbd_cutoff"),
    )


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

    def to_spec(self) -> Dict[str, Any]:
        """Return a plain-dict specification accepted by :meth:`from_spec`."""
        spec: Dict[str, Any] = {
            "name": self.name,
            "roi": {
                "esum_min": self.roi[0],
                "esum_max": self.roi[1],
                "threshold": self.threshold,
            },
            "binning": {"bin_size": self.bin_size},
            "coord": self.coord,
            "smooth": list(self.smooth) if isinstance(self.smooth, tuple) else self.smooth,
            "prior_width": self.prior_width,
            "mkchain_samples": self.mkchain_samples,
            "components": [dict(c) for c in self.components],
        }
        if self.roi_cuts:
            spec["cuts"] = {"roi_cuts": self.roi_cuts}
        return spec

    @classmethod
    def from_spec(
        cls,
        key: str,
        spec: Mapping[str, Any],
        *,
        co_cuts: Optional[Mapping[str, str]] = None,
        ndbd_cutoffs: Optional[Mapping[str, str]] = None,
    ) -> "Model":
        """Validate and build one model from a resolved plain-dict specification."""
        binning = spec.get("binning") or {}
        if "u_range" in binning or "v_range" in binning:
            raise ValueError(
                f"Model '{key}' uses deprecated binning.u_range/v_range. "
                "Active h2uv configs derive rotated-axis ranges from roi/esum and threshold. "
                "Please remove u_range/v_range and keep only binning.bin_size (defined in e1/e2 space)."
            )

        roi = spec.get("roi") or {}
        missing = [
            f"roi.{name}" for name in ("esum_min", "esum_max", "threshold") if name not in roi
        ]
        if "bin_size" not in binning:
            missing.append("binning.bin_size")
        if missing:
            raise ValueError(
                f"Model '{key}' is missing required config values: {', '.join(missing)}."
            )

        esum_min = float(roi["esum_min"])
        esum_max = float(roi["esum_max"])
        threshold = float(roi["threshold"])
        bin_size = float(binning["bin_size"])
        coord = str(spec.get("coord") or spec.get("coord_type") or "h2uv")
        name = str(spec.get("name") or f"hmu_{key}")

        smooth = _normalize_smoothing(spec)
        prior_width = str(spec.get("prior_width") or "5sig")
        resolve_prior_width(prior_width)
        raw_samples = spec.get("mkchain_samples")
        mkchain_samples = int(raw_samples) if raw_samples is not None else 100

        components = tuple(dict(c) for c in (spec.get("components") or ()))
        model_cuts = spec.get("cuts") or {}
        roi_cuts = model_cuts.get("roi_cuts") if isinstance(model_cuts, Mapping) else None

        return cls(
            key=key,
            name=name,
            roi=(esum_min, esum_max),
            threshold=threshold,
            bin_size=bin_size,
            coord=coord,
            smooth=smooth,
            prior_width=prior_width,
            mkchain_samples=mkchain_samples,
            components=components,
            co_cuts=dict(co_cuts or {}),
            ndbd_cutoffs=dict(ndbd_cutoffs or {}),
            roi_cuts=str(roi_cuts) if roi_cuts else None,
        )

    @classmethod
    def from_cfg(cls, cfg: DictConfig, model_key: Optional[str] = "default") -> "Model":
        """Construct the requested ``Model`` from a composed Hydra ``DictConfig``.

        Only the requested model is validated; other configured models are left
        untouched until they are explicitly built.
        """
        resolved_key = resolve_model_key(cfg, model_key)
        specs = build_model_specs(cfg)
        if resolved_key not in specs:
            raise KeyError(
                f"model_key '{resolved_key}' has no model definition. "
                f"Available models: {list(specs.keys())}"
            )
        co_cuts, ndbd_cutoffs = global_cut_maps(cfg)
        return cls.from_spec(
            resolved_key,
            specs[resolved_key],
            co_cuts=co_cuts,
            ndbd_cutoffs=ndbd_cutoffs,
        )

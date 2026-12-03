"""Strict study configuration loading, validation, and point expansion."""

from dataclasses import dataclass
import hashlib
import itertools
from pathlib import Path
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from omegaconf import OmegaConf

from qpym2.cfg.layout import get_repo_root
from qpym2.cfg.load import Config, compose_raw, from_cfg, load, resolve_config_dir
from qpym2.cfg.model import resolve_prior_width
from qpym2.cfg.point import Point, normalize_blinded, normalize_optional_str
from qpym2.storage.hasher import canonical_json

STUDY_CONFIG_NAMES = ("study.yaml", "study.yml")
STUDY_TYPES = ("fit", "toy", "syst", "combine")
ALLOWED_POINT_FIELDS = (
    "model_key",
    "co_cut",
    "ndbd_cutoff",
    "co_shift",
    "ndbd_shift",
    "skip_roi",
    "blinded",
    "suffix",
)
ALLOWED_DEFAULTS_FIELDS = (
    "environment",
    "staging",
    "analysis",
    "execution_profile",
    "model_key",
)
ALLOWED_FIT_FIELDS = (
    "chains",
    "draws",
    "tune",
    "target_accept",
    "single_core",
    "save_trace",
    "prior_width",
    "mkchain_samples",
    "model_name",
    "seed",
)
ALLOWED_TOP_LEVEL_FIT = ("study", "defaults", "reference", "sweep", "points", "fit")
LEGACY_ALIASES = {
    "co_shifts": "co_shift",
    "co_cuts": "co_cut",
    "ndbd_cutoffs": "ndbd_cutoff",
    "ndbd_shifts": "ndbd_shift",
    "model_keys": "model_key",
    "models": "model_key",
    "model": "model_key",
    "save_traces": "save_trace",
}
_SAFE_TOKEN_RE = re.compile(r"^[A-Za-z0-9._-]+$")


@dataclass(frozen=True)
class StudyPoint:
    """One resolved physics evaluation point within a study."""

    point_id: str
    index: int
    model_key: str
    point: Point
    varied: Tuple[Tuple[str, Any], ...] = ()


@dataclass(frozen=True)
class FitSettings:
    """Task-level settings for ``type: fit`` studies."""

    chains: Optional[int] = None
    draws: Optional[int] = None
    tune: Optional[int] = None
    target_accept: Optional[float] = None
    single_core: Optional[bool] = None
    save_trace: Optional[bool] = None
    prior_width: Optional[str] = None
    mkchain_samples: Optional[int] = None
    model_name: str = "m2"
    seed: Optional[int] = None

    def __post_init__(self) -> None:
        if self.chains is not None and self.chains <= 0:
            raise ValueError(f"fit.chains must be > 0, got {self.chains}")
        if self.draws is not None and self.draws <= 0:
            raise ValueError(f"fit.draws must be > 0, got {self.draws}")
        if self.tune is not None and self.tune < 0:
            raise ValueError(f"fit.tune must be >= 0, got {self.tune}")
        if self.target_accept is not None and not (0.0 < self.target_accept < 1.0):
            raise ValueError(f"fit.target_accept must be in (0, 1), got {self.target_accept}")
        if self.prior_width is not None:
            resolve_prior_width(self.prior_width)
        if self.mkchain_samples is not None and self.mkchain_samples <= 0:
            raise ValueError(f"fit.mkchain_samples must be > 0, got {self.mkchain_samples}")
        if self.model_name not in ("m2", "m2_binned"):
            raise ValueError(
                f"Unsupported fit.model_name {self.model_name!r}; expected 'm2' or 'm2_binned'."
            )

    def run_overrides_dict(self) -> Dict[str, Any]:
        """Return explicit non-None Run overrides declared in the ``fit:`` block."""
        fields = ("chains", "draws", "tune", "target_accept", "single_core", "save_trace")
        return {k: getattr(self, k) for k in fields if getattr(self, k) is not None}


@dataclass(frozen=True)
class StudySpec:
    """Validated, expanded specification for a study campaign."""

    name: str
    study_type: str
    description: str
    study_dir: Path
    defaults: Mapping[str, Optional[str]]
    reference: StudyPoint
    points: Tuple[StudyPoint, ...]
    fit: FitSettings
    config_dir: Optional[Path] = None
    hydra_overrides: Tuple[str, ...] = ()


def _validate_allowed_keys(
    mapping: Mapping[str, Any],
    allowed: Sequence[str],
    *,
    section: str,
) -> None:
    allowed_set = set(allowed)
    for raw_key in mapping:
        key = str(raw_key)
        if key in LEGACY_ALIASES:
            raise ValueError(
                f"Unsupported legacy key {key!r} in section {section!r}. "
                f"Use {LEGACY_ALIASES[key]!r} instead."
            )
        if key not in allowed_set:
            raise ValueError(
                f"Unknown key {key!r} in section {section!r}. Allowed keys: {sorted(allowed_set)}."
            )


def _as_optional_int(val: Any, *, name: str) -> Optional[int]:
    if val is None:
        return None
    if isinstance(val, bool):
        raise ValueError(f"{name} must be an integer, got boolean {val!r}.")
    return int(val)


def _as_optional_float(val: Any, *, name: str) -> Optional[float]:
    if val is None:
        return None
    if isinstance(val, bool):
        raise ValueError(f"{name} must be a float, got boolean {val!r}.")
    return float(val)


def _as_optional_bool(val: Any, *, name: str) -> Optional[bool]:
    if val is None:
        return None
    if isinstance(val, bool):
        return val
    raise ValueError(f"{name} must be a boolean, got {val!r}.")


def _point_payload(raw: Mapping[str, Any], default_model_key: str) -> Tuple[str, Point]:
    _validate_allowed_keys(raw, ALLOWED_POINT_FIELDS, section="point")
    raw_mk = normalize_optional_str(raw.get("model_key"))
    model_key = default_model_key if raw_mk in (None, "default") else raw_mk
    skip_raw = raw.get("skip_roi")
    skip_roi = tuple(float(v) for v in skip_raw) if skip_raw is not None else None
    point = Point(
        co_cut=raw.get("co_cut"),
        ndbd_cutoff=raw.get("ndbd_cutoff"),
        co_shift=0.0 if raw.get("co_shift") is None else float(raw["co_shift"]),
        ndbd_shift=0.0 if raw.get("ndbd_shift") is None else float(raw["ndbd_shift"]),
        skip_roi=skip_roi,
        blinded=raw.get("blinded", False),
        suffix=raw.get("suffix"),
    )
    return model_key, point


def _field_value(model_key: str, point: Point, field_name: str) -> Any:
    if field_name == "model_key":
        return model_key
    return getattr(point, field_name)


def _format_token_value(val: Any, *, canonical_digest: str) -> str:
    if val is None:
        return "none"
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, (int, float)):
        num = 0.0 if float(val) == 0.0 else float(val)
        return f"{num:g}"
    if isinstance(val, tuple) and len(val) == 2:
        lo = 0.0 if float(val[0]) == 0.0 else float(val[0])
        hi = 0.0 if float(val[1]) == 0.0 else float(val[1])
        return f"{lo:g}_{hi:g}"
    s = str(val)
    if _SAFE_TOKEN_RE.match(s):
        return s
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")[:24] or "expr"
    return f"{cleaned}_{canonical_digest}"


def format_point_id(
    varied: Sequence[Tuple[str, Any]],
    *,
    model_key: str,
    point: Point,
) -> str:
    """Build a deterministic, order-independent identifier for a study point."""
    if not varied:
        return "nominal"
    canonical_payload = {
        "model_key": model_key,
        "co_cut": point.co_cut,
        "ndbd_cutoff": point.ndbd_cutoff,
        "co_shift": 0.0 if point.co_shift == 0.0 else point.co_shift,
        "ndbd_shift": 0.0 if point.ndbd_shift == 0.0 else point.ndbd_shift,
        "skip_roi": list(point.skip_roi) if point.skip_roi is not None else None,
        "blinded": normalize_blinded(point.blinded),
        "suffix": point.suffix,
    }
    digest = hashlib.sha256(canonical_json(canonical_payload).encode("utf-8")).hexdigest()[:8]
    varied_map = dict(varied)
    tokens = [
        f"{field}_{_format_token_value(varied_map[field], canonical_digest=digest)}"
        for field in ALLOWED_POINT_FIELDS
        if field in varied_map
    ]
    return "__".join(tokens)


def expand_study_points(
    reference_dict: Optional[Mapping[str, Any]] = None,
    *,
    sweep: Optional[Mapping[str, Any]] = None,
    explicit_points: Optional[Sequence[Mapping[str, Any]]] = None,
    default_model_key: str = "default",
) -> Tuple[StudyPoint, Tuple[StudyPoint, ...]]:
    """Expand reference + (sweep | points) into validated, order-independent StudyPoints."""
    if sweep and explicit_points:
        raise ValueError("Specify either 'sweep' or 'points' in study.yaml, not both.")

    base_raw = dict(reference_dict or {})
    ref_model_key, ref_point = _point_payload(base_raw, default_model_key)
    ref_sp = StudyPoint(
        point_id="nominal",
        index=0,
        model_key=ref_model_key,
        point=ref_point,
        varied=(),
    )

    if not sweep and explicit_points is None:
        return ref_sp, (ref_sp,)

    raw_combos: List[Tuple[Dict[str, Any], Tuple[str, ...]]] = []
    if sweep:
        _validate_allowed_keys(sweep, ALLOWED_POINT_FIELDS, section="sweep")
        ordered_axes: List[Tuple[str, List[Any]]] = []
        for field in ALLOWED_POINT_FIELDS:
            if field not in sweep:
                continue
            vals = sweep[field]
            if not isinstance(vals, (list, tuple)) or len(vals) == 0:
                raise ValueError(f"sweep.{field} must be a non-empty list of values.")
            ordered_axes.append((field, list(vals)))

        if not ordered_axes:
            return ref_sp, (ref_sp,)

        axis_names = tuple(ax[0] for ax in ordered_axes)
        axis_values = [ax[1] for ax in ordered_axes]
        for combo in itertools.product(*axis_values):
            merged = dict(base_raw)
            merged.update(dict(zip(axis_names, combo)))
            raw_combos.append((merged, axis_names))
    else:
        if not isinstance(explicit_points, (list, tuple)) or len(explicit_points) == 0:
            raise ValueError("'points' must be a non-empty list of point mappings.")
        varied_set = set()
        for entry in explicit_points:
            if not isinstance(entry, Mapping):
                raise ValueError(f"Each entry in 'points' must be a mapping, got {type(entry).__name__}.")
            _validate_allowed_keys(entry, ALLOWED_POINT_FIELDS, section="points")
            varied_set.update(entry.keys())
        ordered_varied = tuple(f for f in ALLOWED_POINT_FIELDS if f in varied_set)
        for entry in explicit_points:
            merged = dict(base_raw)
            merged.update(dict(entry))
            raw_combos.append((merged, ordered_varied))

    expanded: List[StudyPoint] = []
    seen_coords = set()
    seen_ids = set()
    for idx, (merged, varied_keys) in enumerate(raw_combos):
        mk, pt = _point_payload(merged, default_model_key)
        coord_key = (mk, pt)
        if coord_key in seen_coords:
            raise ValueError(f"Duplicate study point configuration: model_key={mk!r}, {pt!r}.")
        seen_coords.add(coord_key)

        varied_items = tuple((k, _field_value(mk, pt, k)) for k in varied_keys)
        pid = format_point_id(varied_items, model_key=mk, point=pt)
        if pid in seen_ids:
            raise ValueError(f"Duplicate study point_id generated: {pid!r}.")
        seen_ids.add(pid)

        expanded.append(
            StudyPoint(
                point_id=pid,
                index=idx,
                model_key=mk,
                point=pt,
                varied=varied_items,
            )
        )

    return ref_sp, tuple(expanded)


def resolve_study_dir(
    study_dir_or_name: Union[str, Path],
    *,
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> Path:
    """Resolve a study directory from a path or study name."""
    p = Path(study_dir_or_name).expanduser()
    checked: List[Path] = [p]
    if p.is_dir():
        return p.resolve()

    name = str(study_dir_or_name).strip()
    try:
        cfg = load(config_dir=config_dir, data_dir=data_dir)
        for base in (cfg.paths.data_root, cfg.paths.fit_data):
            cand = base / "studies" / name
            checked.append(cand)
            if cand.is_dir():
                return cand.resolve()
    except (FileNotFoundError, ValueError, KeyError):
        pass

    repo_root = get_repo_root()
    for cand in (repo_root / p, repo_root / "studies" / name):
        checked.append(cand)
        if cand.is_dir():
            return cand.resolve()

    checked_str = ", ".join(str(c) for c in checked)
    raise FileNotFoundError(
        f"Study directory not found for {study_dir_or_name!r}. Checked: {checked_str}."
    )


def find_study_config_file(study_dir: Path) -> Path:
    """Return the canonical ``study.yaml`` or ``study.yml`` file inside ``study_dir``."""
    for fname in STUDY_CONFIG_NAMES:
        cand = study_dir / fname
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"No study configuration file ({', '.join(STUDY_CONFIG_NAMES)}) found in {study_dir}."
    )


def _split_overrides(overrides: Optional[Sequence[str]]) -> Tuple[List[str], List[str]]:
    study_roots = set(ALLOWED_TOP_LEVEL_FIT) | {"toy", "syst", "combine"}
    study_ovs: List[str] = []
    hydra_ovs: List[str] = []
    for raw_ov in overrides or ():
        ov = str(raw_ov).strip()
        if not ov:
            continue
        key_part = ov.split("=", 1)[0].strip().lstrip("+~")
        root = key_part.split(".", 1)[0]
        if root in study_roots:
            study_ovs.append(ov)
        else:
            hydra_ovs.append(ov)
    return study_ovs, hydra_ovs


def _parse_fit_settings(raw_fit: Optional[Mapping[str, Any]]) -> FitSettings:
    if not raw_fit:
        return FitSettings()
    if not isinstance(raw_fit, Mapping):
        raise ValueError("'fit' section in study.yaml must be a mapping.")
    _validate_allowed_keys(raw_fit, ALLOWED_FIT_FIELDS, section="fit")
    raw_model = raw_fit.get("model_name")
    return FitSettings(
        chains=_as_optional_int(raw_fit.get("chains"), name="fit.chains"),
        draws=_as_optional_int(raw_fit.get("draws"), name="fit.draws"),
        tune=_as_optional_int(raw_fit.get("tune"), name="fit.tune"),
        target_accept=_as_optional_float(raw_fit.get("target_accept"), name="fit.target_accept"),
        single_core=_as_optional_bool(raw_fit.get("single_core"), name="fit.single_core"),
        save_trace=_as_optional_bool(raw_fit.get("save_trace"), name="fit.save_trace"),
        prior_width=normalize_optional_str(raw_fit.get("prior_width")),
        mkchain_samples=_as_optional_int(raw_fit.get("mkchain_samples"), name="fit.mkchain_samples"),
        model_name="m2" if raw_model is None else str(raw_model),
        seed=_as_optional_int(raw_fit.get("seed"), name="fit.seed"),
    )


def load_study(
    study_dir_or_name: Union[str, Path],
    *,
    overrides: Optional[Sequence[str]] = None,
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> Tuple[Config, StudySpec, Path]:
    """Load and validate a study directory into typed ``(Config, StudySpec, Path)``."""
    study_dir = resolve_study_dir(study_dir_or_name, config_dir=config_dir, data_dir=data_dir)
    study_file = find_study_config_file(study_dir)

    raw_doc = OmegaConf.load(str(study_file))
    study_ovs, hydra_ovs = _split_overrides(overrides)
    if study_ovs:
        raw_doc = OmegaConf.merge(raw_doc, OmegaConf.from_dotlist(study_ovs))

    raw_dict = OmegaConf.to_container(raw_doc, resolve=True)
    if not isinstance(raw_dict, dict):
        raise ValueError(f"Study file {study_file} must define a YAML mapping.")

    study_sec = raw_dict.get("study")
    if not isinstance(study_sec, Mapping):
        raise ValueError(f"Study file {study_file} is missing required 'study' mapping.")
    _validate_allowed_keys(study_sec, ("name", "type", "description"), section="study")

    raw_type = normalize_optional_str(study_sec.get("type"))
    if raw_type is None:
        raise ValueError(f"Study file {study_file} must declare study.type.")
    if raw_type in ("toy", "syst", "combine"):
        raise NotImplementedError(
            f"Study type {raw_type!r} is not yet implemented in this milestone (supported: 'fit')."
        )
    if raw_type != "fit":
        raise ValueError(f"Unknown study.type {raw_type!r}. Expected one of {STUDY_TYPES}.")

    _validate_allowed_keys(raw_dict, ALLOWED_TOP_LEVEL_FIT, section="top-level")

    study_name = normalize_optional_str(study_sec.get("name")) or study_dir.name
    description = str(study_sec.get("description") or "")

    raw_defaults = raw_dict.get("defaults") or {}
    if not isinstance(raw_defaults, Mapping):
        raise ValueError("'defaults' section in study.yaml must be a mapping.")
    _validate_allowed_keys(raw_defaults, ALLOWED_DEFAULTS_FIELDS, section="defaults")
    defaults = {
        k: normalize_optional_str(raw_defaults.get(k)) for k in ALLOWED_DEFAULTS_FIELDS
    }

    resolved_cfg_dir, cfg_source = resolve_config_dir(config_dir=config_dir, data_dir=data_dir)
    raw_cfg = compose_raw(
        environment=defaults["environment"],
        staging=defaults["staging"],
        analysis=defaults["analysis"],
        execution_profile=defaults["execution_profile"],
        overrides=hydra_ovs or None,
        config_dir=resolved_cfg_dir,
    )
    cfg = from_cfg(raw_cfg, model_key=defaults["model_key"] or "default")

    ref_sp, points = expand_study_points(
        raw_dict.get("reference"),
        sweep=raw_dict.get("sweep"),
        explicit_points=raw_dict.get("points"),
        default_model_key=cfg.model_key,
    )
    fit_settings = _parse_fit_settings(raw_dict.get("fit"))

    for mk in dict.fromkeys([ref_sp.model_key, *(p.model_key for p in points)]):
        cfg.get_model(mk)

    repo_cfg_dir = (get_repo_root() / "config").resolve()
    explicit_cfg_dir: Optional[Path] = None
    if config_dir is not None or data_dir is not None or cfg_source in ("QPYM2_CONFIG_DIR", "data_dir"):
        explicit_cfg_dir = resolved_cfg_dir
    elif resolved_cfg_dir != repo_cfg_dir:
        explicit_cfg_dir = resolved_cfg_dir

    spec = StudySpec(
        name=study_name,
        study_type=raw_type,
        description=description,
        study_dir=study_dir,
        defaults=defaults,
        reference=ref_sp,
        points=points,
        fit=fit_settings,
        config_dir=explicit_cfg_dir,
        hydra_overrides=tuple(hydra_ovs),
    )
    return cfg, spec, study_dir

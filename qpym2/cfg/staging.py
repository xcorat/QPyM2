"""Staging contract and validation objects for QPyM2."""

from dataclasses import dataclass, field
import math
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Optional, Tuple

from omegaconf import DictConfig

from qpym2.cfg.layout import Layout, resolve_data_path

if TYPE_CHECKING:
    from qpym2.cfg.model import Model


def _ensure_root_ext(name: str) -> str:
    return name if name.endswith(".root") else f"{name}.root"


def _merge_cuts(*cuts: Optional[str]) -> str:
    merged = []
    for cut in cuts:
        if cut is None:
            continue
        cut_str = str(cut).strip()
        if not cut_str or cut_str.lower() == "true":
            continue
        merged.append(cut_str)
    return " && ".join(merged) if merged else "true"


def _source_extra_cuts(cfg: DictConfig, role: str) -> str:
    analysis_cuts = getattr(cfg, "analysis_cuts", None)
    multiplicity_cut = (
        analysis_cuts.get("multiplicity", "Multiplicity == 2")
        if analysis_cuts is not None
        else "Multiplicity == 2"
    )
    cuts_cfg = getattr(cfg, "cuts", None)
    base_cuts = cuts_cfg.get("base_cuts", "true") if cuts_cfg is not None else "true"
    if role == "data":
        role_cuts = cuts_cfg.get("data_cuts") if cuts_cfg is not None else None
    else:
        role_cuts = cuts_cfg.get("mc_cuts") if cuts_cfg is not None else None
    return _merge_cuts(multiplicity_cut, base_cuts, role_cuts)


def _finite_non_neg(val: Any, name: str) -> float:
    if val is None:
        raise ValueError(f"Missing {name}.")
    try:
        fval = float(val)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite non-negative number.") from exc
    if not math.isfinite(fval) or fval < 0:
        raise ValueError(f"{name} must be a finite non-negative number.")
    return fval


def _get_qroot(cfg: DictConfig) -> Any:
    staging_sec = getattr(cfg, "staging", None)
    return getattr(cfg, "qroot", None) or (
        getattr(staging_sec, "qroot", None) if staging_sec is not None else None
    )


@dataclass(frozen=True)
class StagedFiles:
    """Canonical filenames inside the staged ROOT directory."""

    ndbd: str = "ndbd.root"
    data: str = "data.root"
    data_blinded: str = "data_blinded.root"

    def __post_init__(self) -> None:
        object.__setattr__(self, "ndbd", _ensure_root_ext(str(self.ndbd)))
        object.__setattr__(self, "data", _ensure_root_ext(str(self.data)))
        object.__setattr__(self, "data_blinded", _ensure_root_ext(str(self.data_blinded)))

    def as_dict(self) -> Dict[str, str]:
        return {
            "ndbd": self.ndbd,
            "data": self.data,
            "data_blinded": self.data_blinded,
        }


@dataclass(frozen=True)
class StagingROI:
    """Staging preselection ROI and padding."""

    esum_min: float
    esum_max: float
    threshold: float
    shift_padding: float = 0.0

    @property
    def min_detector_energy(self) -> float:
        return self.threshold - self.shift_padding


@dataclass(frozen=True)
class QRootSchema:
    """Input/output ROOT tree and branch schema for staging."""

    tree_name: str
    energy_var: str
    esum_var: str
    channel_vars: Tuple[str, str]
    dataset_var: str = "Dataset"
    time_var: str = "Time"
    output_tree_name: str = "uvtree"
    output_columns: Tuple[str, ...] = ("u0", "v0", "ch1", "ch2", "ds", "t")


@dataclass(frozen=True)
class Staging:
    """Resolved staging identity, file contract, and optional creation contract."""

    version: str = "v1"
    tree: str = "uvtree"
    dir: Optional[Path] = None
    files: StagedFiles = field(default_factory=StagedFiles)
    roi: Optional[StagingROI] = None
    cuts: Optional[str] = None
    coverage: Optional[Dict[str, Any]] = None
    qroot: Optional[QRootSchema] = None
    source_roles: Optional[Dict[str, Dict[str, Any]]] = None
    output_paths: Optional[Dict[str, str]] = None

    def require_contract(self) -> "Staging":
        """Ensure the full raw-to-staged contract is present."""
        if (
            self.roi is None
            or self.qroot is None
            or self.source_roles is None
            or self.cuts is None
            or self.coverage is None
            or self.output_paths is None
            or self.dir is None
        ):
            raise ValueError(
                "Full staging contract is required (staging.roi, qroot, staging.sources, and data_root)."
            )
        return self

    def to_legacy_dict(self) -> Dict[str, Any]:
        """Convert to the dictionary layout consumed by ``staging_plan`` / ``staging_writer``."""
        self.require_contract()
        assert self.roi is not None
        assert self.qroot is not None
        assert self.coverage is not None
        assert self.source_roles is not None
        assert self.output_paths is not None
        ver: Any = int(self.version) if str(self.version).isdigit() else self.version
        return {
            "version": ver,
            "outpath": str(self.dir),
            "treename": self.tree,
            "out_cols": list(self.qroot.output_columns),
            "cuts": self.cuts,
            "roi": {
                "esum_min": self.roi.esum_min,
                "esum_max": self.roi.esum_max,
                "threshold": self.roi.threshold,
                "shift_padding": self.roi.shift_padding,
            },
            "coverage": dict(self.coverage),
            "qroot": {
                "tree_name": self.qroot.tree_name,
                "energy_var": self.qroot.energy_var,
                "esum_var": self.qroot.esum_var,
                "channel_vars": list(self.qroot.channel_vars),
                "dataset_var": self.qroot.dataset_var,
                "time_var": self.qroot.time_var,
            },
            "source_roles": {k: dict(v) for k, v in self.source_roles.items()},
            "output_paths": dict(self.output_paths),
        }

    def check(self, model: "Model", additional_margin: float = 0.0) -> Dict[str, Any]:
        """Check that staging retains ``model``'s padded threshold region."""
        self.require_contract()
        assert self.roi is not None
        assert self.coverage is not None

        threshold = float(model.threshold)
        padding = float(self.roi.shift_padding)
        if not math.isfinite(threshold) or not math.isfinite(padding) or padding < 0:
            raise ValueError(
                f"Model '{model.key}' or staging.roi has invalid threshold or shift_padding values."
            )
        try:
            margin = float(additional_margin)
        except (TypeError, ValueError) as exc:
            raise ValueError("additional_margin must be a finite non-negative number.") from exc
        if not math.isfinite(margin) or margin < 0:
            raise ValueError("additional_margin must be a finite non-negative number.")

        required_raw_floor = threshold - padding - margin
        stage_floor = float(self.coverage["min_detector_energy"])
        if stage_floor > required_raw_floor:
            raise ValueError(
                f"Staging coverage ({stage_floor:g} keV) is too high for model "
                f"'{model.key}' with additional coverage margin {margin:g} keV: "
                f"the required raw lower-detector floor is <= {required_raw_floor:.6g} keV. "
                "Lower staging.roi.threshold (or increase staging.roi.shift_padding) and bump staging.version."
            )

        return {
            "model_key": model.key,
            "model_threshold": threshold,
            "shift_padding": padding,
            "additional_margin": margin,
            "required_raw_floor": required_raw_floor,
            "staging_floor": stage_floor,
            "compatible": True,
        }

    @classmethod
    def from_cfg(
        cls,
        cfg: DictConfig,
        paths: Optional[Layout] = None,
        *,
        require_contract: bool = False,
    ) -> "Staging":
        """Build a ``Staging`` instance from a Hydra ``DictConfig``."""
        staging_sec = getattr(cfg, "staging", None)
        raw_version = getattr(staging_sec, "version", None) if staging_sec is not None else None
        version = str(raw_version) if raw_version is not None else "v1"

        qroot = _get_qroot(cfg)
        raw_tree = getattr(qroot, "output_tree_name", None) if qroot is not None else None
        tree = str(raw_tree) if raw_tree else "uvtree"

        sources = getattr(staging_sec, "sources", None) if staging_sec is not None else None
        infra = getattr(cfg, "infrastructure", None)
        naming = getattr(infra, "naming_conventions", None) if infra is not None else None

        ndbd_src = getattr(sources, "ndbd_mc", None) if sources is not None else None
        data_src = getattr(sources, "data", None) if sources is not None else None

        ndbd_name = (
            (getattr(ndbd_src, "out_fname", None) if ndbd_src is not None else None)
            or (getattr(naming, "ndbd_staging", None) if naming is not None else None)
            or "ndbd.root"
        )
        data_name = (
            (getattr(data_src, "out_fname", None) if data_src is not None else None)
            or (getattr(naming, "data_name", None) if naming is not None else None)
            or "data.root"
        )
        blinded_name = (
            (getattr(data_src, "out_blinded_fname", None) if data_src is not None else None)
            or (getattr(naming, "data_blinded_name", None) if naming is not None else None)
            or "data_blinded.root"
        )
        files = StagedFiles(
            ndbd=str(ndbd_name),
            data=str(data_name),
            data_blinded=str(blinded_name),
        )

        staging_dir: Optional[Path] = paths.staging if paths is not None else None
        if staging_dir is None and infra is not None:
            out_paths = getattr(infra, "output_paths", None)
            raw_sdir = getattr(out_paths, "staging_dir", None) if out_paths is not None else None
            if raw_sdir:
                try:
                    resolved = resolve_data_path(cfg, raw_sdir)
                    if resolved:
                        staging_dir = Path(resolved)
                except ValueError:
                    staging_dir = None

        roi_sec = getattr(staging_sec, "roi", None) if staging_sec is not None else None
        has_contract = (
            staging_sec is not None
            and qroot is not None
            and roi_sec is not None
            and sources is not None
            and getattr(staging_sec, "cuts", None) is not None
        )
        if not require_contract and not has_contract:
            return cls(version=version, tree=tree, dir=staging_dir, files=files)

        if qroot is None:
            raise ValueError("No qroot definition found in cfg or cfg.staging.")
        if roi_sec is None:
            raise ValueError(
                "Missing staging.roi; configure esum_min, esum_max, threshold, and shift_padding."
            )
        if staging_sec is None or getattr(staging_sec, "cuts", None) is None:
            raise ValueError("Missing staging.cuts in configuration.")
        if sources is None:
            raise ValueError("Missing staging.sources in configuration.")

        energy_var = str(qroot.energy_var)
        esum_var = str(qroot.esum_var)
        channel_vars_list = list(qroot.channel_vars)
        if len(channel_vars_list) != 2:
            raise ValueError("qroot.channel_vars must contain exactly two branch names.")
        dataset_var = str(getattr(qroot, "dataset_var", "Dataset"))
        time_var = str(getattr(qroot, "time_var", "Time"))
        branch_names = [energy_var, esum_var, *(str(n) for n in channel_vars_list), dataset_var, time_var]
        if any(not name.strip() for name in branch_names):
            raise ValueError("QROOT input branch names must be non-empty strings.")

        esum_min = _finite_non_neg(getattr(roi_sec, "esum_min", None), "staging.roi.esum_min")
        esum_max = _finite_non_neg(getattr(roi_sec, "esum_max", None), "staging.roi.esum_max")
        if esum_max <= esum_min:
            raise ValueError("staging.roi.esum_max must be greater than staging.roi.esum_min.")
        threshold = _finite_non_neg(getattr(roi_sec, "threshold", None), "staging.roi.threshold")
        shift_padding = _finite_non_neg(
            getattr(roi_sec, "shift_padding", 0.0), "staging.roi.shift_padding"
        )
        min_detector_energy = threshold - shift_padding
        if min_detector_energy < 0:
            raise ValueError(
                "staging.roi.threshold - staging.roi.shift_padding must be non-negative."
            )

        roi_obj = StagingROI(
            esum_min=esum_min,
            esum_max=esum_max,
            threshold=threshold,
            shift_padding=shift_padding,
        )
        qroot_obj = QRootSchema(
            tree_name=str(qroot.tree_name),
            energy_var=energy_var,
            esum_var=esum_var,
            channel_vars=(str(channel_vars_list[0]), str(channel_vars_list[1])),
            dataset_var=dataset_var,
            time_var=time_var,
            output_tree_name=tree,
            output_columns=tuple(str(c) for c in qroot.output_columns),
        )

        s_cuts = staging_sec.cuts
        broad_preselection = s_cuts.get("broad_preselection")
        if not broad_preselection:
            broad_preselection = (
                f"{esum_var} >= {esum_min - shift_padding:g} && {esum_var} <= {esum_max:g}"
            )
        cuts = _merge_cuts(s_cuts.get("base"), s_cuts.get("multiplicity"), broad_preselection)
        energy_order_cut = f"{energy_var} > {esum_var}/2"
        coverage_cut = f"({esum_var} - {energy_var}) > {min_detector_energy:g}"
        cuts = _merge_cuts(cuts, energy_order_cut, coverage_cut)
        coverage = {
            "min_detector_energy": min_detector_energy,
            "energy_order_cut": energy_order_cut,
            "cut": coverage_cut,
        }

        layout = paths or Layout.from_cfg(cfg)
        staging_dir = layout.staging
        outpath = str(staging_dir)

        ndbd = sources.ndbd_mc
        data = sources.data
        if not layout.reduced_data:
            raise ValueError(
                "Missing required config value infrastructure.data_files.reduced_data "
                "needed to stage observed data."
            )
        data_fname = layout.reduced_data
        source_roles = {
            "bkg_mc": {
                "discovery": "jags_table",
                "inpath": str(layout.bkg_mc),
                "output": "source_named",
                "extra_cuts": _source_extra_cuts(cfg, "bkg_mc"),
            },
            "ndbd_mc": {
                "discovery": "glob",
                "pattern": str(ndbd.pattern),
                "inpath": str(layout.ndbd_mc),
                "out_fname": str(ndbd.out_fname),
                "extra_cuts": _source_extra_cuts(cfg, "ndbd_mc"),
            },
            "data": {
                "discovery": "configured_file",
                "fname": data_fname,
                "inpath": str(layout.bm_dir),
                "out_fname": str(data.out_fname),
                "out_blinded_fname": str(data.out_blinded_fname),
                "extra_cuts": _source_extra_cuts(cfg, "data"),
            },
        }
        output_paths = {
            "bkg_mc_dir": outpath,
            "ndbd_mc": str(staging_dir / str(ndbd.out_fname)),
            "data": str(staging_dir / str(data.out_fname)),
            "data_blinded": str(staging_dir / str(data.out_blinded_fname)),
        }

        return cls(
            version=version,
            tree=tree,
            dir=staging_dir,
            files=files,
            roi=roi_obj,
            cuts=cuts,
            coverage=coverage,
            qroot=qroot_obj,
            source_roles=source_roles,
            output_paths=output_paths,
        )

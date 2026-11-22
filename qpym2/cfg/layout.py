"""Path layout and resolution for QPyM2."""

from dataclasses import dataclass
import os
from pathlib import Path
from typing import Any, Optional, Union

from omegaconf import DictConfig


def get_repo_root() -> Path:
    """Return the repository root directory (3 levels up from this file)."""
    return Path(__file__).resolve().parent.parent.parent


def resolve_path(
    path_val: Union[str, Path, None],
    base: Union[str, Path, None] = None,
) -> Optional[str]:
    """Resolve a path value against a base directory.

    Rules:
        * ``None`` or ``""`` resolves to ``None``.
        * An absolute path (``Path.is_absolute()``, after ``expanduser``) is
          returned unchanged.
        * Otherwise the path is joined onto ``base`` (or the repository root
          when ``base`` is ``None``). A relative ``base`` is resolved against
          the repository root first.
    """
    if path_val is None or path_val == "":
        return None
    p = Path(str(path_val)).expanduser()
    if p.is_absolute():
        return str(p)
    root = Path(str(base)).expanduser() if base is not None else get_repo_root()
    if not root.is_absolute():
        root = get_repo_root() / root
    return str((root / p).resolve())


def resolve_repo_path(path_val: Union[str, Path, None]) -> Optional[str]:
    """Resolve a path relative to the repository root (absolute paths pass through)."""
    return resolve_path(path_val)


def get_data_root(cfg: DictConfig) -> str:
    """Return the absolute data root from config (or ``QPYM2_DATA_DIR``)."""
    raw = None
    infrastructure = getattr(cfg, "infrastructure", None)
    if infrastructure is not None:
        raw = getattr(infrastructure, "data_root", None)
    if raw is None or raw == "":
        raw = os.environ.get("QPYM2_DATA_DIR")
    if raw is None or raw == "":
        raise ValueError(
            "No data root configured. Set infrastructure.data_root to an absolute "
            "path, or set the QPYM2_DATA_DIR environment variable."
        )
    p = Path(str(raw)).expanduser()
    if not p.is_absolute():
        raise ValueError(
            f"infrastructure.data_root must be an absolute path (got {raw!r}); "
            "all relative paths are resolved against it."
        )
    return str(p)


def get_cuore_data_root(cfg: DictConfig) -> str:
    """Return the absolute CUORE raw-data root (defaults to ``infrastructure.data_root``)."""
    raw = None
    infrastructure = getattr(cfg, "infrastructure", None)
    if infrastructure is not None:
        raw = getattr(infrastructure, "cuore_data_root", None)
    if raw is None or raw == "":
        return get_data_root(cfg)
    p = Path(str(raw)).expanduser()
    if not p.is_absolute():
        raise ValueError(
            f"infrastructure.cuore_data_root must be an absolute path (got {raw!r}); "
            "all relative staging input paths are resolved against it."
        )
    return str(p)


def resolve_data_path(
    cfg: DictConfig,
    path_val: Union[str, Path, None],
    root_key: Optional[str] = None,
) -> Optional[str]:
    """Resolve a path relative to the configured data root (or ``root_key``)."""
    if path_val is None or path_val == "":
        return None
    p = Path(str(path_val)).expanduser()
    if p.is_absolute():
        return str(p)
    base = get_cuore_data_root(cfg) if root_key == "cuore_data_root" else get_data_root(cfg)
    return resolve_path(p, base=base)


def _opt_path(
    cfg: DictConfig,
    raw_val: Any,
    root_key: Optional[str] = None,
) -> Optional[Path]:
    resolved = resolve_data_path(cfg, raw_val, root_key=root_key)
    return Path(resolved) if resolved is not None else None


_REQUIRE_KEYS = {
    "jags": "infrastructure.data_files.jags_output",
    "corrmat": "infrastructure.data_files.bkg_syst_corrmat",
    "lss_data": "infrastructure.data_files.lss_data_path",
    "results_raw": "infrastructure.data_files.results_raw",
    "syst": "infrastructure.output_paths.systematic_dir",
    "toys": "infrastructure.output_paths.toy_results_dir",
    "artifacts": "infrastructure.output_paths.artifact_store",
}


@dataclass(frozen=True)
class Layout:
    """Resolved filesystem paths for inputs, staging, outputs, and auxiliary files."""

    data_root: Path
    cuore_data_root: Path
    staging: Path
    fit: Path
    fit_data: Path
    plots: Path
    bm_dir: Path
    bkg_mc: Path
    ndbd_mc: Path
    jags: Optional[Path] = None
    reduced_data: Optional[str] = None
    corrmat: Optional[Path] = None
    lss_data: Optional[Path] = None
    results_raw: Optional[Path] = None
    artifacts: Optional[Path] = None
    data_dir: Optional[Path] = None
    syst: Optional[Path] = None
    toys: Optional[Path] = None

    def require(self, field_name: str) -> Path:
        """Return a configured optional Path or raise an actionable ``ValueError``."""
        val = getattr(self, field_name, None)
        if val is None:
            yaml_key = _REQUIRE_KEYS.get(field_name, field_name)
            raise ValueError(
                f"Required path {field_name!r} is not configured. "
                f"Please configure {yaml_key}."
            )
        return val

    @classmethod
    def from_cfg(cls, cfg: DictConfig) -> "Layout":
        """Build a resolved ``Layout`` from a composed Hydra ``DictConfig``."""
        data_root = Path(get_data_root(cfg))
        cuore_data_root = Path(get_cuore_data_root(cfg))

        infra = getattr(cfg, "infrastructure", None)
        out_paths = getattr(infra, "output_paths", None) if infra is not None else None
        dirs = getattr(infra, "directories", None) if infra is not None else None
        data_files = getattr(infra, "data_files", None) if infra is not None else None

        staging_cfg = getattr(cfg, "staging", None)
        source_root_key = (
            getattr(staging_cfg, "staging_input_root", "cuore_data_root")
            if staging_cfg is not None
            else "cuore_data_root"
        ) or "cuore_data_root"

        staging = (
            _opt_path(cfg, getattr(out_paths, "staging_dir", None)) or (data_root / "staging")
        )
        fit = _opt_path(cfg, getattr(out_paths, "fit_dir", None)) or (data_root / "fits")
        fit_data = (
            _opt_path(cfg, getattr(out_paths, "fit_data_dir", None)) or (data_root / "fit_data")
        )
        data_dir = _opt_path(cfg, getattr(out_paths, "data_dir", None))

        explicit_plots = _opt_path(cfg, getattr(out_paths, "plots_dir", None))
        plots = explicit_plots or ((data_dir / "plots") if data_dir else (fit / "plots"))

        explicit_syst = _opt_path(cfg, getattr(out_paths, "systematic_dir", None))
        syst = explicit_syst or ((data_dir / "syst_results") if data_dir else None)

        explicit_toys = _opt_path(cfg, getattr(out_paths, "toy_results_dir", None))
        toys = explicit_toys or ((data_dir / "toy_results") if data_dir else None)

        artifacts = _opt_path(cfg, getattr(out_paths, "artifact_store", None))

        bm_dir = _opt_path(
            cfg, getattr(dirs, "bm_dir", None) or "BM_1ton", root_key=source_root_key
        )
        bkg_mc = _opt_path(
            cfg, getattr(dirs, "bkg_mc_dir", None) or "MC/ares", root_key=source_root_key
        )
        ndbd_mc = _opt_path(
            cfg, getattr(dirs, "ndbd_mc_dir", None) or "MC/ares/0vbb", root_key=source_root_key
        )
        assert bm_dir is not None and bkg_mc is not None and ndbd_mc is not None

        raw_jags = None
        if data_files is not None:
            raw_jags = getattr(data_files, "jags_output", None) or getattr(
                data_files, "bkg_model_jags", None
            )
        jags = _opt_path(cfg, raw_jags)

        raw_reduced = getattr(data_files, "reduced_data", None) if data_files is not None else None
        reduced_data = str(raw_reduced) if raw_reduced else None

        corrmat = (
            _opt_path(cfg, getattr(data_files, "bkg_syst_corrmat", None))
            if data_files is not None
            else None
        )

        raw_lss = getattr(data_files, "lss_data_path", None) if data_files is not None else None
        if not raw_lss:
            syst_sec = getattr(cfg, "syst", None)
            raw_lss = getattr(syst_sec, "lss_data_path", None) if syst_sec is not None else None
        lss_data = _opt_path(cfg, raw_lss)

        results_raw = (
            _opt_path(cfg, getattr(data_files, "results_raw", None))
            if data_files is not None
            else None
        )

        return cls(
            data_root=data_root,
            cuore_data_root=cuore_data_root,
            staging=staging,
            fit=fit,
            fit_data=fit_data,
            plots=plots,
            bm_dir=bm_dir,
            bkg_mc=bkg_mc,
            ndbd_mc=ndbd_mc,
            jags=jags,
            reduced_data=reduced_data,
            corrmat=corrmat,
            lss_data=lss_data,
            results_raw=results_raw,
            artifacts=artifacts,
            data_dir=data_dir,
            syst=syst,
            toys=toys,
        )

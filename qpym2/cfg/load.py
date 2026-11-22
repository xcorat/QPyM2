"""Stateless Hydra configuration loader and typed ``Config`` bundle for QPyM2."""

from dataclasses import dataclass
import logging
import os
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Tuple, Union

from hydra import compose, initialize_config_dir
from hydra.core.global_hydra import GlobalHydra
from omegaconf import DictConfig, OmegaConf

from qpym2.cfg.layout import Layout, get_repo_root
from qpym2.cfg.model import Model, resolve_model_key
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging

logger = logging.getLogger(__name__)


def resolve_config_dir(
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> Tuple[Path, str]:
    """Resolve which directory holds the Hydra configuration.

    Precedence:
        1. explicit ``config_dir`` argument
        2. ``QPYM2_CONFIG_DIR`` environment variable
        3. ``data_dir`` argument or ``QPYM2_DATA_DIR`` -> ``<dir>/config``
        4. ``./config`` (current working directory); emits a warning when composed
        5. repository ``config/`` (packaged example)
    """
    if config_dir is not None:
        return Path(config_dir).expanduser().resolve(), "flag"

    env_config_dir = os.environ.get("QPYM2_CONFIG_DIR")
    if env_config_dir:
        return Path(env_config_dir).expanduser().resolve(), "QPYM2_CONFIG_DIR"

    resolved_data_dir = data_dir or os.environ.get("QPYM2_DATA_DIR")
    if resolved_data_dir:
        candidate = Path(resolved_data_dir).expanduser().resolve() / "config"
        if candidate.is_dir():
            return candidate, "data_dir"

    cwd_candidate = Path.cwd() / "config"
    if cwd_candidate.is_dir():
        return cwd_candidate.resolve(), "cwd"

    return (get_repo_root() / "config").resolve(), "repo"


def compose_raw(
    environment: Optional[str] = None,
    staging: Optional[str] = None,
    analysis: Optional[str] = None,
    execution_profile: Optional[str] = None,
    overrides: Optional[List[str]] = None,
    config_name: str = "config",
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> DictConfig:
    """Statelessly compose raw Hydra ``DictConfig`` without touching mutable class state."""
    resolved_config_dir, config_source = resolve_config_dir(
        config_dir=config_dir, data_dir=data_dir
    )
    if config_source == "cwd":
        logger.warning(
            "Using './config' as the configuration directory. Pass "
            "--config-dir or set QPYM2_CONFIG_DIR to silence this warning."
        )

    if not resolved_config_dir.exists():
        raise FileNotFoundError(f"Config directory not found: {resolved_config_dir}")

    override_list: List[str] = []
    if environment is not None:
        override_list.append(f"environments={environment}")
    if staging is not None:
        override_list.append(f"staging={staging}")
    if analysis is not None:
        override_list.append(f"analysis={analysis}")
    if execution_profile is not None:
        override_list.append(f"execution_profiles={execution_profile}")
    if overrides:
        override_list.extend(overrides)

    GlobalHydra.instance().clear()
    try:
        with initialize_config_dir(
            version_base=None,
            config_dir=str(resolved_config_dir.absolute()),
        ):
            cfg = compose(config_name=config_name, overrides=override_list)
            logger.debug("Loaded config with overrides: %s", override_list)
            return cfg
    except Exception as exc:
        logger.error("Failed to load config: %s", exc)
        raise


def list_options(
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> dict:
    """List available Hydra tier options from the resolved config directory."""
    resolved_dir, _ = resolve_config_dir(config_dir=config_dir, data_dir=data_dir)

    def _list_subdir(subdir_name: str) -> List[str]:
        path = resolved_dir / subdir_name
        if not path.exists() or not path.is_dir():
            return []
        return [p.stem for p in sorted(path.glob("*.yaml"))]

    return {
        "environments": _list_subdir("environments"),
        "staging": _list_subdir("staging"),
        "analysis": _list_subdir("analysis"),
        "execution_profiles": _list_subdir("execution_profiles"),
    }


def get_default_selections(
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> dict:
    """Read ``config.yaml`` defaults and return default tier selections."""
    resolved_dir, _ = resolve_config_dir(config_dir=config_dir, data_dir=data_dir)
    config_file = resolved_dir / "config.yaml"
    defaults: Dict[str, Optional[str]] = {
        "environment": None,
        "staging": None,
        "analysis": None,
        "execution_profile": None,
    }
    if not config_file.exists():
        return defaults

    try:
        cfg = OmegaConf.load(str(config_file))
        for entry in cfg.get("defaults", []):
            if isinstance(entry, (dict, DictConfig)):
                for k, v in dict(entry).items():
                    if k == "environments":
                        defaults["environment"] = v
                    elif k == "staging":
                        defaults["staging"] = v
                    elif k == "analysis":
                        defaults["analysis"] = v
                    elif k == "execution_profiles":
                        defaults["execution_profile"] = v
    except Exception:
        pass
    return defaults


@dataclass(frozen=True)
class Config:
    """Top-level typed configuration bundle built once at an entry point."""

    paths: Layout
    stage: Staging
    model: Model
    run: Run
    models: Mapping[str, Model]
    pipeline_version: str = "0.6.0"

    def get_model(self, model_key: Optional[str] = None) -> Model:
        """Return the selected ``Model`` or look up another configured model by key."""
        if model_key in (None, "default"):
            return self.model
        if model_key not in self.models:
            raise KeyError(
                f"model_key '{model_key}' not found in configured models. "
                f"Available models: {list(self.models.keys())}"
            )
        return self.models[model_key]


def from_cfg(
    cfg: DictConfig,
    model_key: Optional[str] = "default",
    *,
    require_staging_contract: bool = False,
) -> Config:
    """Convert a composed Hydra ``DictConfig`` into a resolved typed ``Config``."""
    paths = Layout.from_cfg(cfg)
    stage = Staging.from_cfg(cfg, paths=paths, require_contract=require_staging_contract)
    resolved_key = resolve_model_key(cfg, model_key)

    models_dict: Dict[str, Model] = {}
    for key in cfg.models.keys():
        val = cfg.models[key]
        if isinstance(val, str):
            continue
        models_dict[str(key)] = Model.from_cfg(cfg, model_key=str(key))

    if resolved_key not in models_dict:
        models_dict[resolved_key] = Model.from_cfg(cfg, model_key=resolved_key)

    pipeline_sec = getattr(cfg, "pipeline", None)
    pipeline_version = (
        str(getattr(pipeline_sec, "version", "0.6.0")) if pipeline_sec is not None else "0.6.0"
    )

    return Config(
        paths=paths,
        stage=stage,
        model=models_dict[resolved_key],
        run=Run.from_cfg(cfg),
        models=models_dict,
        pipeline_version=pipeline_version,
    )


def load(
    environment: Optional[str] = None,
    staging: Optional[str] = None,
    analysis: Optional[str] = None,
    execution_profile: Optional[str] = None,
    model_key: Optional[str] = "default",
    overrides: Optional[List[str]] = None,
    config_name: str = "config",
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
    require_staging_contract: bool = False,
) -> Config:
    """Compose Hydra configuration and return a resolved typed ``Config``."""
    raw = compose_raw(
        environment=environment,
        staging=staging,
        analysis=analysis,
        execution_profile=execution_profile,
        overrides=overrides,
        config_name=config_name,
        config_dir=config_dir,
        data_dir=data_dir,
    )
    return from_cfg(
        raw,
        model_key=model_key,
        require_staging_contract=require_staging_contract,
    )

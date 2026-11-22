"""Hydra Configuration Adapter for QPyM2 (compatibility wrapper over ``qpym2.cfg.load``)."""

import logging
from pathlib import Path
from typing import List, Optional, Union

from omegaconf import DictConfig, OmegaConf

from qpym2.cfg.layout import (
    get_cuore_data_root,
    get_data_root,
    get_repo_root,
    resolve_data_path,
    resolve_path,
    resolve_repo_path,
)
from qpym2.cfg.load import (
    compose_raw,
    get_default_selections as _get_default_selections,
    list_options as _list_options,
    resolve_config_dir,
)

logger = logging.getLogger(__name__)

__all__ = [
    "HydraConfigManager",
    "get_config",
    "get_repo_root",
    "resolve_path",
    "resolve_repo_path",
    "resolve_config_dir",
    "get_data_root",
    "get_cuore_data_root",
    "resolve_data_path",
]


class HydraConfigManager:
    """Compatibility wrapper around stateless loaders in ``qpym2.cfg.load``."""

    _config_dir: Optional[Path] = None

    @classmethod
    def _get_config_dir(cls) -> Path:
        if cls._config_dir is None:
            cls._config_dir = get_repo_root() / "config"
        return cls._config_dir

    @classmethod
    def set_config_dir(cls, config_dir: Union[str, Path]) -> None:
        """Override the config directory path."""
        cls._config_dir = Path(config_dir)

    @classmethod
    def get_config(
        cls,
        environment: Optional[str] = None,
        staging: Optional[str] = None,
        analysis: Optional[str] = None,
        hyperparams: Optional[str] = None,
        overrides: Optional[List[str]] = None,
        config_name: str = "config",
        config_dir: Union[str, Path, None] = None,
        data_dir: Union[str, Path, None] = None,
        execution_profile: Optional[str] = None,
    ) -> DictConfig:
        """Load configuration with optional overrides."""
        if hyperparams is not None:
            logger.debug("hyperparams argument is deprecated and ignored.")
        effective_config_dir = cls._config_dir if cls._config_dir is not None else config_dir
        return compose_raw(
            environment=environment,
            staging=staging,
            analysis=analysis,
            execution_profile=execution_profile,
            overrides=overrides,
            config_name=config_name,
            config_dir=effective_config_dir,
            data_dir=data_dir,
        )

    @classmethod
    def get_config_dict(cls, **kwargs) -> dict:
        """Load configuration and convert to plain Python dict."""
        cfg = cls.get_config(**kwargs)
        return OmegaConf.to_container(cfg, resolve=True)

    @classmethod
    def print_config(cls, cfg: Optional[DictConfig] = None, **kwargs) -> None:
        """Print configuration in YAML format."""
        if cfg is None:
            cfg = cls.get_config(**kwargs)
        print(OmegaConf.to_yaml(cfg))

    @classmethod
    def list_options(cls) -> dict:
        """List available config options from the config directory."""
        return _list_options(config_dir=cls._get_config_dir())

    @classmethod
    def get_default_selections(cls) -> dict:
        """Read the base ``config.yaml`` defaults and return default selections."""
        return _get_default_selections(config_dir=cls._get_config_dir())


def get_config(
    environment: Optional[str] = None,
    staging: Optional[str] = None,
    analysis: Optional[str] = None,
    hyperparams: Optional[str] = None,
    overrides: Optional[List[str]] = None,
    config_name: str = "config",
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
    execution_profile: Optional[str] = None,
) -> DictConfig:
    """Shortcut for ``HydraConfigManager.get_config()``."""
    return HydraConfigManager.get_config(
        environment=environment,
        staging=staging,
        analysis=analysis,
        hyperparams=hyperparams,
        overrides=overrides,
        config_name=config_name,
        config_dir=config_dir,
        data_dir=data_dir,
        execution_profile=execution_profile,
    )

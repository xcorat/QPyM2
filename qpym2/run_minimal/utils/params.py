"""Params-file loading and config-directory discovery."""

import os
import runpy
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Optional, Union


PARAMS_ENV_VAR = "QPYM2_PARAMS"

REQUIRED_PARAMS = (
    "ENVIRONMENT",
    "STAGING",
    "ANALYSIS",
    "EXECUTION_PROFILE",
    "CONFIG_DIR",
    "OVERRIDES",
    "MODEL_KEY",
    "CO_CUT",
    "NDBD_CUTOFF",
    "CO_SHIFT",
    "CO_SHIFTS",
    "NDBD_SHIFT",
    "SKIP_ROI",
    "BLINDED",
    "PRIOR_WIDTH",
    "MKCHAIN_SAMPLES",
    "STUDY_NAME",
    "STUDY_DIR",
    "POINT_ID",
    "TASK_ID",
    "OUTPUT_DIR",
    "OUTPUT_CSV",
    "SEED",
    "CHAINS",
    "DRAWS",
    "TUNE",
    "TARGET_ACCEPT",
    "SINGLE_CORE",
    "N_FITS",
    "WORKERS",
    "MAX_TASKS_PER_CHILD",
    "FAIL_FAST",
    "SAVE_SUMMARY",
    "BIAS_MIN",
    "BIAS_MAX",
    "BIAS_XMIN",
    "SAVE_BIAS_CALIBRATION",
    "REFERENCE_NC",
    "SAVE_VALIDATION_SUMMARY",
    "SAVE_TRACE",
    "RESUME",
    "OVERWRITE",
    "DRY_RUN",
)


def validate_params(p: Any) -> Any:
    """Raise if a loaded params object is missing required names."""
    missing = [name for name in REQUIRED_PARAMS if not hasattr(p, name)]
    if missing:
        raise ValueError(f"Params object is missing required values: {', '.join(missing)}")
    return p


def inherit_params(path: Union[str, Path]) -> dict:
    """Load values from a base params file for a generated task params file."""
    values = runpy.run_path(str(Path(path).expanduser().resolve()))
    return {key: value for key, value in values.items() if not key.startswith("__")}


def load_params(
    default_path: Optional[Union[str, Path]] = None,
    *,
    env_var: str = PARAMS_ENV_VAR,
) -> SimpleNamespace:
    """Load a params file into ``p``.

    Precedence:
        1. ``QPYM2_PARAMS`` environment variable (filesystem path)
        2. ``default_path``

    Relative paths are resolved against the current working directory.
    """
    raw = os.environ.get(env_var)
    selected = raw if raw else default_path
    if selected is None:
        raise ValueError(f"No params file selected. Set {env_var} or pass default_path=...")

    path = Path(selected).expanduser()
    if not path.is_absolute():
        path = Path.cwd() / path
    if not path.is_file():
        raise FileNotFoundError(f"Params file not found: {path}")

    values = runpy.run_path(str(path))
    p = SimpleNamespace(**{key: value for key, value in values.items() if not key.startswith("__")})
    p.params_path = path
    p.params_dir = path.parent
    return validate_params(p)


def resolve_config_dir(p: Any) -> Optional[Path]:
    """Resolve the config directory from params, or discover it next to the params file.

    Precedence:
        1. ``p.CONFIG_DIR`` when set
        2. the nearest ancestor of the params file containing ``config/config.yaml``
        3. ``None`` (let :func:`qpym2.cfg.load.load` use its usual fallback)
    """
    configured = getattr(p, "CONFIG_DIR", None)
    if configured:
        return Path(configured).expanduser()

    params_path = getattr(p, "params_path", None)
    if params_path is None:
        return None

    start = Path(params_path).resolve().parent
    for parent in (start, *start.parents):
        candidate = parent / "config"
        if (candidate / "config.yaml").is_file():
            return candidate
    return None

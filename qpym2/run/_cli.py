"""Small argparse helpers shared by command-line runners."""

import argparse
from typing import Any, Dict, Optional

from qpym2.cfg.load import Config, load
from qpym2.cfg.point import Point, normalize_blinded, normalize_optional_str
from qpym2.cfg.run import Run

_SAMPLER_OVERRIDE_KEYS = (
    "chains",
    "draws",
    "tune",
    "target_accept",
    "single_core",
    "save_trace",
)


def add_config_args(parser):
    """Add common Hydra configuration selection arguments."""
    parser.add_argument("-e", "--environment", default=None, help="Hydra environment config name.")
    parser.add_argument("--staging", default=None, help="Hydra staging config name.")
    parser.add_argument("-a", "--analysis", default=None, help="Analysis config name.")
    parser.add_argument(
        "--config-dir",
        default=None,
        help="Optional path to custom config directory.",
    )
    parser.add_argument(
        "-o",
        "--override",
        dest="overrides",
        action="append",
        default=None,
        help="Hydra dotlist override (repeatable).",
    )
    return parser


def add_fit_args(parser):
    """Add fit configuration and prior selection arguments."""
    parser.add_argument(
        "--execution-profile",
        default=None,
        help="Execution profile config name (default: selected by config).",
    )
    parser.add_argument(
        "--prior-width",
        choices=["5sig", "10sig", "syst", "2syst"],
        default=None,
        help="Prior width mode (default: selected model config).",
    )
    parser.add_argument(
        "--mkchain-samples",
        type=int,
        default=None,
        help="Number of JAGS chain samples for prior generation (default: selected model config).",
    )
    return parser


def add_model_point_args(
    parser,
    *,
    model_default=None,
    co_cut_default=None,
    ndbd_cutoff_default=None,
):
    """Add common model and cut selection arguments."""
    parser.add_argument(
        "-m",
        "--model-key",
        "--model",
        dest="model_key",
        default=model_default,
        help="Model key from the analysis config.",
    )
    parser.add_argument("--co-cut", default=co_cut_default, help="Co-60 cut key or expression.")
    parser.add_argument(
        "--ndbd-cutoff",
        default=ndbd_cutoff_default,
        help="NDBD cutoff key or expression.",
    )
    return parser


def add_point_args(parser, *, include_suffix: bool = True):
    """Add shift, ROI exclusion, blinding, and optional suffix arguments."""
    parser.add_argument(
        "--co-shift",
        type=float,
        default=0.0,
        help="Co-60 energy scale shift in keV.",
    )
    parser.add_argument(
        "--ndbd-shift",
        type=float,
        default=0.0,
        help="NDBD energy scale shift in keV.",
    )
    parser.add_argument(
        "--skip-roi",
        nargs=2,
        type=float,
        metavar=("MIN", "MAX"),
        default=None,
        help="Exclude energy range from fit (e.g. --skip-roi 2515 2535).",
    )
    parser.add_argument(
        "--blinded",
        nargs="?",
        const=True,
        default=False,
        help="Fit blinded observed data (flag or custom dataset identifier).",
    )
    if include_suffix:
        parser.add_argument(
            "--suffix",
            default=None,
            help="Optional filename suffix for fit output (e.g. d40k -> fit_<UUID>_d40k.h5).",
        )
    return parser


def add_sampler_args(parser):
    """Add sampling options; omitted values inherit from the execution profile."""
    parser.add_argument(
        "--chains",
        type=int,
        default=argparse.SUPPRESS,
        help="Number of MCMC chains (default: execution profile).",
    )
    parser.add_argument(
        "--draws",
        type=int,
        default=argparse.SUPPRESS,
        help="MCMC draws per chain (default: execution profile).",
    )
    parser.add_argument(
        "--tune",
        type=int,
        default=argparse.SUPPRESS,
        help="Tuning steps (default: execution profile).",
    )
    parser.add_argument(
        "--target-accept",
        type=float,
        default=argparse.SUPPRESS,
        help="Sampler target acceptance (default: execution profile).",
    )
    parser.add_argument(
        "--single-core",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
        help="Run sampling with one core (otherwise use the execution profile).",
    )
    parser.add_argument(
        "--save-trace",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
        help="Persist the posterior trace (otherwise use the execution profile).",
    )
    return parser


def load_from_args(args, *, require_staging_contract: bool = False) -> Config:
    """Load typed ``Config`` bundle from parsed CLI arguments."""
    return load(
        environment=getattr(args, "environment", None),
        staging=getattr(args, "staging", None),
        analysis=getattr(args, "analysis", None),
        execution_profile=getattr(args, "execution_profile", None),
        model_key=getattr(args, "model_key", None) or "default",
        overrides=getattr(args, "overrides", None),
        config_dir=getattr(args, "config_dir", None),
        require_staging_contract=require_staging_contract,
    )


def sampler_overrides_from_args(args) -> Dict[str, Any]:
    """Extract explicitly supplied sampler/trace CLI overrides."""
    return {
        key: getattr(args, key)
        for key in _SAMPLER_OVERRIDE_KEYS
        if hasattr(args, key) and getattr(args, key) is not None
    }


def resolve_run_args(args, run: Run) -> Run:
    """Apply explicitly provided CLI sampler/trace options onto a ``Run`` instance."""
    return run.with_overrides(**sampler_overrides_from_args(args))


def point_from_args(
    args,
    *,
    co_shift: Optional[float] = None,
    ndbd_shift: Optional[float] = None,
) -> Point:
    """Build an immutable ``Point`` from parsed CLI arguments."""
    skip_roi_raw = getattr(args, "skip_roi", None)
    eff_co_shift = co_shift if co_shift is not None else getattr(args, "co_shift", 0.0)
    eff_ndbd_shift = ndbd_shift if ndbd_shift is not None else getattr(args, "ndbd_shift", 0.0)
    return Point(
        co_cut=normalize_optional_str(getattr(args, "co_cut", None)),
        ndbd_cutoff=normalize_optional_str(getattr(args, "ndbd_cutoff", None)),
        co_shift=0.0 if eff_co_shift is None else float(eff_co_shift),
        ndbd_shift=0.0 if eff_ndbd_shift is None else float(eff_ndbd_shift),
        skip_roi=tuple(float(v) for v in skip_roi_raw) if skip_roi_raw else None,
        blinded=normalize_blinded(getattr(args, "blinded", False)),
        suffix=normalize_optional_str(getattr(args, "suffix", None)),
    )


def resolve_sampler_args(args, cfg):
    """Resolve explicitly supplied sampling options against a ``Config``, ``Run``, or ``DictConfig``."""
    if isinstance(cfg, Run):
        base = cfg
    elif isinstance(cfg, Config):
        base = cfg.run
    else:
        base = Run.from_cfg(cfg)
    resolved = resolve_run_args(args, base)
    return {
        "chains": resolved.chains,
        "draws": resolved.draws,
        "tune": resolved.tune,
        "target_accept": resolved.target_accept,
        "single_core": resolved.single_core,
        "save_trace": resolved.save_trace,
    }

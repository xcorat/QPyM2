"""
Create fit input HDF5 files from staging ROOT files for M2 analysis.

Fit inputs contain histogrammed data and MC components in 2D u,v space,
prepared for Bayesian fitting with PyMC.

Usage:
    python run_create_input.py [--environment ENV] [--analysis ANALYSIS]
    python run_create_input.py --co-cut gamma10_v150 --ndbd-cutoff u1740 --co-shifts 0.8 1.0 1.2
    python run_create_input.py --ndbd-syst  # Create NDBD systematic variations
"""

import argparse
import time

from qpym2.cfg.hydra_adapter import get_config
from qpym2.cfg.config_builders import (
    get_jags_path, build_input_config, build_write_config, get_h2uv_model,
    get_model_cut_dicts,
)
from qpym2.cfg.model_utils import build_model_grid
from qpym2.cfg.params_grid import ALL_CO_CUTS, ALL_NDBD_CUTS, ALL_CO_SHIFTS
from qpym2.fit.create_m2uv import create_input
from qpym2.fit.params import model_cfg
from qpym2.utils.logging import debug

def parse_args():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(
        description='Create fit input HDF5 files from staging ROOT files.',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run with default tech_note environment
  python run_create_input.py

  # Run with specific environment and analysis profile
  python run_create_input.py --environment production --analysis threshold_350

  # Run one (co_cut, ndbd_cutoff) point with multiple co_shifts (SLURM mode)
  python run_create_input.py --co-cut gamma10_v150 --ndbd-cutoff u1740 --co-shifts 0.8 1.0 1.2

  # Create NDBD systematic variations
  python run_create_input.py --ndbd-syst
        """
    )

    parser.add_argument(
        '--environment', '-e',
        default=None,
        help='Environment name (default from config: local)'
    )
    parser.add_argument(
        '--analysis', '-a',
        default=None,
        help='Analysis profile name (default from config: base)'
    )
    parser.add_argument(
        '--model-key', '-m',
        default='default',
        help='Model key in config/analysis/ (default: default)'
    )

    parser.add_argument(
        '--ndbd-syst',
        action='store_true',
        help='Create NDBD systematic variations'
    )

    parser.add_argument(
        '--blinded',
        action='store_true',
        help='Use blinded data (TO BE IMPLEMENTED)'
    )

    # Single grid-point args (for SLURM array parallelism)
    parser.add_argument(
        '--co-cut',
        default=None,
        help='Single co_cut value (e.g. gamma10_v150).'
    )
    parser.add_argument(
        '--ndbd-cutoff',
        default=None,
        help='Single ndbd_cutoff value (e.g. u1740)'
    )
    parser.add_argument(
        '--co-shifts',
        nargs='+',
        type=float,
        default=None,
        help='One or more co_shift values (e.g. 0.8 1.0 1.2). '
             'Shared ROOT reads are cached across shifts within the same task.'
    )

    return parser.parse_args()

def main(args=None):
    """Create fit input files for main analysis."""
    if args is None:
        args = parse_args()

    # Load Hydra configuration
    config = get_config(
        environment=args.environment,
        analysis=args.analysis
    )

    jags_fpath, input_cfg, write_cfg, h2uv_model = _build_input_context(
        config, model_key=args.model_key
    )
    co_cuts_dict, ndbd_cuts_dict = get_model_cut_dicts(config)

    if args.blinded:
        print('WARNING: Blinded data mode is TO BE IMPLEMENTED.')
        # TODO: Enable blinded mode properly
        # Note: This requires proper implementation in create_input

    # Single grid-point mode (for SLURM array jobs)
    single_point = (args.co_cut is not None or args.ndbd_cutoff is not None
                    or args.co_shifts is not None)
    if single_point:
        co_cuts      = [args.co_cut]
        ndbd_cutoffs = [args.ndbd_cutoff]
        co_shifts    = args.co_shifts if args.co_shifts is not None else [0.0]
    else:
        # Default grid (full-grid / single-node mode)
        co_cuts      = ALL_CO_CUTS[3:4]    # ['gamma10_v150']
        ndbd_cutoffs = ALL_NDBD_CUTS[2:3]  # ['u1740']
        co_shifts    = ALL_CO_SHIFTS[3:]   # [0.8, 1.0, 1.2, 1.5]

    fit_models = build_model_grid(
        h2uv_model,
        co_cuts,
        ndbd_cutoffs,
        co_shifts,
        co_cuts_dict=co_cuts_dict,
        ndbd_cuts_dict=ndbd_cuts_dict,
    )

    # Create fit inputs — shared cache avoids re-reading ROOT files
    # for components whose (fpath, defs, filters) are identical across co_shifts.
    hist_cache = {}
    t_total = time.perf_counter()
    for fit_cfg in fit_models.cfg.values.flatten():
        debug('running:', fit_cfg['name'])
        t0 = time.perf_counter()
        create_input(fit_cfg, input_cfg, jags_fpath, fit_name=None,
                     write_cfg=write_cfg, hist_cache=hist_cache)
        print(f"  [{fit_cfg['name']}] done in {time.perf_counter() - t0:.1f}s")
    print(f"Total time: {time.perf_counter() - t_total:.1f}s")


def _build_input_context(config, model_key='default'):
    """Resolve the Hydra config values needed by input creation."""
    return (
        get_jags_path(config),
        build_input_config(config, model_key=model_key),
        build_write_config(config),
        get_h2uv_model(config, model_key=model_key),
    )


def main_blinded():
    """Create fit input files for blinded analysis.

    TODO: This function needs proper testing and blinded data implementation.
    """
    print('WARNING: Blinded input creation is TO BE IMPLEMENTED.')
    raise SystemExit(1)


def ndbd_syst_main(args=None):
    """Create NDBD systematic variation inputs."""
    if args is None:
        args = parse_args()

    # Load Hydra configuration
    analysis = args.analysis if args.analysis else args.environment
    cfg = get_config(
        environment=args.environment,
        analysis=analysis
    )

    jags_fpath, input_cfg, write_cfg, h2uv_model = _build_input_context(cfg)

    # Fixed model configuration with NDBD shift variations
    coc, ndc, cos = 'gamma10_v150', 'u1740', 1.0
    ndbd_shifts = [0, 0.3, 0.5, 0.8, 1, 1.2, 1.5][1:5]

    cfgs = [model_cfg(h2uv_model, co_cut=coc, ndbd_cutoff=ndc, co_shift=cos, ndbd_shift=nds)
            for nds in ndbd_shifts]

    hist_cache = {}
    for fit_cfg in cfgs:
        debug('running:', fit_cfg['name'])
        create_input(fit_cfg, input_cfg, jags_fpath, fit_name=None,
                     write_cfg=write_cfg, hist_cache=hist_cache)


if __name__ == '__main__':
    args = parse_args()

    if args.ndbd_syst:
        ndbd_syst_main(args)
    elif args.blinded:
        main_blinded()
    else:
        main(args)

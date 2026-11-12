# QPyM2 — CUORE M2 Analysis Framework

Framework for the CUORE Multiplicity-2 (M2) analysis: staging raw ROOT data,
building histogram fit inputs, running PyMC Bayesian fits, and producing
systematics, toy/sensitivity/bias studies, and plots.

## Overview

The pipeline is driven by per-stage parameter grids (TSV files) whose rows are
executed on NERSC Perlmutter via SLURM array jobs (or locally for testing):

```
raw ROOT ─► staging ROOT ─► input.h5 ─► fit.nc/.h5 ─► systematics ─► toys/sens/bias ─► plots
```

- Package: `qpym2/` (Python). Config: Hydra + OmegaConf. CLIs: `argparse`.
- HPC: NERSC Perlmutter via `scripts/slurm/*.slurm` + `scripts/run_job.sh`.

## Installation

On NERSC Perlmutter, create and install the environment from the repository root:

```bash
module load python
conda create --prefix /global/u2/x/xcorat/Software/conda/v06 python=3.11 pip
conda activate /global/u2/x/xcorat/Software/conda/v06
python -m pip install -e ".[test]"
```

## Setup

Activate the environment with `activate.sh` (NERSC uses the `v06` prefix above;
other environments use the local micromamba setup):

```bash
source activate.sh
```

See [`docs/setup.md`](docs/setup.md) for details and validation steps.

## Data directory

Initialize a data directory with the selected environment and analysis
configuration, then run the pipeline from that directory. The data directory
argument is required; use `.` explicitly to initialize the current directory.
Output folders such as `staging/` and `fit_data/` are created by the run scripts
when needed.

```bash
bash scripts/setup_data_dir.sh -e nersc -a base /path/to/m2-data
cd /path/to/m2-data
python -m qpym2.run.run_create_staging -e nersc -a base
```

See [`scripts/README.md`](scripts/README.md) for all setup options, including
copying example study configurations.

## Quickstart

```bash
source activate.sh

# Generate a fit parameter grid
python scripts/gen_params.py fit --environment m2v5-1 --analysis tech_note \
    --chains 8 --draws 20000 --prior-width 2syst

# Run one stage locally
python -m qpym2.run.run_create_staging -e m2v5-1 -a tech_note
python -m qpym2.run.run_create_input   -e m2v5-1 -a tech_note
python -m qpym2.run.run_single_fit -e m2v5-1 -a tech_note \
    --co-cut None --ndbd-cutoff None --co-shift 0.0 --chains 8 --draws 20000

# Submit to SLURM
bash scripts/submit.sh fit --chains 8 --draws 20000
```

See [`scripts/README.md`](scripts/README.md) for the full SLURM command
reference.

## Testing

```bash
pytest -m "not integration"   # pure tests (no data/ROOT required)
pytest -m integration         # requires configured env + NERSC data
```

Some tests are currently known-broken; see the testing section of
[`AGENTS.md`](AGENTS.md).

## Documentation

- [`AGENTS.md`](AGENTS.md) — architecture, commands, conventions, gotchas
  (also nested in `qpym2/`, `config/`, `scripts/`, `notebooks/`).
- [`docs/setup.md`](docs/setup.md) — installation and environment validation.
- [`docs/v0.6-storage-and-config-guide.md`](docs/v0.6-storage-and-config-guide.md) — v0.6 storage architecture, 4-tier config, and fit runners.
- [`config/README.md`](config/README.md) — configuration layout.
- [`scripts/README.md`](scripts/README.md) — parameter grids and job submission.

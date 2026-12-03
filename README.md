# QPyM2 — CUORE M2 Analysis Framework

Framework for the CUORE Multiplicity-2 (M2) analysis: staging raw ROOT data,
building identity-addressed HDF5 fit inputs, running PyMC Bayesian fits, and
executing systematic, toy/sensitivity/bias studies and rate marginalisation.

## Overview

The v0.6 pipeline uses deterministic geometry- and UUID-encoded storage under
`fit_data/` and declarative `study.yaml` workflows orchestrated by the split
study runners `run_study_local`, `run_study_batch`, and `run_study_collect`:

```
raw ROOT ─► staging/*.root ─► fit_data/<coords>/input/*.h5 ─► fit_data/<coords>/output/fit_<UUID>.h5/.nc ─► studies/<name>/...
```

- Package: `qpym2/` (Python). Config: 4-tier Hydra + OmegaConf loaded via `qpym2.cfg.load()`. CLIs: `argparse`.
- HPC: NERSC Perlmutter via `scripts/staging.slurm` + `scripts/submit_staging.sh`.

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

# 1. Preview staging plan locally (pass --execute to write staged ROOT files)
python -m qpym2.run.run_create_staging -e local

# 2. Preview / generate source templates and observed data for a fit point
python -m qpym2.run.run_create_inputs -e local -a base -m tech_note_200 \
    --co-cut gamma10_v150 --ndbd-cutoff u1740 --co-shifts 0.0 0.8 1.0 1.2 --dry-run

# 3. Preview / run a single Bayesian storage fit
python -m qpym2.run.run_fit -e local -a base -m tech_note_200 \
    --co-shift 0.8 --dry-run

# 4. Inspect and run a declarative study locally
python -m qpym2.run.run_study_local -s studies/example_fit_study --plan
python -m qpym2.run.run_study_local -s studies/example_fit_study --collect

# 5. Or emit/submit SLURM arrays for the same plan, then collect results
python -m qpym2.run.run_study_batch -s studies/example_fit_study --submit
python -m qpym2.run.run_study_collect -s studies/example_fit_study --strict
```

Only `type: fit` studies are currently loadable; the other `studies/example_*`
directories are legacy campaign configs that the current study loader rejects.
Both `run_create_inputs` and `run_fit` default `-m` to `default`, so pass
`-m tech_note_200` (or your configured model key) explicitly.

In Python, resolve configuration once at the entry point via `qpym2.cfg.load()`:

```python
from qpym2.cfg import load

cfg = load(environment="local", model_key="tech_note_200")
# cfg.paths (Layout), cfg.stage (Staging), cfg.model (Model), cfg.run (Run)
# cfg.get_model(other_key) builds and validates another configured model on demand
```

Submit staging jobs on NERSC Perlmutter with `bash scripts/submit_staging.sh`
(see [`scripts/README.md`](scripts/README.md)).

## Testing

```bash
pytest -m "not integration"   # pure tests (no external NERSC data required)
pytest -m integration         # requires configured env + NERSC data
```

## Documentation

- [`AGENTS.md`](AGENTS.md) — architecture, commands, conventions, gotchas
  (also nested in `qpym2/`, `config/`, `scripts/README.md`, `notebooks/`).
- [`docs/setup.md`](docs/setup.md) — installation and environment validation.
- [`docs/analysis/README.md`](docs/analysis/README.md) — step-by-step analysis workflow notes, including systematics campaigns and bias calibration.
- [`docs/v0.6-storage-and-config-guide.md`](docs/v0.6-storage-and-config-guide.md) — v0.6 storage architecture, 4-tier config, studies, and fit runners.
- [`docs/v0.6-systematics-study-guide.md`](docs/v0.6-systematics-study-guide.md) — systematics methodology, `study.yaml` schemas, and rate marginalisation. See [`docs/analysis/systematic-variations.md`](docs/analysis/systematic-variations.md) for the current step-6 runbook.
- [`config/config_guide.md`](config/config_guide.md) & [`config/README.md`](config/README.md) — configuration tiers and typed API guide.
- [`scripts/README.md`](scripts/README.md) — data-dir setup and staging job submission.

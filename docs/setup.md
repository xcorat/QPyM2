# Setup/Installation steps

## Setup conda environment

The local environment is managed using **micromamba** with packages installed under `/data/cuore/conda`.

### 1. Create micromamba environment
```bash
export MAMBA_ROOT_PREFIX=/data/cuore/conda
export XDG_CACHE_HOME=/data/cuore/conda/cache
/data/cuore/bin/micromamba create -f environment.yml -y
```

### 2. Activate environment
In each new shell:
```bash
source ./activate.sh
```

Or manually:
```bash
export MAMBA_ROOT_PREFIX=/data/cuore/conda
export XDG_CACHE_HOME=/data/cuore/conda/cache
eval "$(/data/cuore/bin/micromamba shell hook --shell bash)"
micromamba activate qpym2
```

The package itself is installed editable (`pip install -e .`).

### 3. Validate
```bash
python -c "import ROOT, pymc, qpym2; print('PyROOT works! ROOT version:', ROOT.gROOT.GetVersion(), 'PyMC:', pymc.__version__)"
```

## Required dependencies

The core analysis code uses dependencies declared in `environment.yml`:
**PyTables** (`tables`), **xarray**, **netcdf4**, **h5py**, and **PyMC / PyTensor / ArviZ**.

## Running tests

```bash
# Pure tests — no external NERSC data required
pytest -m "not integration"

# Integration tests — require the configured environment and NERSC data
pytest -m integration
```

## Smoke test

Run no-write previews locally before executing writes or submitting to SLURM (activate environment first):

```bash
source ./activate.sh

python -m qpym2.run.run_create_staging -e local
python -m qpym2.run.run_create_storage_inputs -e local -a base -m tech_note_200 --dry-run
python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 --co-shift 0.0 --dry-run
python -m qpym2.run.run_study --study-dir studies/example_co_shift --check-inputs
```

For the HPC workflow see [`scripts/README.md`](../scripts/README.md).

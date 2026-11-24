# AGENTS.md — QPyM2

Guidance for AI coding agents working in this repository.

## What this is

QPyM2 is the CUORE Multiplicity-2 (M2) analysis framework. It converts raw ROOT
data into staged ROOT files, builds histogram fit inputs, runs PyMC Bayesian
fits, and produces systematics / toy / sensitivity / bias studies and plots.

Language: Python (`qpym2` package, ~20k LOC). Config: Hydra + OmegaConf.
CLIs: stdlib `argparse`. HPC: NERSC Perlmutter via SLURM.

## Environment

- Activate the environment with `source activate.sh` (sets up micromamba under `/data/cuore/conda` and activates `qpym2`).
- `python` is **not** guaranteed to be on `PATH` in a bare shell — run `source activate.sh` first. The package is installed editable (`pip install -e .`).
- Hard requirements: **PyROOT/ROOT**, **PyMC >= 5.25 + PyTensor + ArviZ**,
  `pandas` (PyTables/`tables`), `h5py`, `netcdf4`, `matplotlib`, `scipy`.
  `tables` and `xarray` are imported by the code but are not declared in
  `setup.py` — do not assume a clean install has them.
- No GPU/CUDA/JAX. All CPU. `numba` is declared but currently unused.
- Data paths point at `/global/cfs/...`. `data/` is a symlink to
  `../../MC/tech_note/`, and `data/`, `output/`, `notebooks/` are gitignored.

## Pipeline

The canonical v0.6 workflow initializes a data directory, builds staged ROOT
files, materializes identity-addressed HDF5 templates and fit outputs under
`fit_data/`, and coordinates sweeps/toys/systematics via declarative `study.yaml`
directories:

```
raw ROOT ─► qpym2.run.run_create_staging (staging/*.root)
         ─► qpym2.run.run_create_storage_inputs (fit_data/.../input/*.h5)
         ─► qpym2.run.run_single_storage_fit (fit_data/.../output/fit_<UUID>.h5/.nc)
         ─► qpym2.run.run_study (studies/<name>/{manifest,.sqlite,results.csv,...})
```

### Canonical v0.6 entry points

| Stage | Entry point | Output |
|---|---|---|
| Data-dir setup | `scripts/setup_data_dir.sh` | initialized data root + configs |
| Staging | `qpym2/run/run_create_staging.py` | staged `uvtree` ROOT + `.staging.json` |
| Staging (SLURM) | `scripts/submit_staging.sh` (`scripts/staging.slurm`) | Perlmutter staging batch job |
| Fit input (storage) | `qpym2/run/run_create_storage_inputs.py` | `fit_data/.../input/*.h5` |
| Fits (storage) | `qpym2/run/run_single_storage_fit.py` | `fit_data/.../output/fit_<UUID>.h5` |
| Studies | `qpym2/run/run_study.py` | `studies/<name>/{results.csv, .sqlite, bias_calibration.json, syst_summary.json}` |
| Plots | `qpym2/plotting/*.py` (library only, called from notebooks/studies) | figures |

Untouched legacy runners (pre-storage / TSV-driven workflow): `qpym2/run/run_create_input.py`,
`run_single_fit.py`, `run_fits.py`, `run_toy_batch.py`, `run_toy_fits.py`,
`run_syst_lss.py`, `run_syst_mc.py`, `run_ndbd_shift_syst.py`.

### Canonical commands

```bash
# Activate env first
source activate.sh

# 0. Initialize a data directory with config tiers
bash scripts/setup_data_dir.sh -e nersc -a base /path/to/m2-data

# 1. Preview or build staging ROOT files (locally or via SLURM)
python -m qpym2.run.run_create_staging -e local
python -m qpym2.run.run_create_staging -e local --execute
bash scripts/submit_staging.sh

# 2. Generate storage inputs and run a single storage fit
python -m qpym2.run.run_create_storage_inputs -e local -a base -m tech_note_200 \
    --co-cut gamma10_v150 --ndbd-cutoff u1740 --co-shifts 0.0 0.8 1.0 1.2 --dry-run
python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 \
    --co-shift 0.8 --save-trace

# 3. Inspect or execute declarative studies
python -m qpym2.run.run_study --study-dir studies/example_co_shift --check-inputs
python -m qpym2.run.run_study --study-dir studies/example_bias_study --check-bias
python -m qpym2.run.run_study --study-dir studies/example_sens_study --check-sens
python -m qpym2.run.run_study --study-dir studies/example_lss_sscl_study --check-syst
python -m qpym2.run.run_study --study-dir studies/example_lss_dq_study --check-syst
```

CLI conventions: every runner uses `parse_args() -> main()`. Shared CLI option
builders and config resolvers (`add_config_args`, `add_fit_args`,
`add_model_point_args`, `add_sampler_args`, `load_from_args`,
`resolve_run_args`, `point_from_args`) live in `qpym2/run/_cli.py`.

## Configuration

Hydra + OmegaConf loaded **programmatically** (not via `@hydra.main` and not
exposed as Hydra CLI flags). `qpym2.cfg.load()` (`from_cfg()` for already-composed
`DictConfig`) composes `config/config.yaml` and returns a typed `Config` bundle
holding `(paths: Layout, stage: Staging, model_key: str, model: Model, run: Run,
model_specs, co_cuts, ndbd_cutoffs)`. Only the requested model is validated;
`cfg.get_model(key)` builds and validates any other configured model on demand.

- Master defaults (`config/config.yaml`): `environments: local`,
  `staging: default`, `analysis: base`, `execution_profiles: nominal`.
- Four live YAML tiers:
  - `config/environments/*.yaml` — infrastructure, paths, `data_root`, `qroot`.
  - `config/staging/*.yaml` — raw-to-staged transform contract (default `broad_preselection: "TotalEnergy >= 2390 && TotalEnergy <= 2570"`).
  - `config/analysis/*.yaml` — physics baseline conventions (`components`, `cuts`, `default_model`, shared `model_defaults`, and named `models.*` overrides with ROI, threshold, binning).
  - `config/execution_profiles/*.yaml` — `run.sampler.*`, `run.single_core`, `fit.save_trace`, and `execution.batch`.
- Point-level cuts, energy shifts, blinding, and ROI exclusions are resolved via
  `qpym2.cfg.point.Point`.
- Legacy pre-v0.6 configs are not shipped; use git history if needed.
- See `config/README.md` and `config/config_guide.md`; live YAML is the source of truth.
- `qpym2/cfg/hydra_adapter.py` and `qpym2/cfg/config_builders.py` remain as thin
  compatibility shims over `qpym2.cfg.load` / typed objects for untouched legacy
  runners. Path resolution is rooted at `infrastructure.data_root` (or `QPYM2_DATA_DIR`).

## Testing

`pyproject.toml` configures pytest: `testpaths = ["qpym2"]`, the `integration`
marker is registered, and the default `addopts` is `-m 'not integration'`. Tests
split into:

- Pure (no external NERSC data): `qpym2/tests/test_cfg_objects.py`,
  `test_config_composition.py`, `test_hydra_adapter.py`, `test_run_cli.py`,
  `test_staging_plan.py`, `test_staging_transforms.py`, `test_staging_writer.py`,
  `test_storage.py`, `test_storage_inputs.py`, `test_storage_fit.py`,
  `test_studies.py`, `test_study_bias.py`, `test_study_sens.py`,
  `test_study_co_shift.py`, `test_study_mc_syst.py`, `test_study_lss_syst.py`,
  `test_study_bm_syst.py`, `test_make_fik_digitize.py`, `test_fit_syst.py`,
  `test_model_grid.py`, `test_run_create_input.py`.
- Integration (`@pytest.mark.integration`): need real config + `/global/...`
  data — `qpym2/tests/test_run_fits.py`.

```bash
pytest -m "not integration"      # pure tests (safe, no data)
pytest -m integration            # requires configured env + NERSC data
```

The suite was pruned so that only tests importing cleanly against the current
tree remain.

## Code conventions

- **Logging**: two coexisting styles. Prefer the custom
  `qpym2.utils.logging` API (`log(level, ...)`, `debug`, global `DEBUG`,
  `start_timer`/`log_elapsed`; levels `< 0` are skipped). A few newer modules use
  stdlib `logging.getLogger(__name__)`. Runners also use `print()`.
- **Docstrings**: Google-style (`Args:` / `Returns:`), with reST `:func:` refs in
  newer modules. Older core modules have minimal docstrings.
- **Types**: inconsistent. Newer modules (`cfg/`, `utils/pool.py`, `io/csv.py`,
  `syst/`) are typed; `fit/`, `models/`, most `io/` are not. No mypy.
- **Errors**: `ValueError` / `FileNotFoundError` / `RuntimeError`; some broad
  `except`. No custom exception hierarchy.
- Do not add comments unless asked. Follow existing module patterns.

## Lint / format

`pyproject.toml` configures ruff (conservative ruleset: `E4,E7,E9,F`). The
`ruff` and `pytest` executables live in the `qpym2` conda env (available after `source activate.sh`).

```bash
ruff check .
ruff format --check .      # apply with: ruff format .
pytest -m "not integration"
pytest -m integration
```

Ruff ignores backup variants (`*.bak`, `*.old`, `*.remove`). Do not do a
repo-wide reformat as part of unrelated changes.

## Legacy cleanup

Stale/broken code was removed from this repository. Do not re-introduce backup
or duplicate variants (`foo copy.py`, `foo.py.old`, `foo.bak`, `*DO_NOT_USE*`);
use git branches or a scratch directory instead.

Canonical modules to prefer: `run/_cli.py`, `run_create_staging.py`,
`run_create_storage_inputs.py`, `run_single_storage_fit.py`, `run_study.py`,
`cfg/load.py`, `cfg/layout.py`, `cfg/staging.py`, `cfg/model.py`, `cfg/point.py`,
`cfg/run.py`, `io/hdf.py`, `io/rdf.py`, `io/staging.py`, `fit/create_m2uv.py`,
`fit/params.py`, `fit/fit.py`, `models/m2.py`, `storage/paths.py`,
`storage/backend.py`, `storage/hasher.py`, `storage/inputs.py`,
`storage/points.py`, `storage/fits.py`, `storage/study.py`,
`studies/point.py`, `studies/study.py`, `studies/assembly.py`,
`studies/toys.py`, `studies/syst_runner.py`, `studies/marginalize.py`.
Compatibility shims for legacy callers: `cfg/hydra_adapter.py`,
`cfg/config_builders.py`; legacy runners: `run_create_input.py`,
`run_single_fit.py`, `run_fits.py`.

## Repository state

Check `git status` / `git diff` before assuming HEAD reflects the working tree.
Never commit unless explicitly asked.

## Nested guidance

See `qpym2/AGENTS.md`, `config/AGENTS.md`, `scripts/README.md`, and
`notebooks/AGENTS.md` for area-specific details.

# QPyM2 Configuration System (v0.6)

QPyM2 uses [Hydra](https://hydra.cc/) + [OmegaConf](https://omegaconf.readthedocs.io/) composed programmatically via `qpym2.cfg.load()` into typed dataclasses (`Config`, `Layout`, `Staging`, `Model`, `Point`, `Run`). Compatibility adapters (`hydra_adapter.py`, `config_builders.py`) remain for untouched legacy runners.

Configuration is structured into decoupled Hydra groups that compose together
into a complete analysis configuration.

---

## Configuration Tiers

```
config/
├── config.yaml              # Master entry point & default composition
├── environments/            # Tier 1: Infrastructure, paths, and system settings
│   ├── base.yaml            # Abstract baseline (paths, output directories, qroot conventions)
│   ├── local.yaml           # Local workstation environment profile (data_root: /data/cuore/Analysis/MC)
│   └── nersc.yaml           # NERSC Perlmutter environment profile (data_root: /global/cfs/...)
├── staging/                 # Tier 2: Staging data contract
│   └── default.yaml         # Raw-to-staged transform contract (cuts, source mappings)
├── analysis/                # Tier 3: Physics baseline & conventions
│   └── base.yaml            # Baseline cuts, component groupings, and named models
└── execution_profiles/      # Run/sampler and batch execution defaults
    └── nominal.yaml         # Default PyMC and SLURM settings
```

### 1. Environments (`config/environments/`)
Controls system-level paths, data roots, raw input directories, and output locations.
- **`base.yaml`**: Declares every directory default (`directories.*`, `output_paths.*`), file naming conventions, and `qroot` ROOT tree definitions. All directory keys are required; a machine config only lists the values it overrides (typically just `data_root` and a few relative paths). Omitting a directory key is a load-time error.
- **`local.yaml`**: Sets `infrastructure.data_root` to local storage (e.g. `/data/cuore/Analysis/MC`) and overrides the relative paths that differ from `base.yaml`.
- **`nersc.yaml`**: Configured for NERSC Perlmutter execution paths under `/global/cfs/...`.

### 2. Staging (`config/staging/`)
Defines the data transformation contract to produce staged ROOT `uvtree` files from raw data.
- **`default.yaml`**: Contains preselection cuts:
  - `broad_preselection`: `"TotalEnergy >= 2390 && TotalEnergy <= 2570"`
  - `base`: `"Multiplicity == 2"`
  - `multiplicity`: `"TimeDiff >= 0 && TimeDiff <= 100e-3"`
  - `data_quality`: `"BaselineQuality == 1 && PulseQuality == 1"`
  And source file match patterns (`bkg_mc`, `ndbd_mc`, `data`).
- *Decoupling principle:* Staging cuts do not depend on downstream model-specific ROI, `co_cut`, `ndbd_cutoff`, binning, or energy shifts.

### 3. Analysis (`config/analysis/`)
Defines the baseline physical definitions and standard cut options:
- **`base.yaml`**: Baseline background MC component groupings (`co60`, `u238`, `th232`, `others`), standard cuts dictionaries (`cuts.co_cuts`, `cuts.ndbd_cutoff`), `default_model`, shared `model_defaults` (`smoothing`, `prior_width`, `mkchain_samples`, `roi.{esum_min, esum_max}`, `cuts.roi_cuts`), and per-model overrides (`models.*`). Smoothing, prior width, and JAGS chain sample count are model-owned.

### 4. Execution profiles (`config/execution_profiles/`)
Defines defaults for sampling and execution resources:
- **`nominal.yaml`**: PyMC sampler settings, trace saving default, and batch/SLURM resource and log-name defaults. It does not own model smoothing or prior-generation settings.

---

## Path Resolution Engine

Paths in configuration are resolved using predictable rules:
1. **Explicit absolute paths**: If a path starts with `/`, it is treated as absolute and passed through unchanged.
2. **Relative paths**: Relative paths are resolved against `infrastructure.data_root` (or the `QPYM2_DATA_DIR` environment variable if set).
3. **Raw inputs**: `directories.*` resolve against `infrastructure.cuore_data_root` when `staging.staging_input_root: "cuore_data_root"`.
4. **Required keys**: Every `directories.*` and `output_paths.*` key has a relative default in `environments/base.yaml` and must be set after composition. `load()` raises `ValueError` listing any missing keys; paths are never inferred in code and nothing is derived from `output_paths.data_dir`.

---

## Programmatic Loading

QPyM2 loads configurations programmatically into typed value objects without `@hydra.main` decorators:

```python
from qpym2.cfg import load
from qpym2.cfg.point import Point

# Load default composition (environments=local, staging=default, analysis=base,
# execution_profiles=nominal)
cfg = load()

# Access resolved paths, staging contract, selected model, and execution defaults
fit_data_dir = cfg.paths.fit_data
h2uv_model = cfg.model.h2uv
mcmc_chains = cfg.run.chains

# Load with environment, model selection, and CLI-style overrides
cfg = load(
    environment="nersc",
    model_key="tech_note_250",
    overrides=["models.tech_note_250.binning.bin_size=1.0"],
)

# Resolve point-level cuts and shift parameters
pt = Point(co_cut="gamma10_v150", ndbd_cutoff="u1740", co_shift=0.8)
resolved_cuts = pt.resolve_cuts(cfg.model)
```

## Legacy Compatibility Shims (`qpym2.cfg.hydra_adapter`, `qpym2.cfg.config_builders`)

Untouched legacy runners (`run_create_input.py`, `run_single_fit.py`, `run_fits.py`, `run_toy_*`, `run_syst_*`) continue to call `HydraConfigManager.get_config` / `get_config` and `qpym2.cfg.config_builders`, which are implemented as thin compatibility shims delegating to the typed config objects.

---

## Legacy Config Preservation

Pre-v0.6 configuration files (which contained coupled `hyperparams/` and `toys/` tiers, as well as per-model environment YAMLs) are not part of the current tree; use git history if they are needed for reference.

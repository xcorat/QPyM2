# QPyM2 Configuration Guide (v0.6)

This guide documents the modern configuration architecture in QPyM2. It reflects the 4-tier Hydra layout in `config/` and the typed configuration layer in `qpym2/cfg/`.

---

## 1. Architecture

QPyM2 uses **Hydra + OmegaConf**, composed programmatically via `qpym2.cfg.load()` into frozen dataclasses (`Config`, `Layout`, `Staging`, `Model`, `Point`, `Run`). The entry point is `config/config.yaml`, which composes four orthogonal tiers:

```yaml
# config/config.yaml
pipeline:
  version: "0.6.1"

defaults:
  - environments: local          # Tier 1: System infrastructure, data roots, output paths
  - staging: default             # Tier 2: Staging data contract (cuts, input patterns)
  - analysis: base               # Tier 3: Physics baseline, cuts, model_defaults, models
  - execution_profiles: nominal  # Tier 4: Sampler and batch execution defaults
  - _self_
```

All tier files use `@package _global_` and standard `.yaml` extensions.

| Tier | Directory | Scope | Example Targets |
|---|---|---|---|
| **Environment** | `config/environments/` | Machine paths, data roots, storage paths, system settings | `base`, `local`, `nersc` |
| **Staging** | `config/staging/` | Raw data matching, filtering, preselection cut contract | `default` |
| **Analysis** | `config/analysis/` | Baseline physics definitions, cuts, `model_defaults`, `models.*` | `base` |
| **Execution Profiles** | `config/execution_profiles/` | PyMC sampling (`run.sampler.*`), trace persistence, SLURM batch settings | `nominal` |

---

## 2. Tier Details

### Tier 1: Environments (`config/environments/`)
Contains the absolute data root plus relative directory overrides.
- `base.yaml`: Declares every `directories.*` and `output_paths.*` key as a path relative to `infrastructure.data_root`, along with file naming conventions and `qroot` ROOT tree definitions. All directory keys are required: `Layout` raises at load time if one is missing, and no path is inferred in code.
- `local.yaml`: Configures `infrastructure.data_root: "/data/cuore/Analysis/MC"` and only the relative paths that differ from `base.yaml` (`tech_note/fits`, `tech_note/plots`, `tech_note/syst_results`, `tech_note/toy_results`).
- `nersc.yaml`: Configures `infrastructure.data_root: "/global/cfs/cdirs/cuore/..."` plus its overrides; remaining directories inherit from `base.yaml`. Absolute paths are allowed and pass through unchanged.

### Tier 2: Staging Contract (`config/staging/`)
Specifies the transformation contract for producing staged `uvtree` ROOT files from raw data.
- Staging default preselection:
  ```yaml
  cuts:
    broad_preselection: "TotalEnergy >= 2390 && TotalEnergy <= 2570"
    base: "Multiplicity == 2"
    multiplicity: "TimeDiff >= 0 && TimeDiff <= 100e-3"
    data_quality: "BaselineQuality == 1 && PulseQuality == 1"
  ```
- **Decoupling principle**: Staging preselection must be broad enough to encompass all downstream model ROIs, but never dependent on individual model thresholds, cutoffs, or energy shifts.

### Tier 3: Analysis & Models (`config/analysis/`)
Defines shared component classifications, standard cuts dictionary, `default_model`, `model_defaults`, and concrete named models under `models.*`:
- `cuts.co_cuts`: Standard selection variants (`v150`, `gamma10`, `gamma10_v150`).
- `cuts.ndbd_cutoff`: Standard $0\nu\beta\beta$ cutoff selections (`u1740`, `u1775`).
- `components`: Standard background groupings (`co60`, `u238`, `th232`, `others`).
- `model_defaults` + `models`: `tech_note_200` (`threshold: 200`, `bin_size: 2.5`), `tech_note_250` (`threshold: 250`, `bin_size: 1.0`), `tech_note_150` (`threshold: 150`, `bin_size: 1.0`), and `tech_note_3comp`.

### Tier 4: Execution Profiles (`config/execution_profiles/`)
Defines PyMC sampling defaults (`run.sampler.{chains,draws,tune,target_accept}`, `run.single_core`), `fit.save_trace`, and SLURM batch settings (`execution.batch`).

---

## 3. Path Resolution Engine

Paths are resolved deterministically in `Layout.from_cfg()` (`qpym2/cfg/layout.py`):
1. **Explicit absolute paths**: Any path starting with `/` is resolved directly as a `Path`.
2. **Relative paths**: Any relative path is resolved relative to `infrastructure.data_root`.
3. **Environment variable override**: If `QPYM2_DATA_DIR` is set in the shell environment, it overrides `data_root` as the base directory for relative paths.
4. **Raw inputs**: `directories.*` resolve against `infrastructure.cuore_data_root` when `staging.staging_input_root: "cuore_data_root"`, otherwise against `data_root`.

Every directory key is required. Defaults live in `config/environments/base.yaml`; machine configs list only `data_root` and the paths they override. If a key is missing after composition, `load()` raises `ValueError` listing the missing keys — no path is inferred or derived from `data_dir` in code. Only input files (`data_files.jags_output`, `bkg_syst_corrmat`, `lss_data_path`, `results_raw`, `reduced_data`) may be omitted if the stage using them is not run.

---

## 4. Programmatic Usage

Loading configuration in Python:

```python
from qpym2.cfg import load
from qpym2.cfg.point import Point

# Load default composition as typed Config bundle
cfg = load()

# Override environment, model key, execution profile, or YAML keys
cfg = load(
    environment="nersc",
    model_key="tech_note_250",
    execution_profile="nominal",
    overrides=["models.tech_note_250.binning.bin_size=1.0"],
)

# Inspect resolved config objects
fit_data_dir = cfg.paths.fit_data
h2uv_model = cfg.model.h2uv
components = cfg.model.component_dicts()
pt = Point(co_cut="gamma10_v150", ndbd_cutoff="u1740", co_shift=0.8)
```

For untouched legacy runners that still accept raw `DictConfig` or plain dicts, `qpym2.cfg.hydra_adapter` (`get_config`) and `qpym2.cfg.config_builders` remain available as compatibility shims.

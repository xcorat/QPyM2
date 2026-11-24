# config/ — Hydra configuration (v0.6)

See the root `AGENTS.md` and `config/README.md` for how config is loaded programmatically.

## Architecture & Layout

`config/config.yaml` is the master entry point and composes four decoupled tiers via Hydra `defaults:`:

```yaml
defaults:
  - environments: local          # Tier 1: System infrastructure, data roots, output paths
  - staging: default             # Tier 2: Raw-to-staged data transformation contract
  - analysis: base               # Tier 3: Physics baseline, cuts, model_defaults, and models.*
  - execution_profiles: nominal  # Tier 4: PyMC sampler and SLURM batch execution defaults
  - _self_
```

- **`environments/*.yaml`** — machine-specific paths and infrastructure only: `infrastructure.data_root`, `infrastructure.raw_data_dir`, `output_paths.*`, `qroot`. Never place physics cuts or model parameters here.
- **`staging/*.yaml`** — data transformation contract for staging raw ROOT to `uvtree`. Staging default: `broad_preselection: "TotalEnergy >= 2390 && TotalEnergy <= 2570"`. Staging cuts must remain decoupled from downstream model ROI and fit variations.
- **`analysis/*.yaml`** — physics baseline conventions and models: component groupings (`components`), cut definitions (`cuts.co_cuts`, `cuts.ndbd_cutoff`), `default_model`, shared `model_defaults`, and named model overrides (`models.<name>`).
- **`execution_profiles/*.yaml`** — PyMC sampler defaults (`run.sampler.*`, `run.single_core`), `fit.save_trace`, and batch defaults (`execution.batch`).

## Programmatic Access

Load resolved typed configurations via `qpym2.cfg.load()` (`from_cfg()` for already-composed `DictConfig`):
```python
from qpym2.cfg import load
from qpym2.cfg.point import Point

cfg = load(environment="local", analysis="base", model_key="tech_note_200")
pt = Point(co_cut="gamma10_v150", ndbd_cutoff="u1740", co_shift=0.8)
# Access cfg.paths (Layout), cfg.stage (Staging), cfg.model (Model), cfg.run (Run)
```

`qpym2.cfg.hydra_adapter` (`HydraConfigManager` / `get_config`) and `qpym2.cfg.config_builders` remain as thin compatibility shims for legacy runners only; new code and v0.6 modules (`storage/`, `studies/`, v0.6 runners) use `qpym2.cfg.load` and typed objects directly.

## Editing Rules

- Keep paths (`environments/`), physics/models (`analysis/`), and sampler/batch settings (`execution_profiles/`) strictly separated.
- Every `directories.*` and `output_paths.*` directory key is required and must have a default in `environments/base.yaml`; machine configs (`local.yaml`, `nersc.yaml`) only list `data_root` and the relative paths they override. A missing key is a load-time error, never inferred in code.
- Prefer relative paths resolved against `infrastructure.data_root`; absolute paths pass through untouched.
- Never add derived $u/v$ rotated coordinate limits to YAML; $u/v$ limits are derived in code from `esum_min`, `esum_max`, and `threshold`.
- Only configure binning via `models.<name>.binning.bin_size` on the $e_1, e_2$ axes (`model_defaults` holds shared `smoothing`, `prior_width`, `mkchain_samples`, `roi.{esum_min, esum_max}`, and `cuts.roi_cuts`).
- Relative paths in `environments/*.yaml` automatically resolve against `infrastructure.data_root` (or `QPYM2_DATA_DIR`). Explicit absolute paths pass through untouched.
- Legacy pre-v0.6 configuration is not shipped; do not re-introduce monolithic or deprecated YAML files.

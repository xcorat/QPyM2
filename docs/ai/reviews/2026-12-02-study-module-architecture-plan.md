# `qpym2/studies/` Architecture & Reconstruction Plan

**Date:** 2026-12-02  
**Branch / Commit:** `refac/v0.6.1` (`9fdf9d6`)  
**Related:** `docs/ai/reviews/2026-12-02-cfg-and-storage-status-review.md`, `docs/plans/v0.6-config-study-identity-plan.md`, `docs/plans/runner-cli-common-args-plan.md`  
**Scope:** Target contract and comprehensive reconstruction plan for `qpym2/studies/` aligned strictly with the v0.6 typed `qpym2/cfg/` and `qpym2/storage/` architecture, clean separation of fit/toy/syst study types, separated `qpym2/run/` entry points (local vs. batch vs. atomic workers), and full replacement of legacy code. No code files are modified by this document.

---

## 1. Quick Overview — What We Expect from `qpym2/studies/`

`qpym2/studies/` is a **thin, declarative campaign orchestrator** aligned **only** with v0.6 `qpym2/cfg/` and `qpym2/storage/`. It reads and validates `study.yaml` into typed specs, resolves evaluation points, reference fits, dependencies, and cache status against `qpym2.storage`, orchestrates the required `qpym2/run/` commands or execution units with exact typed parameters, and collects study-level metadata and summary tables.

### Responsibilities: Owns vs. Does NOT Own

| Owns (`qpym2/studies/`) | Explicitly Does NOT Own |
|---|---|
| 1. Loading and validating `study.yaml` + Hydra overrides via `qpym2.cfg.compose_raw` / `from_cfg` into typed `(Config, StudySpec)`. | 1. Legacy config/IO compatibility (`hydra_adapter`, `config_builders`, `fit.params.model_cfg`, `io.toys`, `fit.results`, `io.hdf`, `io.fit`). |
| 2. Expanding validated `reference` + `sweep` (or explicit `points`) into deterministic, order-independent `StudyPoint` instances wrapping `qpym2.cfg.Point`. | 2. PyMC model compilation, NUTS/MCMC sampling loops, or histogram/template assembly (belongs in `qpym2/storage/fits.py` and `qpym2/fit/`). |
| 3. Resolving the dependency DAG (`inputs -> reference fit(s) -> study tasks -> collection`) and checking real cache/completion status through `qpym2.storage` APIs. | 3. Physics toy generation, systematic perturbation engines, delta calculation, or rate smearing (belongs in `qpym2/fit/` and `qpym2/syst/`). |
| 4. Orchestrating execution — running typed library units locally in-process or emitting/submitting per-task CLI commands (`python -m qpym2.run.*`) for batch arrays from the exact same `StudyPlan`. | 4. Matplotlib plotting / PNG figure generation (belongs in `qpym2/plotting/` and notebooks, invoked explicitly via `run_study_plot.py`). |
| 5. Study bookkeeping (`<study>.manifest`, `<study>.sqlite`, `results.csv`, summary JSONs) strictly through `qpym2.storage.study` and `qpym2.storage.paths`. | 5. Synthetic fallback posteriors or hardcoded fallback physics deltas when prerequisites are missing (must fail fast with actionable errors). |

### Hard Alignment Invariants (Strict `cfg` + `storage` Contract)

1. **Single typed config boundary:** Config enters only through `qpym2.cfg.compose_raw` + `from_cfg`; all study sections are parsed into frozen dataclasses once at load time, never kept as untyped dicts.
2. **Strict `Run` precedence:** Execution settings resolve strictly in order: `config/execution_profiles` (`cfg.run`) < `study.yaml` task section < explicit CLI/API overrides. Hardcoded `default_chains` / `default_draws` never overwrite `execution_profiles` when omitted in `study.yaml`.
3. **Single cache-validity truth:** Planning/status checks and execution share the exact same predicates (`storage.fits.is_fit_cache_valid`, `storage.inputs` metadata validation) — never `Path.exists()` in planning vs. metadata inspection in execution.
4. **Atomic, canonical storage I/O:** Every file write uses `storage.paths.atomic_temp_path`, every study path comes from `storage.paths.get_study_paths()`, every timestamp uses `datetime.now(timezone.utc)`, and every SQLite update uses one canonical `point_id` via `record_study_points()`.
5. **Strict one-way layering:** `qpym2/studies/` never imports from `qpym2/run/`. Separated `qpym2/run/` entry points wrap `studies/` and `storage/`.

---

## 2. Study Taxonomy & Reference-Fit Contract

Separating studies into **regular fits (`fit`)**, **toy fits (`toy`)**, and **systematic fits (`syst`)** — with a distinct downstream **`combine`** step for rate marginalisation — cleanly reflects the physics data flow:

| Study Type | Role | Takes Reference Fit? | Observed Data | Input Histograms | Typical Sampler / Traces | Core Outputs |
|---|---|---|---|---|---|---|
| **`fit`** (regular fits) | Fit observed (or blinded) data for a single point or parameter grid (e.g., model selection, Co-60 shift scan). | No (produces reference fits) | Real or blinded `data_<selection_key>.h5` | Created/reused in `fit_data/<coords>/input/` | High-stats (`execution_profiles`), **`save_trace: true`** by default | `fit_data/<coords>/output/fit_<UUID>.h5` + `.nc`, `results.csv` |
| **`toy`** (`sens` / `bias` / `validation`) | Rerun the **same fit** `N` times with resampled pseudo-data from the reference components; all geometry, templates, and priors stay fixed. | **Yes** (required: `fit_<UUID>.h5`, plus `.nc` for `validation`) | Resampled pseudo-data per toy | **Never recreated** (reuses reference `fit_comps` + `edges`) | Lower-stats (configured in `toy:` block), no `.nc` traces | `tasks/toys_<mode>_<point_id>.csv`, `bias_calibration.json` (`bias`), `sens_summary.json` (`sens`) |
| **`syst`** (`co_shift`, `ndbd_shift`, `bin_size`, `bm_threshold`, `bm_binning`, `bmmc`, `lss_sscl`, `lss_dq`) | Evaluate systematic variations against the reference posterior. | **Yes** (required: nominal `.nc` posterior + nominal priors) | Fixed (except `bm_threshold`, where threshold changes detector acceptance `data_<key>.h5`) | Created/reused for storage variations (`co_shift`, `ndbd_shift`, `bin_size`, `bm_threshold`); perturbed in-memory for `bmmc`, `bm_binning`, `lss_*` | Per-study `syst:` overrides; traces optional (required for `co_shift`) | `tasks/syst_<cat>_<point_id>.csv` + `_samples.h5`, `syst_<cat>_<point_id>.h5`, `syst_summary.json` |
| **`combine`** *(downstream post-study step)* | Combine collected systematic deltas, bias calibration, and reference posterior into smeared posterior, decay rate, and 90% CL $T_{1/2}$ limit. | **Yes** (nominal `.nc` + `bias_calibration.json` + upstream `syst_summary.json`s) | N/A (operates on posteriors) | N/A | N/A (analytic / MC smearing) | `delta_table.csv`, `combined_result.h5`, `syst_rate_summary.json` |

### Toy Modes (`type: toy`) — One Kernel, Three Truth Recipes

All three toy modes share **one** simulation/sampling engine in `qpym2/fit/toys.py`, differing only in how truth component normalizations `norms` are constructed for `sample_hist(get_sum_hist(fit_comps, norms), xedges, yedges, rng=rng)`:

- **`sens`:** Background norms fixed from the reference fit's `fit_comps`; signal fixed to `ndbd = 0.0`. Collects median expected 90% CL upper limit and $\pm 1\sigma / \pm 2\sigma$ bands (`sens_summary.json`), with optional bias correction.
- **`bias`:** Background norms fixed from the reference fit's `fit_comps`; signal drawn `ndbd ~ Uniform(bias_min, bias_max)`. Collects linear calibration `y = a * x + b` for `n_inj > xmin` (`bias_calibration.json`).
- **`validation`:** All component norms (backgrounds + `ndbd`) fixed to the reference fit's posterior mode from `fit_<UUID>.nc`. Evaluates pull and parameter recovery on resampled pseudo-data matching the observed fit.

### Systematic Sub-Families (`type: syst`)

1. **Storage-input variations (`co_shift`, `ndbd_shift`, `bin_size`, `bm_threshold`):** Vary `Point` or `Model` coordinates, so `inputs` and (when cached trace is missing) storage `fits` are planned/checked before systematic collection:
   - `co_shift`: sweeps `co_shift`, runs high-stats fits with traces saved, fits log-likelihood parabola, forms softmax-weighted mixture, and computes HDI deltas against `reference_co_shift`.
   - `ndbd_shift`: varies `ndbd_shift` on the signal template (`ndbd_<input_UUID>.h5`) and compares bias-corrected posterior against reference.
   - `bin_size`: evaluates alternate `Model.bin_size` storage inputs while verifying fixed observed event counts and reusing nominal priors.
   - `bm_threshold`: compares an alternate threshold model (`model_key_syst`, e.g., `tech_note_250`, which intentionally uses its own thresholded `data_<key>.h5`) with BM variant modes from `paths.require("results_raw")`.
2. **On-the-fly variations (`bmmc`, `bm_binning`, `lss_sscl`, `lss_dq`):** Observed data and nominal priors remain fixed; only MC normalizations (`bmmc`, `bm_binning`) or staged `uvtree` event transforms (`lss_sscl`, `lss_dq`) are regenerated in memory per systematic draw/dataset.

### Reference-Fit Contract

- Every `toy`, `syst`, and `combine` study explicitly identifies its reference point (`reference:` in `study.yaml`: `model_key`, `Point` fields, optional `prior_width` / `mkchain_samples`), resolving deterministically to `fit_<output_UUID>.h5` and `fit_<output_UUID>.nc` via `storage.fits.resolve_fit_spec`.
- **Self-contained reference fit artifacts:** Persist bin `edges` in `fit_<output_UUID>.h5` (via `storage.backend.write_fit`, Phase 0) alongside `components` and `data`. Toy fits (`sens`, `bias`, `validation`) then load `fit_comps` and `edges` straight from `fit_<output_UUID>.h5` (plus posterior modes from `.nc` for `validation`) without re-reading source HDF5 templates or re-sampling JAGS priors.
- If a required reference fit `.h5` or `.nc` is missing (or fails `is_fit_cache_valid`), `plan` reports it explicitly as a blocking prerequisite (or schedules the upstream `fit` stage when requested); no downstream stage ever fabricates synthetic posteriors or substitutes `sample[0]`.

---

## 3. Target Layering, `qpym2/studies/` Layout, & Separated `qpym2/run/` Scripts

```text
  qpym2/cfg/          Typed Config, Layout, Staging, Model, Point, Run
       │
       ▼
  qpym2/storage/      paths, schema, UUIDs, atomic HDF5/NetCDF/JSON/SQLite backend,
       │              inputs.py, fits.py (execute_storage_fit, load_fit_inputs, is_fit_cache_valid), study.py
       ▼
  Domain libraries    (zero Study / study.yaml awareness)
    ├── qpym2/fit/       sample_m2(...), summarize_posterior(...), toys.py, syst_lss.py
    ├── qpym2/syst/      systematic variant runners, delta/combination/smearing/rate math
    └── qpym2/plotting/  pure figure rendering from saved storage/study artifacts
       │
       ▼
  qpym2/studies/      Thin declarative orchestrator (~900–1,200 LOC total, replacing ~5,700)
    ├── spec.py          frozen StudySpec, ReferenceFitSpec, Fit/Toy/Syst/Combine task specs
    ├── config.py        resolve_study_dir, load_study -> (Config, StudySpec, Path)
    ├── plan.py          StudyPoint, TaskSpec, StudyPlan, build_study_plan(...)
    ├── handlers.py      StudyHandler Protocol + strict type/category registry
    ├── executor.py      run_plan_local(...) + emit_plan_commands / emit_slurm_scripts
    └── study.py         thin Study facade & assemble_study(...) for notebooks + CLIs
       ▲
       │
  qpym2/run/          Cleanly separated worker & campaign CLIs (sharing run/_cli.py + studies/)
    ├── Atomic workers:   run_create_staging.py, run_create_inputs.py, run_fit.py,
    │                     run_toys.py, run_syst.py, run_combine.py
    └── Study lifecycle:  run_study_local.py, run_study_batch.py,
                          run_study_collect.py, run_study_plot.py
```

### Lean `qpym2/studies/` Package

- **`spec.py`:** Frozen dataclasses (`StudySpec`, `ReferenceFitSpec`, `FitStudySpec`, `ToyStudySpec`, `SystStudySpec` variants, `CombineSpec`). Validates allowed fields, required parameters, and closed `(study.type, syst.category)` enums at load time with zero legacy aliases.
- **`config.py`:** `resolve_study_dir` and `load_study` calling `qpym2.cfg.compose_raw` + `from_cfg` directly (no `HydraConfigManager`, no disabling struct mode on base `Config` tiers).
- **`plan.py`:** Defines `StudyPoint` (order-independent content `point_id`), `TaskSpec` (`stage`, `task_id`, `point_id`, `command: list[str]`, typed inputs/outputs, deterministic `SeedSequence` seed, cache status), and `StudyPlan`. `build_study_plan(cfg, spec, study_dir)` resolves all required models, inputs, reference fits, task units, and serializable manifests.
- **`handlers.py`:** `StudyHandler` `Protocol` (`required_models`, `plan_tasks`, `run_task`, `collect`) registered explicitly for `fit`, `toy/{sens,bias,validation}`, `syst/{co_shift,ndbd_shift,bin_size,bm_threshold,bm_binning,bmmc,lss_sscl,lss_dq}`, and `combine`. Any unknown type or category raises `ValueError`.
- **`executor.py`:** Executes `StudyPlan` stages locally (`run_plan_local`, reusing in-memory `hist_cache` and loaded inputs/reference fits) or renders shell commands and SLURM array scripts (`emit_plan_commands`, `emit_slurm_scripts`) directly from `TaskSpec.command`.
- **`study.py`:** Thin facade (`Study`, `assemble_study`) holding `(cfg, spec, plan, study_dir)` with `plan()`, `status()`, `generate_inputs()`, `run()`, `collect()`, `save_manifest()`, and one shared status-table formatter.

### Separated `qpym2/run/` Entry Points (Sharing Underlying Layers)

Keeping `qpym2/run/` split into **atomic single-unit workers** and **separate study lifecycle runners** replaces the 454-LOC monolithic `run_study.py` with clean, focused CLIs that share `qpym2/run/_cli.py`, `qpym2/cfg/`, `qpym2/storage/`, and `qpym2/studies/`:

#### Atomic Single-Unit Workers (Standalone or Invoked by SLURM Arrays)
- **`run_create_staging.py`:** Raw ROOT -> staged `uvtree` ROOT + `.staging.json` manifests (unchanged role).
- **`run_create_inputs.py`** *(replacing `run_create_storage_inputs.py`)*: Staged ROOT -> `fit_data/<coords>/input/` templates & `data_<key>.h5` for one point or shift list.
- **`run_fit.py`** *(replacing `run_single_storage_fit.py`)*: Executes ONE regular Bayesian fit via `storage.fits.execute_storage_fit` -> `fit_<output_UUID>.h5` + `.nc`.
- **`run_toys.py`:** Executes ONE toy batch (`--mode sens|bias|validation`) against a resolved reference fit -> `tasks/toys_<mode>_<point_id>.csv`.
- **`run_syst.py`:** Executes ONE systematic task/point (`--category ...`) against a resolved reference fit -> `tasks/syst_<cat>_<point_id>.csv` + `_samples.h5`.
- **`run_combine.py`:** Executes systematic delta combination, split-Gaussian smearing, and rate/half-life conversion -> `combined_result.h5` + `syst_rate_summary.json`.

#### Study Lifecycle Runners (Local vs. Batch vs. Collect vs. Plot)
- **`run_study_local.py`:** Loads `study.yaml` -> builds `StudyPlan` -> prints status/dry-run (`--plan` / `--dry-run`) or executes pending `inputs`, `fits`, and `tasks` locally in-process (sharing in-memory `hist_cache` and loaded templates across points).
- **`run_study_batch.py`:** Loads `study.yaml` -> builds the exact same `StudyPlan` -> emits `<study_dir>/batch/<stage>_tasks.txt` + Perlmutter SLURM array scripts (configured from `cfg.run.batch` in `config/execution_profiles/`) that call `run_create_inputs`, `run_fit`, `run_toys`, and `run_syst` with `--dependency=afterok` stage chaining (`inputs -> fits -> tasks`), and optionally submits them (`--submit`).
- **`run_study_collect.py`:** Validates task completion, aggregates prefix-scoped task CSVs via `storage.study.collect_study_results`, computes study summaries (`bias_calibration.json`, `sens_summary.json`, `syst_summary.json`), and updates `<study>.sqlite` atomically via `record_study_points`.
- **`run_study_plot.py`:** Standalone plotting CLI calling `qpym2/plotting/` against collected study outputs, keeping all compute and collection runners headless and `matplotlib`-free.

---

## 4. Canonical `study.yaml` Contract (No Legacy Aliases)

Every `study.yaml` uses one consistent top-level structure matching the four study types (`fit`, `toy`, `syst`, `combine`):

```yaml
# 1) Regular fit / scan (type: fit)
study:
  name: co_shift_scan
  type: fit
  description: "Regular fits across the Co-60 shift grid"

defaults:
  environment: local
  staging: default
  analysis: base
  execution_profile: nominal
  model_key: tech_note_200

reference:
  model_key: tech_note_200
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0
  blinded: false

sweep:
  co_shift: [0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0]

fit:
  save_trace: true
```

```yaml
# 2) Toy study (type: toy) — mode: sens | bias | validation
study:
  name: reference_bias
  type: toy
  description: "Signal-injection bias calibration against reference fit"

defaults:
  environment: local
  staging: default
  analysis: base
  execution_profile: nominal
  model_key: tech_note_200

reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0
  blinded: false

sweep:
  co_shift: [0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0]

toy:
  mode: bias            # sens | bias | validation
  n_toys: 200
  bias_min: 5.0         # bias only
  bias_max: 200.0       # bias only
  xmin: 15.0            # bias only
  seed: 28673
  chains: 4             # optional Run overrides (execution_profiles < study < CLI)
  draws: 4000
  tune: 1000
  single_core: true
```

```yaml
# 3) Systematic study (type: syst)
study:
  name: reference_lss_dq
  type: syst
  description: "Calibration curve residual (lss_dq) systematic study"

defaults:
  environment: local
  staging: default
  analysis: base
  execution_profile: nominal
  model_key: tech_note_200

reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0
  blinded: false

syst:
  category: lss_dq      # co_shift | ndbd_shift | bin_size | bm_threshold | bm_binning | bmmc | lss_sscl | lss_dq
  dq_mode: pm1
  chains: 4
  draws: 4000
  tune: 1000
  seed: 28673
  bias_calibration: "../reference_bias/bias_calibration.json"
```

```yaml
# 4) Downstream rate combination (type: combine)
study:
  name: reference_combine
  type: combine
  description: "Combine systematic deltas and extract 90% CL rate/half-life limit"

defaults:
  environment: local
  staging: default
  analysis: base
  execution_profile: nominal
  model_key: tech_note_200

reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0
  blinded: false

combine:
  bias_calibration: "../reference_bias/bias_calibration.json"
  systematics:
    lss_dq: {source: "../reference_lss_dq"}
    lss_sscl: {source: "../reference_lss_sscl"}
    bmmc: {source: "../reference_bmmc"}
    bm_threshold: {source: "../reference_bm_threshold"}
    bm_binning: {source: "../reference_bm_binning"}
    co_shift: {source: "../co_shift"}
    ndbd_shift: {delta_left: -0.42, delta_right: 0.00}
    bias_corr: {delta_left: -0.04, delta_right: 0.30}
  exposure: 1038.4
  eff_mc: 0.04
  psa_mean: 0.99
  psa_sig: 0.01
  n_smear: 200000
  rng_seed: 42
```

### Schema Validation Rules

- **`sweep:` / `points:`:** Only declared `Point` fields + `model_key` are permitted (`model_key`, `co_cut`, `ndbd_cutoff`, `co_shift`, `ndbd_shift`, `skip_roi`, `blinded`, `suffix`); unknown keys or aliases raise `ValueError` at load time. `blinded` preserves `Union[bool, str]`.
- **`reference:` & external files:** Every external artifact (`bias_calibration`, `systematics.<name>.source`, `results_raw_path`, `lss_data_path`) is resolved relative to `study_dir` or `cfg.paths` and checked upfront during planning.

---

## 5. Orchestration Flow — Local vs. Batch

One `build_study_plan(cfg, spec, study_dir)` call produces the complete ordered DAG of `TaskSpec` nodes (`inputs` -> `fits` -> `tasks` -> `collect`), ensuring local and SLURM runs agree on every coordinate, seed, and artifact path:

1. **`inputs` stage:** Deduplicates `(Model.coords, Point)` pairs across all points (and extra systematic models such as `bm_threshold.model_key_syst` or `bin_size`). Each `TaskSpec` maps 1:1 to `run_create_inputs` (or `storage.inputs.create_storage_inputs_for_point`).
2. **`fits` stage:** Resolves reference fits via `storage.fits.resolve_fit_spec` and checks `storage.fits.is_fit_cache_valid(..., draws=..., chains=..., require_trace=...)`. Required upstream fits for `toy` (`sens`/`bias`/`validation`), `syst`, and `combine` are verified here (or scheduled when `type: fit`). Each `TaskSpec` maps 1:1 to `run_fit` (or `storage.fits.execute_storage_fit`).
3. **`tasks` stage:** Builds per-point `TaskSpec`s for `toy` (`run_toys --mode ...`), `syst` (`run_syst --category ...`), or `combine` (`run_combine`) with deterministic `SeedSequence`-derived `--seed` and exact `Run` flags.
4. **Execution mode divergence at the edge only:**
   - **Local (`run_study_local.py`):** Runs pending `TaskSpec`s sequentially/in-pool in-process, passing typed objects and sharing an in-memory `hist_cache` across input points and preloaded `fit_comps`/data across tasks.
   - **Batch (`run_study_batch.py`):** Emits `<study_dir>/batch/<stage>_tasks.txt` + `<stage>.slurm` job arrays using `cfg.run.batch` (`config/execution_profiles/`), chaining `inputs -> fits -> tasks` via `--dependency=afterok:<jobid>`.
5. **`collect` (`run_study_collect.py`) & `plot` (`run_study_plot.py`):** `run_study_collect.py` merges explicit prefix-scoped `result_csv_paths` via `storage.study.collect_study_results`, writes summary JSONs atomically, and updates SQLite once via `record_study_points`. `run_study_plot.py` renders diagnostic PNGs separately from saved artifacts.

---

## 6. Clean Replacement & Legacy Removal Inventory

Legacy compatibility layers are **not** retained; all replaced/orphaned modules will be removed once the new pipeline passes verification:

- **Replace `qpym2/studies/` (all 15 existing files):** Replace `_common.py`, `assembly.py`, `config.py`, `fit_validation.py`, `marginalize.py`, `point.py`, `study.py`, `syst_bm.py`, `syst_co_shift.py`, `syst_lss.py`, `syst_mc.py`, `syst_runner.py`, `syst_template.py`, `toys.py`, and `__init__.py` with the 6-module orchestrator (`spec.py`, `config.py`, `plan.py`, `handlers.py`, `executor.py`, `study.py`) + `__init__.py`, after relocating pure toy/systematic compute kernels to `qpym2/fit/` & `qpym2/syst/` and plotting to `qpym2/plotting/`.
- **Replace `qpym2/run/`:** Replace monolithic `run_study.py`, `run_create_storage_inputs.py`, and `run_single_storage_fit.py` with the separated atomic workers (`run_create_staging.py`, `run_create_inputs.py`, `run_fit.py`, `run_toys.py`, `run_syst.py`, `run_combine.py`) and study lifecycle runners (`run_study_local.py`, `run_study_batch.py`, `run_study_collect.py`, `run_study_plot.py`); delete untracked `qpym2/run_bak/`.
- **Delete legacy `qpym2/cfg/` modules:** `hydra_adapter.py`, `config_builders.py`, `model_utils.py`, `params_grid.py`, `toy_config.py` (move live LSS dataset/file constants from `syst_config.py` into `io/qls_scaling.py`, migrate remaining callers in `plotting/posterior_plots.py` and the Marimo workbenches `bias_study_workbench.py`, `config_validation.py`, `staging_inventory.py` to `qpym2.cfg.load`).
- **Delete legacy `qpym2/io/` & `qpym2/fit/` modules:** `io/fit_data/sidecar.py`, `io/syst.py`, `io/csv.py`, `io/fit.py`, `io/hdf.py`, `io/toys.py`, `fit/create_m2uv.py`, `fit/results.py`, `fit/posterior_checks.py`, legacy `model_cfg` from `fit/params.py`, legacy builders from `fit/syst.py` (after moving `summarize_posterior`, `unflatten_stat_columns`, and `_hist_from_np`/`_empty_hist` into clean non-legacy modules).
- **Delete orphaned dead modules:** `core/hists.py`, `core/qroot.py`, `utils/math.py`, `utils/grid_parser.py`, `utils/diagnostics.py`, `utils/hist_cut_generator.py`, `utils/pool.py`, `utils/pool_monitor.py`, `utils/stats.py`, `plotting/post2.py`, `plotting/read_hists.py`, `plotting/data_plots.py`, `guide/chapter2.py`.
- **Update `studies/*/study.yaml`** (and `M2v6` study YAMLs when ready) directly to the canonical `fit` / `toy` / `syst` / `combine` schema with no alias baggage.

---

## 7. Defect Traceability & Phased Implementation Roadmap

### Defect Traceability

| Audited Defect | Resolution in Reconstructed Architecture |
|---|---|
| Silent `N(15, 8)` / Tech Note delta / sample-`[0]` fallbacks (`marginalize.py`, `syst_mc.py`, `syst_bm.py`, `syst_lss.py`) | Fail-fast dependency validation in `plan.py` + `require_nominal_posterior()` / `require_bias_calibration()`. |
| Repeated 6-way `if/elif/else -> bmmc` switches in `syst_runner.py` | Strict `(study.type, syst.category)` handler registry in `handlers.py`; unknown/missing values raise `ValueError`. |
| `StudyPoint.check_fit` (`h5_path.exists()`) bypasses `_is_fit_cache_valid` | Single public `storage.fits.is_fit_cache_valid(..., require_trace=...)` shared across planning and execution. |
| Double HDF5 template loads & discarded PyMC builds in `syst_*`; toys re-reading templates | Persist `edges` in `fit_<UUID>.h5` for toys; split `storage.fits.load_fit_inputs()` from `build_pymc_model()`. |
| 6x duplicated `pm.sample` loops + `fit.syst_lss.run_lss_fit` ignoring `Run`/`seed` | Single `fit.fit.sample_m2(comps, data, edges, run, seed)` helper used everywhere. |
| Non-reproducible `sample_hist` in `run_bias_toys` + global `np.random.seed` mutations | Pass explicit `np.random.Generator` (spawned per task via `SeedSequence`) to `sample_hist(..., rng=rng)`. |
| `studies/point.py` importing `qpym2.run`; SQLite `point_id` mismatch (`p0_...` vs. `shift_...`); `collect_results` dropping `study_name`/`summary_json` | Move `execute_storage_fit` to `storage/fits.py`; only `studies/` writes study SQLite rows in batch via `record_study_points` with canonical `point_id`. |
| Legacy couplings (`hydra_adapter`, `fit.params.model_cfg` mutable `common_cuts=[]`, `io.toys._unflatten_columns`, `fit.results._get_stats`) | Removed completely; use `cfg.load`, `Point.resolve_cuts(model)`, `stage.files.ndbd`, and clean summary helpers. |
| Cross-workflow `tasks/*.csv` globbing & fixed `.tmp_*` atomic paths | Pass explicit prefix-scoped `result_csv_paths`; use `storage.paths.atomic_temp_path`, `get_study_paths()`, and `datetime.now(timezone.utc)`. |
| `Study.section_run` clobbering `execution_profiles` (`cfg.run`) with hardcoded defaults | Resolve `Run` via `cfg.run` -> `StudySpec` optional overrides -> CLI overrides only. |
| Bare `print()`, `point: Any` / `study: Any`, `except Exception: pass`, control-flow `assert`s, hardcoded `ResultsRaw.h5` path | Standardize logging, concrete `TYPE_CHECKING` types, explicit narrow error handling, no `assert`s, require `paths.require("results_raw")`. |

### Implementation Phases

- **Phase 0 — `storage` & Domain Foundation:** Persist `edges` in `storage.backend.write_fit`, expose `is_fit_cache_valid`, `load_fit_inputs`, `execute_storage_fit`, and `observed_data_key` from `qpym2/storage/`; add `fit.fit.sample_m2`, `rng`-aware `sample_hist`, `summarize_posterior`, `unflatten_stat_columns`, and unified `qpym2/fit/toys.py` + `qpym2/syst/` engines (passing `Run`/`seed` cleanly to `syst_lss`, removing hardcoded `/data/cuore/...` paths and silent fallbacks).
- **Phase 1 — `qpym2/studies/` Core (`spec.py`, `config.py`, `plan.py`):** Implement frozen `StudySpec` validation, struct-safe `compose_raw`/`from_cfg` loading, canonical `StudyPoint`/`TaskSpec`/`StudyPlan`, `SeedSequence` seeds, real cache inspection, CLI command generation, and manifest serialization.
- **Phase 2 — `qpym2/studies/` Orchestration (`handlers.py`, `executor.py`, `study.py`):** Implement handler registry for `fit`, `toy`, `syst`, and `combine`, in-process local executor, SLURM script generator, and lean `Study`/`assemble_study` facade.
- **Phase 3 — Separated `qpym2/run/` CLIs & Downstream Consumers:** Implement atomic workers (`run_create_inputs.py`, `run_fit.py`, `run_toys.py`, `run_syst.py`, `run_combine.py`) and study runners (`run_study_local.py`, `run_study_batch.py`, `run_study_collect.py`, `run_study_plot.py`); update `studies/*/study.yaml` and Marimo notebooks under `notebooks/marimo/` to match.
- **Phase 4 — Cleanup, Docs & Verification:** Delete all legacy/orphaned modules listed in Section 6 (including `qpym2/run_bak/`); sync `AGENTS.md`, `qpym2/AGENTS.md`, `docs/v0.6-storage-and-config-guide.md`, and `docs/v0.6-systematics-study-guide.md`; run full `pytest -m "not integration"`, `ruff check .`, and dry-run plan verification against all example and `M2v6` studies.

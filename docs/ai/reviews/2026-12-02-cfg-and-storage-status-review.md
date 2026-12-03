# `qpym2/cfg` & `qpym2/storage` Status Review

**Date:** 2026-12-02  
**Branch / Commit:** `refac/v0.6.1` (`9fdf9d6`)  
**Scope:** Status audit of the new typed `qpym2/cfg/` and `qpym2/storage/` modules against legacy modules, git history, documentation, and active callers. No code files were changed by this review.

*(Method note: findings are based on git history, documentation, AST import analysis across `qpym2/` and `notebooks/`, and direct code inspection; `pytest` was not run here because `/data/cuore/bin/micromamba` was unavailable in this shell.)*

## Executive Summary

1. **The new typed `cfg` and `storage` layers are now the production pipeline.** Every v0.6 runner (`run_create_staging.py`, `run_create_storage_inputs.py`, `run_single_storage_fit.py`, `run_study.py`), the entire `qpym2/studies/` package, and the active `M2v6` outputs run on them.
2. **Legacy runners are already gone, while legacy config/IO/fit modules remain.** Commit `9fdf9d6` deleted all 8 legacy runners (`run_create_input.py`, `run_single_fit.py`, `run_fits.py`, `run_toy_batch.py`, `run_toy_fits.py`, `run_syst_lss.py`, `run_syst_mc.py`, `run_ndbd_shift_syst.py`) and their 2 test files (`test_run_create_input.py`, `test_run_fits.py`), removing the primary justification for keeping `hydra_adapter.py`, `config_builders.py`, `io/fit.py`, `io/hdf.py`, and `fit/create_m2uv.py`.
3. **A handful of small couplings still keep legacy modules alive**, and several core docs (`AGENTS.md`, `qpym2/AGENTS.md`, `config/AGENTS.md`, `config/README.md`, `config/config_guide.md`, `docs/v0.6-storage-and-config-guide.md`) have drifted behind commits `25d03b3`, `a190fd0`, and `9fdf9d6`.

## Recent Evolution (`main` -> `refac/v0.6.1`)

| Commit | Milestone |
|---|---|
| `dfe025e` -> `f849319` | Introduced 4-tier Hydra YAML and unified `hydra_adapter.py` / `config_builders.py` with strict model-key resolution. |
| `466a6e4` -> `f50483b` | Built `qpym2/storage/` (paths, schema, SHA-256 UUIDs, HDF5 backend, input generation, fit setup, SQLite study index). |
| `fe5ae3f` -> `df8ea57` | Built validated ROOT staging (`staging_plan.py`, `io/staging_writer.py`, `.staging.json` manifests). |
| `94d65ed`, `81e634a` | Consolidated `models.*` into `analysis/`, moved `roi`/`shift_padding` into `staging/`, and added `execution_profiles/` as tier 4. |
| `573af06` | Extracted shared point/UUID/shift primitives into `storage/points.py` and `fit/transforms.py`. |
| `d9fff64` | Replaced `DictConfig`/builder usage across `storage/`, `studies/`, and v0.6 runners with typed immutable dataclasses (`Config`, `Layout`, `Staging`, `Model`, `Point`, `Run`); excluded MCMC settings from `<output_UUID>`. |
| `25d03b3` | Required all `Layout` directory paths in YAML and switched `Config` to lazy per-model validation (`Config.get_model`). |
| `a190fd0`, `9fdf9d6` | Scoped `ndbd_cutoff` strictly to NDBD, added selection-keyed `data_<selection_key>.h5`, and deleted all 8 legacy runners. |

## 1. Status of `qpym2/cfg/` vs. Old Config Modules

### Canonical Typed Layer (Implemented & Live)

- `qpym2/cfg/load.py` (`load`, `from_cfg`, `compose_raw`, `Config`, `Config.get_model`)
- `qpym2/cfg/layout.py` (`Layout`)
- `qpym2/cfg/staging.py` (`Staging`, `StagingROI`, `QRootSchema`, `StagedFiles`)
- `qpym2/cfg/model.py` (`Model`, `Model.from_spec`, `build_model_specs`)
- `qpym2/cfg/point.py` (`Point`)
- `qpym2/cfg/run.py` (`Run`, `Batch`)
- Part A (required `Layout` directory paths) and Part B (selected-model-only validation) from `docs/plans/config-required-paths-and-lazy-models-plan.md` are both implemented.

### Legacy / Shim Modules Still in `qpym2/cfg/`

| Module | Status | Remaining non-test callers | Notes |
|---|---|---|---|
| `qpym2/cfg/hydra_adapter.py` | Thin shim over `load.compose_raw` | `qpym2/studies/config.py:14`, `qpym2/plotting/posterior_plots.py:13`, `qpym2/fit/params.py:92,100`, `qpym2/cfg/model_utils.py:11`, `qpym2/guide/chapter2.py:23`, and 3 Marimo notebooks (`bias_study_workbench.py`, `config_validation.py`, `staging_inventory.py`) | `studies/config.py` is the only active v0.6 module still calling `HydraConfigManager.get_config` instead of `compose_raw`. |
| `qpym2/cfg/config_builders.py` | Thin shim over typed objects | `qpym2/fit/syst.py:11`, `qpym2/cfg/syst_config.py:43`, and 2 Marimo notebooks (`config_validation.py`, `staging_inventory.py`) | Zero callers in `storage/`, `studies/`, or `run/`. |
| `qpym2/cfg/syst_config.py` | Hybrid (live LSS constants + legacy path helpers) | `qpym2/io/qls_scaling.py:109,182,282,334`, `qpym2/fit/syst.py:12` | Still needed for `DEFAULT_LSS_DATASETS`, LSS file patterns, and `build_lss_file_paths`. |
| `qpym2/cfg/model_utils.py` | Legacy naming + xarray grid | `qpym2/fit/params.py:5`, `qpym2/fit/results.py:5`, `qpym2/cfg/__init__.py:52` | `get_model_dir_from_config` still reads deleted `cfg.hyperparams`. |
| `qpym2/cfg/params_grid.py` | **Orphaned** | None (0 callers, 0 tests) | Left over from deleted `scripts/gen_params.py`. |
| `qpym2/cfg/toy_config.py` | **Broken / orphaned** | `qpym2/cfg/__init__.py:56`, `qpym2/utils/grid_parser.py:16` (itself unused) | Points to removed `config/toys/*.yaml` tier; always raises `FileNotFoundError`. |

### Unfinished Items from `cfg` Plans

- **CLI / request unification (`docs/plans/runner-cli-common-args-plan.md`):** `config/execution_profiles/` and a smaller `qpym2/run/_cli.py` were implemented, but `qpym2/cfg/cli.py`, `qpym2/cfg/request.py`, sparse `DictConfig` override trees, and converting `qpym2/run/run_study.py` from 16 sequential `if` blocks to subcommands remain unimplemented (`run_study.py` does not use `_cli.py`).
- **Tracked gaps (`docs/plans/config-required-paths-and-lazy-models-plan.md` §5):** `Model`/`Config` are frozen but unhashable (dict fields); `qpym2/run/_cli.py:152` (`point_from_args`) coerces string `blinded` to `bool`; `Run`/`Batch` duplicate YAML defaults from `execution_profiles/`; `qpym2/cfg/staging.py:150-154,184-185` still use `assert` statements; `qpym2/utils/TempConfig.py` is still used by `Model.make_h2uv()`.

## 2. Status of `qpym2/storage/` vs. Old I/O & Fit Modules

### Canonical `qpym2/storage/` Package (Implemented & Live)

All 9 modules (`paths.py`, `schema.py`, `hasher.py`, `metadata.py`, `backend.py`, `points.py`, `inputs.py`, `fits.py`, `study.py`) are active and implement atomic HDF5/NetCDF writes, parameter-set `<input_UUID>` sharing, selection-keyed observed data (`data_<selection_key>.h5` / `data_blinded_<selection_key>.h5`), `<output_UUID>` fit hashing (excluding `mcmc` sampler settings), and SQLite/CSV study collection.

### Old I/O & Fit Modules Replaced by `storage/`

| Old module | Status vs. `storage/` | Remaining couplings / callers |
|---|---|---|
| `qpym2/io/fit_data/sidecar.py` | **Broken & unused** | Committed in `9e38d52` with 0 callers; line 10 imports nonexistent `hash_file` from `qpym2.storage.hasher`. |
| `qpym2/io/syst.py`, `qpym2/io/csv.py` | **Orphaned** | 0 callers (superseded by `syst/io.py`, `storage/study.py`, `studies/_common.py`). |
| `qpym2/io/fit.py`, `qpym2/io/hdf.py` | Legacy monolithic `input.h5` / `fit.h5` format | No v0.6 callers; referenced only by `fit/create_m2uv.py`, `fit/results.py`, `io/syst.py`, `io/toys.py` (`write_toys`), `plotting/post2.py`, `guide/chapter2.py`. |
| `qpym2/io/toys.py` | Legacy HDF5/CSV toy I/O | **Active coupling:** `qpym2/studies/toys.py:16` and `notebooks/marimo/bias_study_workbench.py:32` still import private `_unflatten_columns`. |
| `qpym2/fit/create_m2uv.py` | Superseded by `storage/inputs.py` | Imported only by `fit/params.py:4` (for legacy `model_cfg` shift-name helpers) and unused `plotting/read_hists.py:1`. |
| `qpym2/fit/params.py` | **Split live / legacy** | `make_priors` is live (`storage/fits.py`), while legacy `model_cfg` is still called by active `qpym2/studies/syst_lss.py:202` solely to expand cuts (and has a mutable default `common_cuts=[]` bug at line 75). |
| `qpym2/fit/results.py` | **Split live / legacy** | Directory readers target old `model_*/fit*.h5`, yet active `studies/` (`_common.py:13`, `toys.py:15`, `fit_validation.py:14`) import private `_get_stats` and `fit/bias.py:1` imports `read_toy_df` / `read_toy_df_csv`. |
| `qpym2/fit/syst.py` | Legacy LSS/ecut builders | Imported only by `fit/syst_lss.py:28` for private `_hist_from_np` and `_empty_hist`. |
| Other orphaned modules | **Unused (0 callers)** | `core/hists.py`, `core/qroot.py`, `utils/math.py` (used only by `core/hists.py`), `utils/diagnostics.py`, `utils/grid_parser.py`, `utils/hist_cut_generator.py`, `utils/pool.py`, `utils/stats.py`, `fit/posterior_checks.py` (+ `utils/pool_monitor.py`), `plotting/post2.py`, `plotting/read_hists.py`, `plotting/data_plots.py`, `guide/chapter2.py`. |

### Open Gaps Inside `qpym2/storage/` & `qpym2/studies/` (vs. `docs/plans/v0.6-config-study-identity-plan.md`)

1. **Staging identity is still manual:** `storage/inputs.py` and `storage/fits.py` hash `stage.version` (`"3"`), without reading or validating the `.staging.json` manifests written by `io/staging_writer.py`.
2. **Asymmetric cache validation:**
   - `generate_observed_data` (`storage/inputs.py:271-284`) checks HDF5 metadata equality on cache hits, while `generate_source_template` (`template_exists`) checks only `Path.is_file()`.
   - `setup_storage_fit` checks `_is_fit_cache_valid` (`draws`/`chains` in HDF5 metadata, `storage/fits.py:309-327`), while `StudyPoint.check_fit` (`studies/point.py:182`) checks only `h5_path.exists()`, so `Study.run_fits()` can treat a lower-draw fit as `FITTED` and skip it.
3. **No execution revisions or prior provenance:** MCMC settings are properly excluded from `<output_UUID>`, but there is no `execution_id` / immutable revisioning (re-running overwrites `fit_<output_UUID>.h5`), and `_sample_prior_chain` (`storage/fits.py:329-355`) does not record a seed or JAGS input provenance.
4. **Minor API / layering edges:**
   - `studies/point.py:215` imports `run_single_storage_fit` from `qpym2.run` (inverted library -> CLI dependency).
   - `observed_data_key` (`storage/paths.py:80`) is not re-exported in `qpym2/storage/__init__.py`.
   - `studies/assembly.py` accepts unvalidated sweep keys into `StudyPoint.params`, and saved manifests are point inventories rather than full dependency/task plans.

## 3. Documentation & Working-Tree Drift

- **Retired runners still documented as live:** `AGENTS.md`, `qpym2/AGENTS.md`, `config/AGENTS.md`, `config/README.md`, and `config/config_guide.md` still list the 8 deleted legacy runners as justification for keeping `hydra_adapter.py`/`config_builders.py` (only `qpym2/run/__init__.py` was updated in `9fdf9d6`).
- **`docs/v0.6-storage-and-config-guide.md` lags `d9fff64` and `9fdf9d6`:**
  - Still documents `data.h5` / `data_blinded.h5` instead of `data_<selection_key>.h5` (both old and new files coexist on disk in `/data/cuore/Analysis/M2v6/fit_data/roi_2400_2570/thr200/h2uv_b2.5/input/`).
  - Line 43 still says `<output_UUID>` hashes MCMC configuration, even though `qpym2/storage/schema.py:120-122` explicitly excludes `mcmc`.
  - Still lists old notebook filenames `fit_run_results.py` and `co_shift_study_workbench.py`.
- **`config/README.md` & `config/config_guide.md` diverge from live YAML/code:**
  - Both describe `config/staging/default.yaml` as having `broad_preselection`, `TimeDiff`, and `data_quality` cuts and place `qroot` in `environments/base.yaml`, whereas live `config/staging/default.yaml` owns `staging.roi` (from which `broad_preselection` is derived) and `qroot`.
  - `config/config_guide.md:72` states `QPYM2_DATA_DIR` overrides `infrastructure.data_root`, whereas `qpym2/cfg/layout.py:46-54` uses `QPYM2_DATA_DIR` only as a fallback when `infrastructure.data_root` is null/empty.
- **Untracked working-tree backup:** `qpym2/run_bak/` (920 KB, previously flagged in `docs/ai/reviews/2026-11-20-run-module-cleanup-review.md`) remains untracked in the repository, alongside the uncommitted rename `notebooks/marimo/fit_run_results.py` -> `notebooks/marimo/05_fit_run_results.py`.

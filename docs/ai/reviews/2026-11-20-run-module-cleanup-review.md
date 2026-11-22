# `qpym2/run/` module cleanup review

**Date:** 2026-11-20  
**Scope:** Inventory of `qpym2/run/` (17 files, ~5,300 LOC): functionality,
consumers, legacy/dead files, and refactor/merge opportunities. No files were
changed by this review.

## First finding: a stray full backup exists

`qpym2/run_bak/` is an **untracked, byte-identical copy** of `qpym2/run/`
(244 KB, created 2026-11-20). It is not gitignored, so it would be committed
accidentally, and it violates the repository rule in `AGENTS.md` ("do not
reintroduce backup/duplicate variants"). Remove it before any other cleanup.

## Inventory and status

| File | LOC | Kind | Status / consumers |
|---|---:|---|---|
| `run_create_staging.py` | 101 | Runner | **Canonical.** Thin CLI over `staging_plan.py` + `io/staging_writer.py`; used by `scripts/staging.slurm`; tested (`test_staging_writer.py`). |
| `staging_plan.py` | 167 | Library (not a runner) | **Canonical.** Pure planning/discovery. Imported by `run_create_staging` and a notebook; tested. Misplaced under `run/`. |
| `run_create_storage_inputs.py` | 167 | Runner | **Canonical (v0.6).** But all logic is inline in `main()` — no importable function, unlike its siblings. |
| `run_single_storage_fit.py` | 330 | Runner + library | **Canonical.** `run_single_storage_fit()` used by `studies/point.py` and notebooks. |
| `run_study.py` | 413 | Runner | **Canonical campaign CLI.** Very large flag surface (16 numbered actions). |
| `run_create_input.py` | 298 | Runner | **Legacy** filesystem-input path, still the feeder for `run_single_fit` / `run_fits` / toys. Contains dead code. |
| `run_single_fit.py` | 360 | Runner + library | **Legacy** atomic fit; `setup_and_run` consumed by `run_fits`. |
| `run_fits.py` | 249 | Runner + library | **Legacy** TSV pool runner. |
| `run_toy_fits.py` | 365 | Library + CLI | **Library is live** (used by `run_toy_batch`, `run_single_fit`); the CLI `main()` is dead weight. |
| `run_toy_batch.py` | 196 | Runner | **Legacy** SLURM toy task; depends on the `io/csv` scatter convention. |
| `run_syst_lss.py` | 705 | Runner | **Legacy standalone**, superseded for studies by `studies/syst_lss.py` + `run_study --run-syst`. |
| `run_syst_mc.py` | 413 | Runner | Same, superseded by `studies/syst_mc.py`. |
| `run_ndbd_shift_syst.py` | 398 | Runner | **Still unique** — no `ndbd_shift` category in `studies/` (only `co_shift`). |
| `run_bin_size_fits.py` | 191 | Runner | **Prototype**, zero importers/callers. |
| `run_bin_size_bias_fits.py` | 327 | Runner | **Prototype**, zero importers/callers. |
| `run_create_staging_deprecated.py` | 582 | Runner | **Dead.** Explicitly `.. deprecated:: 0.6.0`, zero references outside docs. |

Only `staging_plan.py` and `run_create_staging.py` have tests. Every other
runner is untested.

## Remove candidates

Strongest first:

1. **`qpym2/run_bak/`** — duplicate tree, untracked.
2. **`run_create_staging_deprecated.py`** — 582 LOC, self-declared deprecated,
   superseded by `run_create_staging.py`, nothing imports it. Remove it and its
   references in `docs/plans/staging-implementation-plan.md`.
3. **`run_bin_size_fits.py` / `run_bin_size_bias_fits.py`** — 518 LOC combined,
   no callers anywhere (code, notebooks, slurm), hardcoded to
   `m2v5_mu` / `tech_note`, and their intent is now covered by
   `studies/syst_template.py` (`bin_size` / `template_binning`) and
   `studies/syst_bm.py`. `docs/todos/analysis-workflow-and-config-reorganization.md`
   already calls `run_bin_size_fits` "a useful prototype." Archive or delete
   after confirming no private usage.
4. **`run_syst_lss.py` / `run_syst_mc.py`** — keep until the study path
   (`studies/syst_lss.py`, `studies/syst_mc.py`, `run_study --run-syst`) is
   confirmed to reproduce the standalone runs. Note that `run_syst_lss`'s
   `pm1` mode and `--dq-seed` map to study features (`dq_mode=pm1`), so
   behavior parity is plausible but should be verified.
   `docs/todos/remove_guide.md` treats these as post-migration removals.

## Refactor / combine candidates

### 1. Model-grid builder is duplicated in three places

`run_toy_fits._build_model_grid` (the xarray `model_cfg` grid) is
re-implemented inline in:

- `run_create_input.py:150-165`
- `run_toy_fits.py:237` (`_build_model_grid`)
- re-used via private import in `run_single_fit.py:34`

Move it to `cfg/params_grid.py` or `cfg/model_utils.py` as a public
`build_model_grid`, and have all three call it. `run_single_fit` importing a
private `_`-prefixed symbol from `run_toy_fits` is a layering smell.

### 2. Filename/naming logic is triplicated

`_get_fit_fname` / `_get_toys_fname` (`run_toy_fits.py:41-60`), the
`fit[_noroi][_blinded]{suffix}` block in `run_single_fit.setup_and_run:133-141`,
and `config_builders.get_input_fname` all encode the same naming convention.
`cfg/model_utils.py` already owns `build_model_dir` / `get_shift_suffix`;
consolidate naming there.

### 3. Systematic-runner worker boilerplate is copied four times

`run_syst_lss.py`, `run_syst_mc.py`, `run_ndbd_shift_syst.py`, and
`run_bin_size_bias_fits.py` each reimplement the same ~100-line block:

- `_WORKER_SHARED` + `_worker_pool_init`
- per-worker `PYTENSOR_FLAGS` / compiledir setup
- ArviZ cache `mkdir`
- `_peak_mem_mb()`
- posterior-mode / p16 / p90 + bias-correction extraction
- the xarray `data_vars` assembly (`ndbd_mode`, `ndbd_p16`, `ndbd_p90`,
  `*_bc`, per-component modes)

Extract a `qpym2/syst/worker.py` (or `run/_worker.py`) with `init_worker`,
`run_worker_fit`, `collect_result_arrays`, and `build_result_dataset`. This is
the single largest duplication win (~1,900 LOC across those files).
`studies/syst_*` already have their own variation of this; ideally both paths
share it.

Also inconsistent: `run_syst_mc` uses a **fork** pool (with COW), while
`run_syst_lss` / `run_ndbd_shift_syst` deliberately use **spawn** and document
libffi QA-ROOT corruption under fork. Pick one strategy.

### 4. `run_create_input.py` needs cleanup or replacement

- `main_blinded()` (lines 180-251) prints an error and `exit(1)`s before doing
  anything — dead code.
- `--blinded` is advertised but unimplemented; the same is duplicated in
  `main_blinded`.
- `DEBUG = 0` (lines 134-135, 206-207, 273-274) imports the flag and rebinds a
  local — a no-op.
- Loop variable `cfg` shadows the `DictConfig` loaded earlier (already flagged
  in `docs/ai/reviews/2026-10-08-config-system-review.md`).
- `ndbd_syst_main()` duplicates `main()` almost verbatim; fold into a shared
  helper.
- Given that `studies/study.generate_inputs()` /
  `point.generate_inputs()` now go through
  `storage.inputs.create_storage_inputs_for_point`, decide explicitly whether
  this runner stays as the legacy feeder or becomes a thin adapter to the
  storage path.

### 5. `run_toy_fits.py` should become a pure library

Its `main()` (lines 319-362) duplicates `run_toy_batch.main()` and has a real
bug: `--write` is `action='store_true', default=True`, so writes can never be
disabled. Since `run_toy_batch` is the documented entry point and
`run_single_fit` imports `_build_model_grid`, drop the CLI (or make it
delegate) and keep only `run_toy_fit` / `run_sens_fit` / `run_bias_fit`.

### 6. `run_toy_batch.py` append logic is convoluted

`append_mode = not args.no_append if args.no_append else toy_cfg['output']['append']`
reduces to `not args.no_append` whenever `--no-append` is set and ignores the
config otherwise; the intended "CLI overrides config" semantics are not
implemented. The `Tee` class is generic and belongs in `utils/logging.py`.

### 7. `run_study.py` flag explosion

Sixteen sequential `if` blocks with three implicit modes (bias/sens/syst) plus
a nested default-input-status condition. Converting to argparse
**subcommands** (`inputs`, `fits`, `toys`, `syst`, `marginalize`, `collect`)
would remove the mode-detection logic and make `--help` usable.

### 8. `run_fits.py` is orphaned from its data contract

`read_fit_params()` expects a `fit_params.tsv` produced by
`scripts/gen_params.py`, and `run_toy_batch` expects `collect_results.py`.
**Neither script exists** — `scripts/` now contains only staging helpers
(`staging.slurm`, `submit_staging.sh`, `setup_data_dir.sh`). So
`run_fits` / `run_toy_batch` have no supported producer/caller. Either restore
the grid generator or retire these runners in favor of the study campaign.

## Cross-cutting issues

- **Two config entry styles:** `get_config(...)` in most runners vs
  `HydraConfigManager.get_config(...)` in `run_create_storage_inputs.py` and
  `run_single_storage_fit.py`. Standardize.
- **Repeated sampler defaults:** `chains=8`, `draws=20000`, `prior_width='5sig'`,
  `tune=1000`, `mkchain_samples=100` are redeclared in `run_single_fit`,
  `run_single_storage_fit`, `run_study`, `run_toy_fits`, and as method
  fallbacks in `Study`. `docs/todos/v0.6_sundry_config.md` already tracks this;
  resolving once from typed config would delete a lot of parser boilerplate.
- **Logging:** `run_syst_*` mix `print()` and `qpym2.utils.logging`; the
  global-`DEBUG` rebinds elsewhere are no-ops.
- **`staging_plan.py` location:** it is pure library code in a package
  documented as "runners." Moving it to `qpym2/io/` (next to
  `staging_writer.py` / `staging_contract.py`) would make `run/` uniformly
  CLI-shaped.
- **Stale docs:** root `AGENTS.md` and `qpym2/AGENTS.md` list all 12 runners as
  canonical and advertise `scripts/gen_params.py`, `collect_results.py`,
  `run_job.sh`, `submit.sh`, etc., none of which exist. Any cleanup should
  update both AGENTS files (and `run/__init__.py`).

## Suggested order

1. Delete `qpym2/run_bak/`.
2. Delete `run_create_staging_deprecated.py` (+ doc reference).
3. Confirm and remove `run_bin_size_fits.py` / `run_bin_size_bias_fits.py`.
4. Extract the shared worker/plumbing module; refactor the three `run_syst_*`
   files onto it.
5. Move `_build_model_grid` and the naming helpers into `cfg/model_utils.py`;
   fix `run_create_input`, `run_single_fit`, `run_toy_fits`, `run_toy_batch`
   to use them.
6. Strip `run_toy_fits.main()` and fix `run_toy_batch` append / `Tee`.
7. Decide the future of the pre-v0.6 pipeline (`run_create_input` →
   `run_single_fit` → `run_fits`, toys) versus the storage/study pipeline, and
   deprecate or rewire the TSV runners accordingly.
8. Update `run/__init__.py`, both `AGENTS.md` files, and add at least
   smoke/import tests for the remaining runners.

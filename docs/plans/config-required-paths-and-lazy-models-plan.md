# Plan: required config paths and selected-model validation

**Status:** implemented (Part A + Part B); machine configs list only `data_root`
and the relative paths they override
**Scope:** make `Layout` read every directory path from YAML and fail loudly when
one is missing; make `from_cfg` validate only the model that was requested.
**Depends on:** commit `d9fff64` (typed config objects). Independent of the CLI
plan in `runner-cli-common-args-plan.md`.
**Explicitly excluded:** dataclass hashability, `assert` cleanup, `--blinded`
string coercion, and the failing version test are tracked separately (see §5).

## 1. Problems

1. `qpym2/cfg/layout.py:172-200` invents paths when a key is absent
   (`staging -> <data_root>/staging`, `fit -> <data_root>/fits`,
   `bkg_mc -> MC/ares`, ...), and `:181-190` derives `plots`, `syst`, and `toys`
   from `data_dir`. A misspelled or missing key silently redirects output
   instead of failing. Verified: `Layout.from_cfg({"infrastructure":
   {"data_root": "/tmp/x", "output_paths": {}}})` returns `/tmp/x/fits`.
2. `qpym2/cfg/load.py:192-201` constructs a `Model` for every entry in
   `cfg.models`, and `Model.from_cfg` validates on construction
   (`qpym2/cfg/model.py:205`, `:221`). A stale model that is never selected
   breaks staging, inputs, fits, and studies. Verified: a `stale` model with
   `binning.u_range` makes `from_cfg(..., model_key="good")` raise.

Both contradict the stated contract that live YAML is the source of truth and
that `load()` returns resolved values.

## 2. Part A — every directory path comes from YAML

### 2.1 Target rule

- `environments/base.yaml` declares a default for **every** directory key.
- `Layout.from_cfg` reads them literally: no `or` fallback, no derivation from
  `data_dir`.
- Missing keys are collected and raised together as one `ValueError` naming the
  YAML keys, at `load()` / `from_cfg()` time.
- Only true input *files* remain optional (`jags`, `corrmat`, `lss_data`,
  `results_raw`, `reduced_data`), because their defaults are machine-specific.

### 2.2 Field classification

| Field | YAML key | After |
|---|---|---|
| `staging` | `output_paths.staging_dir` | required |
| `fit` | `output_paths.fit_dir` | required |
| `fit_data` | `output_paths.fit_data_dir` | required |
| `plots` | `output_paths.plots_dir` | required |
| `artifacts` | `output_paths.artifact_store` | required |
| `syst` | `output_paths.systematic_dir` | required |
| `toys` | `output_paths.toy_results_dir` | required |
| `bm_dir` | `directories.bm_dir` | required |
| `bkg_mc` | `directories.bkg_mc_dir` | required |
| `ndbd_mc` | `directories.ndbd_mc_dir` | required |
| `data_dir` | `output_paths.data_dir` | optional, legacy grouping only; no derivation |
| `jags`, `corrmat`, `lss_data`, `results_raw`, `reduced_data` | `data_files.*` | optional, `Layout.require()` |

### 2.3 YAML changes

`config/environments/base.yaml` — fill the two missing output defaults:

```yaml
  output_paths:
    staging_dir: "staging"
    fit_dir: "fits"
    fit_data_dir: "fit_data"
    plots_dir: "plots"
    artifact_store: "artifact_store"
    systematic_dir: "syst_results"
    toy_results_dir: "toy_results"
    data_dir: null          # legacy grouping; not used for derivation
```

`config/environments/local.yaml` — pin the values that currently match the
on-disk layout (only `systematic_dir` / `toy_results_dir` are new):

```yaml
  output_paths:
    staging_dir: "staging"
    fit_dir: "tech_note/fits"
    fit_data_dir: "fit_data"
    plots_dir: "tech_note/plots"
    systematic_dir: "tech_note/syst_results"
    toy_results_dir: "tech_note/toy_results"
    artifact_store: "artifact_store"
```

`config/environments/nersc.yaml` — no change required: it inherits the base
defaults above `data_root`. Add a comment stating that so future edits keep it
explicitly deliberate.

`scripts/setup_data_dir.sh` — no code change. It copies `base.yaml` plus the
selected environment, so generated data configs carry the defaults. Verify with
one `setup_data_dir.sh` run against a temp directory.

### 2.4 Code changes (`qpym2/cfg/layout.py`)

1. Add `_require_path(cfg, raw_val, yaml_key, root_key=None) -> Path` that raises
   `ValueError` for `None`/`""` and returns the resolved `Path`.
2. In `Layout.from_cfg`, replace the `or` fallbacks (`:172-190`) with that
   helper, and collect missing keys so the error lists all of them:

   ```
   Missing required config paths:
     - infrastructure.output_paths.fit_dir
     - infrastructure.output_paths.systematic_dir
   Set them in the environment config (config/environments/<env>.yaml) or inherit
   the defaults in config/environments/base.yaml.
   ```

3. Delete the `plots`/`syst`/`toys` derivation from `data_dir`; each is read
   directly.
4. Delete `assert bm_dir is not None ...` (`:201`); it becomes unreachable
   because the values are required.
5. `Layout.require()` stays, but `_REQUIRE_KEYS` shrinks to the optional file
   fields (`jags`, `corrmat`, `lss_data`, `results_raw`). Directory fields become
   non-`Optional`, so `paths.require("fit_data")` call sites in
   `qpym2/studies/*.py` revert to plain `paths.fit_data`.
6. `qpym2/cfg/staging.py:363` (`str(cfg.infrastructure.data_files.reduced_data)`)
   becomes an explicit `ValueError` with the YAML key, consistent with
   `Layout.require`.

### 2.5 Compatibility check

Resolved layout for `-e local` before → after (no file moves):

| field | before | after |
|---|---|---|
| staging | `MC/staging` | same |
| fit | `MC/tech_note/fits` | same (explicit) |
| fit_data | `MC/fit_data` | same |
| plots | `MC/tech_note/plots` | same (explicit) |
| systematic_dir | `None` (study syst commands error out) | `MC/tech_note/syst_results` |
| toy_results_dir | `None` | `MC/tech_note/toy_results` |
| artifact_store | `MC/artifact_store` | same |

Storage UUIDs are unaffected: hashes use `staging_id`, cuts, transforms, and
model coordinates only (`storage/schema.py`). The golden tests in
`qpym2/tests/test_cfg_objects.py:34-47` must stay green.

### 2.6 Tests

- Rewrite `test_layout_require_and_precedence`
  (`test_cfg_objects.py:195`) into:
  - `test_layout_requires_every_directory`: complete minimal config in a fixture;
    parametrize by deleting each required key and assert `ValueError` mentions
    that YAML key.
  - `test_layout_optional_files`: `require()` still raises for `jags`/`corrmat`.
- Add a shared `complete_infra(tmp_path)` fixture in `qpym2/tests/conftest.py`
  (or a helper in `test_cfg_objects.py`) and reuse it in
  `test_from_cfg_model_defaults_and_lazy_h2uv` (`:264`), which currently passes
  only `data_root`.
- Add `test_shipped_environments_complete`: compose `local` and `nersc` and
  assert every `Layout` directory field is set. This is the regression guard for
  future tier edits.
- Existing composition tests (`test_config_composition.py`) use the real
  config and should pass unchanged.

### 2.7 Docs

- `config/README.md:29`, `config/config_guide.md:38` and the tier tables: state
  that `base.yaml` defines every directory default and that omitting one is a
  load-time error.
- `docs/v0.6-storage-and-config-guide.md:72` and the `Layout` field list
  (`:100`): `syst`/`toys` are now always present; note the removal of
  `data_dir` derivation.
- Root `AGENTS.md` config section and `config/AGENTS.md` editing rules: add
  "never omit an `output_paths`/`directories` key; add a default to
  `base.yaml` instead".

## 3. Part B — validate only the requested model

### 3.1 Target state

`Config` stores resolved *plain* model specifications and builds a `Model` only
when one is asked for. `from_cfg` validates exactly the selected key; every
other key is validated the first time `get_model(key)` returns it.

### 3.2 `Config` shape

Replace `models: Mapping[str, Model]` (`load.py:166`) with:

| field | type | contents |
|---|---|---|
| `model_key` | `str` | resolved selected key |
| `model` | `Model` | selected model, already validated |
| `model_specs` | `Mapping[str, Mapping[str, Any]]` | per-model dict with `model_defaults` merged and fallback components injected |
| `co_cuts`, `ndbd_cutoffs` | `Mapping[str, str]` | global cut maps, parsed once |
| `get_model(key=None)` | method | returns `model` for the selected key, otherwise builds `Model.from_spec(...)`; `KeyError` lists available keys |

Keep `paths`, `stage`, `run`, `pipeline_version` as today. All fields are plain
containers, so `Config` remains frozen and becomes picklable without OmegaConf.

### 3.3 Code moves

- `qpym2/cfg/model.py`
  - Add `build_model_specs(cfg) -> dict[str, dict]`: one `OmegaConf.to_container`
    pass per model with `merge_model_defaults`, plus the existing
    `components` fallback chain (`model -> cfg.components -> cfg.analysis.components`)
    resolved during the build so `Model.from_spec` never touches OmegaConf.
  - Add `Model.from_spec(key, spec, *, co_cuts, ndbd_cutoffs) -> Model`: the
    current body of `Model.from_cfg` (`:199-247`), unchanged in behavior and
    error messages. All validation stays here, so it runs only for the model
    being built.
  - Keep `Model.from_cfg(cfg, model_key)` as a two-line wrapper
    (`build_model_specs` + `from_spec`) because
    `config_builders.get_h2uv_model` / `get_comp_cfg` /
    `validate_staging_coverage` call it.
- `qpym2/cfg/load.py`
  - Delete the eager loop at `:192-201`.
  - `from_cfg` calls `build_model_specs`, validates only the selected key via
    `Model.from_spec`, and stores it in `Config.model`; the other specs stay in
    `Config.model_specs`.
  - `Config.get_model` builds non-selected models from `model_specs` on demand;
    no cache in the first pass (construction is pure dict work; measure before
    adding one).
  - `Model.to_spec()` provides the inverse of `from_spec` for fixtures and
    round-trip checks.
- `qpym2/cfg/config_builders.py` — no change beyond what the wrapper preserves.

### 3.4 API compatibility

- `cfg.models` disappears. In-tree users: `test_config_composition.py:28`
  (`cfg.models.tech_note_200...`) and `test_hydra_adapter.py:25`
  (`"tech_note_200" in cfg.models`). Rewrite both as
  `cfg.get_model("tech_note_200")` / `"tech_note_200" in cfg.model_specs`.
- If external notebooks need the old attribute, add a read-only `models`
  property returning `{k: self.get_model(k) for k in self.model_specs}`.
  Recommendation: do not add it; it re-introduces eager validation.
- Unknown selected key still fails at `load()` through `resolve_model_key`; an
  unknown key requested later fails in `get_model` with the existing message.
- Docs to update: `docs/v0.6-storage-and-config-guide.md:99-104`,
  `config/README.md`, `config/config_guide.md`, and the root `AGENTS.md`
  sentence "holding `(paths, stage, model, run, models)`".

### 3.5 Tests

- `test_unselected_invalid_model_does_not_fail_load`: `stale` model with
  `binning.u_range` and `good` selected → `load()` succeeds.
- `test_selected_invalid_model_still_fails`: select `stale` → same
  `ValueError` text as today.
- Same pair for a structurally broken model (missing `roi`) and for an invalid
  `prior_width`, to prove parsing is deferred, not just validation.
- `test_get_model_builds_other_models`: `cfg.get_model("tech_note_250").threshold == 250`.
- Optional: `pickle.loads(pickle.dumps(cfg))` round-trip (guards the
  plain-container requirement).

## 4. Sequencing

Each step is one commit and leaves the suite green except step 0, which is the
prerequisite fix.

0. **Prerequisite (separate commit):** make
   `test_hydra_adapter.py:24` assert against `qpym2.cfg.__version__`, update the
   two `"0.6.0"` defaults in `load.py`, and the `config_guide.md` example block.
1. **Part A code + YAML:** `layout.py` strict resolution, `base.yaml`/
   `local.yaml` defaults, shrink `_REQUIRE_KEYS`, drop the `assert`, fix
   `staging.py:363`.
2. **Part A tests + docs:** fixture, rewritten layout tests, environment
   completeness test, doc updates.
3. **Part B code:** `build_model_specs` / `Model.from_spec` / lazy `Config`.
4. **Part B tests + docs:** new validation tests, `cfg.models` rewrites, doc
   updates.

## 5. Out of scope (tracked separately)

- `frozen=True` but unhashable `Model`/`Config` (dict fields).
- `assert` removal in `staging.py` (`:150-154`, `:184-185`).
- `_cli.point_from_args` coercing a blinding string to `bool`.
- `Run`/`Batch` hardcoded defaults duplicating `execution_profiles`.
- Version bump completion (`0.6.1` everywhere) — covered by step 0.

## 6. Verification

```bash
source activate.sh
ruff check qpym2/cfg qpym2/storage qpym2/studies qpym2/tests
pytest -m "not integration"

# No-write path resolution for every shipped environment
python -m qpym2.run.run_single_storage_fit -e local -a base -m tech_note_200 \
    --co-cut gamma10_v150 --ndbd-cutoff u1740 --co-shift 0.8 --dry-run
python -m qpym2.run.run_single_storage_fit -e nersc -a base -m tech_note_200 --dry-run

# Negative checks
QPYM2_CONFIG_DIR=<tmp-config-without-fit_dir> python -m qpym2.run.run_single_storage_fit --dry-run
#   -> ValueError listing infrastructure.output_paths.fit_dir
python - <<'PY'  # unselected stale model must load
...
PY
```

Acceptance: `pytest -m "not integration"` fully green, `b164fca99496` still
produced for the dry-run point, and staging preview unchanged for `-e local`
(modulo the local MC data being present).

# Plan: shared, config-tied argument handling for `qpym2/run/`

**Status:** proposal; resolved decisions in §10  
**Scope:** design of a common argparse layer whose options are declared against the
composed Hydra config. For the current implementation, scope is limited to the
new config layer (Phase 2): no runner/CLI behavior or SLURM script changes.  
**Related:** [`../ai/reviews/2026-11-20-run-module-cleanup-review.md`](../ai/reviews/2026-11-20-run-module-cleanup-review.md),
[`../todos/v0.6_sundry_config.md`](../todos/v0.6_sundry_config.md),
[`../todos/analysis-workflow-and-config-reorganization.md`](../todos/analysis-workflow-and-config-reorganization.md),
[`v0.6-config-study-identity-plan.md`](v0.6-config-study-identity-plan.md).

## 1. Problem statement

Every runner re-declares the same flags with hard-coded defaults:

- tier selection: `-e/--environment`, `-a/--analysis`, `--staging`, `-m/--model-key`,
  `--config-dir`;
- model point: `--co-cut`, `--ndbd-cutoff`, `--co-shift`, `--ndbd-shift`,
  `--blinded`, `--skip-roi`;
- fit/sampler: `--prior-width`, `--mkchain-samples`, `--save-trace`,
  `--chains`, `--draws`, `--tune`, `--single-core`;
- invocation: `--dry-run`, `--force`/`--overwrite`, `--suffix`, `--study-dir`,
  `-v`.

The same values also exist in YAML (`config/models`, `config/analysis`, study
`reference`/`bias`/`syst` blocks), but the CLI defaults are unrelated literals.
Consequences already visible in the tree:

- `chains=8`, `draws=20000`, `prior_width='5sig'`, `tune=1000`,
  `mkchain_samples=100` are copied into five parsers and several method
  signatures; changing a policy default requires a repo-wide grep.
- `--model-key` vs `--model`, `--blinded` as a bool in one place and a
  true/false/custom-dataset string in another.
- `"None"`/`"null"`/`""` normalization is duplicated
  (`run_single_fit.py`, `run_single_storage_fit.py`).
- `analysis = args.analysis or args.environment` fallbacks, `default="local"`
  parser defaults, and `default='gamma10_v150'` point defaults silently mask
  configuration.
- Study runners mutate `study.cfg` *after* assembly
  (`run_study.py:272-287`) instead of feeding a single override channel.
- TSV/launcher generation (when restored) would have to duplicate the flag
  list again unless it shares a registry.

The review's item 8 and `v0.6_sundry_config.md` both call for the same fix:
**resolve sampler/prior/toy values once from typed config; treat CLI values as
explicit overrides; record the final values.**

## 2. Design principles

1. **YAML/config owns defaults.** For options that have a config home, argparse
   uses `default=argparse.SUPPRESS`, so an omitted flag is absent and cannot
   mask a config value. Model-point values are the exception by decision:
   they are invocation inputs passed to library functions (see §4.2 / §6.1),
   and their defaults live in one `FitPoint` declaration, not in each parser.
   Invocation flags such as `--dry-run`, `--force`, and `--verbose` also have no
   config default.
2. **Every config-backed CLI option declares its config address.** One registry
   entry says "this flag writes `run.sampler.chains`". The same entry supplies
   the flag name, type, choices, and help text. Adding an option is one table
   row. Options with no config home declare `config_path=None` explicitly.
3. **Four argument classes are kept distinct.**
   - *Tier selection* — inputs to Hydra composition (`environment`, `analysis`,
     `staging`, `execution_profile`, `config_dir`).
   - *Config overrides* — values that address a resolved config leaf
     (sampler, prior, toy, syst, batch execution).
   - *Invocation inputs* — model-point values passed to library functions
     (`co_cut`, `ndbd_cutoff`, `co_shift`, `blinded`, ...); no config path.
   - *Invocation flags* — flags with no config default (e.g. `--dry-run`,
     `--force`, `--verbose`, `--help`, `--list-elements`).
4. **One resolution path.** `args -> sparse override tree -> composed cfg ->
   typed request`. Runners must not read scientific values from `args` after
   resolution.
5. **Typed views, not dicts.** Resolved values are exposed as frozen
   dataclasses (`FitPoint`, `SamplerSettings`, ...), matching the dataclass
   direction already used by `studies/point.py` and the identity plan.
6. **Provenance is observable.** Dry-run/manifest output can report each
   effective value and whether it came from config, study YAML, `-o`, or a
   typed flag.
7. **Preserve the dual-use convention.** Importable library functions keep
   explicit keyword signatures; the shared layer only exists at the CLI edge.

### Non-goals

- Replacing argparse with Click/Typer/pydantic-settings. The repo is stdlib
  argparse; the win is consolidation, not a new dependency.
- Making `studies/` or the storage layer depend on `qpym2/cfg/cli.py`.
- Redesigning study sweep semantics. This plan only gives existing study
  settings one override channel.

## 3. Target layering

```
qpym2/cfg/cli.py          # option registry + parser builders + override extraction
qpym2/cfg/request.py      # FitPoint / FitSettings / SamplerSettings / ExecutionOptions / BatchSettings / RunRequest
qpym2/run/run_*.py        # compose groups, resolve, call library function
config/<tier>/*.yaml      # defaults; single source of truth
```

`cli.py` depends on `hydra_adapter` and `request`; runners depend on both.
`request.py` must not import `run/` (layering direction: `cfg` is lower than
`run`).

A `RunRequest` is deliberately *not* the library API. It is the CLI/edge
representation, so `run_single_storage_fit(cfg, ...)` can still be called by
notebooks and `studies/point.py` with plain keywords.

## 4. The option registry

### 4.1 Entry type

```python
# qpym2/cfg/cli.py
@dataclass(frozen=True)
class Option:
    dest: str                       # argparse dest / dataclass field
    flags: tuple[str, ...]          # canonical flag(s)
    config_path: str | tuple[str, ...] | None  # address(es); None = runtime/point
    help: str
    group: str                      # "select" | "point" | "sampler" | ...
    kind: str = "value"             # value | flag | tri_state | nargs
    type: Callable[[str], Any] | None = None
    choices: Sequence[Any] | None = None
    nargs: str | int | None = None
    metavar: str | tuple[str, ...] | None = None
    default: Any = argparse.SUPPRESS   # used for config_path=None options
```

For config-backed options the parser always uses `argparse.SUPPRESS`. Point
defaults are read from the `FitPoint` declaration, so `--co-shift` has one
default in the whole codebase. Invocation flags use their explicit CLI default
(typically `False`) and never write to the config tree.

The registry is a tuple of `Option`s plus group names. The equivalent of the
current `parse_args()` in each runner becomes:

```python
def build_parser(description: str, groups: Sequence[str], *, section: str | None = None):
    p = argparse.ArgumentParser(description=description, ...)
    for opt in select_options(groups, section=section):
        default = argparse.SUPPRESS if opt.config_path is not None else opt.default
        p.add_argument(*opt.flags, dest=opt.dest, default=default, ...)
    return p
```

`section` rewrites the config address for study runners: the same
`--chains` option is `syst.chains` in a systematic study, `bias.chains` in a
bias study, and `run.sampler.chains` for a single fit. That is required because
the current study YAMLs already own `bias.chains`/`syst.chains`
(`studies/example_bias_study/study.yaml`, `studies/example_bm_binning_study/study.yaml`).

A small extension supports fallback addresses when a study block is absent:

```python
config_path: str | tuple[str, ...]   # first existing path wins; write to first
```

### 4.2 Suggested groups

| Group | Options (canonical) | Default config address |
|---|---|---|
| `select` | `-e/--environment`, `-a/--analysis`, `--staging`, `--config-dir`, `--execution-profile` | Hydra kwargs, not merged |
| `model` | `-m/--model-key` | runtime selection resolved by `_get_model_key` |
| `point` | `--co-cut`, `--ndbd-cutoff`, `--co-shift`, `--ndbd-shift`, `--blinded`, `--skip-roi` | **none** — invocation inputs (§6.1) |
| `fit` | `--prior-width`, `--mkchain-samples`, `--save-trace` | `fit.*` |
| `sampler` | `--chains`, `--draws`, `--tune`, `--single-core` | `run.sampler.*`, `run.single_core` |
| `execution` | `--dry-run`, `--force`, `--suffix`, `--study-dir`, `-v/--verbose` | invocation flags or runner-specific config |
| `batch` | SLURM submission resources and log naming | `execution.batch.*` |
| `toys` | `--n`, `--bias-min`, `--bias-max`, `--seed`, `--write`, `--no-append`, `--output-csv`, `--log-file` | `toys.*` |
| `syst` | `--category`, `--dq-mode`, `--n-dq`, `--n-samples`, `--stat-only`, `--njobs`, `--bias-csv`, `--xmin-bias`, `--lss-data-path` | `syst.*` |
| `staging` | `--roles`, `--execute`, `--additional-coverage-margin` | `staging.*`; `--execute` is an invocation flag |

Runner-specific flags stay local. Example: `run_create_input` keeps
`--ndbd-syst`, `--co-shifts` (the plural grid axis); `run_syst_lss` keeps its
`sscl`/`dq` subcommands.

Because the CLI is allowed to break (§10), flags have exactly one canonical
spelling. `--model`, `--overwrite`, bare boolean `--blinded`, and the old
`--analysis`-implied-by-`--environment` behavior are removed rather than
aliased. Every removal must be reflected in the remaining SLURM scripts, docs,
and any restored TSV producer.

### 4.3 Tri-state and optional values

Two normalizations must live in the registry, not in runners:

- `--blinded [VALUE]` with `nargs="?"`, `const=True`, `default=SUPPRESS`:
  bare `--blinded` → `True`, `--blinded false` → `False`, any other string → a
  custom HDF5 dataset name. Replaces `_parse_blinded`.
- A shared `optional_str` type that maps `""`, `"none"`, `"null"`, `"None"` →
  `None`, replacing the duplicated blocks in `run_single_fit` /
  `run_single_storage_fit`.

`--no-*` pairs are generated automatically for config booleans so a YAML value
of `true` can be overridden, not just OR-ed.

## 5. Resolution pipeline

### 5.1 Sparse override tree (not a dotlist string)

Rather than formatting `--chains 4` into `run.sampler.chains=4` (quoting,
list, and `None` pitfalls), build a sparse `DictConfig` containing only the
options the user actually supplied:

```python
def cli_overrides(args, options) -> DictConfig:
    tree = OmegaConf.create({})
    for opt in options:
        if opt.config_path is None:
            continue
        if opt.dest not in vars(args):       # SUPPRESS => not provided
            continue
        OmegaConf.update(tree, opt.config_path, getattr(args, opt.dest), merge=True)
    return tree
```

When `config_path` is a fallback tuple, write to the first address (resolve
`{section}` templates at parser-build time).

`hydra_adapter.get_config` and `studies/config.load_study_config` gain an
optional `overrides_cfg: DictConfig | None` parameter merged after composition
and after the study YAML respectively. This has three benefits:

- typed values never round-trip through strings;
- Hydra `struct` mode cannot reject an unknown CLI path at the dotlist stage;
- the sparse tree *is* the provenance record (`cli_overrides` leaves = CLI).

If passing string overrides outward is still required (SLURM/manifest), a
`to_dotlist()` helper can serialize the tree at the boundary.

### 5.2 Precedence

One documented order, enforced in one place:

1. Hydra tier composition (`config/config.yaml` + `environments` + `staging` +
   `analysis` + `execution_profiles`).
2. Study YAML (study runners only), merged by `load_study_config`.
3. Typed CLI flags (sparse tree).
4. `-o/--override` dotlist, applied last as the explicit escape hatch.

**Resolved:** `-o` wins. It is the unconstrained "I know the exact config
path" tool and should beat a typed convenience flag. Point values are outside
this order entirely: they never enter the config tree and are passed straight
to the library function.

### 5.3 Validation

- `Option.choices` and the YAML/config schema must not disagree. Where the
  schema can validate (e.g. `prior_width`), the registry reads the allowed
  values from the schema/dataclass instead of restating them.
- A `validate_config_paths(cfg, options)` test asserts every declared address
  exists in a composed fixture config, so a renamed YAML key fails CI rather
  than at runtime.
- Missing required values raise `ValueError` naming the config path (or the
  invocation argument for point values) and the flag that sets it; never a
  silent hard-coded fallback, per the sundry TODO.

## 6. Config schema changes

### 6.1 New `execution_profiles` tier; no `point` config block

Per decision, model-point values stay invocation inputs. The new config tier
carries fit/run policy and batch-submission defaults. `dry_run`, `force`, and
`verbose` are invocation flags, not config values. `save_trace` is a fit
option.

```yaml
# config/execution_profiles/nominal.yaml
# @package _global_
fit:
  prior:
    width: 5sig
    mkchain_samples: 100
  smoothing: { ... }
  save_trace: false

run:                # execution metadata; NOT part of fit identity
  sampler:
    chains: 8
    draws: 20000
    tune: 1000
    target_accept: 0.9
  single_core: false

execution:
  batch:
    account: m2812
    qos: regular
    constraint: cpu
    tasks: 1
    cpus_per_task: 1
    time_limit: "04:00:00"
    job_name: qpym2-staging
    stdout: "staging_%j.out"
    stderr: "staging_%j.err"
```

```yaml
# config/config.yaml
defaults:
  - environments: local
  - staging: default
  - analysis: base
  - execution_profiles: nominal
  - _self_
```

`--execution-profile` is therefore a *selection* flag, exactly like
`--environment`: `get_config(..., execution_profile="nominal")` appends
`execution_profiles=nominal` to the Hydra overrides. Study YAMLs add
`defaults.execution_profile: nominal` and `load_study_config` forwards it.

Semantics matter here: `fit.prior` and `fit.smoothing` change the posterior
target and therefore the fit identity; `fit.save_trace`, `run.sampler`,
`run.single_core`, and `execution.batch` are run/output metadata and must
**not** enter a fit UUID. This matches
`docs/todos/model-parameter-taxonomy.md`. Today `storage/fits.py` hashes
`chains/draws/tune`; that is a separate identity bug and should not be
reproduced by the new schema.

The batch names map to SLURM concepts: `account` (`-A`), `qos` (`-q`),
`constraint` (`-C`), `tasks` (`-n`), `cpus_per_task` (`-c`),
`time_limit` (`-t`), `job_name` (`-J`), `stdout` (`-o`), and `stderr` (`-e`).
`stdout` and `stderr` may contain SLURM substitutions such as `%j`. These are
configuration defaults only; this phase does not change SLURM scripts or
runner behavior. Values such as `job_name` and log paths may be profile- or
job-specific.

Point defaults are declared once, on the `FitPoint` dataclass, and the parser
builder reads them from there (`Option.default` for `config_path=None`
options). Study YAML `reference.*` still describes a study's nominal point;
that is study data, not a CLI default source. `--co-cut`, `--co-shift`, etc.
remain direct arguments to the library functions.

### 6.2 Model-key resolution

The tree currently has `default_model` and `models:` inside
`config/analysis/base.yaml`, while docs describe a separate `models` tier.
`-m/--model-key` is a runtime request value, not a config leaf:

- keep `defaults.model_key` / `default_model` resolution in
  `config_builders._get_model_key`;
- `RunRequest.resolve` calls `_get_model_key(cfg, args.model_key)` and stores
  the resolved key in `FitPoint.model_key`;
- when the `models` tier is (re)introduced, `-m` may become `models=<key>`
  composition instead; because the registry declares it as a selection option,
  the change stays local.

This is flagged as a remaining decision in §10.

## 7. Typed request layer

```python
# qpym2/cfg/request.py
@dataclass(frozen=True)
class FitPoint:
    model_key: str
    co_cut: str | None
    ndbd_cutoff: str | None
    co_shift: float
    ndbd_shift: float
    blinded: bool | str
    skip_roi: tuple[float, float] | None

@dataclass(frozen=True)
class SamplerSettings:
    chains: int
    draws: int
    tune: int
    target_accept: float
    single_core: bool

@dataclass(frozen=True)
class FitSettings:
    prior_width: str
    mkchain_samples: int
    save_trace: bool

@dataclass(frozen=True)
class ExecutionOptions:
    dry_run: bool
    force: bool
    verbose: bool

@dataclass(frozen=True)
class BatchSettings:
    account: str
    qos: str
    constraint: str
    tasks: int
    cpus_per_task: int
    time_limit: str
    job_name: str
    stdout: str
    stderr: str

@dataclass(frozen=True)
class RunRequest:
    cfg: DictConfig
    point: FitPoint | None
    fit: FitSettings | None
    sampler: SamplerSettings | None
    execution: ExecutionOptions
    batch: BatchSettings | None
    origins: Mapping[str, str]      # config path -> "config" | "study" | "cli" | "-o"
```

`RunRequest.resolve(args, groups=..., section=...)`:

1. splits `select` options (including `--execution-profile`) from config overrides;
2. calls `get_config(...)` / `load_study_config(...)` with the sparse tree;
3. builds `FitPoint` from args, resolving `model_key` with
   `_get_model_key(cfg, args.model_key)`; point fields are *not* read from
   `cfg`;
4. reads and validates fit, sampler, and batch fields from `cfg` (with the
   study-section fallback described in §7.1);
5. combines config-backed settings with invocation flags such as `--dry-run`,
   `--force`, and `--verbose`, then returns the frozen request.

Runners then look like:

```python
def main(argv=None):
    parser = build_parser(
        __doc__, groups=("select", "point", "fit", "sampler", "execution", "batch")
    )
    args = parser.parse_args(argv)
    req = RunRequest.resolve(args, require=("point", "sampler"))
    return run_single_storage_fit(
        req.cfg,
        model_key=req.point.model_key,
        co_cut=req.point.co_cut,
        ...
    )
```

Stage-specific extras (e.g. `--n`, `--category`) are added with a tiny
`add_options(parser, TOY_OPTIONS, section="toys")` before parsing and read
from `req.cfg`/`vars(args)`.

### 7.1 Section fallback for study runners

Study YAMLs already own `bias.chains`, `syst.chains`, etc. The registry
supports a fallback address list:

```python
SAMPLER_OPTIONS = (
    Option("chains", ("--chains",), ("{section}.chains", "run.sampler.chains"), ...),
    ...
)
```

`section` is `"bias"`, `"syst"`, `"toys"`, or `None` depending on the runner.
Read: first existing address wins. Write (`--chains`): the first address, which
must exist in the study schema; `validate_config_paths` enforces that. This
avoids duplicating the whole option table per study mode while keeping study
YAML authoritative.

## 8. Per-runner application

| Runner | Groups | Notes |
|---|---|---|
| `run_create_staging.py` | `select`, `staging` | remove `analysis=args.analysis or args.environment`; `--execute` and `--force` are invocation flags. |
| `run_create_storage_inputs.py` | `select`, `point`, `execution` | `--co-shifts` (plural) stays local grid axis; `--blinded`, `--force`, `--dry-run` shared. |
| `run_single_storage_fit.py` | `select`, `point`, `fit`, `sampler`, `execution` | pilot runner: richest surface, canonical v0.6 path. |
| `run_create_input.py` | `select`, `point`, `staging` | `--co-shifts` and `--ndbd-syst` local; remove dead `--blinded` branch when cleaned. |
| `run_single_fit.py` | `select`, `model`, `point`, `fit`, `sampler`, `execution` | drop duplicate `_parse_blinded`/`"None"` handling; remove the `--model` spelling in favor of `--model-key`. |
| `run_fits.py` | `select`, `fit`, `sampler` | TSV column names should match `Option.dest`; pool jobs should pass a resolved request, not re-derive defaults. |
| `run_toy_fits.py` | library only | if the CLI is kept, use `select`, `point`, `toys`; fix `--write` while doing it. |
| `run_toy_batch.py` | `select`, `point`, `toys`, `execution` | replace hand-written `load_toy_config` merge and broken append logic with config + override tree. |
| `run_study.py` | `select`, `sampler`, `toys`, `syst`, `execution` | move all `study.cfg.syst.*` mutation into overrides passed to `assemble_study`; ideal moment to split into subcommands. |
| `run_syst_lss.py` | `select`, `point`, `sampler`, `syst` | keep `sscl`/`dq` subparsers; share the sampler/syst options. |
| `run_syst_mc.py` | same | plus the shared worker module from the review. |
| `run_ndbd_shift_syst.py` | same | unique, so keep but reuse groups. |

## 9. Migration phases

**Phase 0 — prerequisite.** Delete the untracked `qpym2/run_bak/` duplicate
(review step 1). It contains its own copies of every parser and would make any
grep-based migration misleading.

**Phase 1 — skeleton.**
- Add `qpym2/cfg/cli.py` and `qpym2/cfg/request.py`.
- Add `overrides_cfg` support to `hydra_adapter.get_config` and
  `load_study_config`; keep string `overrides` working during the migration.
- Unit tests: registry integrity, suppressed defaults, precedence, tri-state
  `blinded`, `optional_str`, `validate_config_paths`.
- This phase adds no runner behavior change; individual runner migrations in
  Phases 3-5 are intentionally breaking (§10).

**Phase 2 — config defaults.**
- Add the `config/execution_profiles/` tier (`nominal.yaml`) and wire
  `execution_profiles=<name>` into `config.yaml`, `get_config`, and
  `load_study_config`.
- Put fit/prior, sampler, `fit.save_trace`, and `execution.batch` defaults in
  the profile. Point values and invocation-only flags stay out of config.
- Do not change runner parsers, method fallbacks, SLURM scripts, or runtime
  behavior in this phase; those belong to the later migration phases.
- Record that sampler and batch settings are run metadata, not fit identity;
  changing identity hashing is outside this phase.

**Phase 3 — pilot runner.**
- Migrate `run_single_storage_fit.py` end to end (select + point + sampler +
  execution), with a before/after CLI equivalence test on dry-run output.
- Then `run_create_storage_inputs.py` (point + execution) and
  `run_create_staging.py` (select + staging).

**Phase 4 — legacy grid runners.**
- `run_create_input.py`, `run_single_fit.py`, `run_fits.py`, `run_toy_*`.
- Point out that these runners are scheduled for retirement in
  `v0.6_sundry_config.md`; migrate only the ones with a confirmed lifetime,
  otherwise deprecate rather than beautify.

**Phase 5 — study and systematics.**
- `run_study.py`: pass a typed override tree into `assemble_study`; then split
  into subcommands (`inputs`, `fits`, `toys`, `syst`, `marginalize`, `collect`)
  as suggested by the review. With subcommands, group choice becomes explicit
  instead of 16 sequential `if` blocks.
- `run_syst_*`: migrate onto shared groups **and** the shared worker module
  from the review; the option work and the worker extraction should land
  together to avoid touching those files twice.

**Phase 6 — cleanup.**
- Update `run/__init__.py`, `qpym2/AGENTS.md`, root `AGENTS.md`, and the
  `scripts/` command examples with the canonical flag spellings.
- Remove the legacy `--model` / `--overwrite` spellings and the
  `analysis or environment` fallback from any remaining docs and scripts.
- Add import/smoke tests for every remaining runner.
- Optional: if `scripts/gen_params.py` is restored, derive TSV columns and
  grid definitions from the same registry so launchers cannot drift from the
  CLI.

## 10. Decisions

### Resolved

1. **Point selection is not config.** `co_cut`, `ndbd_cutoff`, `co_shift`,
   `ndbd_shift`, `blinded`, `skip_roi` remain invocation arguments to library
   functions. Their defaults are declared once on `FitPoint`; they never enter
   the config tree.
2. **Fit/run defaults live in a new `config/execution_profiles/` tier**
   (`nominal.yaml`), selected by `--execution-profile` /
   `defaults.execution_profile`. `fit.prior` and `fit.smoothing` are fit
   identity; `fit.save_trace`, `run.sampler`, `run.single_core`, and
   `execution.batch` are run/output metadata.
3. **SLURM settings are owned by the execution profile.** Keep the batch
   resource and account/queue/log fields together under `execution.batch`;
   do not split them into the environment tier. Profiles may provide different
   batch defaults when needed.
4. **`-o/--override` is applied last** and beats a typed CLI flag.
5. **The CLI breaks to canonical spellings.** Remove `--model`,
   `--overwrite`, boolean-only `--blinded`, and
   `analysis = args.analysis or args.environment`.

### Remaining

6. **Model selection mechanism.** Keep `-m/--model-key` as a runtime value
   resolved by `_get_model_key` for now, or take this migration as the moment
   to reconcile `config/analysis/base.yaml`'s embedded `models:` with a real
   `models` Hydra tier and make `-m` a `models=<key>` selection. The registry
   change is local either way.
7. **Does the registry also drive SLURM/TSV generation?** If
   `scripts/gen_params.py` is restored, sharing the registry prevents
   launcher/CLI drift. If not, keep the scope to argparse only.

## 11. Acceptance criteria

- No runner declares a sampler/prior default literal; `grep -n
  "chains.*default=\|draws.*default=\|prior_width.*default=" qpym2/run/` is
  empty. Point defaults appear only in `FitPoint`.
- Omitting a config-backed flag never changes a config-provided value.
- `--help` names the config path (or "request value"/"invocation flag") for
  every option.
- `-o`, typed flags, and study YAML follow the documented precedence in a test.
- One `--blinded`/`None` normalization implementation, covered by tests.
- Removed spellings (`--model`, `--overwrite`) are gone from `scripts/`,
  `docs/`, and `run/__init__.py`; no alias silently survives.
- A dry-run/`--show-config` output reports every effective scientific value
  and its origin.
- Every runner's parser is smoke-tested; `validate_config_paths` passes on the
  composed fixture config.
- `qpym2/cfg/request.py` has no import from `qpym2/run/`.

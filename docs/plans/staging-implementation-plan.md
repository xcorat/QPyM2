# Plan: implement the v0.6 staging runner

**Status:** Proposed implementation plan; threshold coverage and Perlmutter
Conda bootstrap should be confirmed before implementation.

**Scope:** Replace the deprecated staging runner with a small, validated ROOT
staging workflow while preserving the staged-file contract used by current
input and systematic code.

## Goals and constraints

- Create a new `qpym2/run/run_create_staging.py`; do not restore the deprecated
  implementation as the new canonical runner.
- Preserve the current ROOT output contract: tree `uvtree`, branches
  `u0`, `v0`, `ch1`, `ch2`, `ds`, and `t`, and the existing flat staging
  filenames/locations expected by downstream code (`data.root`, `ndbd.root`,
  and source-named MC files).
- Preserve `u0` and `v0` as the unshifted event coordinates. Systematic
  workflows use them as the nominal values from which smeared/shifted
  coordinates are derived.
- Allow an expected source to produce a valid staged file with zero selected
  events. Record the zero count; do not treat it as a staging failure.
- Treat a missing source file, missing input tree/branch, failed Snapshot, or
  invalid output schema as an error. A missing source must not be represented as
  an empty histogram/file.
- Keep existing storage-input, fit, and systematic behavior unchanged unless a
  staging integration test demonstrates that a particular consumer must change.
- Keep ROOT as the staging output format in this implementation. Parquet and a
  format-independent downstream I/O migration are separate follow-up work.

## Current findings

- `qpym2/run/run_create_staging.py` was deprecated and has been moved to
  `qpym2/run/run_create_staging_deprecated.py`. Its useful behavior can be
  consulted for parity, but it is not the target API.
- `config/staging/default.yaml` already owns common staging cuts, the output
  tree/columns, and source roles. `build_staging_config()` in
  `qpym2/cfg/config_builders.py` resolves this contract without selecting a
  model.
- The old runner discovers background sources from the JAGS table, uses a
  wildcard for NDBD MC, and stages reduced data. Existing downstream input code
  expects flat staged ROOT paths and reads `u0`/`v0` directly.
- `qpym2/io/rdf.py:create_rdf()` currently catches errors and only logs them.
  That masks failed ROOT writes. Its callers cannot determine whether a valid
  output was produced.
- `config/models/tech_note.yaml` defines model thresholds of 150, 200, and
  250 keV (with `shift_padding: 10`). `qpym2/core/qroot.py:get_roi_cuts()` shows
  the relevant lower-detector energy as `TotalEnergy - Energy`, together with
  the energy-ordering cut `Energy > TotalEnergy/2`.
- `qpym2/storage/inputs.py` currently uses `cfg.staging.version` in its input
  hashes and reads the established flat staging paths. Changing stage
  directories or filenames would require a downstream migration and is not
  assumed here.

## Threshold ownership and semantics

The stage needs an energy threshold for *coverage*, but it should not look up
the selected model and silently copy that model's fit threshold. That would
couple reusable staged files to a model and could discard events needed by a
lower-threshold model or a systematic shift.

1. Keep `models.<model>.roi.threshold` as the model's analysis threshold.
2. Add an explicit staging coverage setting in `config/staging/default.yaml`,
   proposed as `staging.coverage.min_detector_energy` (keV). It describes the
   lowest lower-detector energy retained in the shared stage, not the threshold
   used by any one fit.
3. Build the raw-input filter from the configured QROOT branch names. Preserve
   the energy ordering (`Energy > TotalEnergy/2`) and apply the configured
   lower-detector floor to `TotalEnergy - Energy`, using the existing strict
   comparison convention unless parity checks require otherwise.
4. Choose the coverage floor to include the lowest supported model threshold
   and the margin needed for downstream shifts/systematics. Confirm this value
   against the actual supported models and shift ranges before setting the
   production default. If a requested model/systematic needs events below the
   configured stage floor, fail a compatibility check or request a broader
   stage; do not silently substitute the model threshold.
5. Include this coverage setting in the staging contract version/manifest. A
   coverage change changes staged event content and therefore must not be
   treated as the same stage contract.

The broad total-energy preselection remains independently configurable in the
staging tier. Model ROI, binning, and fit-only cuts remain downstream.

## Conda environment initialization

Create a dedicated Conda environment named `v06` for this checkout and use it
for both interactive and staging-job execution.

1. Update `environment.yml` to name `v06` and declare the dependencies needed
   by the supported workflows, including PyROOT/ROOT, PyMC/PyTensor/ArviZ,
   NumPy/SciPy, pandas/PyTables, h5py, xarray/netCDF4, Hydra/OmegaConf, and the
   project package. Confirm package availability and compatible versions on
   Perlmutter before relying on the spec.
2. Update `activate.sh` to initialize the Perlmutter Conda command using the
   supported NERSC mechanism and activate `v06`. Do not use the old
   `/data/cuore/conda` micromamba root or the shared `sachi/qpym2` prefix for
   this workflow.
3. Align `docs/setup.md` and the relevant README/agent setup instructions with
   environment creation, activation, and validation. Keep this environment
   setup change separate from scientific staging logic.

## Implementation phases

### Phase 1 — configuration and source/task planning

- Add and validate the stage coverage setting described above.
- Extend the staging config builder to return the effective cuts, QROOT branch
  names, output tree/columns, coverage value, source roles, and output paths as
  one resolved staging configuration.
- Add deterministic source discovery and task construction for background MC,
  NDBD MC, and data. Validate required source sets before starting writes;
  expand wildcard sources explicitly and fail if a required pattern matches no
  files.
- Keep the current configured output directory and filenames so existing
  consumers continue to work.
- Provide a no-write preview of resolved sources, filters, and destination
  paths. The preview must not submit jobs or create staged outputs.

### Phase 2 — ROOT writer and new runner

- Implement a focused ROOT staging writer and a thin `run_create_staging.py`
  CLI. Keep the scientific transformation definitions and output columns
  unchanged (`u0`, `v0`, `ch1`, `ch2`, `ds`, `t`).
- Make output-directory creation, Snapshot completion, and output-file checks
  explicit. Write to a temporary path and move into the established destination
  only after the output ROOT file and tree can be opened and validated.
- Permit zero selected entries when the input source/tree is valid. Record the
  input count, selected count, and output count, including zero.
- Add a sidecar staging manifest for the resolved contract, source paths and
  available source metadata, output schema/counts, creation time, and code
  revision. Write a per-output sidecar (or have each task return metadata for a
  single parent-side collector); do not let parallel workers append to or
  overwrite one shared manifest. Keep manifests additive: do not require
  downstream consumers to read them in this phase.
- Record a stable transformation identifier (currently
  `qroot_m2_to_uvtree_v1`) in the contract metadata and preview. The identifier
  participates in contract comparison; transformation expressions do not need
  a separate hash. Change the identifier when staging transformation semantics
  change, and bump `staging.version` when that change affects staged data so
  downstream input hashes are invalidated. Record the git commit and
  dirty-working-tree flag as provenance, not as transformation identity.
- Preserve the current explicit overwrite behavior only if requested. Never
  silently replace an output produced under a different contract; require a
  contract-version change or explicit rebuild and report what will be replaced.

### Phase 3 — ROOT error policy

Use errors for failed or invalid I/O, not for empty selections:

| Condition | Behavior |
|---|---|
| Expected raw source is absent or a pattern has no matches | Raise an actionable error before staging begins. |
| Input ROOT file/tree/required branch cannot be opened/read | Propagate an error with the source and task context. |
| Input is valid but filters select zero events | Write/retain a valid zero-entry staged tree and record count `0`. |
| Snapshot fails or output file/tree/schema is invalid | Raise; do not report the task as successful. |

For `qpym2/io/rdf.py`, remove the broad exception swallowing in the staging
writer path and let failures propagate. Add source/task context in the staging
runner with exception chaining. Keep empty-histogram behavior in downstream
histogram consumers; do not change `qpym2/io/staging.py` or fit/systematics
consumers unless tests identify a concrete missing-file ambiguity that requires
a narrow fix.

This should be a localized I/O change, not a general rewrite: the expected code
touches are `qpym2/io/rdf.py`, the new staging runner/writer, and focused tests.
Any broader `rdf.py` callers should be inventoried and tested before changing
their behavior.

### Expected change size

- The error-policy change itself should be small: adjust the staging write path
  in `qpym2/io/rdf.py` and add focused tests. No blanket change to all readers is
  planned.
- The staging replacement is a medium, self-contained change: staging config
  and builder, a new runner/writer and source planner, per-output validation /
  manifest handling, plus synthetic ROOT and pure planning tests.
- Environment setup and supported staging launch scripts are a separate small
  set of changes. No fit, storage-input, histogram, or systematic consumer
  changes are expected in the first pass.

### Phase 4 — execution adapters and workflow integration

- Keep task generation separate from execution so the same resolved tasks can
  run serially, with a local pool, or through the existing Perlmutter packed
  execution path.
- Update staging submission integration only as needed for the new CLI and
  `v06` environment. Remove stale hard-coded checkout paths from the staging
  SLURM scripts that are still supported; do not change unrelated fit/toy
  launchers.
- Leave downstream input, fit, and systematic paths unchanged. First verify
  that generated files have the established names, tree, columns, and values.
  Any later migration to identity-addressed staging paths or manifest-resolving
  consumers must be a separate change with explicit cache and compatibility
  tests.

### Phase 5 — validation and acceptance

- Pure tests: resolved config and coverage filters; deterministic task/source
  planning; missing source and unmatched pattern errors; zero-entry success;
  output/manifest fields; overwrite and contract-version rules.
- ROOT-backed tests on small synthetic inputs: expected branch names/types,
  selected event values, zero-entry output, unreadable input, failed/malformed
  output, and successful reopen of every published ROOT file.
- Compare representative old/new outputs using the deprecated runner only as a
  parity reference: source set, selected events, event counts, `u0`/`v0`, and
  downstream histograms/systematic smearing inputs.
- Run existing pure tests, then the ROOT/data integration checks in the `v06`
  environment. Do not submit production SLURM work until local validation and
  the explicit Perlmutter dry-run pass.

## Out of scope for this first implementation

- Changing the staged coordinate schema or renaming `u0`/`v0`.
- Changing model thresholds, ROI behavior, fit-input construction, or systematic
  algorithms.
- Replacing ROOT with Parquet or changing downstream staging readers.
- Moving stage files into a new directory hierarchy or requiring consumers to
  resolve a `staging_id`; those changes need a separate migration plan.
- Removing `run_create_staging_deprecated.py` before the replacement passes
  parity checks and the old implementation is no longer needed as a reference.

## Review checkpoints

1. Confirm the staging coverage floor and the intended shift/systematic margin.
2. Confirm the supported Perlmutter Conda bootstrap and dependency versions for
   the new `v06` environment.
3. Review the runner/config/I/O implementation and synthetic ROOT tests before
   touching scheduler integration.
4. Review output parity and downstream smoke-test results before enabling
   production staging or removing the deprecated implementation.

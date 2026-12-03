# `qpym2.run_minimal` — PARAMS-driven runners

The minimal runners execute one fit or one toy campaign directly from a
`PARAMS.py` file. They reuse the same typed config and storage primitives as the
full study workflow, but they do not build a `StudyPlan`, expand sweeps, or
schedule dependencies.

This makes them convenient for:

- one-off fits and checks,
- generating per-task `PARAMS.py` files for campaigns,
- running toy jobs where each SLURM array task owns one params file.

The output layout matches `qpym2.studies` / `qpym2.storage`.

## Layout

```text
qpym2/run_minimal/
├── PARAMS.py                 # defaults; task files import * from this
├── run_create_inputs.py      # staged ROOT -> fit_data/.../input/*.h5
├── run_fit.py                # one observed-data fit
├── run_toy_sens.py           # background-only sensitivity toys
├── run_toy_bias.py           # signal-injection bias toys
├── run_toy_validation.py     # reference-posterior validation toys
└── utils/
    ├── params.py             # PARAMS loading/validation
    ├── output.py             # output paths, CSV columns, summaries
    ├── run_utils.py          # run keys, metadata, one-fit execution
    ├── storage.py            # HDF5 input loading and component assembly
    ├── toys.py               # toy generation, workers, resume
    └── stats.py              # posterior summary statistics
```

## Quickstart

Activate the environment first:

```bash
source activate.sh
```

The runners use `PARAMS.py` next to the package by default. For a real task,
create a task-specific params file and point `QPYM2_PARAMS` at it:

```bash
export QPYM2_PARAMS=/path/to/study/tasks/sens_co_shift_0.0/PARAMS.py
```

Preview a fit without sampling:

```bash
QPYM2_PARAMS=my_task/PARAMS.py python -m qpym2.run_minimal.run_fit
```

Generate storage inputs for one or more Co-60 shifts:

```bash
QPYM2_PARAMS=my_task/PARAMS.py python -m qpym2.run_minimal.run_create_inputs
```

Set `CO_SHIFTS = [0.0, 0.3, 0.5, 0.8, 1.0]` in the params file to generate
inputs for several shifts in one call.

Run sensitivity, bias, or validation toys:

```bash
QPYM2_PARAMS=my_task/PARAMS.py python -m qpym2.run_minimal.run_toy_sens
QPYM2_PARAMS=my_task/PARAMS.py python -m qpym2.run_minimal.run_toy_bias
QPYM2_PARAMS=my_task/PARAMS.py python -m qpym2.run_minimal.run_toy_validation
```

Each runner reads `DRY_RUN` from the params file, so set `DRY_RUN = True` to
inspect the resolved paths, cuts, sampler settings, and expected event count
before launching a long job.

## Writing a task PARAMS file

Start from the shipped defaults and override only what differs:

```python
from qpym2.run_minimal.PARAMS import *

# Config tiers
ENVIRONMENT = "local"
STAGING = "default"
ANALYSIS = "base"
EXECUTION_PROFILE = "nominal"
MODEL_KEY = "tech_note_200"
# CONFIG_DIR = "/data/cuore/Analysis/M2v6/config"

# Physics point
CO_CUT = "gamma10_v150"
NDBD_CUTOFF = "u1740"
CO_SHIFT = 0.8
NDBD_SHIFT = 0.0

# Output layout
STUDY_NAME = "reference_sensitivity"
# STUDY_DIR = "/data/cuore/Analysis/M2v6/studies/reference_sensitivity"
POINT_ID = "p3_co_shift_0.8"
TASK_ID = 3

# Toy settings
N_FITS = 500
SEED = 28673
CHAINS = 4
DRAWS = 4000
TUNE = 1000
TARGET_ACCEPT = 0.9
WORKERS = 8
RESUME = True
DRY_RUN = False
```

If the params file is outside the repository and cannot discover
`config/config.yaml` from its ancestors, set `CONFIG_DIR` explicitly (or export
`QPYM2_CONFIG_DIR`).

Relative `STUDY_DIR` and `OUTPUT_DIR` paths resolve against the directory
containing the params file.

## PARAMS reference

### Config tiers

| Name | Meaning |
|---|---|
| `ENVIRONMENT` | `config/environments/<name>.yaml` |
| `STAGING` | `config/staging/<name>.yaml` |
| `ANALYSIS` | `config/analysis/<name>.yaml` |
| `EXECUTION_PROFILE` | `config/execution_profiles/<name>.yaml` |
| `MODEL_KEY` | Model key under `analysis.models.*` |
| `CONFIG_DIR` | Optional explicit config directory |
| `OVERRIDES` | Optional list of Hydra dotlist overrides |

### Point and sampler

| Name | Meaning |
|---|---|
| `CO_CUT`, `NDBD_CUTOFF` | Selection cuts |
| `CO_SHIFT`, `NDBD_SHIFT` | Energy/template shifts |
| `CO_SHIFTS` | Input-generation sweep; `None` uses `[CO_SHIFT]` |
| `SKIP_ROI`, `BLINDED` | Optional ROI exclusion and blinding |
| `PRIOR_WIDTH`, `MKCHAIN_SAMPLES` | Prior configuration |
| `SEED` | Master seed |
| `CHAINS`, `DRAWS`, `TUNE`, `TARGET_ACCEPT` | Sampler overrides |
| `SINGLE_CORE` | Force single-core sampling |

### Output

| Name | Meaning |
|---|---|
| `STUDY_NAME` | Study root under `<data_root>/studies/<name>` |
| `STUDY_DIR` | Explicit study root; overrides `STUDY_NAME` |
| `POINT_ID` | Task CSV/summary identifier; defaults to `nominal` |
| `TASK_ID` | Bookkeeping index stored in the CSV |
| `OUTPUT_DIR` | Override the output directory |
| `OUTPUT_CSV` | Override the exact CSV path |

### Run controls

| Name | Meaning |
|---|---|
| `DRY_RUN` | Resolve and print paths without writing or sampling |
| `RESUME` | Skip completed work found in the output CSV |
| `OVERWRITE` | Regenerate existing HDF5 inputs |
| `SAVE_TRACE` | Write the fit `.nc` trace |
| `WORKERS` | Toy pool size |
| `MAX_TASKS_PER_CHILD` | Pool worker recycling |
| `FAIL_FAST` | Raise on the first failed toy |
| `SAVE_SUMMARY` | Write `sens_summary.json` |
| `SAVE_BIAS_CALIBRATION` | Write `bias_calibration.json` |
| `SAVE_VALIDATION_SUMMARY` | Write `validation_summary.json` |
| `N_FITS`, `BIAS_MIN`, `BIAS_MAX`, `BIAS_XMIN` | Toy campaign settings |
| `REFERENCE_NC` | Optional reference trace for validation toys |

## Output layout

| Run | Output |
|---|---|
| Inputs | `<fit_data>/<roi>/<thr>/<coord>/input/*.h5` |
| Fit | `<fit_data>/<roi>/<thr>/<coord>/output/fit_<UUID>.csv` |
| Fit trace | `<fit_data>/<roi>/<thr>/<coord>/output/fit_<UUID>.nc` |
| Sensitivity toys | `<study>/tasks/toys_sens_<point_id>.csv` |
| Bias toys | `<study>/tasks/toys_bias_<point_id>.csv` |
| Validation toys | `<study>/tasks/fit_validation_<point_id>.csv` |
| Sensitivity summary | `<study>/sens_summary.json` |
| Bias calibration | `<study>/bias_calibration.json` |
| Validation summary | `<study>/validation_summary.json` |

If no study is configured, toy outputs fall back to `cfg.paths.toys`
(`infrastructure.output_paths.toy_results_dir`).

`OUTPUT_CSV` and `OUTPUT_DIR` take precedence over the canonical locations.

A minimal campaign can look like this:

```text
studies/reference_sensitivity/
├── study.yaml
├── PARAMS.py
├── jobs/
│   └── sens/
│       ├── co_shift_0/PARAMS.py
│       └── co_shift_0.8/PARAMS.py
├── tasks/
│   ├── toys_sens_co_shift_0.0.csv
│   └── toys_sens_co_shift_0.8.csv
├── batch/
│   ├── sens_params.txt
│   ├── sens.slurm
│   └── sens_manifest.json
├── sens_summary.json
├── results.csv
└── reference_sensitivity.sqlite
```

## Generating toy jobs for SLURM

The minimal task generator expands a toy study's `study.yaml` into one params
file per physics point and a SLURM array. It does **not** create storage inputs:
toy runners read the existing HDF5 inputs through the same storage paths used
by studies.

The study type selects the runner by default (`sens`, `bias`, or `validation`):

```bash
python -m qpym2.run_minimal.generate_tasks \
    --study-dir studies/example_sens_study
sbatch studies/example_sens_study/batch/sens.slurm
```

Or select another supported runner explicitly:

```bash
python -m qpym2.run_minimal.generate_tasks \
    --study-dir studies/example_sens_study --runner bias
```

Use `--plan` to preview task paths without writing files, `--array-limit N` to
cap simultaneous array elements, and `--force` to replace conflicting
generated files. The generator creates a base `PARAMS.py` at the study root
only when one does not already exist. Per-point params under `jobs/<runner>/`
inherit that base and set a unique, mode-qualified `POINT_ID`; toy CSVs remain
under `tasks/`.

Each array element runs the full configured `n_toys` batch for one physics
point. It uses `WORKERS = 1` and `SINGLE_CORE = True`; array concurrency provides
parallelism across points. Do not submit multiple elements writing to the same
CSV. Validation jobs require the reference trace to already exist.

The generated `<runner>_submit.sh` submits only that array. There is no input
job or dependency chain. After arrays finish, collect outputs with:

```bash
python -m qpym2.run_minimal.collect_study \
    --study-dir studies/example_sens_study
```

## Collecting results

Toy tasks write one CSV per `(mode, point_id)`. To merge them into
`results.csv` and update the study SQLite index:

```bash
python - <<'PY'
from qpym2.storage.study import collect_study_results

study_dir = "/data/cuore/Analysis/M2v6/studies/reference_sensitivity"
df = collect_study_results(study_dir, "reference_sensitivity")
print(f"{len(df)} rows -> {study_dir}/results.csv")
PY
```

The SQLite index is updated only if `<study>/<study>.sqlite` already exists. To
create one:

```python
from qpym2.storage.study import init_study_db

init_study_db("/path/to/study/reference_sensitivity.sqlite")
```

Task rows are indexed by `point_id`, so set `POINT_ID` explicitly for every task.

## Relationship to `qpym2.studies`

The minimal runners are execution-focused:

- a lightweight `study.yaml` loader expands toy-runner sweeps,
- no dependency planning or cache-status DAG,
- SLURM arrays are generated for minimal toy runners only.

They reuse:

- `qpym2.cfg` for typed config,
- `qpym2.storage.inputs` for HDF5 inputs,
- `qpym2.storage.fits` for fit UUIDs and cache paths,
- `qpym2.fit` / `qpym2.models` for sampling.

For a minimal toy campaign, the intended split is:

1. generate one inherited `PARAMS.py` per physics point,
2. submit the selected toy-runner array,
3. collect the per-task CSVs with `collect_study_results`.

## Notes and limitations

- `run_fit` writes the CSV and optional `.nc`, but not the canonical
  `fit_<UUID>.h5`. The `qpym2.studies` cache checker will not see these fits as
  cached.
- Use a unique `POINT_ID` per task; otherwise toy outputs overwrite each other.
- `run_fit` uses the storage `output_uuid`, which excludes sampler settings.
  Re-running with different `draws`/`chains` overwrites the same CSV/trace.
- `RESUME` checks for the output CSV (and the trace when `SAVE_TRACE=True`).
- Toy CSV appends are serialized inside one process; concurrent jobs should
  write different `POINT_ID` files, which the filename convention already does.

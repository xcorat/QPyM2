"""Default parameters for the minimal QPyM2 runners.

These are neutral defaults: sampler settings of ``None`` inherit from the
selected execution profile.  For a real campaign, point ``QPYM2_PARAMS`` at a
task-specific ``PARAMS.py`` outside the package, e.g.::

    QPYM2_PARAMS=/data/cuore/Analysis/M2v6/studies/fit/PARAMS.py \
        python -m qpym2.run_minimal.run_fit

A task-specific file should normally start with::

    from qpym2.run_minimal.PARAMS import *

and then override only the values that differ.  Outputs follow the same layout
as ``qpym2.studies`` / ``qpym2.storage``:

- regular fits: ``<fit_data>/<roi>/<thr>/<coord>/output/fit_<UUID>.csv`` (+ ``.nc``)
- toys: ``<study_dir>/tasks/toys_<mode>_<point_id>.csv``

Set ``STUDY_DIR`` or ``STUDY_NAME`` to select the study root, ``POINT_ID`` and
``TASK_ID`` for bookkeeping, and ``OUTPUT_DIR`` / ``OUTPUT_CSV`` to override the
resolved location.  Relative output paths resolve against the params file
directory.  Input generation writes HDF5 files under ``cfg.paths.fit_data``.
"""

# Config tiers
ENVIRONMENT = "local"
STAGING = "default"
ANALYSIS = "base"
EXECUTION_PROFILE = "nominal"
CONFIG_DIR = None
OVERRIDES = None

# Physics point
MODEL_KEY = "tech_note_200"
CO_CUT = "gamma10_v150"
NDBD_CUTOFF = "u1740"
CO_SHIFT = 0.0
CO_SHIFTS = None  # None -> [CO_SHIFT]; used by run_create_inputs
NDBD_SHIFT = 0.0
SKIP_ROI = None
BLINDED = False
PRIOR_WIDTH = None
MKCHAIN_SAMPLES = None

# Output layout (aligned with qpym2.studies / qpym2.storage)
STUDY_NAME = None
STUDY_DIR = None
POINT_ID = None
TASK_ID = None
OUTPUT_DIR = None
OUTPUT_CSV = None

# Run controls
SEED = 42
CHAINS = None
DRAWS = None
TUNE = None
TARGET_ACCEPT = None
SINGLE_CORE = None

# Toy controls (ignored by the regular-fit runner)
N_FITS = 500
WORKERS = 1
MAX_TASKS_PER_CHILD = 25
FAIL_FAST = False
SAVE_SUMMARY = True

# Bias toys
BIAS_MIN = 5.0
BIAS_MAX = 200.0
BIAS_XMIN = 15.0
SAVE_BIAS_CALIBRATION = True

# Validation toys
REFERENCE_NC = None
SAVE_VALIDATION_SUMMARY = True

# Regular-fit controls (ignored by the toy runner)
SAVE_TRACE = True

# Shared output controls
RESUME = True
OVERWRITE = False
DRY_RUN = False

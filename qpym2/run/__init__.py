"""
QPyM2 Run Module — pipeline stage runners.

Canonical v0.6 runners:
    _cli: Shared argparse builders and typed Config/Run/Point resolvers.
    run_create_staging: Plan and create staged ROOT uvtree files from raw data.
    run_create_inputs: Generate identity-addressed HDF5 templates and observed data.
    run_fit: Execute or reuse an atomic Bayesian fit in storage.
    run_study_local: Inspect plans or execute study stages locally in-process.
    run_study_batch: Emit (and optionally submit) SLURM array scripts for a study.
    run_study_collect: Collect completed study outputs into results.csv and SQLite.
"""

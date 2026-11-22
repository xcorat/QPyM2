"""
QPyM2 Run Module — pipeline stage runners.

Canonical v0.6 runners:
    _cli: Shared argparse builders and typed Config/Run/Point resolvers.
    run_create_staging: Plan and create staged ROOT uvtree files from raw data.
    run_create_storage_inputs: Generate identity-addressed HDF5 templates and data.
    run_single_storage_fit: Execute or reuse an atomic Bayesian fit in storage.
    run_study: Assemble studies and execute/collect fit, bias, sens, and syst workflows.

Legacy runners (pre-storage / TSV-driven workflow):
    run_create_input: Create legacy fit input HDF5 files from staging.
    run_single_fit: Atomic runner for a single legacy Bayesian fit point.
    run_fits: Local multiprocessing.Pool runner that executes every row of a
        fit_params.tsv via run_single_fit.setup_and_run.
    run_toy_fits: Run toy / sensitivity / bias fits for validation.
    run_toy_batch: SLURM array task wrapper for run_toy_fits.
    run_syst_lss: Systematic uncertainty fits from LSS variations.
    run_syst_mc: Systematic uncertainty fits from background MC variations.
    run_ndbd_shift_syst: Systematic fits for the NDBD energy-scale shift.
"""

"""
QPyM2 Run Module — pipeline stage runners.

Canonical v0.6 runners:
    _cli: Shared argparse builders and typed Config/Run/Point resolvers.
    run_create_staging: Plan and create staged ROOT uvtree files from raw data.
    run_create_storage_inputs: Generate identity-addressed HDF5 templates and data.
    run_single_storage_fit: Execute or reuse an atomic Bayesian fit in storage.
    run_study: Assemble studies and execute/collect fit, bias, sens, and syst workflows.
"""

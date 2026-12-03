"""Minimal, self-contained QPyM2 runners (no study plan/orchestration layer).

- ``run_fit``: regular observed-data fit
- ``run_toy_sens``: background-only sensitivity toys
- ``run_toy_bias``: signal-injection bias toys
- ``run_toy_validation``: reference-posterior validation toys
- ``run_create_inputs``: staged ROOT -> storage HDF5 inputs

Outputs follow the ``qpym2.studies`` / ``qpym2.storage`` layout while the run is
configured entirely from ``PARAMS.py`` (or ``QPYM2_PARAMS``).
"""

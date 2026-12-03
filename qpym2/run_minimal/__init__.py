"""Minimal, self-contained QPyM2 runners (no storage/study layers).

- ``run_fit``: regular observed-data fit
- ``run_toy_sens``: background-only sensitivity toys
- ``run_toy_bias``: signal-injection bias toys
- ``run_toy_validation``: reference-posterior validation toys
- ``run_create_inputs``: staged ROOT -> storage HDF5 inputs

Both runners load parameters into ``p`` from ``PARAMS.py`` unless
``QPYM2_PARAMS`` points to an external params file.
"""

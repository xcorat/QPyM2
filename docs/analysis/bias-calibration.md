# Signal-injection bias calibration

This guide expands workflow step 5 in [`README.md`](README.md). The v0.6 bias
study generates signal-injection pseudo-data at each Co-60 shift, fits each
sample, and estimates the linear relation

$N_{\mathrm{fit}} = a N_{\mathrm{inj}} + b.$

The correction applied to fitted signal counts is

$$N_{\mathrm{bc}} = \frac{N_{\mathrm{fit}} - b}{a}.$$

## Study definition

The M2v6 study configuration is
`/data/cuore/Analysis/M2v6/studies/reference_bias/study.yaml`. It uses the
reference model and cuts (`tech_note_200`, `gamma10_v150`, `u1740`) and the
full nine-point Co-60 shift grid from the existing reference Co-shift study
and `qpym2.cfg.params_grid.ALL_CO_SHIFTS`:

```text
0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0
```

This grid is broader than the seven shifts listed in the technical note. Keep
the chosen grid recorded when comparing with technical-note results.

The configured campaign has 200 toys per shift, with injected counts uniform
on [5, 200]. The calibration fit uses injections strictly greater than
`xmin: 15`. Sampling is configured for 4 chains, 2,000 draws, and 500 tune
steps per chain, using single-core execution. That is 1,800 toy fits; the
campaign is computationally substantial.

## Prerequisites and commands

Before launching toys, verify the point inputs and the configured JAGS file.
Bias execution calls `setup_storage_fit` for each point and requires the
observed-data HDF5 file, all required background and signal templates, and the
JAGS background-model input. The study runner's bias-status check checks toy
task CSVs; it does not replace input validation.

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/reference_bias

# Check that every shift has its required stored inputs.
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs

# Inspect existing bias task status.
python -m qpym2.run.run_study --study-dir "$STUDY" --check-bias

# Run pending bias tasks. A complete task is skipped; collection runs after
# the bias tasks and writes the combined results and calibration JSON.
python -m qpym2.run.run_study --study-dir "$STUDY" --run-bias
```

For collection without rerunning toys, use:

```bash
python -m qpym2.run.run_study --study-dir "$STUDY" --collect-bias
```

Each task writes `tasks/toys_bias_<point_id>.csv`. Collection writes
`results.csv`, `reference_bias.sqlite`, and `bias_calibration.json` in the study
directory. The JSON contains one calibration per point, including `a`, `b`,
their errors and covariance, `xmin`, and the number of toys used. The shift is
also recorded, so downstream code can select the matching calibration.

## Calibration review and application

Review the injected versus fitted signal yield at every shift before using the
calibration. Check that each task has the configured number of toys; inspect
the fitted-versus-injected trend, residuals, pull distribution, and stability
of the fitted coefficients to the `xmin` choice. Confirm that the calibrations
match the intended model, cuts, and shift points. In particular, use the
`co_shift: 1.0` calibration for the nominal reference posterior; use the
matching shift calibration when correcting a Co-shift mixture.

The study collects coefficients but does not itself load and correct a
reference fit posterior. Downstream systematic and rate-marginalization code
can apply the linear correction when given the calibration JSON. The
calibration covariance is preserved in the JSON, but the usual downstream
deterministic correction uses only `(a, b)`; propagation of coefficient
uncertainty must be handled and recorded as part of the bias-correction
systematic, rather than assumed to happen automatically. See
[`systematic-variations.md`](systematic-variations.md) for the current
procedure and remaining implementation gap.

## Implementation caveats to resolve

Two details in the current runner need validation before interpreting this
campaign as the final technical-note bias result:

1. `run_bias_toys` takes the background component normalizations from
   `fit_comps["integral"]` returned by `setup_storage_fit`, then replaces the
   signal normalization with each injection. It does not explicitly load the
   selected observed-data reference fit's fitted background normalizations.
   Confirm that these component integrals are the intended toy truth; if the
   truth should be the reference fit's fitted yields, the runner needs to be
   updated before production use.
2. The configured seed fixes the injection values and is passed to each PyMC
   fit, but pseudo-data are drawn by `sample_hist` using NumPy's global random
   state without setting that state in the bias runner. Repeating a task is
   therefore not fully reproducible from `bias.seed` alone.

Also note that an incomplete task is rerun as a whole rather than resumed
toy-by-toy. Do not treat a partial CSV as a completed calibration.

## Completion criteria

- All nine shift tasks have 200 toys and their inputs/configuration have been
  checked.
- The fitted-versus-injected relation and pulls have been reviewed; the
  selected fit range and calibration coefficients are recorded.
- The reference posterior is corrected with the calibration for its shift,
  and the effect of calibration covariance is explicitly evaluated or
  assigned to the bias systematic.
- The calibration JSON and study outputs are retained with the analysis
  provenance. No calibration is reused across different model or cut settings
  without justification.

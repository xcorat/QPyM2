# Systematic variations

> **Draft.** This note documents the intended QPyM2 v0.6 workflow for step 6 of
> [`README.md`](README.md): evaluate systematic variations against the reference
> fit, collect their posteriors, produce diagnostics, and record the signed
> 68% HDI changes. Sections marked **TODO / verify** have not yet been run
> end-to-end for the M2v6 analysis. Update the status table and the log at the
> bottom as each campaign is executed.

## Scope

This step evaluates one controlled variation at a time:

- background-model statistical fluctuations (BMMC);
- background-model threshold and binning choices;
- template likelihood bin size;
- lineshape energy-scale and resolution variations (LSS);
- Co-60 energy-shift selection;
- signal energy shift;
- bias-correction parameter uncertainty.

Rate marginalisation, split-Gaussian smearing, and the final half-life limit
belong to step 7 and are only mentioned here where an output feeds that step.

The starting point is the reference fit selected in
[`model-validation-reference-selection.md`](model-validation-reference-selection.md).
For the broader methodology, schema, and rate-marginalisation details, see
[`../v0.6-systematics-study-guide.md`](../v0.6-systematics-study-guide.md).
For the reference configuration used by the examples:

```text
model_key:   tech_note_200
co_cut:      gamma10_v150
ndbd_cutoff: u1740
co_shift:    1.0
ndbd_shift:  0.0
```

## Conventions

### Comparison metric

For a variation with posterior $p_\mathrm{syst}$ and the nominal
bias-corrected posterior $p_\mathrm{nom}$, the signed 68% HDI changes are

$$
\Delta_\mathrm{left}
  = \min\!\left(0,\ \mathrm{HDI}_\mathrm{lo}^{(\mathrm{syst})}
                    - \mathrm{HDI}_\mathrm{lo}^{(\mathrm{nom})}\right),
\qquad
\Delta_\mathrm{right}
  = \max\!\left(0,\ \mathrm{HDI}_\mathrm{hi}^{(\mathrm{syst})}
                    - \mathrm{HDI}_\mathrm{hi}^{(\mathrm{nom})}\right).
$$

The mode shift, $\Delta_\mathrm{mode}$, is also recorded for review. Do not
add the variations together in this step; step 7 combines the left and right
contributions in quadrature.

The BMMC, BM-threshold, template-bin-size, and Co-shift collectors implement
this HDI-edge definition. The LSS collectors currently use mode shifts for the
returned aggregate deltas and p16/p90 percentile shifts for the per-dataset
bar plots; see [Known issues](#known-issues). Treat the LSS aggregate values as
provisional until that is resolved.

### Bias correction

Use the calibration produced in
[`bias-calibration.md`](bias-calibration.md) and the matching Co-60 shift.
Systematic fits should be corrected with the same central $(a,b)$ as the
reference; the calibration is applied by the collectors when a calibration
file is configured or passed.

The usual correction is deterministic:

$$
N_\mathrm{bc} = \frac{N_\mathrm{fit} - b}{a}.
$$

The calibration covariance is stored in `bias_calibration.json` as
`pcov_00`, `pcov_01`, `pcov_10`, and `pcov_11`, but is not automatically
propagated by the standard collectors. That propagation is the separate
bias-correction systematic described below.

### Paths and working directory

Run commands from the repository root after activating the environment:

```bash
cd /data/cuore/Analysis/M2/QPyM2
source activate.sh
```

The example studies live under `studies/`. Production studies used for the
M2v6 note should live under the M2v6 analysis tree, for example
`/data/cuore/Analysis/M2v6/studies/reference_bmmc`. Prefer absolute paths for
`bias_calibration`, `results_raw_path`, and `lss_data_path`; relative
`bias_calibration` paths are first resolved under the study directory and then
under the current working directory.

## Quick command reference

Use one study directory per systematic category. Collections merge every task
CSV in that directory, so mixing categories in one directory is not supported.

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/reference_bmmc

# Record the resolved study inputs and points.
python -m qpym2.run.run_study --study-dir "$STUDY" --save-manifest

# Check that the required data and templates exist. This does not validate
# external inputs such as ResultsRaw.h5 or LSS calibration files.
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs

# Materialise missing storage inputs required by the study. BM-threshold
# studies include both the nominal and systematic model input sets.
python -m qpym2.run.run_study --study-dir "$STUDY" --generate-inputs

# Inspect task completion.
python -m qpym2.run.run_study --study-dir "$STUDY" --check-syst

# Run pending tasks. The runner collects results and writes plots afterwards.
python -m qpym2.run.run_study --study-dir "$STUDY" --run-syst

# Collect without rerunning fits.
python -m qpym2.run.run_study --study-dir "$STUDY" --collect-syst
```

Useful overrides:

```bash
--force-fits          # rerun completed points
--save-trace          # retain fit-level ArviZ traces where supported
--n-samples N         # BMMC sample count, or random LSS dQ draws
--stat-only           # BMMC: sample the raw JAGS chain without covariance
--dq-mode pm1|random  # LSS dQ evaluation mode
--category NAME       # override syst.category, e.g. co_shift
```

Co-60 shift studies need the category override with the current example
configuration:

```bash
python -m qpym2.run.run_study \
  --study-dir /data/cuore/Analysis/M2v6/studies/co_shift \
  --category co_shift --run-syst
```

`--run-syst` also runs collection. If collection fails after the fits finish,
rerun collection alone with `--collect-syst`; do not treat a partial task CSV
as a completed campaign.

## Campaigns

### 1. Background-model statistical fluctuations (BMMC)

**Example:** `studies/example_bmmc_study/study.yaml`  
**Category:** `bmmc` (`mc_stats` and `bm_norm` are accepted aliases)

The current runner draws background-normalisation vectors from the JAGS chain
and optionally perturbs them with the BM covariance matrix. Each sampled
normalisation vector is used in a full M2 refit. The resulting posteriors are
combined with likelihood weights, then compared with the nominal posterior.

Configuration to record:

```yaml
syst:
  category: bmmc
  n_samples: 100          # technical note used 500; choose and record
  stat_only: false        # false = covariance-perturbed, true = raw chain
  seed: 42
  chains: 2
  draws: 2500
  tune: 500
  bias_calibration: /absolute/path/to/bias_calibration.json
```

Prerequisites:

- observed data and all components for the reference point;
- the JAGS background-model file configured by `infrastructure.data_files.jags`;
- `corrmat` configured when `stat_only: false`;
- a bias calibration matching the reference Co-60 shift.

Run:

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/reference_bmmc
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs
python -m qpym2.run.run_study --study-dir "$STUDY" --run-syst
```

Products:

- `tasks/syst_mc_<point_id>.csv` and `tasks/syst_mc_<point_id>_samples.h5`;
- `syst_bmmc_<point_id>.h5` with combined `raw_post` and `bc_post`;
- `syst_summary.json`, `results.csv`, and `<study_name>.sqlite`;
- `plots/bmmc_comparison_<point_id>.png`.

Review the fitted-mode distribution, the log-likelihood distribution, the
effective sample size of the mixture weights, and whether the combined
posterior shift is stable as `n_samples` increases.

### 2. Background-model threshold

**Example:** `studies/example_bm_threshold_study/study.yaml`  
**Category:** `bm_threshold`

This variation repeats the M2 fit with the 250 keV BM model while keeping the
M2 analysis otherwise fixed. The study points use `tech_note_200`; the runner
loads `tech_note_250` through `syst.model_key_syst`.

```yaml
syst:
  category: bm_threshold
  variant: Threshold250
  model_key_syst: tech_note_250
  results_raw_path: /data/cuore/Analysis/BMMC/inputs/ResultsRaw.h5
  chains: 2
  draws: 2500
  tune: 500
  bias_calibration: /absolute/path/to/bias_calibration.json
```

The upstream BM modes are read from `ResultsRaw.h5`; this file is an external
prerequisite and is not generated by the study input command. The fit uses
`tech_note_250` storage inputs in addition to the nominal `tech_note_200`
inputs. Because these models use different thresholds and bin sizes, their
inputs are stored separately. For `bm_threshold`, `--check-inputs` and
`--generate-inputs` include both the point's nominal model and
`syst.model_key_syst` (default: `tech_note_250`). Generation skips any model
whose required inputs are already cached; the input-status report shows the
readiness of each required model:

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/reference_bm_threshold
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs
python -m qpym2.run.run_study --study-dir "$STUDY" --generate-inputs
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs
```

Once all storage inputs are ready, run the study with `--run-syst`.

Products:

- `tasks/syst_bm_threshold_<point_id>.csv` and `_samples.h5`;
- `syst_bm_threshold_<point_id>.h5`;
- `syst_summary.json`, `results.csv`, and the SQLite index;
- `plots/bm_threshold_comparison_<point_id>.png`.

Check whether an efficiency correction was applied to the posterior before
combining it with the other systematics. The technical note rescales the
threshold posterior to the nominal 200 keV efficiency; the current study
collector records the posterior shift but does not apply an efficiency scale
by itself.

### 3. Background-model binning

**Example:** `studies/example_bm_binning_study/study.yaml`  
**Category:** `bm_binning`

This variation replaces the background component normalisations with modes
from alternative upstream BM binning fits. The current default variants are:

```yaml
syst:
  category: bm_binning
  variants:
    - MinBinSize_5_20
    - MinBinSize_25_60
    - BinningIntraAlphaBands
  results_raw_path: /data/cuore/Analysis/BMMC/inputs/ResultsRaw.h5
  chains: 2
  draws: 2500
  tune: 500
  bias_calibration: /absolute/path/to/bias_calibration.json
```

Run in the same way as the threshold study. The collector forms a conservative
envelope: the minimum left shift and maximum right shift across variants.
BM-binning variants reuse the nominal model's storage inputs; only the
upstream `ResultsRaw.h5` variants differ.

Products:

- `tasks/syst_bm_binning_<point_id>.csv` and `_samples.h5`;
- `syst_bm_binning_<point_id>.h5`;
- `syst_summary.json` with `per_variant` entries and the combined envelope;
- `results.csv` and the SQLite index.

No comparison plot is currently written by this collector. The variant samples
are in the task HDF5; use `notebooks/marimo/bm_syst_study_workbench.py` or
build a comparison directly from those samples. Note that the collected result
HDF5 stores the nominal posterior in `bc_post`/`raw_post`; the per-variant
samples remain in the task file.

### 4. Template likelihood bin size

**Category:** `bin_size` (`template_binning` is an accepted alias)

This variation changes the 2D $(u,v)$ bin size used to build the likelihood.
The source MC templates must be materialized at each requested bin size; the
runner uses the matching storage inputs and edges for each fit. There is no
shipped repository example directory; use a configuration like:

```yaml
study:
  name: reference_bin_size
  type: syst
  description: "Template likelihood bin-size systematic"

defaults:
  environment: local
  staging: default
  analysis: base
  model_key: tech_note_200

reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0
  blinded: false

syst:
  category: bin_size
  bin_sizes: [1.0, 5.0, 10.0]  # alternatives to the nominal model bin size
  chains: 2
  draws: 2500
  tune: 500
  bias_calibration: /absolute/path/to/bias_calibration.json
```

Products:

- `tasks/syst_bin_size_<point_id>.csv` and `_samples.h5`;
- `syst_bin_size_<point_id>.h5`;
- `syst_summary.json` with `per_bin_size` entries.

`--generate-inputs` creates/checks storage inputs for every requested bin size.
The nominal reference fit trace must exist before collection; run the reference
fit with `--run-fits --save-trace`. If the sweep includes the nominal bin size,
that fit is retained as a closure check and excluded from the systematic
envelope.

No collector plot is currently generated. As with BM binning, the collected
result HDF5 stores the nominal posterior; read the variant posteriors from the
task HDF5.

The technical note also discusses smoothing choices. The v0.6 systematic
runner does not currently expose a smoothing-variation category; evaluate
smoothing separately or add a dedicated study before claiming that systematic
is covered.

### 5. Lineshape: energy resolution (`lss_sscl`) and energy scale (`lss_dq`)

**Examples:** `studies/example_lss_sscl_study/study.yaml`,
`studies/example_lss_dq_study/study.yaml`  
**Categories:** `lss_sscl` (resolution / sigma scaling), `lss_dq` (energy scale / ΔQ)

LSS studies perturb the staged event energies per dataset and refit. They need
the staged ROOT files as well as the storage inputs: the runner rebuilds event
trees, applies the per-dataset lineshape variation, and fits the resulting
histograms. `lss_data_path` must point to the directory containing the
`residual_and_width_vs_energy_ds{ds}.root` and `PeakShape_ds*.root` files.

```yaml
syst:
  category: lss_dq          # or lss_sscl
  dq_mode: pm1              # pm1: +1σ/-1σ per dataset; random: sampled draws
  datasets: [3601, 3602, 3603, 3604, 3605, 3606, 3607, 3608,
             3609, 3610, 3611, 3612, 3613, 3614, 3615]
  chains: 2
  draws: 2500
  tune: 500
  bias_calibration: /absolute/path/to/bias_calibration.json
```

`lss_sscl` runs one fit per dataset. `lss_dq` with `dq_mode: pm1` runs two
fits per dataset (`dqres_1r`, `dqres_1l`); `dq_mode: random` uses `n_samples`
random parameter draws per dataset and is substantially more expensive.

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/reference_lss_dq
python -m qpym2.run.run_study --study-dir "$STUDY" --check-inputs
python -m qpym2.run.run_study --study-dir "$STUDY" --check-syst
python -m qpym2.run.run_study --study-dir "$STUDY" --run-syst
```

Products:

- `tasks/syst_lss_sscl_<point_id>.csv` / `_samples.h5`;
- `tasks/syst_lss_dq_<point_id>.csv` / `_samples.h5`;
- `syst_lss_sscl_<point_id>.h5` / `syst_lss_dq_<point_id>.h5`, containing
  `per_post` records;
- `syst_summary.json`, `results.csv`, and the SQLite index;
- `plots/lss_sscl_barplot_<point_id>.png` or
  `plots/lss_dq_barplot_<point_id>.png`.

Review the per-dataset shifts, the sign pattern of the left and right arms,
the number of completed fits, and which datasets dominate the quadrature sum.
The bar plots show p16/p90 percentile shifts. The aggregate
`delta_left`/`delta_right` in `syst_summary.json` currently come from mode
shifts, not from those plotted percentile shifts. Neither is exactly the
technical note's 68% HDI-edge definition; see [Known issues](#known-issues).

### 6. Cobalt-60 shift selection

**Examples:** `studies/example_co_shift/study.yaml`,
`/data/cuore/Analysis/M2v6/studies/co_shift/study.yaml`  
**Category:** `co_shift`

The study refits every requested Co-60 shift, extracts a likelihood score from
each saved trace, fits a quadratic score curve, and builds a likelihood-weighted
mixture of the bias-corrected shift posteriors. The nominal reference shift is
then compared with that mixture.

The current example grid is the nine-point `ALL_CO_SHIFTS` grid:

```text
0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0
```

The technical note discusses seven points through 1.5. Choose the intended grid
and record it with the result; do not mix the two definitions.

The example YAML has no `syst` section, so the category must be supplied on the
command line:

```bash
STUDY=/data/cuore/Analysis/M2v6/studies/co_shift
python -m qpym2.run.run_study --study-dir "$STUDY" --category co_shift --check-syst
python -m qpym2.run.run_study --study-dir "$STUDY" --category co_shift --run-syst
```

If collection is run separately, use `--category co_shift --collect-syst`.
The example has no `syst` section, so sampler settings come from the execution
profile unless `syst.chains`, `syst.draws`, and `syst.tune` are added.

Co-shift fits always save traces. A normal repeat skips points whose traces
already exist; use `--force-fits` to resample. The current Co-shift runner does
not pass `--seed` to the sampler, so a forced rerun is not deterministic.

Products:

- fit traces in the storage output directory, located through each point's
  fit specification;
- `syst_summary.json` with `nominal` and `co_shift_marginal` entries;
- `syst_co_shift_marginal.h5`;
- `plots/co_shift_logp_parabola.png`;
- `plots/co_shift_posterior_overlay.png`;
- `plots/co_shift_marginal_comparison.png`.

Review the score-versus-shift points, the quadratic vertex and curvature, the
shift weights, and the posterior overlay. Check that the nominal reference
shift used by the collector is the intended one and that the bias calibration
was actually applied.

### 7. Signal energy shift — **TODO / verify**

The point model already supports `ndbd_shift`, which shifts only the NDBD
signal template. A manual comparison can be built by declaring both the
nominal and shifted points in a study and generating their inputs:

```yaml
reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 1.0
  ndbd_shift: 0.0

sweep:
  ndbd_shift: [0.0, 1.0]
```

Then run `--generate-inputs`, `--run-fits --save-trace`, and
`--collect-results`, and compare the `ndbd` posterior from the two traces.
There is no `ndbd_shift` systematic collector or diagnostic plot in the current
v0.6 study runner. The legacy `run_ndbd_shift_syst` implementation is not part
of the canonical tree and should not be treated as the production path.

Record the injected shift, the efficiency change, and the signed HDI-edge
changes before adding this contribution to the rate-marginalisation table.

### 8. Bias-correction uncertainty — **TODO / verify**

The bias correction itself is a systematic: the calibration coefficients
$(a,b)$ have a covariance. A controlled evaluation redraws coefficient pairs
from that covariance for each posterior sample and compares the resulting
corrected posterior with the central correction.

`qpym2.fit.bias.sample_corrected` implements the sampling:

```python
import json
import numpy as np
from qpym2.fit.bias import sample_corrected

with open("bias_calibration.json") as f:
    calib = json.load(f)

entry = calib["<point_id>"]  # use the reference point
popt = (entry["a"], entry["b"])
pcov = np.array([
    [entry["pcov_00"], entry["pcov_01"]],
    [entry["pcov_10"], entry["pcov_11"]],
])

rng = np.random.default_rng(42)
corrected = sample_corrected(nominal_posterior_samples, popt, pcov, rng)
```

Compute the signed HDI-edge changes against the central correction and record
the result. There is no v0.6 study category for this variation yet; the
`example_syst_rate/study.yaml` file accepts an explicit `bias_corr` delta once
the evaluation has been done.

### 9. PSA efficiency

PSA efficiency is propagated at rate-conversion time, together with exposure
and signal efficiency. It is not a fit-level systematic and belongs to step 7
rather than this campaign list.

## Artifact reference

| Product | Contents |
|---|---|
| `tasks/syst_<category>_<point>.csv` | Per-fit or per-variant summary rows |
| `tasks/syst_<category>_<point>_samples.h5` | Per-fit `ndbd` posterior samples and, where available, likelihood scores |
| `syst_summary.json` | Collected deltas and per-point metadata |
| `results.csv` | Merged task rows |
| `<study_name>.sqlite` | Study point index and summary records |
| `syst_<category>_<point>.h5` | Format-v2 collected result; payload depends on category |
| `plots/*.png` | Collector diagnostics; see the per-campaign lists above |

Use `qpym2.syst.io.load_syst_result` to inspect collected HDF5 files. For task
samples, read `ndbd_samples` directly with `h5py`. The result HDF5 layouts are
not uniform: BMMC and threshold store combined `bc_post`/`raw_post`; LSS stores
`per_post`; BM binning and template bin size store the nominal posterior plus
per-variant records; Co-shift stores the marginal mixture and nominal raw
posterior.

## Plotting and inspection

Collectors produce the comparison and bar plots listed above. For additional
figures, the package provides:

- `qpym2.syst.plots.plot_syst_comparison` for a nominal-vs-systematic overlay;
- `qpym2.syst.plots.plot_lss_sscl_barplot` and `plot_lss_dq_barplot` for
  per-dataset LSS shifts;
- `qpym2.plotting.syst_posterior.plot_multi_posterior_overlay` for several
  posteriors on one axis;
- `qpym2.plotting.syst_posterior.plot_posterior_comparison` for a two-posterior
  overlay.

The interactive workbenches under `notebooks/marimo/` are useful for review:

- `bmmc_study_workbench.py`
- `bm_syst_study_workbench.py`
- `lss_study_workbench.py`
- `co_shift_study_workbench.py`

Check these against the current collector output schema before relying on them;
several workbench cells were written against older helper signatures.

## Known issues

1. **LSS aggregate metric.** `syst_lss.collect_syst_lss` computes the returned
   `delta_left`/`delta_right` from mode shifts; the generated bar plots use
   p16/p90 percentile shifts; the technical note tabulates 68% HDI-edge shifts.
   These are three related but different estimators. Either update the collector
   to return the HDI-edge combination or document the distinction prominently
   when filling the technical-note table.

2. **Co-shift YAML options.** The collector reads `syst.reference_co_shift`,
   `syst.estimator`, `syst.lp_var`, and `syst.bias_calibration`. The
   `co_shift_marginalization.*` block in the example is not consumed. Add the
   relevant keys under `syst` (or pass the category/calibration explicitly).
   Applying bias correction requires a discoverable `bias_calibration`; without
   one the collector leaves the posteriors uncorrected.

3. **BM threshold input readiness.** `--check-inputs` checks the nominal model,
   not `tech_note_250` inputs used by `model_key_syst`. Generate and verify
   the threshold-model inputs separately.

4. **BM binning and template bin-size plots.** Neither collector writes a
   comparison plot. Their collected result HDF5 files contain the nominal
   posterior; per-variant samples are in the task HDF5 files.

5. **Signal shift and bias-correction studies.** Both lack a first-class v0.6
   study category, collector, and diagnostic. The manual paths above need to be
   promoted to runners before these systematics are reproducible through
   `run_study` alone.

6. **BMMC sample count and weighting.** The shipped example uses 100 samples,
   while the technical note describes 500. The collector uses likelihood
   weights; the stat-only workbench recommends equal weights for unperturbed
   chain draws. Choose and record both choices.

7. **Partial tasks.** An interrupted systematic task is rerun as a whole. Do
   not use a partial CSV in a collection.

## Completion checklist

- [ ] Reference point and bias calibration fixed and recorded.
- [ ] BMMC completed with the chosen sample count and weighting.
- [ ] BM threshold completed, including the threshold-model inputs and any
      efficiency rescaling.
- [ ] BM binning completed, with the variant envelope reviewed.
- [ ] Template bin-size variation completed and plotted.
- [ ] LSS `lss_dq` and `lss_sscl` completed for all datasets.
- [ ] Co-shift grid chosen and the likelihood mixture reviewed.
- [ ] Signal energy shift evaluated and recorded.
- [ ] Bias-correction covariance propagated and recorded.
- [ ] Each campaign has `syst_summary.json`, tasks, and diagnostic plots.
- [ ] The signed HDI-edge changes are tabulated with the reference point and
      input provenance.

## Status log

| Date | Study | Action | Result | Notes |
|---|---|---|---|---|
| 2026-11-25 | — | Draft created | Not yet run | Workflow documented from the current runner and examples |

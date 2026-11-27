# Model validation and reference-fit selection

This guide expands workflow step 4 in [`README.md`](README.md): test candidate
M2 fit configurations, check fit behavior, compare expected sensitivity, and
select the reference configuration. It maps the technical-note figures to the
current QPyM2 storage/study workflow and notes where a future runner is still
needed.

## Analysis decision to reproduce

The technical note considers variations in:

- **Co-60 rejection:** no cut, `v150`, `gamma10`, or `gamma10_v150`.
- **Signal cutoff:** none, `u1740`, or `u1775`.
- **Co-60 energy shift:** the note’s scan points are 0.0, 0.3, 0.5, 0.8,
  1.0, 1.2, and 1.5.

The note selects the `gamma10_v150` rejection and `u1740` signal cutoff as a
robust reference. Its shift scan has the largest likelihood at 0.8, but a
quadratic fit to the likelihood scores places the continuous maximum near
1.03, so 1.0 is used for the nominal reference. Sensitivity alone is not a
decisive ranking criterion: the tested configurations have similar expected
sensitivity, so robustness and reduced sensitivity to the Co-60 mismatch
inform the cut choice.

Keep the candidate matrix and inference settings fixed and recorded while
comparing points. Treat changes such as background-model threshold or binning
as dedicated background-model studies unless they are explicitly added to the
reference-selection matrix. Follow the analysis blinding protocol before
using signal-region data to make the choice.

## Studies to run

### 1. Candidate fit grid

Create a declarative fit study with a `reference` point and `sweep` axes.
`qpym2.studies.assembly.expand_study_points` supports Cartesian sweeps over
`model_key`, `co_cut`, `ndbd_cutoff`, `co_shift`, and `ndbd_shift`. Use only the
approved combinations; sweeping every cut and shift together can multiply
the number of fits substantially.

The current study workflow is:

1. Assemble and save the study manifest; check inputs for every point.
2. Generate missing fit inputs, then check readiness again.
3. Run fits with ArviZ traces retained for candidate points that need
   posterior, convergence, or likelihood diagnostics.
4. Collect fit summaries. Review per-point configuration and output UUID along
   with the posterior summaries; do not treat a cached result as belonging to
   the current point without checking its metadata.

The v0.6 entry point is `qpym2.run.run_study`; single-point inspection and
execution are available in `notebooks/marimo/fit_run_results.py`. Study
artifacts include the manifest, fit HDF5 summaries, optional NetCDF traces,
`results.csv`, and the SQLite point index.

#### Input cut scope and generation

The point cuts have different scopes:

- `co_cut` is the common event selection for data, all background templates,
  and the NDBD signal template.
- `ndbd_cutoff` applies only to the NDBD signal template.
- `co_shift` transforms only Co-60 templates; `ndbd_shift` transforms only the
  NDBD template.

Input UUIDs include the cuts that actually apply to each input. Inputs made
before this scope was corrected must not be mixed with corrected inputs;
regenerate them and rerun the affected fits. If an existing `data.h5` has
different cut metadata, input generation requires overwrite rather than
silently reusing it. Source-level HDF5 templates are unsmoothed; configured
smoothing is applied later when fit components are assembled.

The standalone `qpym2.run.run_create_storage_inputs` command and
`run_study --generate-inputs` use the same storage-input builder. For the same
resolved configuration and points, they produce equivalent input artifacts.
The standalone runner takes one model/cut configuration and a list of
Co-shifts; a study obtains points from `study.yaml`, checks readiness, and
tracks a manifest and study status. The overwrite flags are `--overwrite` for
the standalone runner and `--overwrite-inputs` for `run_study`.

Input generation is deterministic and has no RNG seed: the Co-shift values are
explicit energy shifts, not random draws. For example, the command used to
materialize the current grid was:

```bash
python -m qpym2.run.run_create_storage_inputs \
  -e local -a base -m tech_note_200 \
  --co-cut gamma10_v150 --ndbd-cutoff u1740 \
  --co-shifts 0.0 0.3 0.5 0.8 1.0 1.2 1.5 1.8 2.0
```

### 2. Fit-validity toy comparison

The note’s fit-validation test generates toy data from the fitted component
normalizations, Poisson-fluctuates the event count, refits each toy, and
compares the observed-data fit with the toy distributions for both
log-likelihood and fitted signal yield. The expected evidence is that the
observed score is compatible with the toy score distribution (the note reports
it within the central 68% interval for the tested models) and the observed
signal yield is compatible with toy expectations.

This is needed to reproduce `04-loglike_validation_grid.png`. The current
v0.6 `Study` workflow does not expose this as a supported fit-validation toy
study with collection and plotting. `qpym2.fit.posterior_checks.toy_fits` is a
lower-level, older helper, not a declarative storage-study workflow; verify
its compatibility before relying on it. A dedicated validation-toy task,
collector, and comparison plot should be implemented before this result is
considered reproducible through the current pipeline.

### 3. Expected-sensitivity comparison

Run a separate `type: sens` study using the same candidate points. Sensitivity
toys set the signal normalization to zero, fluctuate the background model,
and refit the toy data. Collect the per-point median 90% upper limit and its
containment bands. This is the current v0.6-supported sensitivity workflow
(`--check-sens`, `--run-sens`, and `--collect-sens` in `run_study.py`); the
repository’s `studies/example_sens_study/study.yaml` is a starting example.

Produce a comparison by candidate configuration showing the median sensitivity
and toy spread (the technical-note asset is `04-sens_comparison.png`). Keep
the fit-validity toys and background-only sensitivity toys distinct: they
answer different questions.

### 4. Co-60 shift selection

Use the Co-shift marginalization study for the approved cut and signal cutoff.
The current example is `studies/example_co_shift/study.yaml`; its points need
fit traces so the study can extract a consistent log-likelihood score for
each shift. The current `run_study.py` routes this category with
`--category co_shift` and supports checking, running, and collecting the
systematic study. The corresponding interactive diagnostics are in
`notebooks/marimo/co_shift_study_workbench.py`.

For the current M2v6 data tree, the study YAML is
`/data/cuore/Analysis/M2v6/studies/co_shift/study.yaml`. The fit command is:

```bash
python -m qpym2.run.run_study \
  --study-dir /data/cuore/Analysis/M2v6/studies/co_shift \
  --category co_shift --run-syst
```

This command has no fixed sampler seed. Although `run_study.py` accepts
`--seed`, the Co-shift runner does not pass it to the fit sampler; the fit also
uses an unseeded JAGS-chain subsample when forming priors. A normal repeat
skips points with cached traces; forcing a rerun resamples but still does not
make it deterministic.

Review the score-versus-shift points and quadratic fit, the inferred vertex,
the likelihood weights, and the shift-posterior mixture before fixing the
nominal shift. The collector currently writes:

- `plots/co_shift_logp_parabola.png`
- `plots/co_shift_posterior_overlay.png`
- `plots/co_shift_marginal_comparison.png`
- `syst_summary.json` and the study’s HDF5 result

**Grid discrepancy to resolve:** the technical note lists seven shift values
through 1.5, while the current example and `qpym2.cfg.params_grid.ALL_CO_SHIFTS`
also include 1.8 and 2.0. Choose and record the intended grid before running
the reference scan; do not silently mix the two definitions.

## Plots and diagnostics for the section

| Evidence to include | Technical-note figure/source | Current package path |
|---|---|---|
| Toy log-likelihood compatibility across candidates | `04-loglike_validation_grid.png` | Requires the fit-validity toy workflow described above; not currently a first-class v0.6 study. |
| Expected 90% sensitivity across candidates | `04-sens_comparison.png` | Sensitivity study plus collected per-point toy summaries; the candidate-comparison figure may need a plotting/collection step. |
| Co-60 data/MC mismatch that motivates rejection cuts | `co_shift_check_g10v150_vlo.png`, `co_shift_check_g10v150_vmid.png` in the fit-model section | Input/spectral inspection; supporting evidence for the cut definition rather than a fit-quality metric. |
| Prior and posterior for each component, with fitted-vs-expected component yields | `05-prior_post_mpl.png` and the reference-fit table | Fit result trace and component summary; retain a trace and render the comparison for the selected point. |
| Data-versus-fit projections and pulls in sum and difference energy | `05-esum_projection.png`, `05-ediff_projection.png` | `qpym2.plotting.projection_plots.plot_proj_h2` / `plot_proj_with_pull`; make one plot per projection for the reference fit. |
| Sampler trace and fitted spectrum | `05-fit_trace.png`, `05-fit_energy.png` | Trace inspection in `fit_run_results.py`; generate the spectrum comparison for the selected fit. |
| Pairwise posterior correlations, especially signal versus Co-60 | `05-posterior_pair_kde.png` (the note also contains `05-posterior_corr_heatmap.png`) | Use the saved posterior trace to produce the pair plot and verify the signal/Co-60 relationship. |
| Likelihood scan, quadratic maximum, and shift mixture | `05-shift_marg.png` | Co-shift study collector and workbench; inspect the generated parabola and posterior overlays. |

The filenames above identify the technical-note figures; the v0.6 package does
not automatically produce every figure with those names. In particular,
`fit_run_results.py` is useful for fit status, posterior summaries, and trace
inspection, while the projection and correlation figures need to be assembled
from the stored fit products.

## Completion criteria

Before accepting a reference fit:

- Every selected candidate point has the expected inputs and a completed fit;
  the Co-shift points required for the scan have NetCDF traces.
- Sampler traces are stable, convergence diagnostics are acceptable, component
  posteriors are interpretable, and fitted component normalizations are
  compared with their priors/expectations.
- Sum- and difference-energy projections show no unexplained structure in
  residuals; inspect the pairwise posterior correlation for signal/background
  degeneracies.
- The sensitivity comparison supports the robustness choice, and the
  likelihood/toy compatibility check has been completed once its supported
  workflow exists.
- The Co-shift score, quadratic vertex, nominal grid point, and posterior
  mixture are recorded, along with the exact shift grid and configuration
  provenance.

This section stops at selecting and validating the reference fit. Signal
injection bias calibration is described in
[`bias-calibration.md`](bias-calibration.md), and systematic uncertainty
evaluation is described in
[`systematic-variations.md`](systematic-variations.md).

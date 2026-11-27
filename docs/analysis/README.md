# M2 analysis workflow summary

This is the high-level sequence for producing the M2 result. It follows the
technical note’s analysis methodology and uses the repository’s current v0.6
staging, storage, and study architecture. The older runner names in the note
describe the historical workflow; implementation-specific commands are
intentionally omitted here.

## Workflow

1. **Define and record the analysis inputs.** Select the analysis model and
   freeze the data periods, background-model inputs, event selections, ROI,
   component grouping, binning, smoothing, and execution settings. Keep
   infrastructure paths, staging selections, physics choices, and execution
   settings separately configurable. Record input versions and provenance.

2. **Prepare staged data and simulations.** Apply the common event-quality and
   multiplicity selections to observed data and simulated sources, then write
   reduced ROOT staging files with enough energy coverage for the ROI and
   planned calibration variations. Check source coverage, selections, and
   exposure before proceeding.

3. **Build fit inputs.** From staging, create the observed-data representation
   and component templates for each model point. Apply point-specific cuts and
   energy shifts, transform energies to the fit coordinates, and build
   histograms from the simulated backgrounds and signal. Combine background
   sources into the configured fit components and retain metadata identifying
   the inputs and transformations.

4. **Validate models and select the reference fit.** Fit the candidate
   configurations, including the relevant cobalt-removal and signal-cut
   choices. Check sampler convergence, posterior behavior, spectral
   projections, and residuals. Use toy fits to check fit behavior and
   background-only toys to compare expected sensitivity. Scan cobalt shifts,
   use the likelihood behavior to select or marginalize over the shift, and
   settle on the reference configuration before final inference.

5. **Measure and correct fit bias.** Generate signal-injection toys for the
   reference configuration, fit the injected samples, and calibrate fitted
   against injected signal counts. Apply the resulting calibration to the
   reference signal posterior and retain the calibration uncertainty.

6. **Evaluate systematic variations.** Refit controlled variations against
   the reference, including lineshape energy-scale and resolution effects,
   background-model statistical and reconstruction choices, template
   binning/smoothing, cobalt-shift selection, signal-energy shift, and bias
   calibration. Compare each bias-corrected signal posterior with the
   reference and record outward changes to its 68% highest-density interval.

7. **Combine systematics and calculate the physics result.** Combine left and
   right systematic contributions separately in quadrature, broaden the
   bias-corrected reference posterior, and account for the low-count boundary.
   Propagate the resulting count posterior through signal efficiency, exposure,
   and pulse-shape efficiency to obtain the decay-rate posterior and 90% CL
   half-life lower limit.

8. **Collect and review the result.** Assemble study outputs into summary
   tables and diagnostic plots. Check that every required study completed,
   inputs and fit products match the recorded configuration, and reported
   count, efficiency, exposure, rate, and half-life results are consistent.

## Current implementation shape

The intended data flow is **raw inputs → staged ROOT files → reusable,
identity-addressed fit inputs → fit outputs → declarative studies and
collected results**. Staging, fit inputs, fits, toy campaigns, and systematic
campaigns are distinct steps so that shared products can be reused and
variations can be inspected independently.

For the model-validation and reference-fit-selection step, see
[model-validation-reference-selection.md](model-validation-reference-selection.md).
For the signal-injection bias calibration in step 5, see
[bias-calibration.md](bias-calibration.md).
For the systematic-variation campaigns in step 6, see
[systematic-variations.md](systematic-variations.md).

This summary is based on the technical-note data, fit-model, methods, results,
systematics, and QPyM2-guide sections, together with the v0.6 storage/config
and systematics study guides and the recent staging, storage, and study
architecture commits. Detailed study definitions, runner interfaces, and
execution commands are given in the step-specific notes linked above.

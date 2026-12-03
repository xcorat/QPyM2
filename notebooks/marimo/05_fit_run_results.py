import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path

    import arviz as az
    import matplotlib.pyplot as plt
    import marimo as mo
    import numpy as np
    import pandas as pd
    from scipy import stats

    from qpym2.cfg.load import (
        compose_raw,
        from_cfg,
        get_default_selections,
        list_options,
        resolve_config_dir,
    )
    from qpym2.cfg.point import Point
    from qpym2.plotting.projection_plots import plot_proj_h2
    from qpym2.storage.backend import read_fit
    from qpym2.storage.fits import execute_storage_fit, setup_storage_fit
    from qpym2.utils.hists import get_hist_settings
    from qpym2.utils.mathy import get_mode

    return (
        Path,
        Point,
        az,
        compose_raw,
        execute_storage_fit,
        from_cfg,
        get_default_selections,
        get_hist_settings,
        get_mode,
        list_options,
        mo,
        np,
        pd,
        plot_proj_h2,
        plt,
        read_fit,
        resolve_config_dir,
        setup_storage_fit,
        stats,
    )


@app.cell
def _(mo, resolve_config_dir):
    default_config_dir, config_dir_source = resolve_config_dir()
    config_dir_input = mo.ui.text(
        value=str(default_config_dir),
        label="Config directory",
        full_width=True,
    )
    mo.vstack(
        [
            mo.md(
                """
                # Reference-fit results and diagnostics

                Inspect the selected reference fit: component yields, prior/posterior
                densities, energy-sum and energy-difference projections, MCMC traces,
                sampler energy diagnostics, and posterior correlations. Co-shift
                marginalization, bias correction, and rate conversion are covered elsewhere.
                """
            ),
            config_dir_input,
            mo.md(f"Config directory source: `{config_dir_source}`."),
        ]
    )
    return (config_dir_input,)


@app.cell
def _(config_dir_input, get_default_selections, list_options, mo):
    tier_options = list_options(config_dir=config_dir_input.value)
    tier_defaults = get_default_selections(config_dir=config_dir_input.value)

    def _selection(option_key, default_key):
        choices = tier_options[option_key]
        preferred = tier_defaults.get(default_key)
        return preferred if preferred in choices else (choices[0] if choices else "")

    environment = mo.ui.dropdown(
        options=tier_options["environments"],
        value=_selection("environments", "environment"),
        label="Environment",
    )
    staging = mo.ui.dropdown(
        options=tier_options["staging"],
        value=_selection("staging", "staging"),
        label="Staging",
    )
    analysis = mo.ui.dropdown(
        options=tier_options["analysis"],
        value=_selection("analysis", "analysis"),
        label="Analysis profile",
    )
    execution_profile = mo.ui.dropdown(
        options=tier_options["execution_profiles"],
        value=_selection("execution_profiles", "execution_profile"),
        label="Execution profile",
    )

    mo.hstack([environment, staging, analysis, execution_profile])
    return analysis, environment, execution_profile, staging


@app.cell
def _(analysis, compose_raw, config_dir_input, environment, execution_profile, mo, staging):
    raw_cfg = compose_raw(
        environment=environment.value,
        staging=staging.value,
        analysis=analysis.value,
        execution_profile=execution_profile.value,
        config_dir=config_dir_input.value,
    )
    model_keys = [str(key) for key in raw_cfg.models]
    model_key = mo.ui.dropdown(
        options=model_keys,
        value="tech_note_200" if "tech_note_200" in model_keys else model_keys[0],
        label="Model entry",
    )
    mo.hstack([mo.md("**Model:**"), model_key])
    return model_key, raw_cfg


@app.cell
def _(from_cfg, model_key, raw_cfg):
    cfg = from_cfg(raw_cfg, model_key=model_key.value)
    return (cfg,)


@app.cell
def _(cfg, mo):
    co_cut_options = ["None", *cfg.model.co_cuts.keys()]
    ndbd_cut_options = ["None", *cfg.model.ndbd_cutoffs.keys()]
    co_cut = mo.ui.dropdown(
        options=co_cut_options,
        value="gamma10_v150" if "gamma10_v150" in co_cut_options else co_cut_options[0],
        label="Co-60 cut",
    )
    ndbd_cutoff = mo.ui.dropdown(
        options=ndbd_cut_options,
        value="u1740" if "u1740" in ndbd_cut_options else ndbd_cut_options[0],
        label="0νββ cutoff",
    )
    co_shift = mo.ui.dropdown(
        options=[0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0],
        value=1.0,
        label="Reference Co-60 shift [keV]",
    )
    ndbd_shift = mo.ui.dropdown(
        options=[0.0, 0.3, 0.5, 0.8, 1.0],
        value=0.0,
        label="0νββ shift [keV]",
    )
    prior_width = mo.ui.dropdown(
        options=["5sig", "10sig", "syst", "2syst"],
        value=cfg.model.prior_width,
        label="Prior width",
    )
    chains = mo.ui.number(value=cfg.run.chains, start=1, step=1, label="Chains")
    draws = mo.ui.number(value=cfg.run.draws, start=100, step=500, label="Draws per chain")
    single_core = mo.ui.checkbox(value=cfg.run.single_core, label="Single core")
    force = mo.ui.checkbox(value=False, label="Force rerun")

    mo.vstack(
        [
            mo.md("## Reference-fit selection"),
            mo.hstack([co_cut, ndbd_cutoff, co_shift, ndbd_shift]),
            mo.hstack([prior_width, chains, draws, single_core, force]),
        ]
    )
    return (
        chains,
        co_cut,
        co_shift,
        draws,
        force,
        ndbd_cutoff,
        ndbd_shift,
        prior_width,
        single_core,
    )


@app.cell
def _(
    Point,
    cfg,
    chains,
    co_cut,
    co_shift,
    draws,
    force,
    mo,
    ndbd_cutoff,
    ndbd_shift,
    pd,
    prior_width,
    setup_storage_fit,
    single_core,
):
    selected_co_cut = None if co_cut.value == "None" else co_cut.value
    selected_ndbd_cutoff = None if ndbd_cutoff.value == "None" else ndbd_cutoff.value
    point = Point(
        co_cut=selected_co_cut,
        ndbd_cutoff=selected_ndbd_cutoff,
        co_shift=float(co_shift.value),
        ndbd_shift=float(ndbd_shift.value),
        blinded=False,
    )
    fit_run = cfg.run.with_overrides(
        chains=int(chains.value),
        draws=int(draws.value),
        single_core=single_core.value,
        save_trace=True,
    )
    fit_setup = setup_storage_fit(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=point,
        run=fit_run,
        prior_width=prior_width.value,
        dry_run=True,
    )
    run_button = mo.ui.run_button(label="Load / run reference fit")

    status_table = pd.DataFrame(
        [
            {"Item": "Fit output", "Value": str(fit_setup["h5_path"])},
            {"Item": "Saved trace", "Value": str(fit_setup["nc_path"])},
            {"Item": "Fit cache valid", "Value": fit_setup["is_cached"]},
            {"Item": "Trace file exists", "Value": fit_setup["nc_path"].is_file()},
            {"Item": "Force rerun", "Value": force.value},
        ]
    )
    mo.vstack([mo.ui.table(status_table), run_button])
    return fit_run, fit_setup, point, run_button


@app.cell
def _(
    cfg,
    execute_storage_fit,
    fit_run,
    fit_setup,
    force,
    mo,
    point,
    prior_width,
    read_fit,
    run_button,
):
    if fit_setup["is_cached"] and not force.value:
        table, trace, data, metadata = read_fit(fit_setup["fit_prefix"])
        fit_message = f"Loaded cached fit `{fit_setup['fit_prefix'].name}`."
    elif run_button.value:
        result = execute_storage_fit(
            paths=cfg.paths,
            stage=cfg.stage,
            model=cfg.model,
            point=point,
            run=fit_run,
            prior_width=prior_width.value,
            force=force.value,
        )
        table, trace, data, metadata = (
            result.get("table"),
            result.get("trace"),
            result.get("data"),
            result.get("metadata"),
        )
        fit_message = f"Fit status: `{result['status']}`."
    else:
        table, trace, data, metadata = None, None, None, None
        fit_message = "No matching cached fit found. Click **Load / run reference fit** to run it."

    mo.md(fit_message)
    return data, metadata, table, trace


@app.cell
def _(get_mode, mo, np, pd, table, trace):
    if table is None:
        fit_variables = []
        summary_df = pd.DataFrame()
    else:
        fit_variables = [
            str(_name)
            for _name in table.index
            if trace is not None and hasattr(trace, "posterior") and _name in trace.posterior
        ]
        _rows = []
        for _name in table.index:
            _prior = table.at[_name, "prior"] if "prior" in table.columns else None
            _prior_name, _prior_params = (None, {})
            if isinstance(_prior, (tuple, list)) and len(_prior) == 2:
                _prior_name, _prior_params = _prior
            _prior_mean = _prior_params.get("mu")
            _prior_sigma = _prior_params.get("sigma")
            _samples = (
                np.asarray(trace.posterior[_name].values).reshape(-1)
                if trace is not None and _name in trace.posterior
                else np.asarray([])
            )
            _rows.append(
                {
                    "Component": str(_name),
                    "Mode": f"{get_mode(_samples):.1f}" if _samples.size else "—",
                    "Expected prior": f"{_prior_mean:.1f} ± {_prior_sigma:.1f}"
                    if _prior_mean is not None and _prior_sigma is not None
                    else "—",
                    "90th percentile": f"{np.percentile(_samples, 90):.1f}"
                    if _samples.size
                    else "—",
                }
            )
        summary_df = pd.DataFrame(_rows)

    mo.vstack(
        [
            mo.md("## Reference-fit component summary"),
            mo.ui.table(summary_df)
            if not summary_df.empty
            else mo.md("Fit results are not loaded."),
        ]
    )
    return fit_variables, summary_df


@app.cell
def _(az, fit_variables, mo, trace):
    if trace is None or not fit_variables:
        diagnostics_df = None
        diagnostics_view = mo.md("MCMC diagnostics are unavailable until a saved trace is loaded.")
    else:
        diagnostics_df = (
            az.summary(
                trace,
                var_names=fit_variables,
                kind="diagnostics",
            )
            .rename_axis("Component")
            .reset_index()
        )
        diagnostics_view = mo.vstack(
            [
                mo.md("## MCMC convergence diagnostics"),
                mo.md("Review `r_hat`, bulk ESS, and tail ESS for each fitted component."),
                mo.ui.table(diagnostics_df),
            ]
        )
    diagnostics_view
    return (diagnostics_df,)


@app.cell
def _(fit_variables, mo, np, plt, stats, table, trace):
    prior_posterior_fig = None
    _background_variables = [_name for _name in fit_variables if _name != "ndbd"]
    if table is not None and trace is not None and _background_variables:
        _ncols = 2
        _nrows = int(np.ceil(len(_background_variables) / _ncols))
        prior_posterior_fig, _axes = plt.subplots(
            _nrows,
            _ncols,
            figsize=(12, 4.2 * _nrows),
            squeeze=False,
        )
        for _ax, _name in zip(_axes.flat, _background_variables):
            _samples = np.asarray(trace.posterior[_name].values).reshape(-1)
            _prior = table.at[_name, "prior"] if "prior" in table.columns else None
            _prior_name, _prior_params = (None, {})
            if isinstance(_prior, (tuple, list)) and len(_prior) == 2:
                _prior_name, _prior_params = _prior
            _mu = float(_prior_params.get("mu", 0.0))
            _sigma = float(_prior_params.get("sigma", 0.0))
            _xmax = max(float(np.percentile(_samples, 99.9)), _mu + 4 * _sigma, 1.0)
            _x = np.linspace(0.0, _xmax, 500)
            if _sigma > 0 and _prior_name == "halfnormal":
                _prior_pdf = stats.truncnorm.pdf(
                    _x, (0.0 - _mu) / _sigma, np.inf, loc=_mu, scale=_sigma
                )
                _ax.plot(_x, _prior_pdf, "--", color="firebrick", label="Prior (truncated normal)")
            elif _sigma > 0 and _prior_name == "normal":
                _ax.plot(
                    _x,
                    stats.norm.pdf(_x, loc=_mu, scale=_sigma),
                    "--",
                    color="firebrick",
                    label="Prior",
                )
            elif _prior_name == "flat":
                _low = float(_prior_params["lower"])
                _high = float(_prior_params["upper"])
                _ax.hlines(
                    1.0 / (_high - _low),
                    _low,
                    _high,
                    color="firebrick",
                    linestyle="--",
                    label="Prior (flat)",
                )
            try:
                _density = stats.gaussian_kde(_samples)
                _y = _density(_x)
                _ax.fill_between(_x, _y, color="tab:orange", alpha=0.3)
                _ax.plot(_x, _y, color="tab:orange", label="Posterior")
            except (ValueError, np.linalg.LinAlgError):
                _ax.hist(
                    _samples,
                    bins=50,
                    density=True,
                    color="tab:orange",
                    alpha=0.4,
                    label="Posterior",
                )
            _ax.set_title(f"Prior vs posterior: {_name}")
            _ax.set_xlabel("Events")
            _ax.set_ylabel("Density")
            _ax.legend()
        for _ax in _axes.flat[len(_background_variables) :]:
            _ax.set_visible(False)
        prior_posterior_fig.tight_layout()
        mo.vstack([mo.md("## Background prior and posterior densities"), prior_posterior_fig])
    else:
        mo.md("Prior/posterior plots are unavailable until the reference fit and trace are loaded.")
    return (prior_posterior_fig,)


@app.cell
def _(cfg, data, fit_variables, get_hist_settings, get_mode, mo, np, plot_proj_h2, table, trace):
    esum_projection_fig = None
    ediff_projection_fig = None
    if table is not None and trace is not None and data is not None and fit_variables:
        _hm = cfg.model.h2uv
        _bins, _ranges = get_hist_settings(_hm)
        _events = np.asarray(data)
        if _events.ndim == 1:
            _events = np.stack(_events)
        _h2_data, _xedges, _yedges = np.histogram2d(
            _events[:, 0],
            _events[:, 1],
            bins=_bins,
            range=_ranges,
        )
        _h2_fit = np.zeros_like(_h2_data, dtype=float)
        for _name in table.index:
            if _name in trace.posterior:
                _mode = get_mode(np.asarray(trace.posterior[_name].values).reshape(-1))
                _h2_fit += np.asarray(table.at[_name, "pdf_hist"]) * _mode
        esum_projection_fig, _, _ = plot_proj_h2(
            _h2_data,
            _h2_fit,
            _xedges,
            _yedges,
            _hm,
            axis="esum",
            title="Reference fit projected onto summed energy",
            figsize=(10, 7),
        )
        ediff_projection_fig, _, _ = plot_proj_h2(
            _h2_data,
            _h2_fit,
            _xedges,
            _yedges,
            _hm,
            axis="ediff",
            title="Reference fit projected onto energy difference",
            figsize=(10, 7),
        )
        mo.vstack(
            [
                mo.md("## Fit projections with pull residuals"),
                esum_projection_fig,
                ediff_projection_fig,
            ]
        )
    else:
        mo.md(
            "Fit projections are unavailable until fit results, event data, and a trace are loaded."
        )
    return ediff_projection_fig, esum_projection_fig


@app.cell
def _(az, fit_variables, mo, np, plt, trace):
    trace_fig = None
    energy_fig = None
    correlation_fig = None
    if trace is not None and fit_variables:
        trace_axes = az.plot_trace(
            trace,
            var_names=fit_variables,
            compact=True,
            figsize=(12, max(6, 2.2 * len(fit_variables))),
        )
        trace_fig = np.asarray(trace_axes, dtype=object).flat[0].figure
        energy_axes = az.plot_energy(trace)
        energy_fig = np.asarray(energy_axes, dtype=object).flat[0].figure
        pair_axes = az.plot_pair(
            trace,
            var_names=fit_variables,
            kind="kde",
            marginals=True,
            point_estimate="mode",
            figsize=(10, 10),
        )
        correlation_fig = np.asarray(pair_axes, dtype=object).flat[0].figure
        trace_fig.tight_layout()
        energy_fig.tight_layout()
        correlation_fig.tight_layout()
        mo.vstack(
            [
                mo.md("## Sampler and posterior diagnostics"),
                mo.md("### MCMC traces"),
                trace_fig,
                mo.md("### Sampling energy (BFMI)"),
                energy_fig,
                mo.md("### Pairwise posterior correlations"),
                correlation_fig,
            ]
        )
    else:
        mo.md("Trace, energy, and correlation plots are unavailable until a saved trace is loaded.")
    return correlation_fig, energy_fig, trace_fig


@app.cell
def _(mo):
    export_dir = mo.ui.text(
        value="", label="Optional output directory for PNG figures", full_width=True
    )
    export_button = mo.ui.run_button(label="Save reference-fit figures")
    mo.vstack(
        [
            mo.md("## Export reference-fit figures"),
            mo.md(
                "Saving is opt-in. The Co-shift, bias-correction, and rate figures are intentionally excluded."
            ),
            export_dir,
            export_button,
        ]
    )
    return export_button, export_dir


@app.cell
def _(
    Path,
    correlation_fig,
    ediff_projection_fig,
    energy_fig,
    export_button,
    export_dir,
    esum_projection_fig,
    mo,
    prior_posterior_fig,
    trace_fig,
):
    export_message = mo.md("")
    if export_button.value:
        if not export_dir.value.strip():
            export_message = mo.callout(
                mo.md("Enter an output directory before saving figures."),
                kind="warn",
            )
        else:
            destination = Path(export_dir.value).expanduser()
            destination.mkdir(parents=True, exist_ok=True)
            figure_map = {
                "05-prior_post_mpl.png": prior_posterior_fig,
                "05-esum_projection.png": esum_projection_fig,
                "05-ediff_projection.png": ediff_projection_fig,
                "05-fit_trace.png": trace_fig,
                "05-fit_energy.png": energy_fig,
                "05-posterior_pair_kde.png": correlation_fig,
            }
            saved_paths = []
            missing_figures = []
            for filename, figure in figure_map.items():
                if figure is None:
                    missing_figures.append(filename)
                else:
                    output_path = destination / filename
                    figure.savefig(output_path, dpi=300, bbox_inches="tight")
                    saved_paths.append(str(output_path))
            export_message = mo.vstack(
                [
                    mo.md("Saved figures:\n" + "\n".join(f"- `{path}`" for path in saved_paths)),
                    mo.md("Unavailable figures: " + ", ".join(missing_figures))
                    if missing_figures
                    else mo.md("All six reference-fit figures were saved."),
                ]
            )

    export_message
    return


if __name__ == "__main__":
    app.run()

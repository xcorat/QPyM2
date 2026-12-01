import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path
    import re

    import marimo as mo
    import pandas as pd
    from omegaconf import OmegaConf

    from qpym2.cfg.load import (
        compose_raw,
        get_default_selections,
        list_options,
        resolve_config_dir,
    )

    return (
        OmegaConf,
        Path,
        compose_raw,
        get_default_selections,
        list_options,
        mo,
        pd,
        re,
        resolve_config_dir,
    )


@app.cell
def _(Path, get_default_selections, list_options, mo, resolve_config_dir):
    default_config_dir, config_source = resolve_config_dir()
    config_dir = mo.ui.text(
        value=str(default_config_dir),
        label="QPyM2 config directory",
        full_width=True,
    )
    defaults = get_default_selections(config_dir=default_config_dir)
    available = list_options(config_dir=default_config_dir)

    def _tier_widget(tier, label, fallback):
        options = available.get(tier) or [fallback]
        selected = defaults.get(tier) or fallback
        if selected not in options:
            selected = options[0]
        return mo.ui.dropdown(options=options, value=selected, label=label)

    environment = _tier_widget("environments", "Environment", "local")
    staging = _tier_widget("staging", "Staging", "default")
    analysis = _tier_widget("analysis", "Analysis", "base")
    typst_path = mo.ui.text(
        value="/data/cuore/Analysis/M2v6/tech_note/typst/920-data.typ",
        label="Chapter 2 Typst source",
        full_width=True,
    )

    mo.vstack(
        [
            mo.md(
                """
                # M2 Main Cuts & Selection Efficiency

                Collect the Chapter 2 main-selection definitions and reported efficiency
                figures. This is not a fit workbench: it does not apply reference-fit
                Co/signal cuts or energy shifts. The plot section uses the configured
                broad E1-E2 display acceptance only.
                """
            ),
            mo.md(f"Default config source: `{config_source}`"),
            config_dir,
            mo.hstack([environment, staging, analysis]),
            typst_path,
        ]
    )
    return analysis, config_dir, environment, staging, typst_path


@app.cell
def _(OmegaConf, analysis, compose_raw, config_dir, environment, mo, staging):
    try:
        _cfg = compose_raw(
            environment=environment.value,
            staging=staging.value,
            analysis=analysis.value,
            config_dir=config_dir.value,
        )
        _config_error = None
    except Exception as _exc:
        _cfg = None
        _config_error = str(_exc)

    if _config_error:
        config_view = mo.callout(
            mo.md(f"Could not compose the selected config: `{_config_error}`"),
            kind="danger",
        )
        config_table = None
    else:
        _rows = [
            {
                "Config setting": "Staging base",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "staging.cuts.base", default="not defined")
                ),
                "Role": "Staging selection",
            },
            {
                "Config setting": "Staging multiplicity",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "staging.cuts.multiplicity", default="not defined")
                ),
                "Role": "M2 pair requirement",
            },
            {
                "Config setting": "Staging broad preselection",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "staging.cuts.broad_preselection", default="not defined")
                ),
                "Role": "Broad staging window",
            },
            {
                "Config setting": "Analysis base cuts",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "cuts.base_cuts", default="not defined")
                ),
                "Role": "Shared source-level cuts",
            },
            {
                "Config setting": "Data cuts",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "cuts.data_cuts", default="not defined")
                ),
                "Role": "Configured data-source cuts",
            },
            {
                "Config setting": "MC cuts",
                "Resolved value": str(
                    OmegaConf.select(_cfg, "cuts.mc_cuts", default="not defined")
                ),
                "Role": "Configured MC-source cuts",
            },
        ]
        config_table = mo.ui.table(_rows, selection=None)
        config_view = mo.vstack(
            [
                mo.md(
                    f"## Resolved main-selection config: "
                    f"`{environment.value}` / `{staging.value}` / `{analysis.value}`"
                ),
                mo.md(
                    "Only staging and source-level cut settings are inspected below. "
                    "The notebook does not resolve or use model-specific cut variants."
                ),
                config_table,
            ]
        )

    config_view
    return _cfg, config_table


@app.cell
def _(mo, pd):
    _main_cut_rows = [
        {
            "Main selection": "M2 pair definition",
            "Typst definition": "Exactly two crystals; 30 ms coincidence window; distance < 150 mm",
            "Config/provenance note": "Multiplicity is configured for staging; timing and distance are described in Typst, not in the reference YAML.",
        },
        {
            "Main selection": "Signal events",
            "Typst variable": "IsSignal",
            "Config/provenance note": "Not explicit in the current YAML cut expressions; verify upstream application.",
        },
        {
            "Main selection": "Pileup rejection",
            "Typst variable": "NumberOfPulses == 1; NoHeaterInWindow",
            "Config/provenance note": "Not explicit in the current YAML cut expressions; verify upstream application.",
        },
        {
            "Main selection": "Reject bad intervals",
            "Typst variable": "RejectBadIntervals",
            "Config/provenance note": "Not explicit in the current YAML cut expressions; verify upstream application.",
        },
        {
            "Main selection": "Bad for Analysis",
            "Typst variable": "BadForAnalysis",
            "Config/provenance note": "Unresolved: it may already be included in data, MC, or both. Confirm provenance before describing it as an applied cut.",
        },
        {
            "Main selection": "Pulse-shape discrimination",
            "Typst variable": "PCA",
            "Config/provenance note": "Included in configured data_cuts; the Typst text also reports its efficiency.",
        },
        {
            "Main selection": "Included",
            "Typst variable": "Included",
            "Config/provenance note": "Included as cutsTree.Included in configured data_cuts.",
        },
        {
            "Main selection": "Multiplet validation",
            "Typst variable": "FullMultiplet && Validation",
            "Config/provenance note": "Both terms are present in configured data_cuts; the text says a pair is rejected if either event fails.",
        },
    ]
    main_cuts = pd.DataFrame(_main_cut_rows)
    mo.vstack(
        [
            mo.md("## Chapter 2 main cuts"),
            mo.md(
                "The table records the Typst list and compares it with the selected YAML "
                "configuration. `BadForAnalysis` is deliberately marked as unresolved."
            ),
            mo.ui.table(main_cuts, selection=None),
        ]
    )
    return (main_cuts,)


@app.cell
def _(Path, mo, pd, re, typst_path):
    _source = Path(typst_path.value).expanduser()
    if not _source.is_file():
        efficiency_view = mo.callout(
            mo.md(
                f"Typst source not found: `{_source}`. Update the source path above to "
                "inspect the reported Chapter 2 efficiencies."
            ),
            kind="warn",
        )
        efficiency_values = None
    else:
        _text = _source.read_text(encoding="utf-8")

        def _percent(pattern):
            _match = re.search(pattern, _text, flags=re.IGNORECASE)
            return float(_match.group(1)) if _match else None

        _overall = _percent(r"overall selection efficiency is\s*([\d.]+)\s*%")
        _m2 = _percent(r"M2 selection\s*([\d.]+)\s*%")
        _pca = _percent(r"PCA\s*([\d.]+)\s*%")
        _combined = _m2 * _pca / 100.0 if _m2 is not None and _pca is not None else None

        _rows = [
            {
                "Quantity": "M2 selection",
                "Efficiency (%)": _m2,
                "Source": "Reported in Chapter 2 text",
            },
            {
                "Quantity": "PCA",
                "Efficiency (%)": _pca,
                "Source": "Reported in Chapter 2 text",
            },
            {
                "Quantity": "M2 × PCA (from reported rounded inputs)",
                "Efficiency (%)": _combined,
                "Source": "Calculated here; not an independent event-level measurement",
            },
            {
                "Quantity": "Overall selection",
                "Efficiency (%)": _overall,
                "Source": "Reported in Chapter 2 text",
            },
        ]
        efficiency_values = pd.DataFrame(_rows)
        _match_note = (
            "The product of the reported M2 and PCA efficiencies is "
            f"{_combined:.4f}% (using rounded inputs), versus the stated overall "
            f"{_overall:.2f}%."
            if _combined is not None and _overall is not None
            else "One or more efficiency values could not be parsed from the source."
        )
        efficiency_view = mo.vstack(
            [
                mo.md("## Main-selection efficiencies"),
                mo.md(
                    "These are the Chapter 2 selection-level figures. No reference-fit "
                    "signal-region/Co cuts or energy shifts are included."
                ),
                mo.ui.table(efficiency_values, selection=None),
                mo.md(_match_note),
                mo.md(f"Source: `{_source}`"),
            ]
        )

    efficiency_view
    return (efficiency_values,)


@app.cell
def _(analysis, config_dir, environment, mo, staging):
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm

    from qpym2.cfg import load
    from qpym2.io import bkg_model, staging as staging_io
    from qpym2.utils import TempConfig
    from qpym2.utils.hists import HistType
    from qpym2.utils.hist_model import get_hm_cuts

    try:
        _cfg = load(
            environment=environment.value,
            staging=staging.value,
            analysis=analysis.value,
            model_key="tech_note_200",
            config_dir=config_dir.value,
        )
        _model = _cfg.get_model("tech_note_200")
        _jags_path = _cfg.paths.require("jags")
        _jags_table, _ = bkg_model.read_jagsh5(str(_jags_path))
        _staging_dir = _cfg.paths.staging
        _missing = [
            str(_staging_dir / str(_row["fname"]))
            for _, _row in _jags_table.iterrows()
            if not (_staging_dir / str(_row["fname"])).is_file()
        ]
        _signal_path = _staging_dir / _cfg.stage.files.ndbd

        if _missing:
            raise FileNotFoundError(
                f"{len(_missing)} JAGS-listed staged MC files are missing; examples: {_missing[:3]}"
            )
        if not _signal_path.is_file():
            raise FileNotFoundError(f"Staged signal file not found: {_signal_path}")

        _esum_min, _esum_max = _model.roi
        _threshold = _model.threshold
        _h2ee = TempConfig(
            name="m2_chapter2_e1e2",
            threshold=_threshold,
            e1min=_esum_min / 2.0,
            e1max=_esum_max - _threshold,
            e2min=_threshold,
            e2max=_esum_max / 2.0,
            binsize=1.0,
            skip_roi=None,
            smooth=None,
            hist_type=HistType.h2ee,
        )
        _filters = [get_hm_cuts(_h2ee, inpars=("u0", "v0"))]
        _defs = [("u", "u0"), ("v", "v0")]

        _background = None
        _x_edges = None
        _y_edges = None
        for _, _row in _jags_table.iterrows():
            _hist, _this_x_edges, _this_y_edges = staging_io.read_hist(
                str(_staging_dir / str(_row["fname"])),
                _h2ee,
                treename=_cfg.stage.tree,
                defs=_defs,
                filters=_filters,
                rtype="numpy",
            )
            _hist = np.asarray(_hist, dtype=float)
            if _background is None:
                _background = np.zeros_like(_hist)
                _x_edges = _this_x_edges
                _y_edges = _this_y_edges
            elif not np.array_equal(_x_edges, _this_x_edges) or not np.array_equal(
                _y_edges, _this_y_edges
            ):
                raise ValueError(f"Histogram bin edges differ for source {_row['fname']!r}.")
            _background += float(_row["mode"]) * _hist

        _signal, _signal_x_edges, _signal_y_edges = staging_io.read_hist(
            str(_signal_path),
            _h2ee,
            treename=_cfg.stage.tree,
            defs=_defs,
            filters=_filters,
            rtype="numpy",
        )
        _signal = np.asarray(_signal, dtype=float)
        if not np.array_equal(_x_edges, _signal_x_edges) or not np.array_equal(
            _y_edges, _signal_y_edges
        ):
            raise ValueError("Signal histogram bin edges differ from background.")
        if not np.any(_background > 0) or not np.any(_signal > 0):
            raise ValueError("The background or signal histogram has no positive bins.")

        def _draw_panel(_ax, _hist, _x, _y, _title, *, _label_colorbar=False):
            _masked = np.ma.masked_less_equal(_hist, 0)
            _positive = _hist[_hist > 0]
            _mesh = _ax.pcolormesh(
                _x,
                _y,
                _masked.T,
                norm=LogNorm(vmin=float(_positive.min()), vmax=float(_positive.max())),
                cmap="viridis",
                shading="auto",
            )
            _ax.set_title(_title)
            _ax.set_xlabel(r"$E_1$ [keV]")
            _ax.set_ylabel(r"$E_2$ [keV]")
            _colorbar = plt.colorbar(_mesh, ax=_ax)
            if _label_colorbar:
                _colorbar.set_label("Counts")

        with plt.rc_context(
            {
                "font.family": "serif",
                "mathtext.fontset": "cm",
                "axes.titlesize": 16,
                "axes.labelsize": 14,
            }
        ):
            figure, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
            _draw_panel(
                axes[0],
                _background,
                _x_edges,
                _y_edges,
                "Expected Background (BM Fit)",
            )
            _draw_panel(
                axes[1],
                _signal,
                _signal_x_edges,
                _signal_y_edges,
                r"Expected $0\nu\beta\beta$",
                _label_colorbar=True,
            )

        _plot_summary = mo.md(
            f"""
            **Plot inputs:** {_jags_table.shape[0]} BM components; staged signal
            `{_signal_path.name}`. The background histogram is weighted by the
            JAGS posterior mode for each component; the signal is shown as simulated.

            **Display acceptance:** $E_{{sum}} \\in [{_esum_min:g}, {_esum_max:g}]$
            keV, lower-crystal threshold {_threshold:g} keV, 1 keV bins.
            No `co_cut`, `ndbd_cutoff`, or energy shift is applied here.
            """
        )
        _plot_error = None
    except Exception as _exc:
        figure = None
        _plot_summary = None
        _plot_error = str(_exc)

    if _plot_error:
        plot_view = mo.callout(
            mo.md(f"Could not build the spectra plot: `{_plot_error}`"),
            kind="danger",
        )
    else:
        plot_view = mo.vstack(
            [
                mo.md("## Expected E1–E2 spectra"),
                mo.md(
                    "This reproduces the two panels referenced in Chapter 2.3. "
                    "It reads the staged MC files without adding event-level main cuts; "
                    "confirm upstream cut provenance, particularly for `BadForAnalysis`."
                ),
                _plot_summary,
                figure,
            ]
        )

    plot_view
    return (figure,)


@app.cell
def _(mo):
    mo.callout(
        mo.md(
            """
            **Interpretation limits**

            - The YAML documents only part of the main cut list; it does not establish
              whether all Ares-level selections are already present in each data/MC input.
            - In particular, `BadForAnalysis` provenance is unresolved and should be
              confirmed before the Chapter 2 text assigns it to data, MC, or both.
            - The efficiency values above are read from the Typst paragraph. They are
              not recalculated from ROOT event counts in this notebook. The spectra
              plot is separately rebuilt from staged ROOT MC files.
            """
        ),
        kind="warn",
    )
    return


if __name__ == "__main__":
    app.run()

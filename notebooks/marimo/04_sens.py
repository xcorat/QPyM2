import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path

    import marimo as mo
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    return Path, mo, np, pd, plt


@app.cell
def _(mo):
    mo.md(r"""
    # 04 — Sensitivity comparison

    Report figures for Section 4.5. Sensitivity is shown as the distribution of
    background-only toy 90% signal upper limits, with comparisons across the
    Co-60 cut, signal cutoff, and Co-60 energy shift.

    Load a study's merged `results.csv` (or select the CSV directly). The
    notebook does not run fits or modify study data.
    """)
    return


@app.cell
def _(mo):
    study_input = mo.ui.text(
        value="studies/example_sens_study",
        label="Sensitivity study directory or results.csv",
        full_width=True,
    )
    mo.vstack(
        [
            mo.md("### Input"),
            study_input,
            mo.md(
                "Expected columns include `ndbd_p90`, `co_cut`, `ndbd_cutoff`, "
                "and `co_shift`. The example study has no collected results until "
                "its sensitivity toys have been run."
            ),
        ]
    )
    return (study_input,)


@app.cell
def _(Path, mo, pd, study_input):
    _input_path = Path(study_input.value).expanduser()
    _csv_path = _input_path / "results.csv" if _input_path.is_dir() else _input_path

    if not _csv_path.is_file():
        results_df = pd.DataFrame()
        input_status = mo.callout(
            mo.md(
                f"No results CSV found at `{_csv_path}`. Run or collect the "
                "sensitivity study, then reload this notebook."
            ),
            kind="warn",
        )
    else:
        try:
            results_df = pd.read_csv(_csv_path)
            input_status = mo.callout(
                mo.md(
                    f"Loaded `{_csv_path}` — **{len(results_df):,} toy rows**, "
                    f"{results_df['point_id'].nunique() if 'point_id' in results_df else 'unknown'} "
                    "study points."
                ),
                kind="success",
            )
        except Exception as _exc:
            results_df = pd.DataFrame()
            input_status = mo.callout(
                mo.md(f"Could not read `{_csv_path}`: `{_exc}`"),
                kind="danger",
            )

    mo.vstack([input_status])
    return (results_df,)


@app.cell
def _(mo, results_df):
    _metric_options = [
        _column for _column in ("ndbd_p90", "ndbd_p90_bc") if _column in results_df.columns
    ]
    if not _metric_options:
        _metric_options = ["ndbd_p90"]

    metric_input = mo.ui.dropdown(
        options=_metric_options,
        value=_metric_options[0],
        label="Upper-limit metric",
    )
    metric_input
    return (metric_input,)


@app.cell
def _(metric_input, mo, np, pd, results_df):
    _required = {"co_cut", "ndbd_cutoff", "co_shift", metric_input.value}
    _missing = sorted(_required.difference(results_df.columns))

    if results_df.empty:
        plot_df = pd.DataFrame()
        data_status = mo.md("*Plots will appear when sensitivity results are available.*")
    elif _missing:
        plot_df = pd.DataFrame()
        data_status = mo.callout(
            mo.md(f"Results CSV is missing required columns: `{', '.join(_missing)}`."),
            kind="danger",
        )
    else:
        plot_df = results_df.copy()
        for _column in ("co_shift", metric_input.value):
            plot_df[_column] = pd.to_numeric(plot_df[_column], errors="coerce")
        plot_df = plot_df.dropna(subset=["co_cut", "ndbd_cutoff", "co_shift", metric_input.value])
        plot_df = plot_df[np.isfinite(plot_df[metric_input.value])]
        plot_df["co_cut"] = plot_df["co_cut"].astype(str)
        plot_df["ndbd_cutoff"] = plot_df["ndbd_cutoff"].astype(str)
        data_status = mo.md(f"Plotting **{len(plot_df):,} valid toy limits**.")

    mo.vstack([data_status])
    return (plot_df,)


@app.cell
def _(metric_input, mo, np, pd, plot_df, plt):
    if plot_df.empty:
        comparison_view = mo.md("*The configuration comparison plot is unavailable.*")
        comparison_fig = None
        summary_table_view = mo.md("*No summary table available.*")
    else:
        _metric = metric_input.value
        _group_columns = ["co_cut", "ndbd_cutoff", "co_shift"]
        _groups = list(plot_df.groupby(_group_columns, dropna=False, sort=False))
        _groups.sort(
            key=lambda _item: (
                _item[0][0],
                _item[0][1],
                float(_item[0][2]),
            )
        )
        _values = [_group[_metric].to_numpy(dtype=float) for _, _group in _groups]
        _labels = [
            f"{_co_cut}\n{_cutoff}\nΔ={float(_shift):g}"
            for (_co_cut, _cutoff, _shift), _ in _groups
        ]
        _cutoffs = list(dict.fromkeys(_key[1] for _key, _ in _groups))
        _palette = plt.get_cmap("tab10")
        _colors = {_cutoff: _palette(_index % 10) for _index, _cutoff in enumerate(_cutoffs)}
        _width = max(10.0, min(22.0, 0.62 * len(_groups) + 4))
        comparison_fig, _ax = plt.subplots(figsize=(_width, 6.0))
        _boxes = _ax.boxplot(
            _values,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": "#222222", "linewidth": 1.8},
            whiskerprops={"color": "#555555"},
            capprops={"color": "#555555"},
        )
        for _box, (_key, _) in zip(_boxes["boxes"], _groups):
            _box.set_facecolor(_colors[_key[1]])
            _box.set_alpha(0.78)
            _box.set_edgecolor("#444444")

        _handles = [
            plt.Rectangle(
                (0, 0), 1, 1, facecolor=_colors[_cutoff], edgecolor="#444444", label=_cutoff
            )
            for _cutoff in _cutoffs
        ]
        _ax.legend(handles=_handles, title="Signal cutoff", loc="best")
        _ax.set_xticks(np.arange(1, len(_labels) + 1))
        _ax.set_xticklabels(_labels, rotation=45, ha="right")
        _ax.set_ylabel("90% upper limit on signal (counts)")
        _ax.set_xlabel("Co-60 cut / signal cutoff / Co-60 shift")
        _ax.set_title("Background-only toy sensitivity by fit configuration")
        _ax.grid(axis="y", alpha=0.25)
        comparison_fig.tight_layout()
        comparison_view = mo.as_html(comparison_fig)

        _summary = (
            plot_df.groupby(_group_columns, dropna=False)[_metric]
            .agg(
                n_toys="count",
                median="median",
                p16=lambda _values: _values.quantile(0.16),
                p84=lambda _values: _values.quantile(0.84),
                p025=lambda _values: _values.quantile(0.025),
                p975=lambda _values: _values.quantile(0.975),
            )
            .reset_index()
            .rename(
                columns={
                    "co_cut": "Co-60 cut",
                    "ndbd_cutoff": "Signal cutoff",
                    "co_shift": "Co-60 shift",
                    "n_toys": "Toys",
                    "median": "Median",
                    "p16": "16%",
                    "p84": "84%",
                    "p025": "2.5%",
                    "p975": "97.5%",
                }
            )
        )
        _summary["Co-60 shift"] = _summary["Co-60 shift"].map(lambda _value: f"{_value:g}")
        summary_table_view = mo.ui.table(
            _summary.round({"Median": 2, "16%": 2, "84%": 2, "2.5%": 2, "97.5%": 2}),
            selection=None,
        )

    mo.vstack(
        [
            mo.md("## Toy-limit distributions"),
            mo.md(
                "Boxes show the interquartile range and median; whiskers show the "
                "Matplotlib 1.5×IQR range. Points beyond the whiskers are hidden. "
                "Color distinguishes signal-cutoff choices."
            ),
            comparison_view,
            mo.md("### Configuration summary"),
            summary_table_view,
        ]
    )
    return (comparison_fig,)


@app.cell
def _(metric_input, mo, np, plot_df, plt):
    if plot_df.empty:
        scan_view = mo.md("*The shift scan is unavailable.*")
        scan_fig = None
    else:
        _metric = metric_input.value
        _group_columns = ["co_cut", "ndbd_cutoff", "co_shift"]
        _summary = (
            plot_df.groupby(_group_columns, dropna=False)[_metric]
            .agg(
                median="median",
                p16=lambda _values: _values.quantile(0.16),
                p84=lambda _values: _values.quantile(0.84),
                p025=lambda _values: _values.quantile(0.025),
                p975=lambda _values: _values.quantile(0.975),
            )
            .reset_index()
            .sort_values("co_shift")
        )
        _series = list(_summary.groupby(["co_cut", "ndbd_cutoff"], sort=True))
        _palette = plt.get_cmap("tab10")
        scan_fig, _ax = plt.subplots(figsize=(9.0, 5.5))
        for _index, ((_co_cut, _cutoff), _group) in enumerate(_series):
            _color = _palette(_index % 10)
            _x = _group["co_shift"].to_numpy(dtype=float)
            _ax.fill_between(
                _x,
                _group["p025"].to_numpy(dtype=float),
                _group["p975"].to_numpy(dtype=float),
                color=_color,
                alpha=0.10,
            )
            _ax.fill_between(
                _x,
                _group["p16"].to_numpy(dtype=float),
                _group["p84"].to_numpy(dtype=float),
                color=_color,
                alpha=0.22,
            )
            _ax.plot(
                _x,
                _group["median"].to_numpy(dtype=float),
                marker="o",
                color=_color,
                linewidth=1.8,
                label=f"{_co_cut} / {_cutoff}",
            )

        _ax.set_xlabel("Co-60 energy shift")
        _ax.set_ylabel("90% upper limit on signal (counts)")
        _ax.set_title("Expected sensitivity versus Co-60 energy shift")
        _ax.grid(alpha=0.25)
        _ax.legend(title="Co-60 cut / signal cutoff", fontsize=8)
        scan_fig.tight_layout()
        scan_view = mo.vstack(
            [
                mo.md("## Sensitivity versus Co-60 shift"),
                mo.md(
                    "Lines show the median toy upper limit. Darker and lighter bands "
                    "show the central 68% and 95% of toy limits, respectively."
                ),
                mo.as_html(scan_fig),
            ]
        )

    scan_view
    return (scan_fig,)


@app.cell
def _(mo):
    save_figures = mo.ui.checkbox(
        value=False,
        label="Save plots to a directory (explicit; existing files are not overwritten)",
    )
    output_dir_input = mo.ui.text(
        value="",
        label="Output directory",
        full_width=True,
    )
    mo.vstack([mo.md("## Optional figure export"), save_figures, output_dir_input])
    return output_dir_input, save_figures


@app.cell
def _(Path, comparison_fig, mo, output_dir_input, save_figures, scan_fig):
    if not save_figures.value:
        export_status = mo.md("*Figure export is off.*")
    elif not output_dir_input.value.strip():
        export_status = mo.callout(
            mo.md("Enter an output directory to save the figures."),
            kind="warn",
        )
    elif comparison_fig is None or scan_fig is None:
        export_status = mo.callout(
            mo.md("Load valid results before exporting figures."),
            kind="warn",
        )
    else:
        _output_dir = Path(output_dir_input.value).expanduser()
        _comparison_path = _output_dir / "04-sens_comparison.png"
        _scan_path = _output_dir / "04-sens_shift_scan.png"
        _existing = [str(_path) for _path in (_comparison_path, _scan_path) if _path.exists()]
        if _existing:
            export_status = mo.callout(
                mo.md(
                    "Not saved because these files already exist: "
                    + ", ".join(f"`{_path}`" for _path in _existing)
                ),
                kind="warn",
            )
        else:
            _output_dir.mkdir(parents=True, exist_ok=True)
            comparison_fig.savefig(_comparison_path, dpi=200, bbox_inches="tight")
            scan_fig.savefig(_scan_path, dpi=200, bbox_inches="tight")
            export_status = mo.callout(
                mo.md(f"Saved figures to `{_output_dir}`."),
                kind="success",
            )

    export_status
    return


if __name__ == "__main__":
    app.run()

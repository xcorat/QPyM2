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
    from matplotlib.colors import LogNorm

    from qpym2.cfg.load import load
    from qpym2.io import bkg_model, staging
    from qpym2.models.m2 import make_bkgcomps_table
    from qpym2.utils import hists as hist_tools
    from qpym2.utils.hist_model import get_hm_cuts

    return (
        LogNorm,
        Path,
        bkg_model,
        get_hm_cuts,
        hist_tools,
        load,
        make_bkgcomps_table,
        mo,
        np,
        pd,
        plt,
        staging,
    )


@app.cell
def _(Path, load, mo):
    working_dir = Path("/data/cuore/Analysis/M2v6")
    cfg = load(
        environment="local",
        staging="default",
        analysis="base",
        model_key="tech_note_200",
        config_dir=working_dir / "config",
    )
    hm = cfg.model.h2uv
    staging_dir = cfg.stage.dir
    jags_path = cfg.paths.require("jags")
    signal_path = staging_dir / cfg.stage.files.ndbd

    mo.vstack(
        [
            mo.md(
                """
                # Fit-model figures — `tech_note_200`

                Component yields, expected $u$/$v$ spectra, rotated $u$-$v$ maps,
                and the `k5b` smoothing kernel used in the fit model.
                """
            ),
            mo.md(
                f"**Staging:** `{staging_dir}`  \n"
                f"**Model:** `{cfg.model.key}` (threshold {cfg.model.threshold:g} keV; "
                f"bin size {cfg.model.bin_size:g} keV)"
            ),
        ]
    )
    return cfg, hm, jags_path, signal_path, staging_dir


@app.cell
def _(
    bkg_model,
    cfg,
    get_hm_cuts,
    hist_tools,
    hm,
    jags_path,
    make_bkgcomps_table,
    mo,
    np,
    signal_path,
    staging,
    staging_dir,
):
    mc_table, _ = bkg_model.read_jagsh5(str(jags_path))
    _missing = [
        str(staging_dir / str(row["fname"]))
        for _, row in mc_table.iterrows()
        if not (staging_dir / str(row["fname"])).is_file()
    ]
    if _missing:
        raise FileNotFoundError(f"Missing staged MC files: {_missing[:3]}")
    if not signal_path.is_file():
        raise FileNotFoundError(f"Staged signal file not found: {signal_path}")

    _definitions = [("u", "u0"), ("v", "v0")]
    _filters = [get_hm_cuts(hm, inpars=("u", "v"))]
    source_histograms = []
    for _, _row in mc_table.iterrows():
        _result = staging.read_hist(
            str(staging_dir / str(_row["fname"])),
            hm,
            treename=cfg.stage.tree,
            defs=_definitions,
            filters=_filters,
            rtype="numpy",
        )
        source_histograms.append(np.asarray(_result[0], dtype=float))

    mctable = mc_table.copy()
    mctable["mchist"] = source_histograms
    background_components = make_bkgcomps_table(
        cfg.model.component_dicts(), mctable, smooth=hm.smooth
    )

    _signal_result = staging.read_hist(
        str(signal_path),
        hm,
        treename=cfg.stage.tree,
        defs=_definitions,
        filters=_filters,
        rtype="numpy",
    )
    signal_hist = np.asarray(_signal_result[0], dtype=float)
    if hm.smooth:
        signal_hist = hist_tools.smooth_nph2(signal_hist, smooth=hm.smooth)
    signal_pdf = signal_hist / signal_hist.sum()

    u_edges = np.asarray(_signal_result[1], dtype=float)
    v_edges = np.asarray(_signal_result[2], dtype=float)
    component_hists = {
        str(name): row["pdf_hist"] * float(row["integral"])
        for name, row in background_components.iterrows()
    }
    bm_hist = sum(
        component_hists.values(),
        start=np.zeros_like(next(iter(component_hists.values()))),
    )
    mo.md(
        f"Loaded {len(mc_table)} staged background sources and "
        f"{len(background_components)} merged components."
    )
    return (
        background_components,
        bm_hist,
        component_hists,
        mc_table,
        signal_pdf,
        source_histograms,
        u_edges,
        v_edges,
    )


@app.cell
def _(background_components, cfg, mc_table, mo, np, pd, source_histograms):
    _source_expected = pd.Series(
        [
            float(row["mode"]) * float(np.sum(hist))
            for (_, row), hist in zip(mc_table.iterrows(), source_histograms)
        ],
        index=mc_table.index.astype(str),
    )
    _source_names = _source_expected.index.to_series()
    _total_expected = float(background_components["integral"].sum())
    _rows = []
    for _component in cfg.model.component_dicts():
        if "filter_regex" in _component:
            _mask = _source_names.str.contains(_component["filter_regex"], regex=True)
        else:
            _mask = ~_source_names.str.contains(_component["filter_regex_inverse"], regex=True)
        _leading = _source_expected[_mask].sort_values(ascending=False).head(3)
        _name = _component["name"]
        _rows.append(
            {
                "Component": {
                    "co60": "Co-60",
                    "u238": "U-238",
                    "th232": "Th-232",
                    "others": "Other",
                }.get(_name, _name),
                "Sources": int(_mask.sum()),
                "Expected events": float(background_components.loc[_name, "integral"]),
                "% total": 100
                * float(background_components.loc[_name, "integral"])
                / _total_expected,
                "Leading sources": "; ".join(
                    f"{_source} ({_events:.0f})" for _source, _events in _leading.items()
                ),
            }
        )

    component_summary = pd.DataFrame(_rows)
    component_table_view = mo.vstack(
        [
            mo.md("## Merged component yields"),
            mo.md(
                "Expected source yields use the JAGS posterior mode and the "
                "selected histogram; grouped yields are taken from the smoothed templates."
            ),
            mo.ui.table(
                component_summary.round({"Expected events": 0, "% total": 1}), selection=None
            ),
        ]
    )
    component_table_view
    return (component_summary,)


@app.cell
def _(component_hists, mo, np, plt, signal_pdf, u_edges, v_edges):
    plt.style.use("bmh")
    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "text.usetex": False})
    _colors = {
        "others": "#348fc0",
        "th232": "#b0002f",
        "u238": "#8068a8",
        "co60": "#4b7f1c",
    }
    _stack_order = ["others", "th232", "u238", "co60"]
    _s2 = np.sqrt(2.0)
    _u_centers = (u_edges[:-1] + u_edges[1:]) / 2
    _v_centers = (v_edges[:-1] + v_edges[1:]) / 2
    _u_widths = np.diff(u_edges)
    _v_widths = np.diff(v_edges)
    _exposure = 1038.4
    _u_components = {name: component_hists[name].sum(axis=1) / _exposure for name in _stack_order}
    _v_components = {name: component_hists[name].sum(axis=0) / _exposure for name in _stack_order}
    _u_signal = signal_pdf.sum(axis=1)
    _v_signal = signal_pdf.sum(axis=0)

    _fig_u, (_ax_u_bm, _ax_u_signal) = plt.subplots(1, 2, figsize=(18, 6))
    _bottom = np.zeros_like(_u_centers)
    for _name in _stack_order:
        _ax_u_bm.bar(
            _u_centers,
            _u_components[_name],
            width=_u_widths,
            bottom=_bottom,
            color=_colors[_name],
            label=_name,
        )
        _bottom += _u_components[_name]
    _roi_min, _roi_max = np.asarray([2520.0, 2570.0]) / _s2
    _roi_mask = (u_edges[:-1] < _roi_max) & (u_edges[1:] > _roi_min)
    if not _roi_mask.any():
        raise ValueError("The u histogram has no bins overlapping the M2 ROI.")
    _m2_rate = (
        sum(component_hists.values()).sum(axis=1)[_roi_mask].sum() / _roi_mask.sum() / _exposure
    )
    _ax_u_bm.axvspan(_roi_min, _roi_max, color="tab:red", alpha=0.15, label="M2 ROI")
    _ax_u_bm.axhline(1.42e-2, color="black", linestyle="--", label="M1 background")
    _ax_u_bm.axhline(_m2_rate, color="red", linestyle="-.", label=f"M2 = {_m2_rate:.2e} ckky")
    _ax_u_bm.set_yscale("log")
    _ax_u_bm.set_xlabel(r"u = $E_{\mathrm{sum}}/\sqrt{2}$ [keV/$\sqrt{2}$]")
    _ax_u_bm.set_ylabel("Counts / (bin kg y)")
    _ax_u_bm.set_title("BM expectation by components")
    _ax_u_bm.legend(loc="upper left")
    _ax_u_signal.bar(
        _u_centers,
        _u_signal,
        width=_u_widths,
        color=_colors["others"],
        label=r"$0\nu\beta\beta$",
    )
    for _cutoff in (1740.0, 1775.0):
        _ax_u_signal.axvline(
            _cutoff, color="red", linestyle="--", label=f"u cutoff {_cutoff:g} keV"
        )
    _ax_u_signal.set_yscale("log")
    _ax_u_signal.set_xlabel(r"u = $E_{\mathrm{sum}}/\sqrt{2}$ [keV/$\sqrt{2}$]")
    _ax_u_signal.set_ylabel("Arbitrary counts")
    _ax_u_signal.set_title(r"Expected $0\nu\beta\beta$ spectrum")
    _ax_u_signal.legend()
    for _ax in (_ax_u_bm, _ax_u_signal):
        _ax.set_xlim(u_edges[0], u_edges[-1])
        _ax.secondary_xaxis(
            "top", functions=(lambda u: u * _s2, lambda energy: energy / _s2)
        ).set_xlabel(r"$E_{\mathrm{sum}}$ [keV]")
    _fig_u.tight_layout()

    _fig_v, (_ax_v_bm, _ax_v_signal) = plt.subplots(1, 2, figsize=(18, 6))
    _bottom = np.zeros_like(_v_centers)
    for _name in _stack_order:
        _ax_v_bm.bar(
            _v_centers,
            _v_components[_name],
            width=_v_widths,
            bottom=_bottom,
            color=_colors[_name],
            label=_name,
        )
        _bottom += _v_components[_name]
    _ax_v_bm.axvline(150, color="black", linestyle="--", label=r"$v=150$ cut")
    _ax_v_bm.set_yscale("log")
    _ax_v_bm.set_xlabel(r"v [keV/$\sqrt{2}$]")
    _ax_v_bm.set_ylabel("Counts / (bin kg y)")
    _ax_v_bm.set_title("BM expectation by components")
    _ax_v_bm.legend(loc="lower right")
    _ax_v_signal.bar(
        _v_centers,
        _v_signal,
        width=_v_widths,
        color=_colors["others"],
        label=r"$0\nu\beta\beta$",
    )
    _ax_v_signal.axvline(150, color="black", linestyle="--", label=r"$v=150$ cut")
    _ax_v_signal.set_yscale("log")
    _ax_v_signal.set_xlabel(r"v [keV/$\sqrt{2}$]")
    _ax_v_signal.set_ylabel("Arbitrary counts")
    _ax_v_signal.set_title(r"Expected $0\nu\beta\beta$ spectrum")
    _ax_v_signal.legend()
    for _ax in (_ax_v_bm, _ax_v_signal):
        _ax.set_xlim(v_edges[0], v_edges[-1])
        _ax.secondary_xaxis(
            "top", functions=(lambda v: v * _s2, lambda difference: difference / _s2)
        ).set_xlabel(r"$\Delta E = v\sqrt{2}$ [keV]")
    _fig_v.tight_layout()

    projections_view = mo.vstack(
        [
            mo.md("## Expected spectra"),
            mo.md(
                "The component colors, stacked order, axis labels, and cut markers follow the reference figures."
            ),
            mo.as_html(_fig_u),
            mo.as_html(_fig_v),
        ]
    )
    plt.close(_fig_u)
    plt.close(_fig_v)
    projections_view
    return


@app.cell
def _(LogNorm, bm_hist, mo, np, pd, plt, signal_pdf, u_edges, v_edges):
    _fig, _axes = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
    for _ax, _hist, _title, _label in (
        (_axes[0], bm_hist, "BM expectation", "Expected counts"),
        (_axes[1], signal_pdf, r"$0\nu$ expectation", "PDF [1/bin]"),
    ):
        _positive = _hist[_hist > 0]
        _mesh = _ax.pcolormesh(
            u_edges,
            v_edges,
            np.ma.masked_less_equal(_hist.T, 0),
            cmap="viridis",
            norm=LogNorm(vmin=float(_positive.min()), vmax=float(_positive.max())),
            shading="auto",
        )
        _ax.set_xlabel(r"u [keV/$\sqrt{2}$]")
        _ax.set_ylabel(r"v [keV/$\sqrt{2}$]")
        _ax.set_title(_title)
        _fig.colorbar(_mesh, ax=_ax, label=_label)

    _kernel = pd.DataFrame(
        [
            [0, 1, 2, 1, 0],
            [1, 2, 4, 2, 1],
            [2, 4, 8, 4, 2],
            [1, 2, 4, 2, 1],
            [0, 1, 2, 1, 0],
        ],
        index=["−2", "−1", "0", "+1", "+2"],
        columns=["−2", "−1", "0", "+1", "+2"],
    )
    rotated_view = mo.vstack(
        [
            mo.md("## Rotated spectra and `k5b` smoothing kernel"),
            mo.as_html(_fig),
            mo.ui.table(_kernel, selection=None),
        ]
    )
    plt.close(_fig)
    rotated_view
    return


if __name__ == "__main__":
    app.run()

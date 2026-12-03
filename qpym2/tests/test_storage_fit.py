"""
Pure unit tests for QPyM2 storage fit routines (qpym2/storage/fits.py).

Does not require external NERSC datasets or PyROOT.
"""

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from qpym2.cfg import Layout, Model, Point, Run, StagedFiles, Staging
from qpym2.storage.backend import fit_exists, read_fit, read_fit_edges, write_fit
from qpym2.storage.fits import (
    assemble_fit_components,
    build_fit_hash,
    execute_storage_fit,
    is_fit_cache_valid,
    resolve_fit_template_uuids,
    setup_storage_fit,
)
from qpym2.storage.paths import get_data_path, observed_data_key


@pytest.fixture
def storage_ctx(tmp_path):
    """Minimal typed config objects fixture."""
    data_root = tmp_path / "data"
    data_root.mkdir()

    paths = Layout(
        data_root=data_root,
        cuore_data_root=data_root,
        staging=data_root / "staging",
        fit=data_root / "fits",
        fit_data=data_root / "fit_data",
        plots=data_root / "plots",
        bm_dir=data_root / "BM_1ton",
        bkg_mc=data_root / "MC" / "ares",
        ndbd_mc=data_root / "MC" / "ares" / "0vbb",
        artifacts=data_root / "artifacts",
        syst=data_root / "syst",
        toys=data_root / "toys",
        jags=data_root / "jags_bkg.h5",
        corrmat=data_root / "corrmat.csv",
    )
    stage = Staging(
        version="v1",
        tree="uvtree",
        dir=paths.staging,
        files=StagedFiles(),
    )
    model = Model(
        key="tech_note_200",
        name="hmu_tech_note",
        roi=(2400.0, 2570.0),
        threshold=200.0,
        bin_size=2.5,
        coord="h2uv",
        smooth=(1.2, 1.2),
        prior_width="5sig",
        mkchain_samples=100,
        components=(
            {"name": "co60", "filter_regex": "60Co"},
            {"name": "u238", "filter_regex": "238U|210Pb"},
            {"name": "th232", "filter_regex": "232Th|208Pb"},
            {"name": "others", "filter_regex_inverse": "60Co|238U|210Pb|232Th|208Pb"},
        ),
        co_cuts={"gamma10_v150": "v>150"},
        ndbd_cutoffs={"u1740": "u>1740"},
    )
    run = Run(chains=8, draws=20000, tune=1000, target_accept=0.9)
    return {"paths": paths, "stage": stage, "model": model, "run": run}


def test_parameter_set_uuid_referencing(storage_ctx):
    """Test parameter-set UUID resolution and linkage to components."""
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]

    tpl_uuids_0, base_0, co_0, ndbd_0 = resolve_fit_template_uuids(
        stage,
        model,
        Point(co_cut="gamma10_v150", co_shift=0.0),
    )
    assert co_0 == base_0 == ndbd_0
    assert tpl_uuids_0["co60"] == base_0
    assert tpl_uuids_0["u238"] == base_0
    assert tpl_uuids_0["ndbd"] == base_0

    tpl_uuids_8, base_8, co_8, ndbd_8 = resolve_fit_template_uuids(
        stage,
        model,
        Point(co_cut="gamma10_v150", co_shift=0.8),
    )
    assert base_8 == base_0
    assert ndbd_8 == ndbd_0
    assert co_8 != base_8
    assert tpl_uuids_8["co60"] == co_8
    assert tpl_uuids_8["u238"] == base_8
    assert tpl_uuids_8["ndbd"] == ndbd_8


def test_ndbd_cutoff_only_changes_signal_template_uuid(storage_ctx):
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]
    without_cutoff = resolve_fit_template_uuids(
        stage, model, Point(co_cut="gamma10_v150", co_shift=0.8)
    )
    with_cutoff = resolve_fit_template_uuids(
        stage,
        model,
        Point(co_cut="gamma10_v150", ndbd_cutoff="u1740", co_shift=0.8),
    )

    no_cut_templates, no_cut_base, no_cut_co, no_cut_signal = without_cutoff
    cut_templates, cut_base, cut_co, cut_signal = with_cutoff
    assert cut_base == no_cut_base
    assert cut_co == no_cut_co
    assert cut_signal != no_cut_signal
    assert cut_templates["u238"] == no_cut_templates["u238"]
    assert cut_templates["co60"] == no_cut_templates["co60"]
    assert cut_templates["ndbd"] == cut_signal


def test_build_fit_hash_determinism():
    """Test output UUID determinism and dependency invalidation."""
    templates = {
        "co60": "uuid_co_a1",
        "u238": "uuid_base_b2",
        "th232": "uuid_base_b2",
        "others": "uuid_base_b2",
        "ndbd": "uuid_base_b2",
    }
    mcmc = {"chains": 8, "draws": 20000, "tune": 1000}
    priors = {"prior_width": "5sig", "sigma_scale": 5.0}
    smoothing = {"enabled": True, "method": "smooth_nph2"}

    p1, uuid1 = build_fit_hash("m2", "data", templates, smoothing, priors, None, mcmc)
    p2, uuid2 = build_fit_hash("m2", "data", templates, smoothing, priors, None, mcmc)
    assert uuid1 == uuid2
    assert len(uuid1) == 12

    mcmc_mod = {"chains": 4, "draws": 40000, "tune": 2000}
    _, uuid_mod_draws = build_fit_hash("m2", "data", templates, smoothing, priors, None, mcmc_mod)
    assert uuid_mod_draws == uuid1

    templates_shifted = dict(templates, co60="uuid_co_different")
    _, uuid_shifted = build_fit_hash("m2", "data", templates_shifted, smoothing, priors, None, mcmc)
    assert uuid_shifted != uuid1

    priors_mod = {"prior_width": "syst", "sigma_scale": 1.0}
    _, uuid_mod_priors = build_fit_hash("m2", "data", templates, smoothing, priors_mod, None, mcmc)
    assert uuid_mod_priors != uuid1


def test_fit_template_assembly_mock(tmp_path):
    """Test assembling mock source templates into likelihood components."""
    jags_table = pd.DataFrame(
        {
            "mode": [100.0, 50.0, 30.0],
            "mean": [100.0, 50.0, 30.0],
            "std": [10.0, 5.0, 3.0],
            "fname": ["60Co.root", "238U.root", "232Th.root"],
        },
        index=["60Co", "238U", "232Th"],
    )

    def mock_read_jagsh5(fpath):
        return jags_table, pd.DataFrame()

    edges = [np.linspace(0, 10, 11), np.linspace(0, 10, 11)]
    hist_sample = np.ones((10, 10), dtype=float)

    def mock_read_template(path):
        return hist_sample.copy(), edges, {"meta": "mock"}

    comp_cfg = [
        {"name": "co60", "filter_regex": "60Co"},
        {"name": "u238", "filter_regex": "238U"},
        {"name": "th232", "filter_regex": "232Th"},
    ]

    class MockHM:
        smooth = None

    input_dir = tmp_path / "mock_input"
    input_dir.mkdir()
    for s in ["60Co", "238U", "232Th", "ndbd"]:
        (input_dir / f"{s}_uuid.h5").touch()

    mctable, sig_df, edges_out, comps_df = assemble_fit_components(
        input_dir=input_dir,
        jags_fpath="dummy.h5",
        comp_cfg=comp_cfg,
        hm=MockHM(),
        uuid_base="uuid",
        uuid_co="uuid",
        uuid_ndbd="uuid",
        read_jagsh5_fn=mock_read_jagsh5,
        read_template_fn=mock_read_template,
    )

    assert "mchist" in mctable.columns
    assert len(mctable) == 3
    assert len(sig_df) == 1
    assert "ndbd" in sig_df.index
    assert "pdf_hist" in comps_df.columns
    assert "integral" in comps_df.columns
    assert set(comps_df.index) == {"co60", "u238", "th232", "ndbd"}


def test_fit_write_and_read_roundtrip(tmp_path):
    """Test writing and reading fit outputs with and without trace."""
    out_dir = tmp_path / "output"
    prefix = out_dir / "fit_test123456"

    comps_df = pd.DataFrame(
        {"integral": [120.0, 45.0], "prior": [None, None]},
        index=["co60", "ndbd"],
    )
    data_events = np.array([2450.5, 2520.1, 2530.0])
    metadata = {"model_name": "m2", "output_uuid": "test123456"}

    h5_p, nc_p = write_fit(
        prefix,
        table=comps_df,
        trace=None,
        data=data_events,
        metadata=metadata,
        save_trace=False,
    )
    assert h5_p.exists()
    assert nc_p is None
    assert fit_exists(prefix)
    assert not fit_exists(prefix, check_trace=True)

    table_read, trace_read, data_read, meta_read = read_fit(prefix)
    assert set(table_read.index) == {"co60", "ndbd"}
    assert np.allclose(table_read["integral"].values, [120.0, 45.0])
    assert len(data_read) == 3
    assert meta_read["output_uuid"] == "test123456"


def test_setup_storage_fit_suffix_and_cache_quality(storage_ctx):
    """Test suffix support and quality-aware caching in setup_storage_fit."""
    paths = storage_ctx["paths"]
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]
    run = storage_ctx["run"]

    res_nosuffix = setup_storage_fit(paths, stage, model, Point(), run, dry_run=True)
    res_suffix = setup_storage_fit(paths, stage, model, Point(suffix="d40k"), run, dry_run=True)

    assert res_nosuffix["output_uuid"] == res_suffix["output_uuid"]
    assert str(res_suffix["fit_prefix"]).endswith(f"fit_{res_suffix['output_uuid']}_d40k")
    assert str(res_nosuffix["fit_prefix"]).endswith(f"fit_{res_nosuffix['output_uuid']}")
    assert res_suffix["fit_params"]["suffix"] == "d40k"

    out_dir = res_nosuffix["output_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = res_nosuffix["fit_prefix"]

    comps_df = pd.DataFrame({"integral": [10.0]}, index=["ndbd"])
    meta = {
        "output_uuid": res_nosuffix["output_uuid"],
        "mcmc": {"draws": 1000, "chains": 4},
    }
    write_fit(prefix, table=comps_df, metadata=meta)

    check_high = setup_storage_fit(
        paths, stage, model, Point(), run.with_overrides(draws=2000, chains=4), dry_run=True
    )
    assert check_high["is_cached"] is False

    check_low = setup_storage_fit(
        paths, stage, model, Point(), run.with_overrides(draws=500, chains=4), dry_run=True
    )
    assert check_low["is_cached"] is True


def test_output_uuid_stability():
    """Pin known output UUID so refactors preserve existing on-disk fit caches."""
    _, out_uuid = build_fit_hash(
        model_name="m2",
        data_source="data",
        template_uuids={
            "co60": "f0944aa568d4",
            "u238": "c36054f6c988",
            "th232": "c36054f6c988",
            "others": "c36054f6c988",
            "ndbd": "c36054f6c988",
        },
        smoothing={"enabled": True, "method": "smooth_nph2", "smooth": [1, "k5b"]},
        priors={
            "prior_width": "5sig",
            "sigma_scale": 5.0,
            "use_sample_std": False,
            "mkchain_samples": 100,
        },
        roi_settings={"skip_roi": None},
        mcmc={"chains": 8, "draws": 20000, "tune": 1000, "target_accept": 0.9},
    )
    assert out_uuid == "32bdad9713cf"


def test_setup_storage_fit_invalid_prior_width(storage_ctx):
    with pytest.raises(ValueError, match="Unsupported prior_width"):
        setup_storage_fit(
            storage_ctx["paths"],
            storage_ctx["stage"],
            storage_ctx["model"],
            Point(),
            storage_ctx["run"],
            prior_width="3sig",
            dry_run=True,
        )


def test_setup_storage_fit_corrupt_cache_ignored(storage_ctx):
    res = setup_storage_fit(
        storage_ctx["paths"],
        storage_ctx["stage"],
        storage_ctx["model"],
        Point(),
        storage_ctx["run"],
        dry_run=True,
    )
    res["h5_path"].parent.mkdir(parents=True, exist_ok=True)
    res["h5_path"].write_bytes(b"not an hdf5 file")

    check = setup_storage_fit(
        storage_ctx["paths"],
        storage_ctx["stage"],
        storage_ctx["model"],
        Point(),
        storage_ctx["run"],
        dry_run=True,
    )
    assert check["is_cached"] is False


def _prepare_mock_fit_inputs(storage_ctx):
    paths = storage_ctx["paths"]
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]
    run = storage_ctx["run"]
    point = Point()

    preview = setup_storage_fit(paths, stage, model, point, run, dry_run=True)
    input_dir = preview["input_dir"]
    input_dir.mkdir(parents=True, exist_ok=True)
    data_cuts = point.resolve_cuts(model)
    data_cuts.pop("ndbd_cutoff", None)
    data_key = observed_data_key(stage.version, data_cuts)
    get_data_path(input_dir, data_key=data_key).touch()

    _, uuid_base, _, uuid_ndbd = resolve_fit_template_uuids(stage, model, point)
    for src in ("60Co", "238U", "232Th"):
        (input_dir / f"{src}_{uuid_base}.h5").touch()
    (input_dir / f"ndbd_{uuid_ndbd}.h5").touch()

    jags_table = pd.DataFrame(
        {
            "mode": [100.0, 50.0, 30.0],
            "mean": [100.0, 50.0, 30.0],
            "std": [10.0, 5.0, 3.0],
            "fname": ["60Co.root", "238U.root", "232Th.root"],
        },
        index=["60Co", "238U", "232Th"],
    )
    edges = [np.linspace(0, 10, 11), np.linspace(0, 10, 11)]
    hist = np.ones((10, 10), dtype=float)
    chain = pd.DataFrame({"60Co": [100.0, 101.0], "238U": [50.0, 51.0], "232Th": [30.0, 31.0]})

    return {
        "read_jagsh5_fn": lambda _fp: (jags_table, pd.DataFrame()),
        "read_template_fn": lambda _p: (hist.copy(), edges, {}),
        "read_data_fn": lambda _p: (np.array([[1.0, 2.0]]), edges, {}),
        "read_chain_fn": lambda _fp: chain,
    }


def test_setup_storage_fit_missing_corrmat_raises(storage_ctx):
    paths = replace(storage_ctx["paths"], corrmat=None)
    readers = _prepare_mock_fit_inputs(storage_ctx)

    with pytest.raises(ValueError, match="bkg_syst_corrmat"):
        setup_storage_fit(
            paths,
            storage_ctx["stage"],
            storage_ctx["model"],
            Point(),
            storage_ctx["run"],
            prior_width="syst",
            mkchain_samples=2,
            **readers,
        )


def test_setup_storage_fit_forwards_model_name_and_no_double_assemble(storage_ctx, monkeypatch):
    from qpym2.storage import fits as storage_fits

    readers = _prepare_mock_fit_inputs(storage_ctx)
    assemble_calls = []
    setup_fit_calls = []

    monkeypatch.setattr(
        storage_fits,
        "assemble_fit_components",
        lambda *args, **kwargs: assemble_calls.append(1),
    )

    def mock_setup_fit(**kwargs):
        setup_fit_calls.append(kwargs)
        return "mock_model", pd.DataFrame({"integral": [1.0]}, index=["ndbd"])

    monkeypatch.setattr("qpym2.fit.fit.setup_fit", mock_setup_fit)

    res = storage_fits.setup_storage_fit(
        storage_ctx["paths"],
        storage_ctx["stage"],
        storage_ctx["model"],
        Point(),
        storage_ctx["run"],
        model_name="m2_binned",
        mkchain_samples=2,
        **readers,
    )

    assert assemble_calls == []
    assert len(setup_fit_calls) == 1
    assert setup_fit_calls[0]["model_name"] == "m2_binned"
    assert setup_fit_calls[0]["smooth"] == storage_ctx["model"].h2uv.smooth
    assert res["pymc_model"] == "mock_model"


def test_fit_edges_roundtrip_and_missing(tmp_path):
    """Test persisting and reading hist_edges alongside components and metadata."""
    comps_df = pd.DataFrame({"integral": [10.0, 2.0]}, index=["co60", "ndbd"])
    edges = [np.array([1.0, 2.0, 3.0]), np.array([10.0, 20.0])]

    legacy_prefix = tmp_path / "fit_legacy"
    write_fit(legacy_prefix, table=comps_df, metadata={"output_uuid": "legacy"})
    assert read_fit_edges(legacy_prefix) is None

    edges_prefix = tmp_path / "fit_with_edges"
    write_fit(edges_prefix, table=comps_df, edges=edges, metadata={"output_uuid": "edges"})
    loaded = read_fit_edges(edges_prefix)
    assert loaded is not None
    assert len(loaded) == 2
    np.testing.assert_array_equal(loaded[0], edges[0])
    np.testing.assert_array_equal(loaded[1], edges[1])

    table_read, _, _, meta_read = read_fit(edges_prefix)
    pd.testing.assert_frame_equal(table_read, comps_df)
    assert meta_read["output_uuid"] == "edges"


def test_is_fit_cache_valid_and_setup_trace_requirement(storage_ctx):
    """Cache validation enforces both MCMC effort and required trace presence."""
    paths = storage_ctx["paths"]
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]
    run = storage_ctx["run"]

    preview = setup_storage_fit(
        paths, stage, model, Point(), run.with_overrides(save_trace=True), dry_run=True
    )
    prefix = preview["fit_prefix"]
    comps_df = pd.DataFrame({"integral": [10.0]}, index=["ndbd"])
    write_fit(
        prefix,
        table=comps_df,
        metadata={"output_uuid": preview["output_uuid"], "mcmc": {"draws": 20000, "chains": 8}},
    )

    assert is_fit_cache_valid(prefix, draws=20000, chains=8, require_trace=False) is True
    assert is_fit_cache_valid(prefix, draws=20000, chains=8, require_trace=True) is False
    assert (
        setup_storage_fit(
            paths, stage, model, Point(), run.with_overrides(save_trace=True), dry_run=True
        )["is_cached"]
        is False
    )

    import arviz as az

    trace = az.from_dict(posterior={"ndbd": [[1.0, 2.0]]})
    write_fit(
        prefix,
        table=comps_df,
        trace=trace,
        metadata={"output_uuid": preview["output_uuid"], "mcmc": {"draws": 20000, "chains": 8}},
        save_trace=True,
        overwrite=True,
    )
    assert is_fit_cache_valid(prefix, draws=20000, chains=8, require_trace=True) is True
    assert (
        setup_storage_fit(
            paths, stage, model, Point(), run.with_overrides(save_trace=True), dry_run=True
        )["is_cached"]
        is True
    )


def test_execute_storage_fit_dry_run_cache_hit_and_upgrade(storage_ctx, monkeypatch):
    """Verify execute_storage_fit skips setup on cache hit, upgrades low-draw cache, and records seed."""
    import arviz as az
    from qpym2.storage import fits as storage_fits

    paths = storage_ctx["paths"]
    stage = storage_ctx["stage"]
    model = storage_ctx["model"]
    low_run = storage_ctx["run"].with_overrides(draws=500, chains=2, tune=50, save_trace=True)
    high_run = storage_ctx["run"].with_overrides(draws=1000, chains=2, tune=50, save_trace=True)

    dry = execute_storage_fit(paths, stage, model, Point(), low_run, dry_run=True)
    assert dry["status"] == "dry_run"
    assert dry["is_cached"] is False

    comps_df = pd.DataFrame({"integral": [100.0, 5.0]}, index=["co60", "ndbd"])
    edges = [np.array([0.0, 1.0]), np.array([0.0, 1.0])]
    data_ev = np.array([[0.5, 0.5]])

    setup_calls = []
    real_setup = storage_fits.setup_storage_fit

    def mock_setup(*args, **kwargs):
        if kwargs.get("dry_run"):
            return real_setup(*args, **kwargs)
        setup_calls.append(1)
        preview = real_setup(*args, **{**kwargs, "dry_run": True})
        return {
            **preview,
            "pymc_model": "mock_pymc_model",
            "fit_comps": comps_df.copy(),
            "data": data_ev.copy(),
            "edges": edges,
        }

    monkeypatch.setattr(storage_fits, "setup_storage_fit", mock_setup)

    def mock_sample(pymc_model, run_obj, *, seed=None):
        assert pymc_model == "mock_pymc_model"
        return az.from_dict(
            posterior={"co60": [[99.0, 101.0]], "ndbd": [[1.0, 3.0]]},
            log_likelihood={"pik": [[-10.0, -9.5]]},
        )

    res1 = execute_storage_fit(paths, stage, model, Point(), low_run, seed=1234, sample_fn=mock_sample)
    assert res1["status"] == "completed"
    assert len(setup_calls) == 1
    assert res1["metadata"]["seed"] == 1234
    assert res1["output_uuid"] == dry["output_uuid"]
    assert read_fit_edges(res1["fit_prefix"]) is not None

    monkeypatch.setattr(
        storage_fits,
        "load_fit_templates",
        lambda *a, **k: pytest.fail("load_fit_templates must not be called on cache hit"),
    )
    res_cached = execute_storage_fit(paths, stage, model, Point(), low_run, seed=9999)
    assert res_cached["status"] == "cached"
    assert len(setup_calls) == 1
    assert res_cached["edges"] is not None

    res_upgrade = execute_storage_fit(
        paths, stage, model, Point(), high_run, seed=5678, force=False, sample_fn=mock_sample
    )
    assert res_upgrade["status"] == "completed"
    assert len(setup_calls) == 2
    assert res_upgrade["metadata"]["mcmc"]["draws"] == 1000
    assert res_upgrade["metadata"]["seed"] == 5678
    assert res_upgrade["output_uuid"] == dry["output_uuid"]

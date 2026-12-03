"""
Pure unit tests for storage input generation routines (qpym2/storage/inputs.py).

Does not require external NERSC datasets or PyROOT installations.
"""

from dataclasses import replace
from pathlib import Path

import numpy as np

from qpym2.storage.inputs import (
    InputContext,
    SourceSpec,
    _cache_key,
    build_cut_filters,
    build_shift_defs,
    generate_observed_data,
    generate_source_template,
    create_storage_inputs_for_point,
)
from qpym2.storage.points import parameter_uuid, resolve_parameter_uuids
from qpym2.storage.schema import build_template_hash_dict
from qpym2.storage.backend import read_observed_data, read_template, template_exists
from qpym2.utils.hists import HistType
from qpym2.cfg import Point, load


class DummyHM:
    hist_type = HistType.h2uv
    umin = 1697.0
    umax = 1817.0
    threshold = 200.0
    skip_roi = None


def test_histogram_cache_key_includes_binning():
    shared = {
        "hist_type": HistType.h2uv,
        "umin": 0.0,
        "umax": 10.0,
        "vmin": 0.0,
        "vmax": 10.0,
    }
    hm_1kev = type("HM1", (), {**shared, "bin_size": 1.0, "binsize": 1.0})()
    hm_5kev = type("HM5", (), {**shared, "bin_size": 5.0, "binsize": 5.0})()

    key_1kev = _cache_key("hist", "mc.root", [], [], histogram_model=hm_1kev)
    key_5kev = _cache_key("hist", "mc.root", [], [], histogram_model=hm_5kev)

    assert key_1kev != key_5kev


def test_build_shift_defs():
    """Verify branch definition generation for RDF."""
    # Zero shift
    defs_zero = build_shift_defs(0.0)
    assert defs_zero == [('u', 'u0'), ('v', 'v0')]

    # ushiftp shift
    defs_shift = build_shift_defs(0.8, shift_type='ushiftp')
    assert defs_shift[0][0] == 'u'
    assert str(0.8 / 1000.0) in defs_shift[0][1]
    assert defs_shift[1][0] == 'v'
    assert str(0.8 / 1000.0) in defs_shift[1][1]


def test_build_cut_filters():
    """Model acceptance is always first; trivial and empty cuts are dropped."""
    filters = build_cut_filters(DummyHM(), {'co_cut': 'v>150', 'trivial': 'true', 'empty': None})

    assert len(filters) == 2
    assert 'v>150' == filters[1]
    assert 'u0>' in filters[0] and 'v0>0' in filters[0]


def test_source_uuid_isolation():
    """Verify co_shift changes the 60Co UUID but leaves other sources invariant."""
    staging_id = "v1"
    cuts = {'common': 'v>150'}

    no_shift = resolve_parameter_uuids(staging_id, cuts)
    co_08 = resolve_parameter_uuids(staging_id, cuts, co_shift=0.8)
    co_10 = resolve_parameter_uuids(staging_id, cuts, co_shift=1.0)

    # A zero shift reuses the base UUID for every parameter set
    assert no_shift.base == no_shift.co == no_shift.ndbd

    # Shifted Co-60 is a new parameter set; invariant sources are untouched
    assert co_08.co != co_08.base
    assert co_08.base == no_shift.base
    assert co_08.ndbd == co_08.base
    assert len({no_shift.co, co_08.co, co_10.co}) == 3

    # NDBD shifts are independent of the Co-60 shift
    ndbd_05 = resolve_parameter_uuids(staging_id, cuts, ndbd_shift=0.5)
    assert ndbd_05.ndbd != ndbd_05.base
    assert ndbd_05.co == ndbd_05.base

    # The component name does not enter the hash: sources share parameter sets
    assert build_template_hash_dict('60Co', staging_id, cuts=cuts) == \
        build_template_hash_dict('208Tl', staging_id, cuts=cuts)


def test_uuid_stability():
    """Pin known UUIDs so a refactor cannot silently re-key the archive."""
    assert parameter_uuid('v1', {'co_cut': 'v>150'}) == 'c36054f6c988'
    assert parameter_uuid(
        'v1',
        {'co_cut': 'v>150'},
        {'shift_type': 'ushiftp', 'shift_val': 0.8},
    ) == 'f0944aa568d4'


def test_generate_source_template_roundtrip_and_cache(tmp_path):
    """Test generating, persisting, caching, and dry-running a source template."""
    input_dir = tmp_path / "fit_data" / "roi_2400_2570" / "thr200" / "h2uv_b2.5" / "input"
    input_dir.mkdir(parents=True, exist_ok=True)

    dummy_hist = np.array([[10.0, 20.0], [30.0, 40.0]])
    dummy_edges = [np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 2.0])]
    calls = []

    def mock_read_hist(fpath, hm, treename, defs, filters, rtype):
        calls.append(fpath)
        return (dummy_hist, *dummy_edges)

    ctx = InputContext(
        treename='uvtree',
        hm=DummyHM(),
        staging_id='v1',
        input_dir=input_dir,
        cuts={'co_cut': 'v>150'},
        hist_cache={},
        read_hist=mock_read_hist,
    )
    spec = SourceSpec(
        name='60Co',
        staging_fpath=tmp_path / 'staging' / '60Co.root',
        transforms={'shift_type': 'ushiftp', 'shift_val': 0.8},
    )

    # Dry run: preview only, nothing written
    preview = generate_source_template(spec, replace(ctx, dry_run=True))
    assert not preview['cached']
    assert not preview['written']
    assert not Path(preview['path']).exists()
    assert calls == []

    # First real call: writes template
    first = generate_source_template(spec, ctx)
    assert first['uuid'] == preview['uuid']
    assert first['path'] == preview['path']
    assert not first['cached']
    assert first['written']
    assert len(calls) == 1

    path = Path(first['path'])
    assert path.exists()
    assert path.name == f"60Co_{first['uuid']}.h5"

    # Verify content
    read_h, read_e, meta = read_template(path)
    np.testing.assert_array_equal(read_h, dummy_hist)
    assert meta['component'] == '60Co'
    assert meta['transforms']['shift_val'] == 0.8

    # Second call: must be detected as CACHE HIT
    second = generate_source_template(spec, ctx)
    assert second['cached']
    assert not second['written']
    assert second['path'] == first['path']
    assert calls == [str(spec.staging_fpath)]

    # Forced overwrite still reuses the in-memory histogram cache
    forced = generate_source_template(spec, replace(ctx, overwrite=True))
    assert forced['written']
    assert calls == [str(spec.staging_fpath)]


def test_generate_source_template_clamps_without_mutating_cache(tmp_path):
    """Negative bins are clamped in the stored copy only."""
    input_dir = tmp_path / "input"
    input_dir.mkdir(parents=True, exist_ok=True)

    negative = np.array([[-1.0, 2.0], [3.0, 4.0]])

    def mock_read_hist(fpath, hm, treename, defs, filters, rtype):
        return (negative, np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 2.0]))

    cache = {}
    ctx = InputContext(
        treename='uvtree', hm=DummyHM(), staging_id='v1', input_dir=input_dir,
        cuts={}, hist_cache=cache, read_hist=mock_read_hist,
    )
    spec = SourceSpec(name='208Tl', staging_fpath=tmp_path / '208Tl.root')

    result = generate_source_template(spec, ctx)
    read_h, _, _ = read_template(result['path'])
    assert read_h.min() == 0.0
    assert negative.min() == -1.0


def test_ndbd_cutoff_is_only_applied_to_signal_template(tmp_path):
    input_dir = tmp_path / "input"
    input_dir.mkdir()
    hist = np.ones((2, 2))
    edges = [np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 2.0])]
    filters_seen = []

    def mock_read_hist(fpath, hm, treename, defs, filters, rtype):
        filters_seen.append(list(filters))
        return hist, *edges

    ctx = InputContext(
        treename="uvtree",
        hm=DummyHM(),
        staging_id="v1",
        input_dir=input_dir,
        cuts={"co_cut": "v>150", "ndbd_cutoff": "u>1740"},
        read_hist=mock_read_hist,
    )
    bg = generate_source_template(
        SourceSpec("TeO2_60Co", tmp_path / "co.root"), ctx
    )
    signal = generate_source_template(
        SourceSpec("ndbd", tmp_path / "ndbd.root"), ctx
    )

    assert filters_seen[0][-1] == "v>150"
    assert "u>1740" not in filters_seen[0]
    assert filters_seen[1][-2:] == ["v>150", "u>1740"]
    assert read_template(bg["path"])[2]["cuts"] == {"co_cut": "v>150"}
    assert read_template(signal["path"])[2]["cuts"] == {
        "co_cut": "v>150",
        "ndbd_cutoff": "u>1740",
    }
    alternate = replace(
        ctx,
        cuts={"co_cut": "v>150", "ndbd_cutoff": "u>1775"},
        dry_run=True,
    )
    bg_alternate = generate_source_template(
        SourceSpec("TeO2_60Co", tmp_path / "co.root"), alternate
    )
    signal_alternate = generate_source_template(
        SourceSpec("ndbd", tmp_path / "ndbd.root"), alternate
    )
    assert bg_alternate["uuid"] == bg["uuid"]
    assert signal_alternate["uuid"] != signal["uuid"]


def test_generate_observed_data_roundtrip_and_cache(tmp_path):
    """Test generating and caching observed data."""
    input_dir = tmp_path / "input"
    input_dir.mkdir(parents=True, exist_ok=True)

    dummy_events = np.array([[1700.0, 50.0], [1750.0, 60.0]])

    def mock_read_evlist(fpath, treename, defs, filters, rtype):
        return dummy_events

    ctx = InputContext(
        treename='uvtree', hm=DummyHM(), staging_id='v1', input_dir=input_dir,
        cuts={'common': 'v>150'}, hist_cache={}, read_evlist=mock_read_evlist,
    )

    # 1. Unblinded data
    first = generate_observed_data(ctx, tmp_path / 'data.root')
    assert first['written']
    assert Path(first['path']).name.startswith('data_')
    assert Path(first['path']).suffix == '.h5'

    # Cache hit on disk
    second = generate_observed_data(ctx, tmp_path / 'data.root')
    assert second['cached']
    assert second['path'] == first['path']

    # Read back
    data_arr, _, meta = read_observed_data(first['path'])
    np.testing.assert_array_equal(data_arr, dummy_events)
    assert not meta['blinded']


def test_observed_data_cache_is_keyed_by_co_cut_but_not_ndbd_cutoff(tmp_path):
    input_dir = tmp_path / "input"
    input_dir.mkdir()

    filters_seen = []

    def mock_read_evlist(fpath, treename, defs, filters, rtype):
        filters_seen.append(list(filters))
        return np.array([[1700.0, 50.0]])

    ctx = InputContext(
        treename="uvtree",
        hm=DummyHM(),
        staging_id="v1",
        input_dir=input_dir,
        cuts={"co_cut": "v>150", "ndbd_cutoff": "u>1740"},
        read_evlist=mock_read_evlist,
    )
    first = generate_observed_data(ctx, tmp_path / "data.root")
    assert first["written"]
    assert filters_seen[0][-1] == "v>150"
    assert "u>1740" not in filters_seen[0]
    assert read_observed_data(first["path"])[2]["cuts"] == {"co_cut": "v>150"}

    other_ndbd_cut = replace(ctx, cuts={"co_cut": "v>150", "ndbd_cutoff": "u>1775"})
    cached = generate_observed_data(other_ndbd_cut, tmp_path / "data.root")
    assert cached["cached"]
    assert cached["path"] == first["path"]

    other_co_cut = replace(ctx, cuts={"co_cut": "v>200", "ndbd_cutoff": "u>1740"})
    separate = generate_observed_data(
        replace(other_co_cut, dry_run=True), tmp_path / "data.root"
    )
    assert not separate["cached"]
    assert separate["path"] != first["path"]


def test_create_storage_inputs_dry_run():
    """Verify dry_run previews paths and UUIDs using real config."""
    cfg = load(environment='local', analysis='base', model_key='tech_note_200')
    pt = Point(
        co_cut='gamma10_v150',
        ndbd_cutoff='u1740',
        co_shift=0.8,
        blinded=False,
    )

    manifest = create_storage_inputs_for_point(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=pt,
        dry_run=True,
    )

    assert manifest['coords']['roi'] == (2400.0, 2570.0)
    assert manifest['coords']['threshold'] == 200.0
    assert 'roi_2400_2570/thr200/h2uv_b2.5/input' in manifest['input_dir']
    assert 'templates' in manifest
    assert len(manifest['templates']) > 0
    assert 'data' in manifest
    assert Path(manifest['data']['path']).name.startswith('data_')
    assert Path(manifest['data']['path']).suffix == '.h5'
    assert not any(t['written'] for t in manifest['templates'].values())

    # NDBD has a signal-only cutoff and therefore its own input UUID.
    uuids = {name: info['uuid'] for name, info in manifest['templates'].items()}
    co_uuids = {u for name, u in uuids.items() if '60Co' in name}
    other_uuids = {u for name, u in uuids.items() if '60Co' not in name and name != 'ndbd'}
    assert len(co_uuids) == 1
    assert len(other_uuids) == 1
    assert co_uuids != other_uuids
    assert uuids['ndbd'] not in other_uuids


def test_template_exists_rejects_empty_file(tmp_path):
    """A zero-byte truncated template file must not count as a cached input."""
    empty_tpl = tmp_path / "60Co_deadbeef1234.h5"
    empty_tpl.touch()
    assert template_exists(empty_tpl) is False

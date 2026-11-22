import pytest
from omegaconf import OmegaConf
from qpym2.cfg.hydra_adapter import get_config, resolve_data_path, get_cuore_data_root
from qpym2.cfg.config_builders import (
    build_staging_config,
    build_input_config,
    get_h2uv_model,
    get_comp_cfg,
    get_artifact_store_dir,
    get_staging_dir,
    get_staging_treename,
    get_staging_version,
    get_staged_filenames,
    get_fit_dir,
    get_model_storage_coords,
    resolve_point_cuts,
    resolve_prior_width,
    validate_staging_coverage,
    _get_model_key,
)


def test_default_config_composition():
    from qpym2.cfg.load import from_cfg

    cfg = get_config()
    resolved = from_cfg(cfg)
    assert cfg.models.tech_note_200.roi.threshold == 200
    assert resolved.model.roi == (2400.0, 2570.0)
    assert resolved.model.threshold == 200.0
    assert cfg.staging.staging_input_root == "cuore_data_root"
    assert cfg.qroot.output_tree_name == "uvtree"
    assert cfg.qroot.tree_name == "outTree"
    assert resolved.model.smooth == (1, "k5b")
    assert resolved.model.prior_width == "5sig"
    assert resolved.model.mkchain_samples == 100
    assert cfg.run.sampler.chains == 8


def test_staging_config_decoupled_from_roi():
    cfg = get_config()
    staging_cfg = build_staging_config(cfg)
    assert "TotalEnergy >= 2390 && TotalEnergy <= 2570" in staging_cfg['cuts']
    assert "Energy > TotalEnergy/2" in staging_cfg['cuts']
    assert "(TotalEnergy - Energy) > 140" in staging_cfg['cuts']
    assert staging_cfg['coverage']['min_detector_energy'] == 140
    assert staging_cfg['qroot']['tree_name'] == "outTree"
    assert staging_cfg['qroot']['channel_vars'] == ["Channel", "Multiplet[1]"]
    assert staging_cfg['qroot']['dataset_var'] == "Dataset"
    assert staging_cfg['qroot']['time_var'] == "Time"
    assert staging_cfg['source_roles']['ndbd_mc']['pattern'] == "0vbb_1M_*.root"
    assert staging_cfg['treename'] == "uvtree"
    assert staging_cfg['outpath'] == "/data/cuore/Analysis/MC/staging"
    assert staging_cfg['output_paths']['ndbd_mc'].endswith("/ndbd.root")


def test_staging_role_cuts_are_not_shared():
    cfg = get_config()
    data_cut = "DATA_ROLE_SELECTION"
    mc_cut = "MC_ROLE_SELECTION"
    cfg.cuts.data_cuts = data_cut
    cfg.cuts.mc_cuts = mc_cut

    staging_cfg = build_staging_config(cfg)

    assert data_cut not in staging_cfg['cuts']
    assert mc_cut not in staging_cfg['cuts']
    assert data_cut in staging_cfg['source_roles']['data']['extra_cuts']
    assert mc_cut not in staging_cfg['source_roles']['data']['extra_cuts']
    for role in ('bkg_mc', 'ndbd_mc'):
        assert mc_cut in staging_cfg['source_roles'][role]['extra_cuts']
        assert data_cut not in staging_cfg['source_roles'][role]['extra_cuts']


def test_staging_coverage_must_be_valid():
    cfg = get_config()
    cfg.staging.roi.shift_padding = -1
    with pytest.raises(ValueError, match="finite non-negative"):
        build_staging_config(cfg)

    cfg = get_config()
    cfg.staging.roi.shift_padding = cfg.staging.roi.threshold + 1
    with pytest.raises(ValueError, match="non-negative"):
        build_staging_config(cfg)


def test_staging_coverage_model_and_margin_compatibility():
    cfg = get_config()
    compatible = validate_staging_coverage(cfg, "tech_note_150")
    assert compatible["required_raw_floor"] == 140
    assert compatible["compatible"] is True

    with pytest.raises(ValueError, match="required raw lower-detector floor"):
        validate_staging_coverage(cfg, "tech_note_150", additional_margin=0.5)


def test_build_input_config():
    cfg = get_config()
    input_cfg = build_input_config(cfg, model_key="tech_note_200")
    assert input_cfg['outpath'] == "/data/cuore/Analysis/MC/staging"
    assert input_cfg['treename'] == "uvtree"
    assert input_cfg['roi']['threshold'] == 200
    assert input_cfg['binning']['bin_size'] == 2.5


def test_get_h2uv_model_defaults():
    cfg = get_config()
    model = get_h2uv_model(cfg)
    assert model.name == "hmu_tech_note"
    assert model.esum_min == 2400
    assert model.esum_max == 2570
    assert model.threshold == 200
    assert model.bin_size == 2.5
    assert model.binsize == pytest.approx(2.5 / (2 ** 0.5))
    assert model.umin == pytest.approx(2400 / (2 ** 0.5))
    assert model.umax == pytest.approx(2570 / (2 ** 0.5))


def test_get_h2uv_model_named():
    cfg = get_config()
    model = get_h2uv_model(cfg, model_key="tech_note_150")
    assert model.name == "hmu_tech_note_150"
    assert model.threshold == 150
    assert model.bin_size == 1.0


def test_component_grouping_custom_model():
    cfg = get_config()
    # Default components: 4 groups (co60, u238, th232, others)
    default_comps = get_comp_cfg(cfg)
    assert len(default_comps) == 4
    comp_names = [c['name'] for c in default_comps]
    assert "u238" in comp_names
    assert "th232" in comp_names

    # Custom 3-component grouping on tech_note_3comp
    m3_comps = get_comp_cfg(cfg, model_key="tech_note_3comp")
    assert len(m3_comps) == 3
    m3_names = [c['name'] for c in m3_comps]
    assert "u_th" in m3_names
    assert "u238" not in m3_names


def test_path_resolution():
    cfg = get_config()
    assert resolve_data_path(cfg, "/absolute/path") == "/absolute/path"
    assert resolve_data_path(cfg, "relative/dir") == "/data/cuore/Analysis/MC/relative/dir"
    assert get_artifact_store_dir(cfg) == "/data/cuore/Analysis/MC/artifact_store"
    assert get_staging_dir(cfg) == "/data/cuore/Analysis/MC/staging"
    assert get_fit_dir(cfg) == "/data/cuore/Analysis/MC/tech_note/fits"
    assert get_cuore_data_root(cfg) == "/data/cuore/Analysis/MC"


def test_nersc_environment_paths():
    cfg = get_config(environment="nersc")
    assert get_staging_dir(cfg) == "/global/cfs/projectdirs/cuore/scratch/xcorat/data/MC/staging"
    assert get_cuore_data_root(cfg) == "/global/cfs/projectdirs/cuore/scratch/xcorat/data"


def test_model_resolution_strict():
    cfg = get_config()

    # Explicit valid model key
    assert _get_model_key(cfg, "tech_note_200") == "tech_note_200"

    # Default model resolution when defaults.model_key is present in config/models/tech_note.yaml
    assert _get_model_key(cfg, "default") == "tech_note_200"
    assert _get_model_key(cfg, None) == "tech_note_200"

    # Nonexistent model key must raise KeyError
    with pytest.raises(KeyError, match="not found in cfg.models"):
        _get_model_key(cfg, "nonexistent_model")

    with pytest.raises(KeyError, match="not found in cfg.models"):
        get_h2uv_model(cfg, model_key="nonexistent_model")

    with pytest.raises(KeyError, match="not found in cfg.models"):
        get_comp_cfg(cfg, model_key="nonexistent_model")

    with pytest.raises(KeyError, match="not found in cfg.models"):
        build_input_config(cfg, model_key="nonexistent_model")


def test_model_resolution_missing_default():
    # If a config has no 'default_model', 'defaults.model_key', and no 'default' entry in models, raise ValueError
    cfg = OmegaConf.create({
        "models": {
            "custom_1": {"roi": {"threshold": 100}},
            "custom_2": {"roi": {"threshold": 200}},
        }
    })
    with pytest.raises(ValueError, match="cannot be resolved"):
        _get_model_key(cfg, "default")

    # If 'default' entry is directly in models, it resolves
    cfg_with_default = OmegaConf.create({
        "models": {
            "default": {"roi": {"threshold": 100}},
        }
    })
    assert _get_model_key(cfg_with_default, "default") == "default"


def test_model_storage_coords():
    cfg = get_config()
    coords = get_model_storage_coords(cfg, "tech_note_200")
    assert coords["threshold"] == 200
    assert coords["roi"] == (2400.0, 2570.0)
    assert coords["bin_size"] == 2.5
    assert coords["coord"] == "h2uv"


def test_staging_config_getters_and_fallbacks():
    cfg = get_config()
    assert get_staging_treename(cfg) == "uvtree"
    assert get_staging_version(cfg) == str(cfg.staging.version)
    assert get_staged_filenames(cfg) == {
        "ndbd": "ndbd.root",
        "data": "data.root",
        "data_blinded": "data_blinded.root",
    }

    minimal = OmegaConf.create({})
    assert get_staging_treename(minimal) == "uvtree"
    assert get_staging_version(minimal) == "v1"
    assert get_staged_filenames(minimal) == {
        "ndbd": "ndbd.root",
        "data": "data.root",
        "data_blinded": "data_blinded.root",
    }


def test_resolve_point_cuts():
    cfg = get_config()
    resolved = resolve_point_cuts(cfg, co_cut="gamma10_v150", ndbd_cutoff="u1740")
    assert resolved == {
        "co_cut": cfg.cuts.co_cuts.gamma10_v150,
        "ndbd_cutoff": cfg.cuts.ndbd_cutoff.u1740,
    }

    assert resolve_point_cuts(cfg, co_cut="v>150", ndbd_cutoff="null") == {"co_cut": "v>150"}
    assert resolve_point_cuts(cfg, co_cut="None", ndbd_cutoff=None) == {}


def test_resolve_prior_width():
    assert resolve_prior_width("5sig") == (5.0, False)
    assert resolve_prior_width("10sig") == (10.0, False)
    assert resolve_prior_width("syst") == (1.0, True)
    assert resolve_prior_width("2syst") == (2.0, True)

    with pytest.raises(ValueError, match="Unsupported prior_width"):
        resolve_prior_width("3sig")

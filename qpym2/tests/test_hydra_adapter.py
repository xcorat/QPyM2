from qpym2.cfg.hydra_adapter import HydraConfigManager, get_config


def test_list_options_returns_expected_keys():
    opts = HydraConfigManager.list_options()
    assert isinstance(opts, dict)
    for key in ("environments", "staging", "analysis"):
        assert key in opts
        assert isinstance(opts[key], list)
        assert len(opts[key]) > 0


def test_get_default_selections():
    defaults = HydraConfigManager.get_default_selections()
    assert isinstance(defaults, dict)
    assert defaults.get('environment') == 'local'
    assert defaults.get('staging') == 'default'
    assert defaults.get('analysis') == 'base'


def test_get_config_defaults():
    cfg = get_config()
    assert cfg.pipeline.version == "0.6.0"
    assert "tech_note_200" in cfg.models
    assert cfg.staging.version == 3
    assert cfg.staging.roi.esum_min == 2400
    assert cfg.staging.roi.esum_max == 2570
    assert cfg.staging.roi.threshold == 150
    assert cfg.staging.roi.shift_padding == 10


def test_get_config_overrides():
    cfg = get_config(environment="nersc")
    assert cfg.infrastructure.data_root == "/global/cfs/projectdirs/cuore/scratch/xcorat/data"

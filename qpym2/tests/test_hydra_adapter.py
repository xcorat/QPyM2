from qpym2.cfg.hydra_adapter import HydraConfigManager, get_config


def test_list_options_returns_expected_keys():
    opts = HydraConfigManager.list_options()
    assert isinstance(opts, dict)
    for key in ("environments", "staging", "analysis", "execution_profiles"):
        assert key in opts
        assert isinstance(opts[key], list)
        assert len(opts[key]) > 0


def test_get_default_selections():
    defaults = HydraConfigManager.get_default_selections()
    assert isinstance(defaults, dict)
    assert defaults.get('environment') == 'local'
    assert defaults.get('staging') == 'default'
    assert defaults.get('analysis') == 'base'
    assert defaults.get('execution_profile') == 'nominal'


def test_get_config_defaults():
    from qpym2.cfg import __version__

    cfg = get_config()
    assert cfg.pipeline.version == __version__
    assert "tech_note_200" in cfg.models
    assert cfg.staging.version == 3
    assert cfg.staging.roi.esum_min == 2400
    assert cfg.staging.roi.esum_max == 2570
    assert cfg.staging.roi.threshold == 150
    assert cfg.staging.roi.shift_padding == 10
    assert cfg.run.sampler.chains == 8
    assert cfg.run.sampler.draws == 20000
    assert cfg.run.sampler.tune == 1000
    assert cfg.run.sampler.target_accept == 0.9
    assert cfg.fit.save_trace is False


def test_execution_profile_override():
    cfg = get_config(execution_profile="nominal")
    assert cfg.run.single_core is False
    assert cfg.execution.batch.account == "m2812"


def test_get_config_overrides():
    cfg = get_config(environment="nersc")
    assert cfg.infrastructure.data_root == "/global/cfs/projectdirs/cuore/scratch/xcorat/data"

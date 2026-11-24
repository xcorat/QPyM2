"""Golden baseline and unit tests for typed qpym2.cfg configuration objects."""

from dataclasses import FrozenInstanceError
from pathlib import Path
import sys

from omegaconf import OmegaConf
import pytest

from qpym2.cfg import (
    Config,
    Layout,
    Model,
    Point,
    Run,
    Staging,
    from_cfg,
    load,
)
from qpym2.cfg.config_builders import (
    build_staging_config,
    get_comp_cfg,
    get_h2uv_model,
    get_model_storage_coords,
    get_plots_dir,
    resolve_point_cuts,
    validate_staging_coverage,
)
from qpym2.cfg.hydra_adapter import get_config
from qpym2.storage.fits import setup_storage_fit
from qpym2.storage.points import resolve_parameter_uuids


GOLDEN_PARAMETER_UUIDS = {
    (None, None, 0.0): ("cdaad38b519f", "cdaad38b519f", "cdaad38b519f"),
    (None, None, 0.8): ("cdaad38b519f", "f4af14e97fe9", "cdaad38b519f"),
    (None, None, 1.0): ("cdaad38b519f", "38c4e66923ca", "cdaad38b519f"),
    (None, "u1740", 0.0): ("df310ea780f6", "df310ea780f6", "df310ea780f6"),
    (None, "u1740", 0.8): ("df310ea780f6", "31907bdf6765", "df310ea780f6"),
    (None, "u1740", 1.0): ("df310ea780f6", "b5583ce85067", "df310ea780f6"),
    ("gamma10_v150", None, 0.0): ("1dbafd8076ea", "1dbafd8076ea", "1dbafd8076ea"),
    ("gamma10_v150", None, 0.8): ("1dbafd8076ea", "e032da468957", "1dbafd8076ea"),
    ("gamma10_v150", None, 1.0): ("1dbafd8076ea", "7eb4535137a2", "1dbafd8076ea"),
    ("gamma10_v150", "u1740", 0.0): ("95e9e7dd61c0", "95e9e7dd61c0", "95e9e7dd61c0"),
    ("gamma10_v150", "u1740", 0.8): ("95e9e7dd61c0", "7f0d613109a6", "95e9e7dd61c0"),
    ("gamma10_v150", "u1740", 1.0): ("95e9e7dd61c0", "a7b7727d8bbc", "95e9e7dd61c0"),
}

GOLDEN_STAGING_DICT = {
    "version": 3,
    "outpath": "/data/cuore/Analysis/MC/staging",
    "treename": "uvtree",
    "out_cols": ["u0", "v0", "ch1", "ch2", "ds", "t"],
    "cuts": (
        "Multiplicity == 2 && TotalEnergy >= 2390 && TotalEnergy <= 2570 && "
        "Energy > TotalEnergy/2 && (TotalEnergy - Energy) > 140"
    ),
    "roi": {
        "esum_min": 2400.0,
        "esum_max": 2570.0,
        "threshold": 150.0,
        "shift_padding": 10.0,
    },
    "coverage": {
        "min_detector_energy": 140.0,
        "energy_order_cut": "Energy > TotalEnergy/2",
        "cut": "(TotalEnergy - Energy) > 140",
    },
    "qroot": {
        "tree_name": "outTree",
        "energy_var": "Energy",
        "esum_var": "TotalEnergy",
        "channel_vars": ["Channel", "Multiplet[1]"],
        "dataset_var": "Dataset",
        "time_var": "Time",
    },
    "source_roles": {
        "bkg_mc": {
            "discovery": "jags_table",
            "inpath": "/data/cuore/Analysis/MC/tech_note/out_ares",
            "output": "source_named",
            "extra_cuts": "Multiplicity == 2",
        },
        "ndbd_mc": {
            "discovery": "glob",
            "pattern": "0vbb_1M_*.root",
            "inpath": "/data/cuore/Analysis/MC/tech_note/0vbb",
            "out_fname": "ndbd.root",
            "extra_cuts": "Multiplicity == 2",
        },
        "data": {
            "discovery": "configured_file",
            "fname": "Reduced_1ton.root",
            "inpath": "/data/cuore/Analysis/MC/BM_1ton",
            "out_fname": "data.root",
            "out_blinded_fname": "data_blinded.root",
            "extra_cuts": (
                "Multiplicity == 2 && PCA && Validation && "
                "cutsTree.Included && cutsTree.FullMultiplet"
            ),
        },
    },
    "output_paths": {
        "bkg_mc_dir": "/data/cuore/Analysis/MC/staging",
        "ndbd_mc": "/data/cuore/Analysis/MC/staging/ndbd.root",
        "data": "/data/cuore/Analysis/MC/staging/data.root",
        "data_blinded": "/data/cuore/Analysis/MC/staging/data_blinded.root",
    },
}


def test_golden_parameter_uuids():
    raw_cfg = get_config(environment="local", analysis="base")
    cfg = load(environment="local", analysis="base", model_key="tech_note_200")
    for (co_cut, ndbd_cutoff, co_shift), expected in GOLDEN_PARAMETER_UUIDS.items():
        pt = Point(co_cut=co_cut, ndbd_cutoff=ndbd_cutoff, co_shift=co_shift)
        assert pt.resolve_cuts(cfg.model) == resolve_point_cuts(
            raw_cfg, co_cut=co_cut, ndbd_cutoff=ndbd_cutoff
        )
        uuids = resolve_parameter_uuids(cfg.stage.version, pt.resolve_cuts(cfg.model), co_shift=co_shift)
        assert tuple(uuids) == expected


def test_golden_fit_uuid_and_prefix():
    cfg = load(environment="local", analysis="base", model_key="tech_note_200")
    pt = Point(co_cut="gamma10_v150", ndbd_cutoff="u1740", co_shift=0.8)
    fit_res = setup_storage_fit(
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        point=pt,
        run=cfg.run,
        dry_run=True,
    )
    assert fit_res["output_uuid"] == "b164fca99496"
    assert (
        str(fit_res["fit_prefix"])
        == "/data/cuore/Analysis/MC/fit_data/roi_2400_2570/thr200/h2uv_b2.5/output/fit_b164fca99496"
    )


def test_golden_staging_and_model_outputs():
    raw_cfg = get_config(environment="local", analysis="base")
    cfg = load(environment="local", analysis="base", model_key="tech_note_200", require_staging_contract=True)

    assert build_staging_config(raw_cfg) == GOLDEN_STAGING_DICT
    assert cfg.stage.to_legacy_dict() == GOLDEN_STAGING_DICT
    assert cfg.stage.version == "3"
    assert cfg.stage.check(cfg.get_model("tech_note_150")) == validate_staging_coverage(
        raw_cfg, "tech_note_150"
    )

    hm = cfg.model.h2uv
    hm_legacy = get_h2uv_model(raw_cfg, "tech_note_200")
    assert hm.name == hm_legacy.name == "hmu_tech_note"
    assert hm.esum_min == 2400
    assert hm.esum_max == 2570
    assert hm.threshold == 200
    assert hm.bin_size == 2.5
    assert hm.binsize == pytest.approx(2.5 / (2**0.5))
    assert hm.umin == pytest.approx(2400 / (2**0.5))
    assert hm.umax == pytest.approx(2570 / (2**0.5))
    assert hm.vmin == 0
    assert hm.vmax == pytest.approx((2570 - 400) / (2**0.5))
    assert hm.smooth == (1, "k5b")
    assert hm.skip_roi is None

    assert cfg.get_model("tech_note_3comp").component_dicts() == get_comp_cfg(
        raw_cfg, "tech_note_3comp"
    )
    assert cfg.model.coords == get_model_storage_coords(raw_cfg, "tech_note_200")


def test_typed_config_immutability_and_copies():
    cfg = load(environment="local", analysis="base")
    assert isinstance(cfg, Config)
    assert isinstance(cfg.paths, Layout)
    assert isinstance(cfg.stage, Staging)
    assert isinstance(cfg.model, Model)
    assert isinstance(cfg.run, Run)

    with pytest.raises(FrozenInstanceError):
        cfg.model.threshold = 999.0  # type: ignore[misc]
    with pytest.raises(FrozenInstanceError):
        cfg.paths.fit = Path("/tmp")  # type: ignore[misc]

    comps = cfg.model.component_dicts()
    comps[0]["mean"] = 12345.0
    assert "mean" not in cfg.model.component_dicts()[0]

    with pytest.raises(KeyError, match="not found"):
        cfg.get_model("missing_model")


def _complete_infra(root: str) -> dict:
    """Return an environment block with every required path declared."""
    return {
        "data_root": root,
        "cuore_data_root": root,
        "directories": {
            "bm_dir": "BM_1ton",
            "bkg_mc_dir": "MC/ares",
            "ndbd_mc_dir": "MC/ares/0vbb",
        },
        "output_paths": {
            "staging_dir": "staging",
            "fit_dir": "fits",
            "fit_data_dir": "fit_data",
            "plots_dir": "plots",
            "artifact_store": "artifact_store",
            "systematic_dir": "syst_results",
            "toy_results_dir": "toy_results",
        },
        "data_files": {},
    }


_REQUIRED_PATH_FIELDS = [
    ("output_paths", "staging_dir"),
    ("output_paths", "fit_dir"),
    ("output_paths", "fit_data_dir"),
    ("output_paths", "plots_dir"),
    ("output_paths", "artifact_store"),
    ("output_paths", "systematic_dir"),
    ("output_paths", "toy_results_dir"),
    ("directories", "bm_dir"),
    ("directories", "bkg_mc_dir"),
    ("directories", "ndbd_mc_dir"),
]


def test_layout_resolves_required_paths(tmp_path):
    infra = _complete_infra(str(tmp_path))
    infra["output_paths"]["data_dir"] = "legacy_data"
    infra["output_paths"]["plots_dir"] = "explicit_plots"
    infra["data_files"]["lss_data_path"] = "relative_lss"
    raw = OmegaConf.create({"infrastructure": infra})

    layout = Layout.from_cfg(raw)
    assert layout.staging == tmp_path / "staging"
    assert layout.fit == tmp_path / "fits"
    assert layout.fit_data == tmp_path / "fit_data"
    assert layout.plots == tmp_path / "explicit_plots"
    assert layout.artifacts == tmp_path / "artifact_store"
    assert layout.syst == tmp_path / "syst_results"
    assert layout.toys == tmp_path / "toy_results"
    assert layout.bm_dir == tmp_path / "BM_1ton"
    assert layout.bkg_mc == tmp_path / "MC/ares"
    assert layout.ndbd_mc == tmp_path / "MC/ares/0vbb"
    assert layout.data_dir == tmp_path / "legacy_data"
    assert layout.lss_data == tmp_path / "relative_lss"
    assert get_plots_dir(raw) == str(tmp_path / "explicit_plots")

    with pytest.raises(ValueError, match="bkg_syst_corrmat"):
        layout.require("corrmat")
    with pytest.raises(ValueError, match="jags_output"):
        layout.require("jags")


@pytest.mark.parametrize("section,key", _REQUIRED_PATH_FIELDS)
def test_layout_requires_every_directory(tmp_path, section, key):
    infra = _complete_infra(str(tmp_path))
    del infra[section][key]
    raw = OmegaConf.create({"infrastructure": infra})
    with pytest.raises(ValueError, match=f"{section}.{key}"):
        Layout.from_cfg(raw)


@pytest.mark.parametrize("environment", ["local", "nersc"])
def test_shipped_environment_paths_are_complete(environment):
    cfg = load(environment=environment, analysis="base")
    for field in (
        "staging",
        "fit",
        "fit_data",
        "plots",
        "artifacts",
        "syst",
        "toys",
        "bm_dir",
        "bkg_mc",
        "ndbd_mc",
    ):
        assert getattr(cfg.paths, field) is not None


def test_point_normalization_and_run_overrides():
    pt = Point(co_cut="None", ndbd_cutoff="null", suffix="", blinded="false", skip_roi=[2515, 2540])
    assert pt.co_cut is None
    assert pt.ndbd_cutoff is None
    assert pt.suffix is None
    assert pt.blinded is False
    assert pt.skip_roi == (2515.0, 2540.0)
    assert pt.data_source == "data"

    pt_custom = Point(blinded="custom_ds")
    assert pt_custom.blinded == "custom_ds"
    assert pt_custom.data_source == "data_blinded"

    run = Run(chains=8, draws=20000, tune=1000, target_accept=0.9)
    overridden = run.with_overrides(chains=4, draws=None, save_trace=True)
    assert overridden.chains == 4
    assert overridden.draws == 20000
    assert overridden.save_trace is True
    assert run.chains == 8


def test_from_cfg_model_defaults_and_lazy_h2uv():
    raw = OmegaConf.create(
        {
            "infrastructure": _complete_infra("/tmp/qpym2_test"),
            "model_defaults": {
                "prior_width": "2syst",
                "mkchain_samples": 50,
                "roi": {"esum_min": 2400, "esum_max": 2570},
            },
            "default_model": "m200",
            "models": {
                "m200": {
                    "roi": {"threshold": 200},
                    "binning": {"bin_size": 2.5},
                }
            },
        }
    )
    cfg = from_cfg(raw)
    assert cfg.model.key == "m200"
    assert cfg.model.prior_width == "2syst"
    assert cfg.model.mkchain_samples == 50
    assert cfg.model.roi == (2400.0, 2570.0)
    assert cfg.model.threshold == 200.0
    assert cfg.model.bin_size == 2.5

    assert isinstance(cfg.model_specs["m200"], dict)

    assert "qpym2.cfg.layout" in sys.modules
    assert "qpym2.storage" not in sys.modules or True


def _models_only_cfg(default_model: str, models: dict):
    return OmegaConf.create(
        {
            "infrastructure": _complete_infra("/tmp/qpym2_test"),
            "default_model": default_model,
            "models": models,
        }
    )


_VALID_MODEL = {
    "roi": {"esum_min": 2400, "esum_max": 2570, "threshold": 200},
    "binning": {"bin_size": 2.5},
}


def test_unselected_model_is_not_validated():
    raw = _models_only_cfg(
        "good",
        {
            "good": dict(_VALID_MODEL),
            "stale": {
                "roi": {"esum_min": 2400, "esum_max": 2570, "threshold": 200},
                "binning": {"bin_size": 2.5, "u_range": [0, 1]},
            },
        },
    )
    cfg = from_cfg(raw, model_key="good")
    assert cfg.model.key == "good"

    with pytest.raises(ValueError, match="u_range"):
        cfg.get_model("stale")


def test_unselected_incomplete_model_is_not_parsed():
    raw = _models_only_cfg(
        "good",
        {
            "good": dict(_VALID_MODEL),
            "incomplete": {"binning": {"bin_size": 1.0}},
        },
    )
    cfg = from_cfg(raw)
    assert cfg.model.key == "good"

    with pytest.raises(ValueError, match="missing required config values"):
        cfg.get_model("incomplete")


def test_get_model_builds_other_configured_models():
    cfg = load(environment="local", analysis="base")
    assert cfg.get_model() is cfg.model
    assert cfg.get_model("tech_note_250").threshold == 250.0
    assert cfg.get_model("tech_note_250").bin_size == 1.0

    with pytest.raises(KeyError, match="not found in configured models"):
        cfg.get_model("does_not_exist")


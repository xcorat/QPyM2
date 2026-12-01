"""
Pure unit tests for qpym2.studies module (config, points, assembly, study).

Does not require external NERSC datasets, live ROOT data, or PyROOT.
"""

from pathlib import Path
import pytest

from qpym2.cfg.layout import Layout
from qpym2.cfg.load import Config
from qpym2.cfg.model import Model
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging
from qpym2.studies.config import (
    HydraConfigManager,
    resolve_study_dir,
    find_study_config_file,
    load_study,
    load_study_config,
)
from qpym2.studies.point import StudyPoint
from qpym2.studies.assembly import expand_study_points
from qpym2.studies.study import Study


def _make_cfg(tmp_path: Path) -> Config:
    paths = Layout(
        data_root=tmp_path,
        cuore_data_root=tmp_path / "cuore",
        staging=tmp_path / "staging",
        fit=tmp_path / "fit",
        fit_data=tmp_path / "fit_data",
        plots=tmp_path / "plots",
        bm_dir=tmp_path / "bm",
        bkg_mc=tmp_path / "bkg",
        ndbd_mc=tmp_path / "ndbd",
        artifacts=tmp_path / "artifacts",
        syst=tmp_path / "syst",
        toys=tmp_path / "toys",
        jags=tmp_path / "dummy_jags.h5",
    )
    model = Model(
        key="tech_note_200",
        name="hmu_tech_note",
        roi=(2400.0, 2570.0),
        threshold=200.0,
        bin_size=2.5,
        components=({"name": "co60", "filter_regex": "co60"},),
    )
    return Config(
        paths=paths,
        stage=Staging(),
        model_key=model.key,
        model=model,
        run=Run(),
        model_specs={model.key: model.to_spec()},
        co_cuts={},
        ndbd_cutoffs={},
    )


def _make_bm_cfg(tmp_path: Path) -> Config:
    cfg = _make_cfg(tmp_path)
    model_syst = Model(
        key="tech_note_250",
        name="hmu_tech_note_250",
        roi=(2400.0, 2570.0),
        threshold=250.0,
        bin_size=1.0,
        components=({"name": "co60", "filter_regex": "co60"},),
    )
    return Config(
        paths=cfg.paths,
        stage=cfg.stage,
        model_key=cfg.model_key,
        model=cfg.model,
        run=cfg.run,
        model_specs={**cfg.model_specs, model_syst.key: model_syst.to_spec()},
        co_cuts=cfg.co_cuts,
        ndbd_cutoffs=cfg.ndbd_cutoffs,
    )


def test_resolve_study_dir(tmp_path):
    """Verify study directory resolution and error handling."""
    study_folder = tmp_path / "my_custom_study"
    study_folder.mkdir()

    # Direct path
    resolved = resolve_study_dir(study_folder)
    assert resolved == study_folder.resolve()

    # Non-existent path raises FileNotFoundError
    with pytest.raises(FileNotFoundError):
        resolve_study_dir(tmp_path / "does_not_exist")


def test_find_study_config_file(tmp_path):
    """Verify primary study configuration file discovery."""
    study_dir = tmp_path / "test_study"
    study_dir.mkdir()

    with pytest.raises(FileNotFoundError):
        find_study_config_file(study_dir)

    cfg_file = study_dir / "study.yaml"
    cfg_file.write_text("study:\n  name: test\n")
    assert find_study_config_file(study_dir) == cfg_file


def test_load_study_config_and_overrides(tmp_path, monkeypatch):
    """Verify loading study config with defaults inheritance and OmegaConf merging."""
    original_get_config = HydraConfigManager.get_config
    selected_profiles = []

    def capture_execution_profile(**kwargs):
        selected_profiles.append(kwargs.get("execution_profile"))
        return original_get_config(**kwargs)

    monkeypatch.setattr(HydraConfigManager, "get_config", capture_execution_profile)

    study_dir = tmp_path / "shift_study"
    study_dir.mkdir()

    study_yaml = study_dir / "study.yaml"
    study_yaml.write_text(
        """
study:
  name: shift_study
  description: "Test study description"

defaults:
  environment: local
  staging: default
  analysis: base
  execution_profile: nominal
  models: tech_note
  model_key: tech_note_200

reference:
  co_cut: gamma10_v150
  co_shift: 0.0

sweep:
  co_shift: [0.0, 0.8, 1.2]
"""
    )

    cfg, resolved_dir = load_study_config(study_dir)
    assert resolved_dir == study_dir.resolve()
    assert cfg.study.name == "shift_study"
    assert cfg.study.description == "Test study description"
    assert cfg.reference.co_shift == 0.0
    assert list(cfg.sweep.co_shift) == [0.0, 0.8, 1.2]

    # Verify base config was loaded and retained
    assert cfg.infrastructure.data_root is not None
    assert cfg.staging.version is not None

    typed_cfg, spec, study_resolved = load_study(study_dir)
    assert study_resolved == study_dir.resolve()
    assert typed_cfg.model.key == "tech_note_200"
    assert spec["study"]["name"] == "shift_study"
    assert cfg.run.sampler.chains == 8
    assert selected_profiles == ["nominal", "nominal"]


def test_study_config_auxiliary_yaml_overrides(tmp_path):
    """Verify auxiliary YAML files in study directory override base settings."""
    study_dir = tmp_path / "aux_study"
    study_dir.mkdir()

    (study_dir / "study.yaml").write_text(
        """
study:
  name: aux_study
defaults:
  environment: local
"""
    )

    # Auxiliary override file
    (study_dir / "cuts_override.yaml").write_text(
        """
reference:
  custom_cut_key: "custom_value"
"""
    )

    cfg, _ = load_study_config(study_dir)
    assert cfg.reference.custom_cut_key == "custom_value"


def test_expand_study_points_nominal():
    """Verify single baseline point expansion when sweep is empty."""
    ref = {
        "co_cut": "gamma10_v150",
        "ndbd_cutoff": "u1740",
        "co_shift": 0.5,
        "blinded": False,
    }

    points = expand_study_points(reference=ref, sweep=None)
    assert len(points) == 1
    p = points[0]
    assert p.point_id == "nominal"
    assert p.task_id == 0
    assert p.co_cut == "gamma10_v150"
    assert p.co_shift == 0.5
    assert p.blinded is False


def test_expand_study_points_cartesian():
    """Verify multi-axis Cartesian sweep expansion."""
    ref = {
        "co_cut": "gamma10_v150",
        "ndbd_cutoff": "u1740",
        "co_shift": 0.0,
        "blinded": False,
    }
    sweep = {
        "co_shift": [0.0, 0.8],
        "co_cuts": ["gamma10_v150", "v150"],
    }

    points = expand_study_points(reference=ref, sweep=sweep)
    assert len(points) == 4

    p_ids = [p.point_id for p in points]
    assert len(set(p_ids)) == 4

    # Verify task_id assignment
    for i, p in enumerate(points):
        assert p.task_id == i

    # Verify parameter combinations
    combos = [(p.co_shift, p.co_cut) for p in points]
    expected = [
        (0.0, "gamma10_v150"),
        (0.0, "v150"),
        (0.8, "gamma10_v150"),
        (0.8, "v150"),
    ]
    assert combos == expected


def test_study_point_check_inputs(tmp_path, monkeypatch):
    """Verify StudyPoint.check_inputs calculates readiness metrics properly."""
    point = StudyPoint(
        point_id="p0_shift0.8",
        task_id=0,
        co_shift=0.8,
    )

    mock_manifest = {
        "input_dir": "/mock/input",
        "param_dir": "/mock/param",
        "data": {"path": "/mock/input/data.h5", "cached": True},
        "templates": {
            "sourceA": {"path": "/mock/input/sourceA_123.h5", "cached": True},
            "sourceB": {"path": "/mock/input/sourceB_456.h5", "cached": False},
        },
    }

    monkeypatch.setattr(
        "qpym2.studies.point.create_storage_inputs_for_point",
        lambda **kwargs: mock_manifest,
    )

    cfg = _make_cfg(tmp_path)
    report = point.check_inputs(cfg.paths, cfg.stage, cfg.model)

    assert report["point_id"] == "p0_shift0.8"
    assert report["total_templates"] == 2
    assert report["cached_templates"] == 1
    assert report["missing_templates"] == 1
    assert report["missing_template_names"] == ["sourceB"]
    assert report["missing_template_paths"] == ["/mock/input/sourceB_456.h5"]
    assert report["data_cached"] is True
    assert report["is_ready"] is False
    assert report["status"] == "MISSING_INPUTS"


def test_study_orchestrator(tmp_path, monkeypatch):
    """Verify Study check_inputs, missing inputs tracking, and manifest serialization."""
    study_dir = tmp_path / "study_run"
    study_dir.mkdir()

    points = [
        StudyPoint(point_id="p0", task_id=0, co_shift=0.0),
        StudyPoint(point_id="p1", task_id=1, co_shift=0.8),
    ]

    mock_manifests = {
        0.0: {
            "input_dir": "/mock/input",
            "param_dir": "/mock/param",
            "data": {"path": "/mock/input/data.h5", "cached": True},
            "templates": {
                "s1": {"path": "/mock/input/s1.h5", "cached": True},
            },
        },
        0.8: {
            "input_dir": "/mock/input",
            "param_dir": "/mock/param",
            "data": {"path": "/mock/input/data.h5", "cached": False},
            "templates": {
                "s1": {"path": "/mock/input/s1.h5", "cached": False},
            },
        },
    }

    monkeypatch.setattr(
        "qpym2.studies.point.create_storage_inputs_for_point",
        lambda **kwargs: mock_manifests[kwargs["point"].co_shift],
    )

    study = Study(
        name="test_orchestrator",
        cfg=_make_cfg(tmp_path),
        points=points,
        study_dir=study_dir,
        description="Test orchestrator unit test",
    )

    assert len(study) == 2

    # Test check_inputs DataFrame
    df = study.check_inputs()
    assert len(df) == 2
    assert bool(df.loc[0, "is_ready"]) is True
    assert bool(df.loc[1, "is_ready"]) is False

    # Test missing inputs dictionary
    missing = study.get_missing_inputs()
    assert "p0" not in missing
    assert "p1" in missing
    assert "/mock/input/s1.h5" in missing["p1"]
    assert "/mock/input/data.h5" in missing["p1"]

    # Test manifest export
    m_dict = study.to_manifest()
    assert m_dict["study_name"] == "test_orchestrator"
    assert m_dict["n_points"] == 2

    # Test save manifest file
    m_file = study.save_manifest()
    assert m_file.is_file()
    assert m_file == study_dir / "test_orchestrator.manifest"


def test_bm_threshold_study_generates_and_checks_both_model_inputs(tmp_path, monkeypatch):
    """BM threshold inputs include the nominal and alternate-threshold model."""
    study_dir = tmp_path / "bm_threshold_study"
    study_dir.mkdir()
    available_models = {"tech_note_200"}
    generated_models = []

    def mock_create_inputs(*, model, dry_run, **kwargs):
        if not dry_run:
            generated_models.append(model.key)
            available_models.add(model.key)
        cached = model.key in available_models
        return {
            "input_dir": f"/mock/{model.key}/input",
            "param_dir": f"/mock/{model.key}",
            "data": {"path": f"/mock/{model.key}/input/data.h5", "cached": cached},
            "templates": {
                model.key: {
                    "path": f"/mock/{model.key}/input/{model.key}.h5",
                    "cached": cached,
                }
            },
        }

    monkeypatch.setattr("qpym2.studies.point.create_storage_inputs_for_point", mock_create_inputs)
    study = Study(
        name="bm_threshold_study",
        cfg=_make_bm_cfg(tmp_path),
        points=[StudyPoint(point_id="p0", task_id=0)],
        study_dir=study_dir,
        spec={"syst": {"category": "bm_threshold", "model_key_syst": "tech_note_250"}},
    )

    before = study.check_inputs()
    assert bool(before.loc[0, "is_ready"]) is False
    assert before.loc[0, "required_input_models"] == ["tech_note_200", "tech_note_250"]
    missing = study.get_missing_inputs()
    assert missing["p0"] == [
        "/mock/tech_note_250/input/tech_note_250.h5",
        "/mock/tech_note_250/input/data.h5",
    ]

    generated = study.generate_inputs(verbose=False)
    assert generated_models == ["tech_note_250"]
    assert generated["p0"]["models"]["tech_note_200"]["status"] == "SKIPPED"
    assert generated["p0"]["models"]["tech_note_250"]["status"] == "GENERATED"
    assert bool(study.check_inputs().loc[0, "is_ready"]) is True

    manifest_point = study.to_manifest()["points"][0]
    assert set(manifest_point["input_models"]) == {"tech_note_200", "tech_note_250"}


def test_bm_binning_inputs_only_require_nominal_model(tmp_path, monkeypatch):
    """BM-binning variants reuse nominal templates and don't require a second model."""
    study_dir = tmp_path / "bm_binning_study"
    study_dir.mkdir()
    calls = []

    def mock_create_inputs(*, model, dry_run, **kwargs):
        if not dry_run:
            calls.append(model.key)
        return {
            "input_dir": f"/mock/{model.key}/input",
            "param_dir": f"/mock/{model.key}",
            "data": {"path": f"/mock/{model.key}/input/data.h5", "cached": True},
            "templates": {
                model.key: {
                    "path": f"/mock/{model.key}/input/{model.key}.h5",
                    "cached": True,
                }
            },
        }

    monkeypatch.setattr("qpym2.studies.point.create_storage_inputs_for_point", mock_create_inputs)
    study = Study(
        name="bm_binning_study",
        cfg=_make_bm_cfg(tmp_path),
        points=[StudyPoint(point_id="p0", task_id=0)],
        study_dir=study_dir,
        spec={"syst": {"category": "bm_binning"}},
    )

    assert bool(study.check_inputs().loc[0, "is_ready"]) is True
    assert study.generate_inputs(verbose=False)["p0"]["status"] == "SKIPPED"
    assert calls == []


def test_study_check_fits_and_collect_results(tmp_path, monkeypatch):
    """Verify Study check_fits and collect_results aggregation into results.csv and SQLite."""
    import pandas as pd
    from qpym2.storage.backend import write_fit

    study_dir = tmp_path / "fit_study"
    study_dir.mkdir()

    p0 = StudyPoint(point_id="p0", task_id=0, co_shift=0.0)
    p1 = StudyPoint(point_id="p1", task_id=1, co_shift=0.8)

    prefix_p0 = study_dir / "fit_out00000000"
    prefix_p1 = study_dir / "fit_out11111111"

    # Write mock fit for p0
    comps = pd.DataFrame({"integral": [100.0, 5.0]}, index=["co60", "ndbd"])
    write_fit(prefix_p0, table=comps, trace=None, data=None, metadata={"output_uuid": "out00000000"})

    # Monkeypatch get_fit_spec on points
    monkeypatch.setattr(
        p0,
        "get_fit_spec",
        lambda *args, **kwargs: {
            "output_uuid": "out00000000",
            "fit_prefix": str(prefix_p0),
            "h5_path": str(prefix_p0.with_suffix(".h5")),
            "nc_path": str(prefix_p0.with_suffix(".nc")),
            "output_dir": str(study_dir),
        },
    )
    monkeypatch.setattr(
        p1,
        "get_fit_spec",
        lambda *args, **kwargs: {
            "output_uuid": "out11111111",
            "fit_prefix": str(prefix_p1),
            "h5_path": str(prefix_p1.with_suffix(".h5")),
            "nc_path": str(prefix_p1.with_suffix(".nc")),
            "output_dir": str(study_dir),
        },
    )

    study = Study(
        name="test_fits",
        cfg=_make_cfg(tmp_path),
        points=[p0, p1],
        study_dir=study_dir,
    )

    # 1. Check fits status
    status_df = study.check_fits()
    assert bool(status_df.loc[0, "is_fitted"]) is True
    assert status_df.loc[0, "status"] == "FITTED"
    assert bool(status_df.loc[1, "is_fitted"]) is False
    assert status_df.loc[1, "status"] == "PENDING_FIT"

    # 2. Collect results for completed point
    results_df = study.collect_results()
    assert len(results_df) == 1
    assert results_df.loc[0, "point_id"] == "p0"
    assert results_df.loc[0, "output_uuid"] == "out00000000"
    assert results_df.loc[0, "co60_integral"] == 100.0

    # Verify results.csv and SQLite DB exist
    assert (study_dir / "results.csv").is_file()
    assert (study_dir / "test_fits.sqlite").is_file()

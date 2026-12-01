from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pandas as pd

from qpym2.cfg.layout import Layout
from qpym2.cfg.load import Config
from qpym2.cfg.model import Model
from qpym2.cfg.run import Run
from qpym2.cfg.staging import Staging
from qpym2.studies.point import StudyPoint
from qpym2.studies.study import Study
from qpym2.studies.syst_template import (
    check_syst_template_binning,
    collect_syst_template_binning,
    run_syst_template_binning,
)


def _make_config(tmp_path: Path) -> Config:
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
        jags=tmp_path / "jags.h5",
    )
    model = Model(
        key="tech_note_200",
        name="hmu_tech_note",
        roi=(2400.0, 2570.0),
        threshold=200.0,
        bin_size=2.5,
        smooth=None,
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


def test_template_binning_study_requires_inputs_for_each_width(tmp_path):
    cfg = _make_config(tmp_path)
    study = Study(
        name="bin_size",
        cfg=cfg,
        points=[StudyPoint(point_id="nominal", model_key=cfg.model_key)],
        study_dir=tmp_path / "study",
        spec={"syst": {"category": "bin_size", "bin_sizes": [1.0, 2.5, 5.0, 10.0]}},
    )

    models = study._required_input_models(study.points[0])

    assert [model.bin_size for model in models] == [2.5, 1.0, 5.0, 10.0]
    assert len({model.key for model in models}) == 4
    assert len({str(model.coords) for model in models}) == 4


class _Trace:
    def __init__(self):
        samples = np.linspace(1.0, 6.0, 100).reshape(1, -1)
        self.posterior = {
            "ndbd": SimpleNamespace(values=samples),
            "co60": SimpleNamespace(values=samples + 1.0),
        }


def test_template_binning_fits_use_width_specific_templates_and_edges(tmp_path, monkeypatch):
    cfg = _make_config(tmp_path)
    point = StudyPoint(
        point_id="nominal",
        task_id=0,
        model_key=cfg.model_key,
        co_shift=1.0,
    )
    setup_widths = []
    fit_width_shapes = []
    nominal_priors = [
        ("normal", {"mu": 100.0, "sigma": 10.0}),
        ("flat", {"lower": 0.0, "upper": 100.0}),
    ]
    event_data = np.array([[0.25, 0.25], [0.75, 0.75]])

    def fake_setup_storage_fit(*, model, **kwargs):
        setup_widths.append(model.bin_size)
        n_bins = {1.0: 4, 2.5: 2, 5.0: 1, 10.0: 1}[model.bin_size]
        hist = np.full((n_bins, n_bins), 1.0 / (n_bins * n_bins))
        comps = pd.DataFrame(
            {
                "integral": [100.0, 5.0],
                "pdf_hist": [hist.copy(), hist.copy()],
                "prior": nominal_priors.copy(),
            },
            index=["co60", "ndbd"],
        )
        edges = np.linspace(0.0, 1.0, n_bins + 1)
        return {"data": event_data.copy(), "fit_comps": comps, "edges": [edges, edges]}

    def fake_fit(data, comps, xedges, yedges):
        expected = (len(xedges) - 1, len(yedges) - 1)
        fit_width_shapes.append(comps["pdf_hist"].iloc[0].shape)
        assert comps["pdf_hist"].iloc[0].shape == expected
        assert comps["pdf_hist"].iloc[1].shape == expected
        assert comps["prior"].tolist() == nominal_priors
        np.testing.assert_array_equal(data, event_data)
        return _Trace()

    monkeypatch.setattr(
        "qpym2.studies.syst_template.storage_fits.setup_storage_fit",
        fake_setup_storage_fit,
    )
    monkeypatch.setattr("qpym2.studies.syst_template.load_bias_popt", lambda **kwargs: None)
    monkeypatch.setattr("qpym2.studies.syst_template.patch_pymc_parallel", lambda: None)

    csv_path, h5_path = run_syst_template_binning(
        point=point,
        paths=cfg.paths,
        stage=cfg.stage,
        model=cfg.model,
        study_dir=tmp_path / "study",
        run=cfg.run,
        bin_sizes=[1.0, 2.5, 5.0, 10.0],
        fit_fn=fake_fit,
        verbose=False,
    )

    assert setup_widths == [2.5, 1.0, 5.0, 10.0]
    assert fit_width_shapes == [(4, 4), (2, 2), (1, 1), (1, 1)]
    assert pd.read_csv(csv_path)["bin_size"].tolist() == [1.0, 2.5, 5.0, 10.0]
    with h5py.File(h5_path, "r") as h5f:
        assert h5f["ndbd_samples"].shape == (4, 100)
        np.testing.assert_allclose(h5f.attrs["bin_sizes"], [1.0, 2.5, 5.0, 10.0])
        assert h5f.attrs["template_binning_schema"] == "width_specific_storage_v1"

    status = check_syst_template_binning(point, tmp_path / "study", bin_sizes=[1.0, 2.5, 5.0, 10.0])
    assert status["is_completed"]
    changed_status = check_syst_template_binning(point, tmp_path / "study", bin_sizes=[1.0, 5.0])
    assert not changed_status["is_completed"]

    monkeypatch.setattr(
        "qpym2.studies.syst_template.resolve_nominal_posterior",
        lambda *args, **kwargs: np.linspace(1.0, 6.0, 100),
    )
    monkeypatch.setattr("qpym2.studies.syst_template.load_bias_popt", lambda *args, **kwargs: None)
    study = Study(
        name="bin_size_test",
        cfg=cfg,
        points=[point],
        study_dir=tmp_path / "study",
        spec={"syst": {"category": "bin_size", "bin_sizes": [1.0, 2.5, 5.0, 10.0]}},
    )
    shuffled_rows = pd.read_csv(csv_path).iloc[::-1].reset_index(drop=True)
    collected = collect_syst_template_binning(
        study, point, shuffled_rows, calib_dict={}, nominal_post=None, verbose=False
    )
    assert collected["reference_bin_size"] == 2.5
    assert collected["envelope_bin_sizes"] == [1.0, 5.0, 10.0]
    assert set(collected["per_bin_size"]) == {"1.0", "2.5", "5.0", "10.0"}

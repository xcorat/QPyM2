from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from qpym2.studies.assembly import expand_study_points
from qpym2.studies import fit_validation


def test_fit_validation_sweep_expands_model_and_shift_grid():
    points = expand_study_points(
        reference={"co_cut": "gamma10_v150", "ndbd_cutoff": "u1740", "co_shift": 1.0},
        sweep={
            "co_cut": [None, "gamma10", "v150", "gamma10_v150"],
            "ndbd_cutoff": [None, "u1775", "u1740"],
            "co_shift": [0.0, 0.3, 0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0],
        },
        default_model_key="tech_note_200",
    )

    assert len(points) == 108
    assert len({point.point_id for point in points}) == 108
    assert {point.co_cut for point in points} == {None, "gamma10", "v150", "gamma10_v150"}
    assert {point.ndbd_cutoff for point in points} == {None, "u1775", "u1740"}
    assert {point.co_shift for point in points} == {
        0.0,
        0.3,
        0.5,
        0.8,
        1.0,
        1.2,
        1.5,
        1.8,
        2.0,
    }


def test_run_fit_validation_toys_uses_reference_modes_and_reports_progress(
    tmp_path, monkeypatch, capsys
):
    class Trace:
        def __init__(self, value):
            self.posterior = {
                "bkg": SimpleNamespace(values=np.full((1, 4), value)),
                "ndbd": SimpleNamespace(values=np.full((1, 4), value)),
            }
            self.log_likelihood = SimpleNamespace(pik=SimpleNamespace(values=np.full((1, 4), -2.0)))

    fit_comps = pd.DataFrame(
        {"pdf_hist": [np.ones((2, 2)), np.ones((2, 2))]},
        index=["bkg", "ndbd"],
    )
    point = SimpleNamespace(
        point_id="grid_point",
        task_id=0,
        model_key="tech_note_200",
        co_shift=1.0,
        ndbd_shift=0.0,
        co_cut="gamma10_v150",
        ndbd_cutoff="u1740",
        get_fit_spec=lambda *args, **kwargs: {"fit_prefix": str(tmp_path / "reference")},
    )
    model = SimpleNamespace(h2uv=object())
    run = SimpleNamespace(draws=4, tune=2, chains=1, single_core=True, target_accept=0.9)
    sample_seeds = []

    monkeypatch.setattr(
        fit_validation,
        "read_fit",
        lambda _: (fit_comps, Trace(2.0), None, {}),
    )
    monkeypatch.setattr(
        fit_validation,
        "get_empty_hist",
        lambda _: (np.zeros((2, 2)), np.array([0, 1, 2]), np.array([0, 1, 2])),
    )
    monkeypatch.setattr(fit_validation, "_get_stats", lambda values: {"mode": float(values[0])})
    monkeypatch.setattr(fit_validation, "get_sum_hist", lambda comps, norms: np.ones((2, 2)))
    monkeypatch.setattr(fit_validation, "sample_hist", lambda *args: np.array([[0.5, 0.5]]))
    monkeypatch.setattr(fit_validation, "extract_logp_mode", lambda _: -2.0)

    def fake_fit(data, comps, xedges, yedges, run, seed):
        sample_seeds.append(seed)
        return Trace(1.0)

    output = fit_validation.run_fit_validation_toys(
        point=point,
        paths=None,
        stage=None,
        model=model,
        study_dir=tmp_path,
        run=run,
        n_toys=2,
        seed=10,
        fit_fn=fake_fit,
    )

    assert Path(output).is_file()
    result = pd.read_csv(output)
    assert result["bkg_truth"].tolist() == [2.0, 2.0]
    assert result["bkg_mode"].tolist() == [1.0, 1.0]
    assert sample_seeds == [11, 12]
    assert "nfits done: 2/2" in capsys.readouterr().out

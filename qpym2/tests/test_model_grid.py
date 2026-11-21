import importlib
from types import SimpleNamespace

from omegaconf import OmegaConf

from qpym2.cfg.config_builders import get_model_cut_dicts
from qpym2.cfg.model_utils import build_model_grid


def test_get_model_cut_dicts_extracts_only_available_mappings():
    cfg = OmegaConf.create(
        {
            "cuts": {
                "co_cuts": {"co": "co expression"},
                "ndbd_cutoff": {"ndbd": "ndbd expression"},
            }
        }
    )

    assert get_model_cut_dicts(cfg) == (
        {"co": "co expression"},
        {"ndbd": "ndbd expression"},
    )
    assert get_model_cut_dicts(OmegaConf.create({})) == (None, None)


def test_build_model_grid_preserves_coordinate_and_flattened_order(monkeypatch):
    params = importlib.import_module("qpym2.fit.params")
    calls = []

    def fake_model_cfg(h2uv_model, **kwargs):
        calls.append(kwargs)
        return f"{kwargs['ndbd_cutoff']}|{kwargs['co_cut']}|{kwargs['co_shift']}"

    monkeypatch.setattr(params, "model_cfg", fake_model_cfg)
    h2uv_model = SimpleNamespace(smooth=False)
    co_cuts = ["co-a", "co-b"]
    ndbd_cutoffs = ["ndbd-a", "ndbd-b"]
    co_shifts = [0.0, 0.8]

    grid = build_model_grid(
        h2uv_model,
        co_cuts,
        ndbd_cutoffs,
        co_shifts,
        co_cuts_dict={"co-a": "cut a", "co-b": "cut b"},
        ndbd_cuts_dict={"ndbd-a": "cut c", "ndbd-b": "cut d"},
        skip_roi=(2515, 2540),
        blinded=True,
    )

    assert list(grid.coords) == ["ndbd_cutoff", "co_cuts", "co_shift"]
    expected = [
        f"{ndbd}|{co}|{shift}" for co in co_cuts for ndbd in ndbd_cutoffs for shift in co_shifts
    ]
    assert grid.cfg.values.flatten().tolist() == expected
    assert all(call["smooth"] is False for call in calls)
    assert all(call["skip_roi"] == (2515, 2540) for call in calls)
    assert all(call["blinded"] is True for call in calls)
    assert calls[0]["co_cuts_dict"] == {
        "co-a": "cut a",
        "co-b": "cut b",
    }
    assert calls[0]["ndbd_cuts_dict"] == {
        "ndbd-a": "cut c",
        "ndbd-b": "cut d",
    }

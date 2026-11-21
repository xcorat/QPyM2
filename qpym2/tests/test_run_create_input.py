from types import SimpleNamespace

import numpy as np

from qpym2.run import run_create_input


def test_main_passes_resolved_settings_and_runs_each_fit(monkeypatch):
    args = SimpleNamespace(
        environment="local",
        analysis="base",
        model_key="tech_note_200",
        co_cut="co-a",
        ndbd_cutoff="ndbd-a",
        co_shifts=[0.8, 1.0],
        blinded=False,
    )
    config = object()
    fit_cfgs = [
        {"name": "fit-a"},
        {"name": "fit-b"},
    ]
    fit_models = SimpleNamespace(cfg=SimpleNamespace(values=np.array(fit_cfgs, dtype=object)))
    context = ("jags.h5", {"outpath": "staging"}, {"outdir": "fits"}, object())
    cut_dicts = ({"co-a": "co expression"}, {"ndbd-a": "ndbd expression"})
    grid_calls = []
    input_calls = []

    monkeypatch.setattr(run_create_input, "parse_args", lambda: args)
    monkeypatch.setattr(run_create_input, "get_config", lambda **kwargs: config)
    monkeypatch.setattr(run_create_input, "_build_input_context", lambda cfg, model_key: context)
    monkeypatch.setattr(run_create_input, "get_model_cut_dicts", lambda cfg: cut_dicts)

    def fake_build_model_grid(*grid_args, **grid_kwargs):
        grid_calls.append((grid_args, grid_kwargs))
        return fit_models

    monkeypatch.setattr(run_create_input, "build_model_grid", fake_build_model_grid)
    monkeypatch.setattr(
        run_create_input,
        "create_input",
        lambda *call_args, **call_kwargs: input_calls.append((call_args, call_kwargs)),
    )

    run_create_input.main()

    assert grid_calls[0][0][1:] == (["co-a"], ["ndbd-a"], [0.8, 1.0])
    assert grid_calls[0][1] == {
        "co_cuts_dict": cut_dicts[0],
        "ndbd_cuts_dict": cut_dicts[1],
    }
    assert [call[0][0] for call in input_calls] == fit_cfgs
    assert all(call[0][1:] == (context[1], context[0]) for call in input_calls)
    assert all(call[1]["write_cfg"] == context[2] for call in input_calls)
    assert input_calls[0][1]["hist_cache"] is input_calls[1][1]["hist_cache"]

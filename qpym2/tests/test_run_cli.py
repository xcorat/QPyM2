import argparse

from omegaconf import OmegaConf

from qpym2.cfg.point import Point
from qpym2.cfg.run import Run
from qpym2.run._cli import (
    add_config_args,
    add_fit_args,
    add_model_point_args,
    add_point_args,
    add_sampler_args,
    load_from_args,
    point_from_args,
    resolve_run_args,
    resolve_sampler_args,
    sampler_overrides_from_args,
)


def test_shared_config_and_model_arguments():
    parser = argparse.ArgumentParser()
    add_config_args(parser)
    add_fit_args(parser)
    add_model_point_args(
        parser,
        model_default="default",
        co_cut_default="gamma10_v150",
        ndbd_cutoff_default="u1740",
    )

    args = parser.parse_args(
        ["-e", "nersc", "-a", "base", "-m", "tech_note_200", "--execution-profile", "nominal"]
    )

    assert args.environment == "nersc"
    assert args.analysis == "base"
    assert args.model_key == "tech_note_200"
    assert args.co_cut == "gamma10_v150"
    assert args.ndbd_cutoff == "u1740"
    assert args.execution_profile == "nominal"
    assert args.prior_width is None
    assert args.mkchain_samples is None


def test_sampler_args_inherit_config_and_accept_overrides():
    parser = argparse.ArgumentParser()
    add_sampler_args(parser)
    cfg = OmegaConf.create(
        {
            "run": {
                "sampler": {
                    "chains": 8,
                    "draws": 20000,
                    "tune": 1000,
                    "target_accept": 0.9,
                },
                "single_core": False,
            },
            "fit": {"save_trace": False},
        }
    )

    inherited = resolve_sampler_args(parser.parse_args([]), cfg)
    assert inherited == {
        "chains": 8,
        "draws": 20000,
        "tune": 1000,
        "target_accept": 0.9,
        "single_core": False,
        "save_trace": False,
    }

    args = parser.parse_args(
        [
            "--chains",
            "4",
            "--draws",
            "5000",
            "--tune",
            "200",
            "--target-accept",
            "0.95",
            "--single-core",
            "--save-trace",
        ]
    )
    overridden = resolve_sampler_args(args, cfg)
    assert overridden == {
        "chains": 4,
        "draws": 5000,
        "tune": 200,
        "target_accept": 0.95,
        "single_core": True,
        "save_trace": True,
    }


def test_resolve_run_args_and_point_from_args():
    parser = argparse.ArgumentParser()
    add_model_point_args(parser)
    add_sampler_args(parser)
    parser.add_argument("--co-shift", type=float, default=0.0)
    parser.add_argument("--ndbd-shift", type=float, default=0.0)
    parser.add_argument("--blinded", action="store_true", default=False)
    parser.add_argument("--skip-roi", nargs=2, type=float, default=None)
    parser.add_argument("--suffix", default=None)

    base_run = Run(chains=8, draws=20000, tune=1000, target_accept=0.9)
    empty_args = parser.parse_args([])
    assert resolve_run_args(empty_args, base_run) == base_run
    assert point_from_args(empty_args) == Point()

    custom_args = parser.parse_args(
        [
            "--co-cut",
            "None",
            "--ndbd-cutoff",
            "u1740",
            "--co-shift",
            "0.8",
            "--blinded",
            "--skip-roi",
            "2515",
            "2535",
            "--suffix",
            "d40k",
            "--chains",
            "4",
            "--save-trace",
        ]
    )
    resolved_run = resolve_run_args(custom_args, base_run)
    assert resolved_run.chains == 4
    assert resolved_run.draws == 20000
    assert resolved_run.save_trace is True

    pt = point_from_args(custom_args)
    assert pt == Point(
        co_cut=None,
        ndbd_cutoff="u1740",
        co_shift=0.8,
        ndbd_shift=0.0,
        skip_roi=(2515.0, 2535.0),
        blinded=True,
        suffix="d40k",
    )


def test_load_from_args():
    parser = argparse.ArgumentParser()
    add_config_args(parser)
    add_fit_args(parser)
    add_model_point_args(parser)

    args = parser.parse_args(["-e", "local", "-a", "base", "-m", "tech_note_250"])
    cfg = load_from_args(args)
    assert cfg.model.key == "tech_note_250"
    assert cfg.model.threshold == 250.0
    assert cfg.run.chains == 8


def test_point_args_and_boolean_optional_sampler_flags():
    parser = argparse.ArgumentParser()
    add_config_args(parser)
    add_fit_args(parser)
    add_model_point_args(parser)
    add_point_args(parser, include_suffix=True)
    add_sampler_args(parser)

    base_run = Run(chains=8, draws=20000, tune=1000, single_core=True, save_trace=True)
    args = parser.parse_args(
        [
            "--staging",
            "default",
            "-o",
            "run.sampler.chains=4",
            "--blinded",
            "custom_ds",
            "--no-save-trace",
            "--no-single-core",
            "--co-shift=-0.5",
        ]
    )
    assert args.staging == "default"
    assert args.overrides == ["run.sampler.chains=4"]
    assert sampler_overrides_from_args(args) == {"single_core": False, "save_trace": False}

    resolved = resolve_run_args(args, base_run)
    assert resolved.single_core is False
    assert resolved.save_trace is False

    pt = point_from_args(args)
    assert pt.blinded == "custom_ds"
    assert pt.co_shift == -0.5

    flag_args = parser.parse_args(["--blinded", "--suffix", "d40k"])
    pt_flag = point_from_args(flag_args)
    assert pt_flag.blinded is True
    assert pt_flag.suffix == "d40k"

    cfg = load_from_args(parser.parse_args(["-e", "local", "-o", "run.sampler.chains=4"]))
    assert cfg.run.chains == 4

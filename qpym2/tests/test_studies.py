"""Pure unit tests for revamped ``qpym2.studies`` (regular ``type: fit`` workflows)."""

import json
from pathlib import Path
import sqlite3
import subprocess

import arviz as az
import numpy as np
import pandas as pd
import pytest

from qpym2.run import (
    run_create_inputs,
    run_fit,
    run_study_batch,
    run_study_collect,
    run_study_local,
)
from qpym2.storage.backend import write_fit
from qpym2.storage.inputs import create_storage_inputs_for_point
from qpym2.studies import (
    Study,
    assemble_study,
    build_study_plan,
    derive_point_seed,
    emit_plan_commands,
    emit_slurm_scripts,
    load_study,
    resolve_study_dir,
    run_plan_local,
    submit_slurm_scripts,
)
from qpym2.studies.config import expand_study_points


def _write_dummy_jags(jags_path: Path) -> Path:
    jags_path.parent.mkdir(parents=True, exist_ok=True)
    chains = pd.DataFrame(
        {
            "60Co": [100.0, 102.0, 101.0, 103.0],
            "238U": [50.0, 51.0, 52.0, 51.0],
            "232Th": [30.0, 31.0, 32.0, 31.0],
            "40K": [20.0, 21.0, 22.0, 21.0],
        }
    )
    mc_data = pd.DataFrame(
        {
            "MCName": ["60Co", "238U", "232Th", "40K"],
            "FileName": ["60Co.root", "238U.root", "232Th.root", "40K.root"],
        }
    )
    chains.to_hdf(str(jags_path), key="MCMC_Chains", mode="w")
    mc_data.to_hdf(str(jags_path), key="MC_Data", mode="a")
    return jags_path


def _write_fit_study_yaml(
    study_dir: Path,
    *,
    name: str = "unit_fit_study",
    body: str = "",
) -> Path:
    study_dir.mkdir(parents=True, exist_ok=True)
    text = body or (
        f"study:\n"
        f"  name: {name}\n"
        f"  type: fit\n"
        f'  description: "Unit test regular fit study"\n\n'
        f"defaults:\n"
        f"  environment: local\n"
        f"  staging: default\n"
        f"  analysis: base\n"
        f"  execution_profile: nominal\n"
        f"  model_key: tech_note_200\n\n"
        f"reference:\n"
        f"  model_key: tech_note_200\n"
        f"  co_cut: gamma10_v150\n"
        f"  ndbd_cutoff: u1740\n"
        f"  co_shift: 1.0\n"
        f"  ndbd_shift: 0.0\n"
        f"  blinded: false\n"
    )
    yaml_path = study_dir / "study.yaml"
    yaml_path.write_text(text, encoding="utf-8")
    return yaml_path


def _data_overrides(tmp_path: Path) -> list[str]:
    data_root = tmp_path / "data_root"
    jags_path = _write_dummy_jags(data_root / "BM_1ton" / "fit" / "Output" / "default" / "Out.h5")
    return [
        f"infrastructure.data_root={data_root}",
        f"infrastructure.cuore_data_root={data_root}",
        f"infrastructure.data_files.jags_output={jags_path}",
    ]


def _materialize_inputs_for_plan(cfg, plan) -> None:
    """Populate real HDF5 templates and observed data for all input tasks without PyROOT."""
    edges = [np.linspace(1690.0, 1820.0, 5), np.linspace(0.0, 400.0, 5)]
    dummy_hist = np.full((4, 4), 2.0, dtype=float)
    dummy_events = np.array([[1730.0, 180.0], [1740.0, 210.0]], dtype=float)

    for task in plan.input_tasks:
        create_storage_inputs_for_point(
            paths=cfg.paths,
            stage=cfg.stage,
            model=cfg.get_model(task.model_key),
            point=task.point,
            overwrite=True,
            read_hist_fn=lambda *a, **k: (dummy_hist.copy(), *edges),
            read_evlist_fn=lambda *a, **k: dummy_events.copy(),
        )


def test_resolve_study_dir(tmp_path):
    sdir = tmp_path / "custom_study"
    sdir.mkdir()
    assert resolve_study_dir(sdir) == sdir.resolve()
    with pytest.raises(FileNotFoundError):
        resolve_study_dir(tmp_path / "missing_study")


def test_config_validation_rejects_legacy_unknown_and_dual_expansion(tmp_path):
    ovs = _data_overrides(tmp_path)

    alias_dir = tmp_path / "alias_study"
    _write_fit_study_yaml(
        alias_dir,
        body="study:\n  name: a\n  type: fit\nsweep:\n  co_shifts: [0.0, 0.8]\n",
    )
    with pytest.raises(ValueError, match="Unsupported legacy key 'co_shifts'"):
        load_study(alias_dir, overrides=ovs)

    models_alias = tmp_path / "models_alias"
    _write_fit_study_yaml(
        models_alias,
        body="study:\n  name: a\n  type: fit\ndefaults:\n  models: tech_note_200\n",
    )
    with pytest.raises(ValueError, match="Unsupported legacy key 'models'"):
        load_study(models_alias, overrides=ovs)

    save_traces_alias = tmp_path / "traces_alias"
    _write_fit_study_yaml(
        save_traces_alias,
        body="study:\n  name: a\n  type: fit\nfit:\n  save_traces: true\n",
    )
    with pytest.raises(ValueError, match="Unsupported legacy key 'save_traces'"):
        load_study(save_traces_alias, overrides=ovs)

    unknown_key = tmp_path / "unknown_key"
    _write_fit_study_yaml(
        unknown_key,
        body="study:\n  name: a\n  type: fit\nextra_block:\n  foo: 1\n",
    )
    with pytest.raises(ValueError, match="Unknown key 'extra_block'"):
        load_study(unknown_key, overrides=ovs)

    dual_dir = tmp_path / "dual"
    _write_fit_study_yaml(
        dual_dir,
        body=(
            "study:\n  name: a\n  type: fit\n"
            "sweep:\n  co_shift: [0.0, 0.8]\n"
            "points:\n  - co_shift: 1.0\n"
        ),
    )
    with pytest.raises(ValueError, match="not both"):
        load_study(dual_dir, overrides=ovs)

    for future_type in ("toy", "syst", "combine"):
        fdir = tmp_path / f"future_{future_type}"
        _write_fit_study_yaml(fdir, body=f"study:\n  name: f\n  type: {future_type}\n")
        with pytest.raises(NotImplementedError):
            load_study(fdir, overrides=ovs)

    bad_type = tmp_path / "bad_type"
    _write_fit_study_yaml(bad_type, body="study:\n  name: b\n  type: unknown_kind\n")
    with pytest.raises(ValueError, match="Unknown study.type"):
        load_study(bad_type, overrides=ovs)


def test_load_study_overrides_and_run_precedence(tmp_path):
    """Verify struct-safe override splitting and strict Run precedence."""
    sdir = tmp_path / "prec_study"
    _write_fit_study_yaml(
        sdir,
        body=(
            "study:\n"
            "  name: prec_study\n"
            "  type: fit\n"
            "defaults:\n"
            "  environment: local\n"
            "  analysis: base\n"
            "  execution_profile: nominal\n"
            "  model_key: tech_note_200\n"
            "reference:\n"
            "  co_cut: gamma10_v150\n"
            "  ndbd_cutoff: u1740\n"
            "  co_shift: 1.0\n"
            "fit:\n"
            "  chains: 4\n"
            "  save_trace: true\n"
        ),
    )
    ovs = _data_overrides(tmp_path) + [
        "reference.co_shift=0.8",
        "run.sampler.draws=5000",
    ]
    study = assemble_study(sdir, overrides=ovs)

    assert study.spec.reference.point.co_shift == 0.8
    assert study.spec.hydra_overrides == tuple(ovs[:3] + ["run.sampler.draws=5000"])
    # execution_profiles (draws=5000, tune=1000) < fit: (chains=4, save_trace=True) < CLI
    plan_default = study.plan()
    assert plan_default.effective_run.chains == 4
    assert plan_default.effective_run.draws == 5000
    assert plan_default.effective_run.tune == 1000
    assert plan_default.effective_run.save_trace is True

    plan_cli = study.plan(chains=2, save_trace=False)
    assert plan_cli.effective_run.chains == 2
    assert plan_cli.effective_run.draws == 5000
    assert plan_cli.effective_run.save_trace is False


def test_expand_points_order_independent_id_seed_and_explicit():
    ref = {"model_key": "tech_note_200", "co_cut": "gamma10_v150", "co_shift": 0.0}

    _, nom_pts = expand_study_points(ref)
    assert len(nom_pts) == 1
    assert nom_pts[0].point_id == "nominal"

    _, pts_ab = expand_study_points(
        ref, sweep={"co_shift": [0.0, 0.8], "co_cut": ["v150", "gamma10_v150"]}
    )
    _, pts_ba = expand_study_points(
        ref, sweep={"co_cut": ["v150", "gamma10_v150"], "co_shift": [0.0, 0.8]}
    )
    assert [p.point_id for p in pts_ab] == [p.point_id for p in pts_ba]
    assert [derive_point_seed(123, p.point_id) for p in pts_ab] == [
        derive_point_seed(123, p.point_id) for p in pts_ba
    ]

    # Arbitrary expression gets sanitized and hash-disambiguated
    _, expr_pts = expand_study_points(ref, sweep={"co_cut": ["v>150 && e1>100"]})
    assert "/" not in expr_pts[0].point_id
    assert ">" not in expr_pts[0].point_id

    # Explicit points list
    _, exp_pts = expand_study_points(
        ref,
        explicit_points=[
            {"co_shift": -0.5, "suffix": "neg"},
            {"co_shift": 1.0, "blinded": "ds_alt"},
        ],
    )
    assert len(exp_pts) == 2
    assert exp_pts[0].point.co_shift == -0.5
    assert exp_pts[1].point.blinded == "ds_alt"

    # Duplicate point rejected
    with pytest.raises(ValueError, match="Duplicate"):
        expand_study_points(ref, sweep={"co_shift": [0.0, 0.0]})


def test_build_study_plan_dedup_cache_manifest_and_cli_roundtrip(tmp_path):
    """Verify input deduplication, cache states, manifest UTC timestamp, and CLI round-trip."""
    sdir = tmp_path / "plan_study"
    _write_fit_study_yaml(
        sdir,
        body=(
            "study:\n"
            "  name: plan_study\n"
            "  type: fit\n"
            "defaults:\n"
            "  environment: local\n"
            "  analysis: base\n"
            "  execution_profile: nominal\n"
            "  model_key: tech_note_200\n"
            "reference:\n"
            "  model_key: tech_note_200\n"
            "  co_cut: gamma10_v150\n"
            "  ndbd_cutoff: u1740\n"
            "  co_shift: 0.0\n"
            "points:\n"
            "  - co_shift: -0.5\n"
            "    suffix: pass_a\n"
            "  - co_shift: -0.5\n"
            "    suffix: pass_b\n"
            "  - co_shift: 0.8\n"
            "fit:\n"
            "  chains: 2\n"
            "  draws: 200\n"
            "  tune: 20\n"
            "  save_trace: true\n"
            "  seed: 77\n"
        ),
    )
    cfg, spec, _ = load_study(sdir, overrides=_data_overrides(tmp_path))
    plan = build_study_plan(cfg, spec)

    # First two points differ only in suffix -> deduplicated to 2 input tasks for 3 fit tasks
    assert len(plan.points) == 3
    assert len(plan.input_tasks) == 2
    assert len(plan.fit_tasks) == 3
    assert all(t.status == "PENDING" for t in plan.input_tasks)
    assert all(t.status == "PENDING" for t in plan.fit_tasks)

    # CLI command round-trip parsing (including negative co_shift)
    for in_task in plan.input_tasks:
        parsed = run_create_inputs.parse_args(list(in_task.command[3:]))
        assert parsed.model_key == in_task.model_key
        assert parsed.co_shift == in_task.point.co_shift
    for fit_task in plan.fit_tasks:
        parsed = run_fit.parse_args(list(fit_task.command[3:]))
        assert parsed.model_key == fit_task.model_key
        assert parsed.co_shift == fit_task.point.co_shift
        assert parsed.suffix == fit_task.point.suffix
        assert parsed.chains == 2
        assert parsed.draws == 200
        assert parsed.save_trace is True
        assert parsed.seed == fit_task.seed

    # Materialize inputs -> input tasks become CACHED
    _materialize_inputs_for_plan(cfg, plan)
    plan_after_in = build_study_plan(cfg, spec)
    assert all(t.status == "CACHED" for t in plan_after_in.input_tasks)

    # Write a low-draw / traceless fit for task 0 -> STALE; valid fit with trace for task 1 -> CACHED
    f0 = plan_after_in.fit_tasks[0]
    f1 = plan_after_in.fit_tasks[1]
    comps_df = pd.DataFrame({"integral": [10.0, 2.0]}, index=["co60", "ndbd"])
    write_fit(
        f0.metadata["fit_prefix"],
        table=comps_df,
        metadata={"output_uuid": f0.metadata["output_uuid"], "mcmc": {"draws": 50, "chains": 2}},
    )
    trace1 = az.from_dict(
        posterior={"co60": [[9.0, 11.0]], "ndbd": [[1.0, 3.0]]},
        log_likelihood={"pik": [[-5.0, -4.5]]},
    )
    write_fit(
        f1.metadata["fit_prefix"],
        table=comps_df,
        trace=trace1,
        metadata={"output_uuid": f1.metadata["output_uuid"], "mcmc": {"draws": 200, "chains": 2}},
        save_trace=True,
    )

    plan_mixed = build_study_plan(cfg, spec)
    assert [t.status for t in plan_mixed.fit_tasks] == ["STALE", "CACHED", "PENDING"]
    assert [t.task_id for t in plan_mixed.pending_tasks("fits")] == [
        f0.task_id,
        plan_mixed.fit_tasks[2].task_id,
    ]
    assert len(plan_mixed.pending_tasks("fits", force=True)) == 3

    manifest = plan_mixed.to_manifest_dict()
    assert manifest["created_at"].endswith("+00:00")
    assert manifest["effective_run"]["save_trace"] is True
    assert set(manifest["stages"]) == {"inputs", "fits"}

    study = Study(cfg=cfg, spec=spec, study_dir=sdir)
    mpath = study.save_manifest()
    assert mpath.is_file()
    saved_manifest = json.loads(mpath.read_text(encoding="utf-8"))
    assert saved_manifest["study_name"] == "plan_study"


def test_run_plan_local_shared_cache_fail_fast_and_collect(tmp_path, monkeypatch):
    """Test local execution, shared hist_cache, missing-inputs guard, and collect_fits."""
    sdir = tmp_path / "exec_study"
    _write_fit_study_yaml(
        sdir,
        body=(
            "study:\n"
            "  name: exec_study\n"
            "  type: fit\n"
            "defaults:\n"
            "  environment: local\n"
            "  analysis: base\n"
            "  execution_profile: nominal\n"
            "  model_key: tech_note_200\n"
            "reference:\n"
            "  model_key: tech_note_200\n"
            "  co_cut: gamma10_v150\n"
            "  ndbd_cutoff: u1740\n"
            "sweep:\n"
            "  co_shift: [0.0, 0.8]\n"
            "fit:\n"
            "  chains: 2\n"
            "  draws: 100\n"
            "  tune: 10\n"
            "  save_trace: true\n"
            "  seed: 101\n"
        ),
    )
    study = assemble_study(sdir, overrides=_data_overrides(tmp_path))
    plan = study.plan()

    # Running fits before inputs must fail fast
    with pytest.raises(RuntimeError, match="required inputs are missing"):
        run_plan_local(study.cfg, study.spec, plan, stages=("fits",))

    # Spy on hist_cache passed to create_storage_inputs_for_point
    seen_caches = []

    def mock_create_inputs(**kwargs):
        seen_caches.append(kwargs["hist_cache"])
        edges = [np.linspace(1690.0, 1820.0, 5), np.linspace(0.0, 400.0, 5)]
        return create_storage_inputs_for_point(
            **{
                **kwargs,
                "read_hist_fn": lambda *a, **k: (np.ones((4, 4), dtype=float), *edges),
                "read_evlist_fn": lambda *a, **k: np.array([[1730.0, 180.0]], dtype=float),
            }
        )

    monkeypatch.setattr(
        "qpym2.studies.executor.create_storage_inputs_for_point",
        mock_create_inputs,
    )

    from qpym2.storage import fits as storage_fits

    real_setup = storage_fits.setup_storage_fit
    comps_df = pd.DataFrame({"integral": [120.0, 4.0]}, index=["co60", "ndbd"])
    edges = [np.linspace(1690.0, 1820.0, 5), np.linspace(0.0, 400.0, 5)]

    def mock_setup(*args, **kwargs):
        if kwargs.get("dry_run"):
            return real_setup(*args, **kwargs)
        preview = real_setup(*args, **{**kwargs, "dry_run": True})
        return {
            **preview,
            "pymc_model": "mock_pymc",
            "fit_comps": comps_df.copy(),
            "data": np.array([[1730.0, 180.0]], dtype=float),
            "edges": edges,
        }

    monkeypatch.setattr(storage_fits, "setup_storage_fit", mock_setup)

    seen_seeds = []

    def mock_sample(pymc_model, run_obj, *, seed=None):
        seen_seeds.append(seed)
        return az.from_dict(
            posterior={"co60": [[118.0, 122.0]], "ndbd": [[1.0, 3.0]]},
            log_likelihood={"pik": [[-12.0, -11.0]]},
            sample_stats={"diverging": [[False, False]]},
        )

    exec_res = study.run(sample_fn=mock_sample)
    assert len(seen_caches) == 2
    assert seen_caches[0] is seen_caches[1]
    assert all(r["status"] == "completed" for r in exec_res["fits"].values())
    assert seen_seeds == [t.seed for t in plan.fit_tasks]

    # Collect results into results.csv and SQLite
    df = study.collect()
    assert len(df) == 2
    assert set(df["point_id"]) == {p.point_id for p in study.points}
    assert "ndbd_mean" in df.columns
    assert "co60_integral" in df.columns
    assert "n_divergences" in df.columns
    assert (study.paths["results_csv"]).is_file()

    with sqlite3.connect(study.paths["sqlite"]) as conn:
        rows = conn.execute(
            "SELECT point_id, study_name, roi_dir, thr_dir, coord_bin_dir, output_uuid, status, summary_json "
            "FROM study_points ORDER BY task_id"
        ).fetchall()
    assert len(rows) == 2
    for idx, row in enumerate(rows):
        assert row[0] == study.points[idx].point_id
        assert row[1] == "exec_study"
        assert row[2] == "roi_2400_2570"
        assert row[3] == "thr200"
        assert row[4] == "h2uv_b2.5"
        assert row[5] == plan.fit_tasks[idx].metadata["output_uuid"]
        assert row[6] == "completed"
        summary_payload = json.loads(row[7])
        assert summary_payload["point_id"] == study.points[idx].point_id


def test_emit_slurm_scripts_and_submit(tmp_path):
    """Verify batch task lists, SLURM directives, submit_all.sh, and afterok chaining."""
    sdir = tmp_path / "batch_study"
    _write_fit_study_yaml(
        sdir,
        body=(
            "study:\n"
            "  name: batch_study\n"
            "  type: fit\n"
            "defaults:\n"
            "  environment: local\n"
            "  analysis: base\n"
            "  execution_profile: nominal\n"
            "  model_key: tech_note_200\n"
            "sweep:\n"
            "  co_shift: [0.0, 0.8]\n"
            "fit:\n"
            "  save_trace: true\n"
        ),
    )
    cfg, spec, _ = load_study(sdir, overrides=_data_overrides(tmp_path))
    plan = build_study_plan(cfg, spec)

    task_files = emit_plan_commands(plan)
    assert set(task_files) == {"inputs", "fits"}
    assert len(task_files["inputs"].read_text(encoding="utf-8").splitlines()) == 2
    assert len(task_files["fits"].read_text(encoding="utf-8").splitlines()) == 2

    scripts = emit_slurm_scripts(cfg, plan)
    assert list(scripts) == ["inputs", "fits"]
    in_slurm = scripts["inputs"].read_text(encoding="utf-8")
    fit_slurm = scripts["fits"].read_text(encoding="utf-8")
    assert "#SBATCH --array=1-2" in in_slurm
    assert "#SBATCH --array=1-2" in fit_slurm
    assert "#SBATCH -A m2812" in fit_slurm

    submit_all = (sdir / "batch" / "submit_all.sh").read_text(encoding="utf-8")
    assert "--dependency=afterok:${JID_0}" in submit_all
    assert "run_study_collect" in submit_all

    seen_cmds = []
    fake_ids = iter(["1001", "1002"])

    def mock_sbatch(cmd, **kwargs):
        seen_cmds.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, stdout=next(fake_ids) + "\n", stderr="")

    submitted = submit_slurm_scripts(scripts, run_cmd=mock_sbatch)
    assert submitted == {"inputs": "1001", "fits": "1002"}
    assert seen_cmds[0][:2] == ["sbatch", "--parsable"]
    assert "--dependency=afterok:1001" in seen_cmds[1]


def test_cli_runners_smoke(tmp_path, capsys):
    """Smoke test run_study_local --plan, run_study_batch, and run_study_collect --strict."""
    sdir = tmp_path / "cli_study"
    _write_fit_study_yaml(
        sdir,
        body=(
            "study:\n"
            "  name: cli_study\n"
            "  type: fit\n"
            "defaults:\n"
            "  environment: local\n"
            "  analysis: base\n"
            "  execution_profile: nominal\n"
            "  model_key: tech_note_200\n"
            "fit:\n"
            "  save_trace: true\n"
        ),
    )
    ovs = _data_overrides(tmp_path)
    ov_flags = [arg for ov in ovs for arg in ("-o", ov)]

    run_study_local.main(["-s", str(sdir), *ov_flags, "--plan", "--save-manifest"])
    out = capsys.readouterr().out
    assert "Study: cli_study" in out
    assert (sdir / "cli_study.manifest").is_file()

    run_study_batch.main(["-s", str(sdir), *ov_flags])
    assert (sdir / "batch" / "inputs.slurm").is_file()
    assert (sdir / "batch" / "fits.slurm").is_file()

    with pytest.raises(SystemExit) as exc:
        run_study_collect.main(["-s", str(sdir), *ov_flags, "--strict"])
    assert exc.value.code == 1

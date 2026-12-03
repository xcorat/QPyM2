"""Pure tests for minimal-runner task generation."""

import json
from pathlib import Path

import pytest

from qpym2.run_minimal.generate_tasks import generate
from qpym2.run_minimal.utils.params import load_params
from qpym2.run_minimal.collect_study import collect


def _study_yaml(tmp_path: Path) -> Path:
    study_dir = tmp_path / "study"
    study_dir.mkdir()
    (study_dir / "study.yaml").write_text(
        """
study:
  name: toy_campaign
  type: sens
defaults:
  environment: local
  staging: default
  analysis: base
  model_key: tech_note_200
reference:
  co_cut: gamma10_v150
  ndbd_cutoff: u1740
  co_shift: 0.0
  ndbd_shift: 0.0
sweep:
  co_shift: [0.0, 0.8]
sens:
  n_toys: 12
  seed: 35
  chains: 2
  draws: 100
  tune: 20
batch:
  array_limit: 1
  time_limit: "02:00:00"
""",
        encoding="utf-8",
    )
    return study_dir


def test_generate_minimal_toy_tasks_without_inputs_stage(tmp_path):
    study_dir = _study_yaml(tmp_path)

    manifest = generate(study_dir, plan=True)

    assert manifest["runner"] == "sens"
    assert manifest["n_tasks"] == 2
    assert not (study_dir / "PARAMS.py").exists()
    assert not (study_dir / "batch").exists()

    manifest = generate(study_dir)
    batch_dir = study_dir / "batch"
    assert not (batch_dir / "inputs.slurm").exists()
    assert not (study_dir / "jobs" / "inputs").exists()
    assert (study_dir / "PARAMS.py").is_file()
    assert (batch_dir / "sens.slurm").is_file()
    assert (batch_dir / "sens_submit.sh").is_file()

    tasks_file = batch_dir / "sens_params.txt"
    params_paths = tasks_file.read_text(encoding="utf-8").splitlines()
    assert len(params_paths) == 2
    first = load_params(default_path=params_paths[0])
    assert first.POINT_ID == "sens__co_shift_0"
    assert first.CO_SHIFT == 0.0
    assert first.N_FITS == 12
    assert first.SEED == 35
    assert first.WORKERS == 1
    assert first.SINGLE_CORE is True
    assert first.OUTPUT_CSV.endswith("tasks/toys_sens_co_shift_0.csv")
    assert Path(first.STUDY_DIR) == study_dir.resolve()

    slurm = (batch_dir / "sens.slurm").read_text(encoding="utf-8")
    assert "#SBATCH --array=1-2%1" in slurm
    assert "qpym2.run_minimal.run_toy_sens" in slurm
    assert "eval " not in slurm

    saved_manifest = json.loads((batch_dir / "sens_manifest.json").read_text(encoding="utf-8"))
    assert [task["array_index"] for task in saved_manifest["tasks"]] == [1, 2]
    assert len({task["point_id"] for task in saved_manifest["tasks"]}) == 2


def test_generate_bias_runner_uses_bias_settings(tmp_path):
    study_dir = _study_yaml(tmp_path)
    study_file = study_dir / "study.yaml"
    text = (
        study_file.read_text(encoding="utf-8")
        .replace("type: sens", "type: bias")
        .replace(
            "sens:\n  n_toys: 12",
            "bias:\n  n_toys: 20\n  bias_min: 5.0\n  bias_max: 200.0\n  xmin: 17.0",
        )
    )
    study_file.write_text(text, encoding="utf-8")

    manifest = generate(study_dir)

    assert manifest["runner"] == "bias"
    params_path = manifest["tasks"][0]["params"]
    params = load_params(default_path=params_path)
    assert params.N_FITS == 20
    assert params.BIAS_MIN == 5.0
    assert params.BIAS_MAX == 200.0
    assert params.BIAS_XMIN == 17.0
    assert (study_dir / "batch" / "bias.slurm").is_file()
    assert not (study_dir / "batch" / "sens.slurm").exists()


def test_generate_refuses_to_replace_different_job_params_without_force(tmp_path):
    study_dir = _study_yaml(tmp_path)
    generate(study_dir)
    params_path = study_dir / "jobs" / "sens" / "co_shift_0" / "PARAMS.py"
    params_path.write_text("USER CHANGE\n", encoding="utf-8")

    with pytest.raises(FileExistsError, match="Use --force"):
        generate(study_dir)

    generate(study_dir, force=True)
    assert "USER CHANGE" not in params_path.read_text(encoding="utf-8")


def test_collect_initializes_sqlite_for_minimal_study(tmp_path):
    study_dir = _study_yaml(tmp_path)
    tasks_dir = study_dir / "tasks"
    tasks_dir.mkdir()
    (tasks_dir / "toys_sens_co_shift_0.csv").write_text(
        "task_id,point_id,status\n0,sens__co_shift_0,ok\n",
        encoding="utf-8",
    )

    study_name, results = collect(study_dir)

    assert study_name == "toy_campaign"
    assert list(results["point_id"]) == ["sens__co_shift_0"]
    assert (study_dir / "toy_campaign.sqlite").is_file()
    assert (study_dir / "results.csv").is_file()

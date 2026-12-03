"""Pure tests for minimal-runner output layout and metadata."""

import json
from pathlib import Path
import sqlite3
from types import SimpleNamespace

import pandas as pd

from qpym2.cfg.point import Point
from qpym2.cfg.run import Run
from qpym2.run_minimal.utils.output import (
    csv_columns,
    resolve_run_outputs,
    resolve_study_root,
    write_summary,
)
from qpym2.run_minimal.utils.run_utils import build_meta
from qpym2.storage.study import collect_study_results, init_study_db


def _cfg(tmp_path: Path) -> SimpleNamespace:
    return SimpleNamespace(
        paths=SimpleNamespace(
            data_root=tmp_path / "data",
            fit_data=tmp_path / "fit_data",
            toys=tmp_path / "toys",
        )
    )


def _params(tmp_path: Path, **overrides) -> SimpleNamespace:
    values = {
        "params_dir": tmp_path / "params",
        "STUDY_NAME": None,
        "STUDY_DIR": None,
        "POINT_ID": "p0_co_shift_0.0",
        "TASK_ID": 0,
        "OUTPUT_DIR": None,
        "OUTPUT_CSV": None,
    }
    values.update(overrides)
    return SimpleNamespace(**values)


def test_toy_outputs_follow_study_layout(tmp_path):
    cfg = _cfg(tmp_path)
    p = _params(tmp_path, STUDY_NAME="reference_bias")
    point = Point(co_shift=0.8)
    run = Run()

    outputs = resolve_run_outputs(cfg, p, mode="bias", point=point, run=run)

    study_dir = tmp_path / "data" / "studies" / "reference_bias"
    assert resolve_study_root(cfg, p) == study_dir
    assert outputs.csv_path == study_dir / "tasks" / "toys_bias_p0_co_shift_0.0.csv"
    assert outputs.study_dir == study_dir
    assert outputs.output_dir == study_dir / "tasks"
    assert outputs.trace_path is None


def test_validation_prefix_and_explicit_study_dir(tmp_path):
    cfg = _cfg(tmp_path)
    p = _params(tmp_path, STUDY_DIR="custom")
    point = Point()
    run = Run()

    outputs = resolve_run_outputs(cfg, p, mode="validation", point=point, run=run)

    assert outputs.study_dir == tmp_path / "params" / "custom"
    assert outputs.csv_path.name == "fit_validation_p0_co_shift_0.0.csv"


def test_output_csv_override(tmp_path):
    cfg = _cfg(tmp_path)
    p = _params(tmp_path, OUTPUT_CSV="manual/result.csv")
    point = Point()
    run = Run()

    outputs = resolve_run_outputs(cfg, p, mode="sens", point=point, run=run)

    assert outputs.csv_path == tmp_path / "params" / "manual" / "result.csv"
    assert outputs.trace_path is None


def test_build_meta_and_columns_include_bookkeeping(tmp_path):
    point = Point(co_shift=1.2)
    run = Run(chains=2, draws=100, tune=10, target_accept=0.9)
    meta = build_meta(
        run_key="abc123",
        run_type="bias",
        model_key="tech_note_200",
        point=point,
        prior_width="5sig",
        mkchain_samples=10,
        seed=7,
        run=run,
        ndbd_inj=25.0,
        task_id=3,
        point_id="p3_co_shift_1.2",
    )

    assert meta["task_id"] == 3
    assert meta["point_id"] == "p3_co_shift_1.2"
    comps = pd.DataFrame({"integral": [1.0, 2.0]}, index=["co60", "ndbd"])
    columns = csv_columns(comps)
    assert {"task_id", "point_id", "output_uuid"} <= set(columns)


def test_sensitivity_summary_merges_at_study_root(tmp_path):
    cfg = _cfg(tmp_path)
    p = _params(tmp_path, STUDY_NAME="reference_sensitivity")
    point = Point(co_shift=1.0)
    run = Run()
    outputs = resolve_run_outputs(cfg, p, mode="sens", point=point, run=run)
    outputs.csv_path.parent.mkdir(parents=True, exist_ok=True)

    frame = pd.DataFrame(
        {
            "run_key": ["aaa", "aaa", "bbb", "bbb"],
            "toy_id": [0, 1, 0, 1],
            "status": ["ok", "ok", "ok", "ok"],
            "ndbd_p90": [10.0, 12.0, 20.0, 22.0],
            "ndbd_mode": [1.0, 2.0, 3.0, 4.0],
            "co_shift": [1.0, 1.0, 1.0, 1.0],
            "co_cut": ["gamma10_v150"] * 4,
            "model_key": ["tech_note_200"] * 4,
        }
    )
    frame.to_csv(outputs.csv_path, index=False)

    write_summary(
        outputs.csv_path,
        "aaa",
        2,
        study_dir=outputs.study_dir,
        point_id="p0_co_shift_1.0",
        task_id=0,
    )
    write_summary(
        outputs.csv_path,
        "bbb",
        2,
        study_dir=outputs.study_dir,
        point_id="p1_co_shift_1.0",
        task_id=1,
    )

    summary = json.loads((outputs.study_dir / "sens_summary.json").read_text(encoding="utf-8"))
    assert set(summary) == {"p0_co_shift_1.0", "p1_co_shift_1.0"}
    assert summary["p0_co_shift_1.0"]["n_toys"] == 2
    assert summary["p0_co_shift_1.0"]["co_shift"] == 1.0


def test_collect_uses_point_id_from_minimal_rows(tmp_path):
    study_dir = tmp_path / "study"
    tasks_dir = study_dir / "tasks"
    tasks_dir.mkdir(parents=True)
    sqlite_path = study_dir / "study.sqlite"
    init_study_db(sqlite_path)

    pd.DataFrame([{"task_id": 0, "point_id": "p0_co_shift_0.0", "ndbd_p90": 12.0}]).to_csv(
        tasks_dir / "toys_sens_p0_co_shift_0.0.csv", index=False
    )

    merged = collect_study_results(study_dir, "study")
    assert list(merged["point_id"]) == ["p0_co_shift_0.0"]

    with sqlite3.connect(sqlite_path) as conn:
        rows = conn.execute("SELECT point_id FROM study_points").fetchall()
    assert rows == [("p0_co_shift_0.0",)]

"""Generate PARAMS-driven toy jobs and SLURM arrays from a study YAML."""

import argparse
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import pprint
import shlex
from typing import Any, Mapping, Optional, Sequence

from omegaconf import OmegaConf

from qpym2.cfg.layout import get_repo_root
from qpym2.cfg.run import Batch
from qpym2.run_minimal.utils.params import load_params, validate_params
from qpym2.storage.paths import atomic_temp_path
from qpym2.studies.config import StudyPoint, expand_study_points

RUNNERS = {
    "sens": "qpym2.run_minimal.run_toy_sens",
    "bias": "qpym2.run_minimal.run_toy_bias",
    "validation": "qpym2.run_minimal.run_toy_validation",
}
BASE_PARAMS_FIELDS = {
    "environment": "ENVIRONMENT",
    "staging": "STAGING",
    "analysis": "ANALYSIS",
    "execution_profile": "EXECUTION_PROFILE",
    "model_key": "MODEL_KEY",
}
SBATCH_FIELDS = (
    "account",
    "qos",
    "constraint",
    "tasks",
    "cpus_per_task",
    "time_limit",
)


@dataclass(frozen=True)
class MinimalTask:
    """One toy-runner task for one expanded physics point."""

    task_id: int
    point: StudyPoint
    params_path: Path
    output_path: Path
    point_id: str


def _study_file(study_dir: Path) -> Path:
    study_path = next(
        (study_dir / name for name in ("study.yaml", "study.yml") if (study_dir / name).is_file()),
        None,
    )
    if study_path is None:
        raise FileNotFoundError(f"No study.yaml or study.yml found in {study_dir}")
    return study_path


def _load_document(study_dir: Path) -> dict:
    study_path = _study_file(study_dir)
    document = OmegaConf.to_container(OmegaConf.load(study_path), resolve=True)
    if not isinstance(document, dict):
        raise ValueError(f"Study YAML must contain a mapping: {study_path}")
    return document


def _mapping(value: Any, *, section: str) -> Mapping[str, Any]:
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError(f"Study YAML section {section!r} must be a mapping.")
    return value


def _study_name(document: Mapping[str, Any], study_dir: Path) -> str:
    study = _mapping(document.get("study"), section="study")
    return str(study.get("name") or study_dir.name)


def _select_runner(document: Mapping[str, Any], runner: Optional[str]) -> str:
    study = _mapping(document.get("study"), section="study")
    selected = runner or str(study.get("type") or "")
    if selected not in RUNNERS:
        raise ValueError(
            f"Unsupported toy runner {selected!r}; choose one of {sorted(RUNNERS)} with --runner."
        )
    return selected


def _expand_points(document: Mapping[str, Any]) -> tuple[StudyPoint, ...]:
    defaults = _mapping(document.get("defaults"), section="defaults")
    reference = _mapping(document.get("reference"), section="reference")
    _, points = expand_study_points(
        reference,
        sweep=document.get("sweep"),
        explicit_points=document.get("points"),
        default_model_key=str(defaults.get("model_key") or "tech_note_200"),
    )
    return points


def _mode_settings(document: Mapping[str, Any], runner: str, study_dir: Path) -> dict:
    raw = _mapping(document.get(runner), section=runner)
    settings = dict(raw)
    if "n_fits" not in settings and "n_toys" in settings:
        settings["n_fits"] = settings["n_toys"]
    reference_nc = settings.pop("reference_nc", settings.pop("reference", None))
    if reference_nc is not None and str(reference_nc).lower() != "auto":
        reference_path = Path(str(reference_nc)).expanduser()
        if not reference_path.is_absolute():
            reference_path = study_dir / reference_path
        settings["reference_nc"] = str(reference_path.resolve())
    mapping = {
        "n_fits": "N_FITS",
        "seed": "SEED",
        "chains": "CHAINS",
        "draws": "DRAWS",
        "tune": "TUNE",
        "target_accept": "TARGET_ACCEPT",
        "bias_min": "BIAS_MIN",
        "bias_max": "BIAS_MAX",
        "xmin": "BIAS_XMIN",
        "bias_xmin": "BIAS_XMIN",
        "reference_nc": "REFERENCE_NC",
    }
    result = {mapping[key]: value for key, value in settings.items() if key in mapping}
    n_fits = result.get("N_FITS")
    if n_fits is not None and int(n_fits) < 1:
        raise ValueError(f"{runner}.n_toys/n_fits must be positive, got {n_fits}.")
    for key in ("CHAINS", "DRAWS", "TUNE", "TARGET_ACCEPT"):
        if key in result and result[key] is not None:
            value = float(result[key])
            if key in ("CHAINS", "DRAWS") and value <= 0:
                raise ValueError(f"{runner}.{key.lower()} must be positive.")
            if key == "TUNE" and value < 0:
                raise ValueError(f"{runner}.tune must be non-negative.")
            if key == "TARGET_ACCEPT" and not 0 < value < 1:
                raise ValueError(f"{runner}.target_accept must be between 0 and 1.")
    return result


def _params_values(
    document: Mapping[str, Any],
    study_dir: Path,
    study_name: str,
) -> dict:
    values: dict[str, Any] = {
        "STUDY_NAME": study_name,
        "STUDY_DIR": str(study_dir),
        "WORKERS": 1,
        "SINGLE_CORE": True,
        "RESUME": True,
        "DRY_RUN": False,
    }
    defaults = _mapping(document.get("defaults"), section="defaults")
    for key, value in defaults.items():
        if key in BASE_PARAMS_FIELDS and value is not None:
            values[BASE_PARAMS_FIELDS[key]] = value
    reference = _mapping(document.get("reference"), section="reference")
    for key, name in (
        ("co_cut", "CO_CUT"),
        ("ndbd_cutoff", "NDBD_CUTOFF"),
        ("co_shift", "CO_SHIFT"),
        ("ndbd_shift", "NDBD_SHIFT"),
        ("skip_roi", "SKIP_ROI"),
        ("blinded", "BLINDED"),
    ):
        if key in reference:
            values[name] = reference[key]
    return values


def _write_text(path: Path, text: str, *, executable: bool = False, force: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        existing = path.read_text(encoding="utf-8")
        if existing == text:
            if executable:
                path.chmod(0o755)
            return
        if not force:
            raise FileExistsError(
                f"Generated file differs from existing file: {path}. Use --force to replace it."
            )
    with atomic_temp_path(path, suffix=path.suffix or ".tmp") as tmp_path:
        tmp_path.write_text(text, encoding="utf-8")
        if executable:
            os.chmod(tmp_path, 0o755)
        os.replace(tmp_path, path)


def _render_base_params(values: Mapping[str, Any]) -> str:
    lines = ["from qpym2.run_minimal.PARAMS import *", ""]
    lines.extend(
        f"{name} = {pprint.pformat(value, sort_dicts=True)}" for name, value in values.items()
    )
    return "\n".join(lines) + "\n"


def _render_task_params(
    base_params: Path,
    point: StudyPoint,
    task: MinimalTask,
    runner: str,
    mode_values: Mapping[str, Any],
    study_name: str,
    study_dir: Path,
) -> str:
    point_values: dict[str, Any] = {
        "MODEL_KEY": point.model_key,
        "CO_CUT": point.point.co_cut,
        "NDBD_CUTOFF": point.point.ndbd_cutoff,
        "CO_SHIFT": point.point.co_shift,
        "NDBD_SHIFT": point.point.ndbd_shift,
        "SKIP_ROI": point.point.skip_roi,
        "BLINDED": point.point.blinded,
        "STUDY_NAME": study_name,
        "STUDY_DIR": str(study_dir),
        "POINT_ID": task.point_id,
        "TASK_ID": task.task_id,
        "OUTPUT_CSV": str(task.output_path),
        "CO_SHIFTS": None,
        "WORKERS": 1,
        "SINGLE_CORE": True,
        "RESUME": True,
        "DRY_RUN": False,
    }
    point_values.update(mode_values)
    if runner == "bias" and "BIAS_XMIN" not in point_values:
        point_values["BIAS_XMIN"] = 15.0
    lines = [
        "from qpym2.run_minimal.utils.params import inherit_params",
        f"globals().update(inherit_params({str(base_params)!r}))",
        "",
    ]
    lines.extend(
        f"{name} = {pprint.pformat(value, sort_dicts=True)}" for name, value in point_values.items()
    )
    return "\n".join(lines) + "\n"


def _task_output_name(runner: str, point_id: str) -> str:
    prefixes = {
        "sens": "toys_sens",
        "bias": "toys_bias",
        "validation": "fit_validation",
    }
    return f"{prefixes[runner]}_{point_id}.csv"


def _build_tasks(
    study_dir: Path,
    runner: str,
    points: Sequence[StudyPoint],
) -> list[MinimalTask]:
    result = []
    for task_id, point in enumerate(points):
        physics_id = point.point_id
        point_id = f"{runner}__{physics_id}"
        result.append(
            MinimalTask(
                task_id=task_id,
                point=point,
                params_path=study_dir / "jobs" / runner / physics_id / "PARAMS.py",
                output_path=study_dir / "tasks" / _task_output_name(runner, physics_id),
                point_id=point_id,
            )
        )
    return result


def _batch_settings(document: Mapping[str, Any], runner: str, array_limit: Optional[int]) -> dict:
    raw = dict(_mapping(document.get("batch"), section="batch"))
    mode_raw = raw.pop(runner, {})
    mode_values = dict(_mapping(mode_raw, section=f"batch.{runner}"))
    values = {
        "account": Batch.account,
        "qos": Batch.qos,
        "constraint": Batch.constraint,
        "tasks": 1,
        "cpus_per_task": 1,
        "time_limit": Batch.time_limit,
    }
    values.update({key: raw[key] for key in SBATCH_FIELDS if key in raw})
    values.update({key: mode_values[key] for key in SBATCH_FIELDS if key in mode_values})
    configured_limit = mode_values.get("array_limit", raw.get("array_limit"))
    values["array_limit"] = array_limit if array_limit is not None else configured_limit
    return values


def _render_slurm(
    *,
    study_name: str,
    runner: str,
    task_list: Path,
    batch_dir: Path,
    n_tasks: int,
    settings: Mapping[str, Any],
) -> str:
    array = f"1-{n_tasks}"
    if settings.get("array_limit"):
        array += f"%{int(settings['array_limit'])}"
    log_dir = batch_dir / "logs"
    lines = [
        "#!/bin/bash",
        f"#SBATCH -J {study_name}_{runner}",
        f"#SBATCH -A {settings['account']}",
        f"#SBATCH -q {settings['qos']}",
        f"#SBATCH -C {settings['constraint']}",
        f"#SBATCH -n {settings['tasks']}",
        f"#SBATCH -c {settings['cpus_per_task']}",
        f"#SBATCH -t {settings['time_limit']}",
        f"#SBATCH --array={array}",
        f"#SBATCH -o {log_dir / (runner + '_%A_%a.out')}",
        f"#SBATCH -e {log_dir / (runner + '_%A_%a.err')}",
        "",
        "set -euo pipefail",
        f"cd {shlex.quote(str(get_repo_root()))}",
        "source activate.sh",
        f"PARAMS=$(sed -n \"${{SLURM_ARRAY_TASK_ID}}p\" {shlex.quote(str(task_list))})",
        'if [[ -z "$PARAMS" ]]; then echo "No params for array index ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; fi',
        'export QPYM2_PARAMS="$PARAMS"',
        f"python -m {RUNNERS[runner]}",
        "",
    ]
    return "\n".join(lines)


def generate(
    study_dir: Path,
    *,
    runner: Optional[str] = None,
    plan: bool = False,
    force: bool = False,
    array_limit: Optional[int] = None,
) -> dict:
    """Generate task params, manifest, task list, and SLURM files."""
    if array_limit is not None and array_limit < 1:
        raise ValueError(f"--array-limit must be positive, got {array_limit}.")
    study_dir = study_dir.expanduser().resolve()
    study_file = _study_file(study_dir)
    document = _load_document(study_dir)
    study_name = _study_name(document, study_dir)
    selected_runner = _select_runner(document, runner)
    points = _expand_points(document)
    mode_values = _mode_settings(document, selected_runner, study_dir)
    tasks = _build_tasks(study_dir, selected_runner, points)
    base_params = study_dir / "PARAMS.py"
    base_values = _params_values(document, study_dir, study_name)
    base_text = _render_base_params(base_values)
    batch_dir = study_dir / "batch"
    task_list = batch_dir / f"{selected_runner}_params.txt"
    slurm_path = batch_dir / f"{selected_runner}.slurm"
    submit_path = batch_dir / f"{selected_runner}_submit.sh"
    manifest_path = batch_dir / f"{selected_runner}_manifest.json"
    settings = _batch_settings(document, selected_runner, array_limit)

    task_texts = [
        _render_task_params(
            base_params,
            task.point,
            task,
            selected_runner,
            mode_values,
            study_name,
            study_dir,
        )
        for task in tasks
    ]
    task_list_text = "\n".join(str(task.params_path) for task in tasks) + "\n"
    slurm_text = _render_slurm(
        study_name=study_name,
        runner=selected_runner,
        task_list=task_list,
        batch_dir=batch_dir,
        n_tasks=len(tasks),
        settings=settings,
    )
    submit_text = f"#!/bin/bash\nset -euo pipefail\nsbatch {shlex.quote(str(slurm_path))}\n"
    manifest = {
        "schema": 1,
        "study": study_name,
        "study_dir": str(study_dir),
        "source_yaml": str(study_file),
        "source_sha256": hashlib.sha256(study_file.read_bytes()).hexdigest(),
        "runner": selected_runner,
        "n_tasks": len(tasks),
        "tasks": [
            {
                "task_id": task.task_id,
                "point_id": task.point_id,
                "physics_point_id": task.point.point_id,
                "array_index": index,
                "params": str(task.params_path),
                "expected_output": str(task.output_path),
            }
            for index, task in enumerate(tasks, start=1)
        ],
        "files": {
            "task_list": str(task_list),
            "slurm": str(slurm_path),
            "submit": str(submit_path),
        },
        "batch": settings,
    }
    manifest_text = json.dumps(manifest, indent=2, sort_keys=True) + "\n"

    if plan:
        print(f"study={study_name} runner={selected_runner} points={len(tasks)}")
        for task in tasks:
            print(f"{task.point_id}: {task.params_path} -> {task.output_path}")
        return manifest

    if not base_params.exists():
        _write_text(base_params, base_text)
    validate_params(load_params(default_path=base_params))
    for task, text in zip(tasks, task_texts):
        _write_text(task.params_path, text, force=force)
        validate_params(load_params(default_path=task.params_path))

    batch_dir.mkdir(parents=True, exist_ok=True)
    (batch_dir / "logs").mkdir(parents=True, exist_ok=True)
    _write_text(task_list, task_list_text, force=force)
    _write_text(slurm_path, slurm_text, executable=True, force=force)
    _write_text(submit_path, submit_text, executable=True, force=force)
    _write_text(manifest_path, manifest_text, force=force)
    return manifest


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate minimal toy-runner params and SLURM arrays from a study YAML."
    )
    parser.add_argument("--study-dir", required=True, help="Study directory containing study.yaml.")
    parser.add_argument(
        "--runner", choices=sorted(RUNNERS), help="Toy runner; defaults to study.type."
    )
    parser.add_argument(
        "--plan", action="store_true", help="Print planned tasks without writing files."
    )
    parser.add_argument("--force", action="store_true", help="Replace conflicting generated files.")
    parser.add_argument("--array-limit", type=int, help="Maximum concurrent array elements.")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    manifest = generate(
        Path(args.study_dir),
        runner=args.runner,
        plan=args.plan,
        force=args.force,
        array_limit=args.array_limit,
    )
    if not args.plan:
        print(
            f"Generated {manifest['n_tasks']} {manifest['runner']} tasks "
            f"under {manifest['study_dir']}/batch"
        )


if __name__ == "__main__":
    main()

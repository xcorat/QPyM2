"""Local execution and SLURM batch emission/submission for ``StudyPlan``."""

import logging
import os
from pathlib import Path
import shlex
import subprocess
from typing import Any, Callable, Dict, Mapping, Optional, Sequence, Tuple, Union

from qpym2.cfg.layout import get_repo_root
from qpym2.cfg.load import Config
from qpym2.cfg.run import Batch
from qpym2.storage.inputs import create_storage_inputs_for_point
from qpym2.storage.paths import atomic_temp_path
from qpym2.studies.config import StudySpec
from qpym2.studies.fits import run_fit_task
from qpym2.studies.plan import StudyPlan, plan_inputs

logger = logging.getLogger(__name__)

VALID_STAGES = ("inputs", "fits")


def _validate_stages(stages: Sequence[str]) -> Tuple[str, ...]:
    ordered = tuple(dict.fromkeys(str(s) for s in stages))
    unknown = [s for s in ordered if s not in VALID_STAGES]
    if unknown:
        raise ValueError(f"Unknown stage(s) {unknown}; expected subset of {VALID_STAGES}.")
    return ordered


def run_plan_local(
    cfg: Config,
    spec: StudySpec,
    plan: StudyPlan,
    *,
    stages: Sequence[str] = VALID_STAGES,
    force: bool = False,
    overwrite_inputs: bool = False,
    dry_run: bool = False,
    sample_fn: Optional[Callable[..., Any]] = None,
) -> Dict[str, Any]:
    """Execute planned ``inputs`` and/or ``fits`` stages locally in-process."""
    selected = _validate_stages(stages)
    results: Dict[str, Any] = {}

    if "inputs" in selected:
        hist_cache: Dict[Any, Any] = {}
        input_results: Dict[str, Any] = {}
        for task in plan.input_tasks:
            if not overwrite_inputs and task.is_cached:
                logger.info("[%s] Inputs cached; skipping.", task.task_id)
                input_results[task.task_id] = {"status": "SKIPPED", "cached": True}
                continue
            if dry_run:
                input_results[task.task_id] = {"status": "DRY_RUN"}
                continue
            logger.info("[%s] Generating inputs for model %s...", task.task_id, task.model_key)
            manifest = create_storage_inputs_for_point(
                paths=cfg.paths,
                stage=cfg.stage,
                model=cfg.get_model(task.model_key),
                point=task.point,
                overwrite=overwrite_inputs,
                dry_run=False,
                hist_cache=hist_cache,
            )
            input_results[task.task_id] = {"status": "GENERATED", "manifest": manifest}
        results["inputs"] = input_results

    if "fits" in selected:
        if not dry_run:
            fresh_inputs = plan_inputs(cfg, spec) if "inputs" in selected else plan.input_tasks
            missing = [t for t in fresh_inputs if not t.is_cached]
            if missing:
                missing_ids = ", ".join(t.task_id for t in missing)
                raise RuntimeError(
                    f"Cannot run fits: required inputs are missing or stale for [{missing_ids}]. "
                    "Run the 'inputs' stage first."
                )

        fit_results: Dict[str, Any] = {}
        for task in plan.fit_tasks:
            if not force and task.is_cached:
                logger.info("[%s] Fit %s cached; skipping.", task.task_id, task.metadata.get("output_uuid"))
                fit_results[task.task_id] = {
                    "status": "SKIPPED",
                    "output_uuid": task.metadata.get("output_uuid"),
                }
                continue
            if dry_run:
                fit_results[task.task_id] = {
                    "status": "DRY_RUN",
                    "output_uuid": task.metadata.get("output_uuid"),
                }
                continue
            logger.info("[%s] Running fit %s...", task.task_id, task.metadata.get("output_uuid"))
            fit_results[task.task_id] = run_fit_task(
                cfg,
                spec,
                task,
                plan.effective_run,
                force=force,
                sample_fn=sample_fn,
            )
        results["fits"] = fit_results

    return results


def _atomic_write_text(path: Path, text: str, *, executable: bool = False) -> Path:
    with atomic_temp_path(path, suffix=path.suffix or ".tmp") as tmp_path:
        with open(tmp_path, "w", encoding="utf-8") as handle:
            handle.write(text)
        if executable:
            os.chmod(tmp_path, 0o755)
        os.replace(tmp_path, path)
    return path


def emit_plan_commands(
    plan: StudyPlan,
    *,
    stages: Sequence[str] = VALID_STAGES,
    force: bool = False,
    overwrite_inputs: bool = False,
    out_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Path]:
    """Write ``<out_dir>/<stage>_tasks.txt`` command lists for non-empty pending stages."""
    selected = _validate_stages(stages)
    target_dir = Path(out_dir) if out_dir is not None else (plan.study_dir / "batch")
    emitted: Dict[str, Path] = {}

    for stage in selected:
        stage_force = overwrite_inputs if stage == "inputs" else force
        tasks = plan.pending_tasks(stage, force=stage_force)
        if not tasks:
            continue

        lines = []
        for task in tasks:
            cmd = list(task.command)
            if stage == "inputs" and overwrite_inputs:
                cmd.append("--overwrite")
            elif stage == "fits" and force:
                cmd.append("--force")
            lines.append(shlex.join(cmd))

        tasks_file = target_dir / f"{stage}_tasks.txt"
        _atomic_write_text(tasks_file, "\n".join(lines) + "\n")
        emitted[stage] = tasks_file

    return emitted


def emit_slurm_scripts(
    cfg: Config,
    plan: StudyPlan,
    *,
    stages: Sequence[str] = VALID_STAGES,
    force: bool = False,
    overwrite_inputs: bool = False,
    out_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Path]:
    """Emit SLURM job-array scripts and a dependency-chained ``submit_all.sh``."""
    target_dir = Path(out_dir) if out_dir is not None else (plan.study_dir / "batch")
    task_files = emit_plan_commands(
        plan,
        stages=stages,
        force=force,
        overwrite_inputs=overwrite_inputs,
        out_dir=target_dir,
    )
    if not task_files:
        return {}

    batch = cfg.run.batch or Batch()
    repo_root = get_repo_root()
    logs_dir = target_dir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)

    slurm_scripts: Dict[str, Path] = {}
    for stage, tasks_file in task_files.items():
        n_tasks = sum(1 for _ in tasks_file.read_text(encoding="utf-8").splitlines() if _)
        job_name = f"{plan.study_name}_{stage}"
        slurm_path = target_dir / f"{stage}.slurm"
        script_body = "\n".join(
            [
                "#!/bin/bash",
                f"#SBATCH -J {job_name}",
                f"#SBATCH -A {batch.account}",
                f"#SBATCH -q {batch.qos}",
                f"#SBATCH -C {batch.constraint}",
                f"#SBATCH -n {batch.tasks}",
                f"#SBATCH -c {batch.cpus_per_task}",
                f"#SBATCH -t {batch.time_limit}",
                f"#SBATCH --array=1-{n_tasks}",
                f"#SBATCH -o {logs_dir / (stage + '_%A_%a.out')}",
                f"#SBATCH -e {logs_dir / (stage + '_%A_%a.err')}",
                "",
                "set -euo pipefail",
                f"cd {shlex.quote(str(repo_root))}",
                "source activate.sh",
                f'CMD=$(sed -n "${{SLURM_ARRAY_TASK_ID}}p" {shlex.quote(str(tasks_file))})',
                'echo "[task ${SLURM_ARRAY_TASK_ID}] $CMD"',
                'eval "$CMD"',
                "",
            ]
        )
        _atomic_write_text(slurm_path, script_body, executable=True)
        slurm_scripts[stage] = slurm_path

    submit_lines = ["#!/bin/bash", "set -euo pipefail", ""]
    prev_var: Optional[str] = None
    for idx, (stage, slurm_path) in enumerate(slurm_scripts.items()):
        var_name = f"JID_{idx}"
        dep_flag = f"--dependency=afterok:${{{prev_var}}} " if prev_var else ""
        submit_lines.append(
            f'{var_name}=$(sbatch --parsable {dep_flag}{shlex.quote(str(slurm_path))})'
        )
        submit_lines.append(f'echo "Submitted {stage}: ${{{var_name}}}"')
        prev_var = var_name
    submit_lines.append("")
    submit_lines.append(
        f'echo "Collect when finished: python -m qpym2.run.run_study_collect -s {shlex.quote(str(plan.study_dir))}"'
    )
    submit_lines.append("")
    _atomic_write_text(target_dir / "submit_all.sh", "\n".join(submit_lines), executable=True)

    return slurm_scripts


def submit_slurm_scripts(
    scripts: Mapping[str, Path],
    *,
    dry_run: bool = False,
    run_cmd: Optional[Callable[..., Any]] = None,
) -> Dict[str, str]:
    """Submit emitted SLURM scripts in order with ``afterok`` dependency chaining."""
    runner = run_cmd or subprocess.run
    job_ids: Dict[str, str] = {}
    prev_job_id: Optional[str] = None

    for stage, slurm_path in scripts.items():
        cmd = ["sbatch", "--parsable"]
        if prev_job_id is not None:
            cmd.append(f"--dependency=afterok:{prev_job_id}")
        cmd.append(str(slurm_path))

        if dry_run:
            job_ids[stage] = "DRY_RUN"
            continue

        proc = runner(cmd, check=True, capture_output=True, text=True)
        job_id = str(proc.stdout).strip().splitlines()[0].split(";")[0]
        job_ids[stage] = job_id
        prev_job_id = job_id

    return job_ids

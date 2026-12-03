"""Deterministic study planning, task specs, input deduplication, and CLI commands."""

from dataclasses import dataclass, field
from datetime import datetime, timezone
import hashlib
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from qpym2.cfg.load import Config
from qpym2.cfg.point import Point
from qpym2.cfg.run import Run
from qpym2.storage.inputs import create_storage_inputs_for_point
from qpym2.studies.config import StudyPoint, StudySpec


def derive_point_seed(
    master_seed: Optional[int],
    point_id: str,
    salt: str = "fit",
) -> Optional[int]:
    """Derive an order-independent deterministic 32-bit seed for one study point."""
    if master_seed is None:
        return None
    digest = hashlib.sha256(f"{int(master_seed)}:{salt}:{point_id}".encode("utf-8")).digest()
    entropy = int.from_bytes(digest[:16], "little")
    return int(np.random.SeedSequence(entropy).generate_state(1, dtype=np.uint32)[0])


@dataclass(frozen=True)
class TaskSpec:
    """Single atomic unit of work (an input-creation or fit execution task)."""

    stage: str
    task_id: str
    point_ids: Tuple[str, ...]
    model_key: str
    point: Point
    command: Tuple[str, ...]
    expected_outputs: Tuple[Path, ...]
    status: str
    seed: Optional[int] = None
    metadata: Mapping[str, Any] = field(default_factory=dict)

    @property
    def is_cached(self) -> bool:
        """Return True when all expected artifacts for this task are valid on disk."""
        return self.status == "CACHED"


def _base_config_args(spec: StudySpec) -> List[str]:
    args: List[str] = []
    if spec.config_dir is not None:
        args.extend(["--config-dir", str(spec.config_dir)])
    if spec.defaults.get("environment"):
        args.extend(["-e", str(spec.defaults["environment"])])
    if spec.defaults.get("staging"):
        args.extend(["--staging", str(spec.defaults["staging"])])
    if spec.defaults.get("analysis"):
        args.extend(["-a", str(spec.defaults["analysis"])])
    for ov in spec.hydra_overrides:
        args.append(f"--override={ov}")
    return args


def _point_cli_args(point: Point, *, include_suffix: bool = True) -> List[str]:
    args = [
        "--co-cut",
        "None" if point.co_cut is None else point.co_cut,
        "--ndbd-cutoff",
        "None" if point.ndbd_cutoff is None else point.ndbd_cutoff,
        f"--co-shift={point.co_shift}",
        f"--ndbd-shift={point.ndbd_shift}",
    ]
    if point.skip_roi is not None:
        args.extend(["--skip-roi", str(point.skip_roi[0]), str(point.skip_roi[1])])
    if isinstance(point.blinded, str):
        args.extend(["--blinded", point.blinded])
    elif point.blinded:
        args.append("--blinded")
    if include_suffix and point.suffix is not None:
        args.extend(["--suffix", point.suffix])
    return args


def build_input_command(
    spec: StudySpec,
    model_key: str,
    point: Point,
) -> Tuple[str, ...]:
    """Build the exact atomic ``qpym2.run.run_create_inputs`` CLI invocation."""
    return tuple(
        [
            "python",
            "-m",
            "qpym2.run.run_create_inputs",
            *_base_config_args(spec),
            "-m",
            model_key,
            *_point_cli_args(point, include_suffix=False),
        ]
    )


def build_fit_command(
    spec: StudySpec,
    model_key: str,
    point: Point,
    run: Run,
    *,
    prior_width: Optional[str] = None,
    mkchain_samples: Optional[int] = None,
    model_name: str = "m2",
    seed: Optional[int] = None,
) -> Tuple[str, ...]:
    """Build the exact atomic ``qpym2.run.run_fit`` CLI invocation."""
    cmd: List[str] = [
        "python",
        "-m",
        "qpym2.run.run_fit",
        *_base_config_args(spec),
    ]
    if spec.defaults.get("execution_profile"):
        cmd.extend(["--execution-profile", str(spec.defaults["execution_profile"])])
    cmd.extend(["-m", model_key, *_point_cli_args(point, include_suffix=True)])
    cmd.extend(
        [
            "--chains",
            str(run.chains),
            "--draws",
            str(run.draws),
            "--tune",
            str(run.tune),
            "--target-accept",
            str(run.target_accept),
            "--single-core" if run.single_core else "--no-single-core",
            "--save-trace" if run.save_trace else "--no-save-trace",
            "--model-name",
            model_name,
        ]
    )
    if prior_width is not None:
        cmd.extend(["--prior-width", prior_width])
    if mkchain_samples is not None:
        cmd.extend(["--mkchain-samples", str(mkchain_samples)])
    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    return tuple(cmd)


def plan_inputs(cfg: Config, spec: StudySpec) -> Tuple[TaskSpec, ...]:
    """Resolve and deduplicate input-generation tasks across all study points."""
    grouped: Dict[Tuple[Any, ...], Dict[str, Any]] = {}
    for sp in spec.points:
        pt = sp.point
        dedup_key = (
            sp.model_key,
            pt.co_cut,
            pt.ndbd_cutoff,
            pt.co_shift,
            pt.ndbd_shift,
            pt.skip_roi,
            pt.blinded,
        )
        if dedup_key not in grouped:
            input_point = Point(
                co_cut=pt.co_cut,
                ndbd_cutoff=pt.ndbd_cutoff,
                co_shift=pt.co_shift,
                ndbd_shift=pt.ndbd_shift,
                skip_roi=pt.skip_roi,
                blinded=pt.blinded,
                suffix=None,
            )
            grouped[dedup_key] = {
                "model_key": sp.model_key,
                "point": input_point,
                "point_ids": [],
            }
        grouped[dedup_key]["point_ids"].append(sp.point_id)

    tasks: List[TaskSpec] = []
    for entry in grouped.values():
        mk = entry["model_key"]
        pt = entry["point"]
        point_ids = tuple(entry["point_ids"])
        model = cfg.get_model(mk)
        manifest = create_storage_inputs_for_point(
            paths=cfg.paths,
            stage=cfg.stage,
            model=model,
            point=pt,
            dry_run=True,
        )
        templates = manifest.get("templates", {})
        data_info = manifest.get("data", {})

        total_templates = len(templates)
        cached_templates = sum(1 for t in templates.values() if t.get("cached"))
        missing_templates = total_templates - cached_templates
        data_cached = bool(data_info.get("cached"))
        data_stale = bool(data_info.get("stale"))

        missing_paths = [t["path"] for t in templates.values() if not t.get("cached") and t.get("path")]
        if not data_cached and data_info.get("path"):
            missing_paths.append(data_info["path"])

        expected_outputs = [Path(t["path"]) for t in templates.values() if t.get("path")]
        if data_info.get("path"):
            expected_outputs.append(Path(data_info["path"]))

        if data_stale:
            status = "STALE"
        elif missing_templates == 0 and data_cached:
            status = "CACHED"
        else:
            status = "PENDING"

        tasks.append(
            TaskSpec(
                stage="inputs",
                task_id=f"inputs:{point_ids[0]}",
                point_ids=point_ids,
                model_key=mk,
                point=pt,
                command=build_input_command(spec, mk, pt),
                expected_outputs=tuple(expected_outputs),
                status=status,
                metadata={
                    "input_dir": manifest.get("input_dir", ""),
                    "param_dir": manifest.get("param_dir", ""),
                    "total_templates": total_templates,
                    "cached_templates": cached_templates,
                    "missing_templates": missing_templates,
                    "data_cached": data_cached,
                    "data_path": str(data_info.get("path", "")),
                    "missing_paths": missing_paths,
                },
            )
        )

    return tuple(tasks)


@dataclass(frozen=True)
class StudyPlan:
    """Complete resolved dependency DAG and cache status for a study."""

    study_name: str
    study_type: str
    description: str
    study_dir: Path
    effective_run: Run
    points: Tuple[StudyPoint, ...]
    input_tasks: Tuple[TaskSpec, ...]
    fit_tasks: Tuple[TaskSpec, ...]

    @property
    def stages(self) -> Dict[str, Tuple[TaskSpec, ...]]:
        """Ordered mapping of non-empty stages to their tasks."""
        result: Dict[str, Tuple[TaskSpec, ...]] = {}
        if self.input_tasks:
            result["inputs"] = self.input_tasks
        if self.fit_tasks:
            result["fits"] = self.fit_tasks
        return result

    def pending_tasks(
        self,
        stage: Optional[str] = None,
        *,
        force: bool = False,
    ) -> List[TaskSpec]:
        """Return tasks that need execution (or all tasks when ``force=True``)."""
        if stage is not None:
            if stage not in ("inputs", "fits"):
                raise ValueError(f"Unknown stage {stage!r}; expected 'inputs' or 'fits'.")
            tasks = self.stages.get(stage, ())
        else:
            tasks = self.input_tasks + self.fit_tasks
        if force:
            return list(tasks)
        return [t for t in tasks if not t.is_cached]

    def inputs_status_df(self) -> pd.DataFrame:
        """Tabular summary of input-stage readiness."""
        rows = []
        for task in self.input_tasks:
            meta = task.metadata
            rows.append(
                {
                    "task_id": task.task_id,
                    "point_ids": ",".join(task.point_ids),
                    "model_key": task.model_key,
                    "co_cut": task.point.co_cut,
                    "ndbd_cutoff": task.point.ndbd_cutoff,
                    "co_shift": task.point.co_shift,
                    "ndbd_shift": task.point.ndbd_shift,
                    "blinded": task.point.blinded,
                    "cached_templates": int(meta.get("cached_templates", 0)),
                    "total_templates": int(meta.get("total_templates", 0)),
                    "missing_templates": int(meta.get("missing_templates", 0)),
                    "data_cached": bool(meta.get("data_cached", False)),
                    "is_cached": task.is_cached,
                    "status": task.status,
                    "input_dir": str(meta.get("input_dir", "")),
                }
            )
        return pd.DataFrame(rows)

    def fits_status_df(self) -> pd.DataFrame:
        """Tabular summary of fit-stage completion status."""
        rows = []
        for task in self.fit_tasks:
            meta = task.metadata
            rows.append(
                {
                    "task_id": task.task_id,
                    "point_id": task.point_ids[0] if task.point_ids else "",
                    "model_key": task.model_key,
                    "co_cut": task.point.co_cut,
                    "ndbd_cutoff": task.point.ndbd_cutoff,
                    "co_shift": task.point.co_shift,
                    "ndbd_shift": task.point.ndbd_shift,
                    "blinded": task.point.blinded,
                    "suffix": task.point.suffix,
                    "output_uuid": str(meta.get("output_uuid", "")),
                    "is_cached": task.is_cached,
                    "has_h5": bool(meta.get("has_h5", False)),
                    "has_trace": bool(meta.get("has_trace", False)),
                    "seed": task.seed,
                    "status": task.status,
                    "h5_path": str(meta.get("h5_path", "")),
                    "nc_path": str(meta.get("nc_path", "")),
                }
            )
        return pd.DataFrame(rows)

    def to_manifest_dict(self) -> Dict[str, Any]:
        """Serialize the full resolved plan and tasks into a JSON-compatible dict."""
        def _serialize_point(sp: StudyPoint) -> Dict[str, Any]:
            return {
                "point_id": sp.point_id,
                "index": sp.index,
                "model_key": sp.model_key,
                "co_cut": sp.point.co_cut,
                "ndbd_cutoff": sp.point.ndbd_cutoff,
                "co_shift": sp.point.co_shift,
                "ndbd_shift": sp.point.ndbd_shift,
                "skip_roi": list(sp.point.skip_roi) if sp.point.skip_roi is not None else None,
                "blinded": sp.point.blinded,
                "suffix": sp.point.suffix,
            }

        def _serialize_task(task: TaskSpec) -> Dict[str, Any]:
            return {
                "stage": task.stage,
                "task_id": task.task_id,
                "point_ids": list(task.point_ids),
                "model_key": task.model_key,
                "status": task.status,
                "is_cached": task.is_cached,
                "seed": task.seed,
                "command": list(task.command),
                "expected_outputs": [str(p) for p in task.expected_outputs],
                "metadata": dict(task.metadata),
            }

        return {
            "study_name": self.study_name,
            "study_type": self.study_type,
            "description": self.description,
            "created_at": datetime.now(timezone.utc).isoformat(),
            "study_dir": str(self.study_dir),
            "effective_run": {
                **self.effective_run.mcmc_dict(),
                "single_core": self.effective_run.single_core,
                "save_trace": self.effective_run.save_trace,
            },
            "n_points": len(self.points),
            "points": [_serialize_point(sp) for sp in self.points],
            "stages": {
                stage_name: [_serialize_task(t) for t in tasks]
                for stage_name, tasks in self.stages.items()
            },
        }

    def format_status_table(self, stage: str = "all") -> str:
        """Render a human-readable status summary for ``inputs``, ``fits``, or ``all``."""
        if stage not in ("all", "inputs", "fits"):
            raise ValueError(f"Unknown stage {stage!r}; expected 'all', 'inputs', or 'fits'.")

        lines: List[str] = [
            "=" * 78,
            f"Study: {self.study_name} (type={self.study_type}, points={len(self.points)})",
            f"Directory: {self.study_dir}",
        ]
        if self.description:
            lines.append(f"Description: {self.description}")
        lines.append(
            "Effective Run: "
            f"chains={self.effective_run.chains}, draws={self.effective_run.draws}, "
            f"tune={self.effective_run.tune}, target_accept={self.effective_run.target_accept}, "
            f"single_core={self.effective_run.single_core}, save_trace={self.effective_run.save_trace}"
        )
        lines.append("=" * 78)

        if stage in ("all", "inputs"):
            df_in = self.inputs_status_df()
            cols = [
                c
                for c in (
                    "task_id",
                    "model_key",
                    "co_shift",
                    "co_cut",
                    "cached_templates",
                    "total_templates",
                    "data_cached",
                    "status",
                )
                if c in df_in.columns
            ]
            n_cached = int(df_in["is_cached"].sum()) if not df_in.empty else 0
            lines.append(f"\n[inputs] {n_cached}/{len(df_in)} cached")
            if not df_in.empty:
                lines.append(df_in[cols].to_string(index=False))

        if stage in ("all", "fits"):
            df_fit = self.fits_status_df()
            cols = [
                c
                for c in (
                    "point_id",
                    "model_key",
                    "co_shift",
                    "output_uuid",
                    "has_h5",
                    "has_trace",
                    "status",
                )
                if c in df_fit.columns
            ]
            n_cached = int(df_fit["is_cached"].sum()) if not df_fit.empty else 0
            lines.append(f"\n[fits] {n_cached}/{len(df_fit)} cached")
            if not df_fit.empty:
                lines.append(df_fit[cols].to_string(index=False))

        lines.append("=" * 78)
        return "\n".join(lines)

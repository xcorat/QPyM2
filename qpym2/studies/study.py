"""Thin Study facade and assembly helper for QPyM2."""

from pathlib import Path
from typing import Any, Callable, Dict, Optional, Sequence, Union

import pandas as pd

from qpym2.cfg.load import Config
from qpym2.storage.paths import get_study_paths
from qpym2.storage.study import write_study_manifest
from qpym2.studies.config import StudyPoint, StudySpec, load_study
from qpym2.studies.executor import VALID_STAGES, emit_slurm_scripts, run_plan_local
from qpym2.studies.fits import build_study_plan, collect_fits
from qpym2.studies.plan import StudyPlan


class Study:
    """Thin facade binding ``(Config, StudySpec, study_dir)`` for CLIs and notebooks."""

    def __init__(self, cfg: Config, spec: StudySpec, study_dir: Union[str, Path]):
        self.cfg = cfg
        self.spec = spec
        self.study_dir = Path(study_dir)

    def __repr__(self) -> str:
        return f"<Study '{self.name}' ({self.study_type}): {len(self.points)} points>"

    def __len__(self) -> int:
        return len(self.points)

    @property
    def name(self) -> str:
        return self.spec.name

    @property
    def study_type(self) -> str:
        return self.spec.study_type

    @property
    def description(self) -> str:
        return self.spec.description

    @property
    def points(self) -> Sequence[StudyPoint]:
        return self.spec.points

    @property
    def paths(self) -> Dict[str, Path]:
        return get_study_paths(self.study_dir, self.name)

    def plan(self, **run_overrides: Any) -> StudyPlan:
        """Resolve the full dependency plan and current disk cache state."""
        return build_study_plan(self.cfg, self.spec, cli_run_overrides=run_overrides or None)

    def status(
        self,
        stage: str = "all",
        **run_overrides: Any,
    ) -> Union[pd.DataFrame, Dict[str, pd.DataFrame]]:
        """Return tabular status for ``'inputs'``, ``'fits'``, or ``'all'``."""
        plan = self.plan(**run_overrides)
        if stage == "inputs":
            return plan.inputs_status_df()
        if stage == "fits":
            return plan.fits_status_df()
        if stage == "all":
            return {"inputs": plan.inputs_status_df(), "fits": plan.fits_status_df()}
        raise ValueError(f"Unknown stage {stage!r}; expected 'all', 'inputs', or 'fits'.")

    def save_manifest(
        self,
        path: Optional[Union[str, Path]] = None,
        **run_overrides: Any,
    ) -> Path:
        """Persist the resolved study manifest JSON atomically."""
        manifest_path = Path(path) if path is not None else self.paths["manifest"]
        plan = self.plan(**run_overrides)
        return write_study_manifest(manifest_path, plan.to_manifest_dict())

    def generate_inputs(
        self,
        *,
        overwrite: bool = False,
        dry_run: bool = False,
    ) -> Dict[str, Any]:
        """Materialize missing (or all if ``overwrite=True``) storage inputs."""
        plan = self.plan()
        return run_plan_local(
            self.cfg,
            self.spec,
            plan,
            stages=("inputs",),
            overwrite_inputs=overwrite,
            dry_run=dry_run,
        )

    def run(
        self,
        *,
        stages: Sequence[str] = VALID_STAGES,
        force: bool = False,
        overwrite_inputs: bool = False,
        dry_run: bool = False,
        sample_fn: Optional[Callable[..., Any]] = None,
        **run_overrides: Any,
    ) -> Dict[str, Any]:
        """Execute pending study stages locally in-process."""
        plan = self.plan(**run_overrides)
        return run_plan_local(
            self.cfg,
            self.spec,
            plan,
            stages=stages,
            force=force,
            overwrite_inputs=overwrite_inputs,
            dry_run=dry_run,
            sample_fn=sample_fn,
        )

    def emit_batch(
        self,
        *,
        stages: Sequence[str] = VALID_STAGES,
        force: bool = False,
        overwrite_inputs: bool = False,
        out_dir: Optional[Union[str, Path]] = None,
        **run_overrides: Any,
    ) -> Dict[str, Path]:
        """Emit SLURM task lists, job-array scripts, and ``submit_all.sh``."""
        plan = self.plan(**run_overrides)
        return emit_slurm_scripts(
            self.cfg,
            plan,
            stages=stages,
            force=force,
            overwrite_inputs=overwrite_inputs,
            out_dir=out_dir,
        )

    def collect(
        self,
        *,
        output_csv: Optional[Union[str, Path]] = None,
        **run_overrides: Any,
    ) -> pd.DataFrame:
        """Collect completed fit summaries into ``results.csv`` and ``<study>.sqlite``."""
        plan = self.plan(**run_overrides)
        return collect_fits(self.cfg, plan, output_csv=output_csv)


def assemble_study(
    study_dir_or_name: Union[str, Path],
    *,
    overrides: Optional[Sequence[str]] = None,
    config_dir: Union[str, Path, None] = None,
    data_dir: Union[str, Path, None] = None,
) -> Study:
    """Load, validate, and assemble a :class:`Study` from a study directory or name."""
    cfg, spec, study_dir = load_study(
        study_dir_or_name,
        overrides=overrides,
        config_dir=config_dir,
        data_dir=data_dir,
    )
    return Study(cfg=cfg, spec=spec, study_dir=study_dir)

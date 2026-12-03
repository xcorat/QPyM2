"""QPyM2 Studies Module (v0.6): declarative study orchestration."""

from qpym2.studies.config import (
    FitSettings,
    StudyPoint,
    StudySpec,
    load_study,
    resolve_study_dir,
)
from qpym2.studies.executor import (
    emit_plan_commands,
    emit_slurm_scripts,
    run_plan_local,
    submit_slurm_scripts,
)
from qpym2.studies.fits import build_study_plan
from qpym2.studies.plan import StudyPlan, TaskSpec, derive_point_seed
from qpym2.studies.study import Study, assemble_study

__all__ = [
    "FitSettings",
    "Study",
    "StudyPlan",
    "StudyPoint",
    "StudySpec",
    "TaskSpec",
    "assemble_study",
    "build_study_plan",
    "derive_point_seed",
    "emit_plan_commands",
    "emit_slurm_scripts",
    "load_study",
    "resolve_study_dir",
    "run_plan_local",
    "submit_slurm_scripts",
]

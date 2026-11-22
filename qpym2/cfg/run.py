"""Execution profile (sampler, trace, batch) settings for QPyM2."""

from dataclasses import dataclass, replace
from typing import Any, Dict, Optional

from omegaconf import DictConfig


@dataclass(frozen=True)
class Batch:
    """SLURM / batch submission resource configuration."""

    account: str = "m2812"
    qos: str = "regular"
    constraint: str = "cpu"
    tasks: int = 1
    cpus_per_task: int = 1
    time_limit: str = "04:00:00"
    job_name: str = "qpym2-job"
    stdout: str = "staging_%j.out"
    stderr: str = "staging_%j.err"


@dataclass(frozen=True)
class Run:
    """Sampler and runtime execution configuration."""

    chains: int = 8
    draws: int = 20000
    tune: int = 1000
    target_accept: float = 0.9
    single_core: bool = False
    save_trace: bool = False
    batch: Optional[Batch] = None

    def with_overrides(self, **kwargs: Any) -> "Run":
        """Return a copy of ``Run`` with any non-``None`` keyword arguments applied."""
        updates = {k: v for k, v in kwargs.items() if v is not None}
        if not updates:
            return self
        return replace(self, **updates)

    def mcmc_dict(self) -> Dict[str, Any]:
        """Return the canonical MCMC metadata dictionary."""
        return {
            "chains": self.chains,
            "draws": self.draws,
            "tune": self.tune,
            "target_accept": self.target_accept,
        }

    @classmethod
    def from_cfg(cls, cfg: DictConfig, section: Optional[str] = None) -> "Run":
        """Construct ``Run`` from composed Hydra config and optional study section."""
        run_sec = getattr(cfg, "run", None)
        sampler_sec = getattr(run_sec, "sampler", None) if run_sec is not None else None
        fit_sec = getattr(cfg, "fit", None)
        exec_sec = getattr(cfg, "execution", None)
        batch_sec = getattr(exec_sec, "batch", None) if exec_sec is not None else None

        chains = int(getattr(sampler_sec, "chains", 8) if sampler_sec is not None else 8)
        draws = int(getattr(sampler_sec, "draws", 20000) if sampler_sec is not None else 20000)
        tune = int(getattr(sampler_sec, "tune", 1000) if sampler_sec is not None else 1000)
        target_accept = float(
            getattr(sampler_sec, "target_accept", 0.9) if sampler_sec is not None else 0.9
        )
        single_core = bool(
            getattr(run_sec, "single_core", False) if run_sec is not None else False
        )
        save_trace = bool(getattr(fit_sec, "save_trace", False) if fit_sec is not None else False)

        batch = None
        if batch_sec is not None:
            batch = Batch(
                account=str(getattr(batch_sec, "account", "m2812")),
                qos=str(getattr(batch_sec, "qos", "regular")),
                constraint=str(getattr(batch_sec, "constraint", "cpu")),
                tasks=int(getattr(batch_sec, "tasks", 1)),
                cpus_per_task=int(getattr(batch_sec, "cpus_per_task", 1)),
                time_limit=str(getattr(batch_sec, "time_limit", "04:00:00")),
                job_name=str(getattr(batch_sec, "job_name", "qpym2-job")),
                stdout=str(getattr(batch_sec, "stdout", "staging_%j.out")),
                stderr=str(getattr(batch_sec, "stderr", "staging_%j.err")),
            )

        base = cls(
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
            single_core=single_core,
            save_trace=save_trace,
            batch=batch,
        )

        if section:
            sec = getattr(cfg, section, None)
            if sec is not None:
                overrides: Dict[str, Any] = {}
                if getattr(sec, "chains", None) is not None:
                    overrides["chains"] = int(sec.chains)
                if getattr(sec, "draws", None) is not None:
                    overrides["draws"] = int(sec.draws)
                if getattr(sec, "tune", None) is not None:
                    overrides["tune"] = int(sec.tune)
                if getattr(sec, "target_accept", None) is not None:
                    overrides["target_accept"] = float(sec.target_accept)
                if getattr(sec, "single_core", None) is not None:
                    overrides["single_core"] = bool(sec.single_core)
                if getattr(sec, "save_trace", None) is not None:
                    overrides["save_trace"] = bool(sec.save_trace)
                elif getattr(sec, "save_traces", None) is not None:
                    overrides["save_trace"] = bool(sec.save_traces)
                base = base.with_overrides(**overrides)

        return base

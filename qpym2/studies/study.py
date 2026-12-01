"""Core Study orchestrator for QPyM2 (v0.6).

Manages study state, checks required input artifacts across all evaluation points,
coordinates on-demand input generation, fit execution, toy simulations,
systematics campaigns, and exports study manifests.
"""

from dataclasses import replace
from datetime import datetime
import math
from pathlib import Path
import time
from typing import Any, Dict, List, Optional, Union
import numpy as np
import pandas as pd

from qpym2.cfg.load import Config
from qpym2.cfg.run import Run
from qpym2.storage.backend import read_fit
from qpym2.storage.study import init_study_db, record_study_point, write_study_manifest
from qpym2.studies.point import StudyPoint


class Study:
    """Orchestrator for a collection of parameter evaluation points.

    Attributes:
        name: Name of the study.
        cfg: Resolved typed ``Config`` bundle.
        points: List of StudyPoint instances composing the study.
        study_dir: Path to study directory.
        description: Human-readable description of study purpose.
        spec: Resolved study-level YAML sections (study, sweep, bias, sens, syst, etc.).
    """

    def __init__(
        self,
        name: str,
        cfg: Config,
        points: List[StudyPoint],
        study_dir: Path,
        description: str = "",
        spec: Optional[Dict[str, Any]] = None,
    ):
        self.name = name
        self.cfg = cfg
        self.points = points
        self.study_dir = Path(study_dir)
        self.description = description
        self.spec: Dict[str, Any] = dict(spec) if spec is not None else {}

    def __repr__(self) -> str:
        return f"<Study '{self.name}': {len(self.points)} points at '{self.study_dir}'>"

    def __len__(self) -> int:
        return len(self.points)

    def section(self, name: str) -> Dict[str, Any]:
        """Return a shallow dict for a study-specific YAML section (e.g. 'bias', 'syst')."""
        sec = self.spec.get(name)
        return dict(sec) if isinstance(sec, dict) else {}

    def _required_input_models(self, point: StudyPoint) -> List[Any]:
        """Return all models whose storage inputs are needed by this point."""
        models = [self.cfg.get_model(point.model_key)]
        syst = self.section("syst")
        if str(syst.get("category", "")) == "bm_threshold":
            model_key_syst = str(syst.get("model_key_syst", "tech_note_250"))
            syst_model = self.cfg.get_model(model_key_syst)
            if all(model.key != syst_model.key for model in models):
                models.append(syst_model)
        elif str(syst.get("category", "")) in ("bin_size", "template_binning"):
            nominal_model = models[0]
            bin_sizes = syst.get("bin_sizes") or [2.0]
            for bin_size in dict.fromkeys(float(size) for size in bin_sizes):
                if not math.isfinite(bin_size) or bin_size <= 0:
                    raise ValueError("Template bin sizes must be finite positive values.")
                if bin_size == nominal_model.bin_size:
                    continue
                key_suffix = f"{bin_size:g}".replace(".", "p").replace("-", "m")
                models.append(
                    replace(
                        nominal_model,
                        key=f"{nominal_model.key}_bin_size_{key_suffix}",
                        bin_size=bin_size,
                    )
                )
        return models

    def _check_point_inputs(self, point: StudyPoint) -> Dict[str, Any]:
        """Check all input sets required to execute this study point."""
        models = self._required_input_models(point)
        reports = {
            model.key: point.check_inputs(self.cfg.paths, self.cfg.stage, model) for model in models
        }
        primary = reports[models[0].key]
        required_ready = all(report.get("is_ready", False) for report in reports.values())

        missing_template_names = []
        missing_template_paths = []
        missing_data_paths = []
        for model_key, report in reports.items():
            missing_template_names.extend(
                f"{model_key}:{name}" for name in report.get("missing_template_names", [])
            )
            missing_template_paths.extend(report.get("missing_template_paths", []))
            if not report.get("data_cached", False) and report.get("data_path"):
                missing_data_paths.append(report["data_path"])

        return {
            **primary,
            "required_input_models": list(reports),
            "input_model_status": {
                model_key: report.get("status", "MISSING_INPUTS")
                for model_key, report in reports.items()
            },
            "total_templates": sum(report.get("total_templates", 0) for report in reports.values()),
            "cached_templates": sum(
                report.get("cached_templates", 0) for report in reports.values()
            ),
            "missing_templates": sum(
                report.get("missing_templates", 0) for report in reports.values()
            ),
            "missing_template_names": missing_template_names,
            "missing_template_paths": missing_template_paths,
            "missing_data_paths": missing_data_paths,
            "data_cached": all(report.get("data_cached", False) for report in reports.values()),
            "is_ready": required_ready,
            "status": "READY" if required_ready else "MISSING_INPUTS",
        }

    def section_run(
        self,
        name: Optional[str] = None,
        *,
        default_chains: Optional[int] = None,
        default_draws: Optional[int] = None,
        default_tune: Optional[int] = None,
        default_target_accept: Optional[float] = None,
        default_single_core: Optional[bool] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        target_accept: Optional[float] = None,
        single_core: Optional[bool] = None,
        save_trace: Optional[bool] = None,
    ) -> Run:
        """Resolve effective ``Run`` settings from base config, study section, and overrides."""
        base = self.cfg.run
        if any(
            v is not None
            for v in (
                default_chains,
                default_draws,
                default_tune,
                default_target_accept,
                default_single_core,
            )
        ):
            base = base.with_overrides(
                chains=default_chains,
                draws=default_draws,
                tune=default_tune,
                target_accept=default_target_accept,
                single_core=default_single_core,
            )

        if name:
            sec = self.section(name)
            if sec:
                base = base.with_overrides(
                    chains=int(sec["chains"]) if "chains" in sec and sec["chains"] is not None else None,
                    draws=int(sec["draws"]) if "draws" in sec and sec["draws"] is not None else None,
                    tune=int(sec["tune"]) if "tune" in sec and sec["tune"] is not None else None,
                    target_accept=(
                        float(sec["target_accept"])
                        if "target_accept" in sec and sec["target_accept"] is not None
                        else None
                    ),
                    single_core=(
                        bool(sec["single_core"])
                        if "single_core" in sec and sec["single_core"] is not None
                        else None
                    ),
                    save_trace=(
                        bool(sec["save_trace"])
                        if "save_trace" in sec and sec["save_trace"] is not None
                        else (
                            bool(sec["save_traces"])
                            if "save_traces" in sec and sec["save_traces"] is not None
                            else None
                        )
                    ),
                )

        return base.with_overrides(
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
            single_core=single_core,
            save_trace=save_trace,
        )

    def check_inputs(self) -> pd.DataFrame:
        """Check existence of all required inputs on disk across all study points."""
        records = [self._check_point_inputs(p) for p in self.points]
        return pd.DataFrame(records)

    def get_missing_inputs(self) -> Dict[str, List[str]]:
        """Return a mapping from point_id to list of missing input file paths."""
        missing_by_point = {}
        for p in self.points:
            report = self._check_point_inputs(p)
            missing = list(report.get("missing_template_paths", []))
            missing.extend(report.get("missing_data_paths", []))
            if missing:
                missing_by_point[p.point_id] = [m for m in missing if m]

        return missing_by_point

    def print_input_status(self, df: Optional[pd.DataFrame] = None) -> None:
        """Print a human-readable summary of input readiness to stdout."""
        status_df = df if df is not None else self.check_inputs()
        total_points = len(status_df)
        ready_points = sum(status_df["is_ready"]) if "is_ready" in status_df else 0
        missing_points = total_points - ready_points

        print("\n" + "=" * 70)
        print(f"Study: {self.name} ({total_points} total points)")
        print(f"Directory: {self.study_dir}")
        if self.description:
            print(f"Description: {self.description}")
        print("=" * 70)

        display_cols = [
            "task_id",
            "point_id",
            "required_input_models",
            "input_model_status",
            "co_shift",
            "co_cut",
            "cached_templates",
            "missing_templates",
            "data_cached",
            "status",
        ]
        available_cols = [c for c in display_cols if c in status_df.columns]
        print(status_df[available_cols].to_string(index=False))

        print("-" * 70)
        if missing_points == 0:
            print(f"✓ All {total_points} points are READY (all inputs cached).")
        else:
            print(f"✗ {missing_points}/{total_points} points have MISSING inputs.")
            missing_dict = self.get_missing_inputs()
            for pid, paths in missing_dict.items():
                print(f"  [{pid}] {len(paths)} missing file(s):")
                for p in paths[:5]:
                    print(f"    - {Path(p).name}")
                if len(paths) > 5:
                    print(f"    ... and {len(paths) - 5} more.")
        print("=" * 70 + "\n")

    def generate_inputs(
        self,
        overwrite: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Materialize all missing (or all if overwrite=True) inputs across the study."""
        hist_cache: Dict[Any, Any] = {}
        results: Dict[str, Any] = {}

        for p in self.points:
            models = self._required_input_models(p)
            reports = {
                model.key: p.check_inputs(self.cfg.paths, self.cfg.stage, model) for model in models
            }
            if not overwrite and all(report.get("is_ready", False) for report in reports.values()):
                if verbose:
                    print(f"[{p.point_id}] Inputs already exist. Skipping.")
                results[p.point_id] = {
                    "status": "SKIPPED",
                    "cached": True,
                    "models": {
                        model_key: {"status": "SKIPPED", "cached": True} for model_key in reports
                    },
                }
                continue

            model_results: Dict[str, Any] = {}
            for model in models:
                report = reports[model.key]
                if not overwrite and report.get("is_ready", False):
                    model_results[model.key] = {"status": "SKIPPED", "cached": True}
                    continue

                if verbose:
                    print(f"[{p.point_id}] Generating inputs for model '{model.key}'...")
                manifest = p.generate_inputs(
                    self.cfg.paths,
                    self.cfg.stage,
                    model,
                    overwrite=overwrite,
                    hist_cache=hist_cache,
                )
                model_results[model.key] = {
                    "status": "GENERATED",
                    "manifest": manifest,
                }

            results[p.point_id] = {
                "status": "GENERATED",
                "models": model_results,
                "manifest": model_results[models[0].key].get("manifest")
                or p.get_required_inputs(self.cfg.paths, self.cfg.stage, models[0]),
            }

        return results

    def to_manifest(self) -> Dict[str, Any]:
        """Serialize study specification, parameters, and expected artifacts to a dict."""
        points_info = []
        for p in self.points:
            input_models = {}
            for model in self._required_input_models(p):
                input_models[model.key] = p.get_required_inputs(
                    self.cfg.paths, self.cfg.stage, model
                )
            req = input_models[self.cfg.get_model(p.model_key).key]
            points_info.append(
                {
                    "point_id": p.point_id,
                    "task_id": p.task_id,
                    "model_key": p.model_key,
                    "co_cut": p.co_cut,
                    "ndbd_cutoff": p.ndbd_cutoff,
                    "co_shift": p.co_shift,
                    "ndbd_shift": p.ndbd_shift,
                    "blinded": p.blinded,
                    "params": p.params,
                    "data": req.get("data", {}),
                    "templates": req.get("templates", {}),
                    "input_models": input_models,
                }
            )

        manifest_data = {
            "study_name": self.name,
            "description": self.description,
            "created_at": datetime.utcnow().isoformat(),
            "study_dir": str(self.study_dir),
            "n_points": len(self.points),
            "points": points_info,
        }
        return manifest_data

    def save_manifest(self, path: Optional[Union[str, Path]] = None) -> Path:
        """Save the study manifest JSON to disk."""
        manifest_path = Path(path) if path else (self.study_dir / f"{self.name}.manifest")
        manifest_data = self.to_manifest()
        return write_study_manifest(manifest_path, manifest_data)

    def check_fit_validation_toys(self, n_toys: Optional[int] = None) -> pd.DataFrame:
        """Check fit-validation toy completion status across all study points."""
        from qpym2.studies.fit_validation import check_fit_validation_toys

        validation = self.section("fit_validation")
        target_n = int(n_toys if n_toys is not None else validation.get("n_toys", 200))
        return pd.DataFrame(
            [
                check_fit_validation_toys(point, self.study_dir, n_toys=target_n)
                for point in self.points
            ]
        )

    def print_fit_validation_status(
        self,
        df: Optional[pd.DataFrame] = None,
        n_toys: Optional[int] = None,
    ) -> None:
        """Print fit-validation toy completion status and aggregate progress."""
        validation = self.section("fit_validation")
        target_n = int(n_toys if n_toys is not None else validation.get("n_toys", 200))
        status_df = df if df is not None else self.check_fit_validation_toys(target_n)
        display_cols = [
            "point_id",
            "co_cut",
            "ndbd_cutoff",
            "co_shift",
            "n_toys_completed",
            "n_toys_target",
            "status",
        ]
        available = [column for column in display_cols if column in status_df.columns]
        print(status_df[available].to_string(index=False))
        completed = int(status_df["n_toys_completed"].sum()) if not status_df.empty else 0
        print(f"Fit-validation nfits done: {completed}/{len(self.points) * target_n}")

    def run_fit_validation_toys(
        self,
        n_toys: Optional[int] = None,
        seed: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        prior_width: Optional[str] = None,
        mkchain_samples: Optional[int] = None,
        force: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Generate and fit validation toys for each point in the study."""
        from qpym2.studies.fit_validation import (
            check_fit_validation_toys,
            run_fit_validation_toys,
        )

        validation = self.section("fit_validation")
        target_n = int(n_toys if n_toys is not None else validation.get("n_toys", 200))
        master_seed = int(seed if seed is not None else validation.get("seed", 42))
        effective_run = self.section_run(
            name="fit_validation",
            chains=chains,
            draws=draws,
            tune=tune,
        )
        total_fits = len(self.points) * target_n
        completed_fits = 0
        campaign_started = time.monotonic()
        results: Dict[str, Any] = {}

        for point in self.points:
            status = check_fit_validation_toys(point, self.study_dir, n_toys=target_n)
            if not force and status["is_completed"]:
                completed_fits += target_n
                if verbose:
                    print(
                        f"[{point.point_id}] nfits done: {completed_fits}/{total_fits} "
                        f"(cached; skipping).",
                        flush=True,
                    )
                results[point.point_id] = {"status": "SKIPPED", "path": status["task_csv"]}
                continue

            model = self.cfg.get_model(point.model_key)
            output_path = run_fit_validation_toys(
                point=point,
                paths=self.cfg.paths,
                stage=self.cfg.stage,
                model=model,
                study_dir=self.study_dir,
                run=effective_run,
                n_toys=target_n,
                seed=master_seed,
                prior_width=prior_width,
                mkchain_samples=mkchain_samples,
                truth_estimator=str(validation.get("truth_estimator", "posterior_mode")),
                force=force,
                verbose=verbose,
                progress_offset=completed_fits,
                progress_total=total_fits,
                progress_started_at=campaign_started,
            )
            completed_fits += target_n
            results[point.point_id] = {"status": "COMPLETED", "path": str(output_path)}

        return results

    def check_fits(
        self,
        prior_width: Optional[str] = None,
        mkchain_samples: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
    ) -> pd.DataFrame:
        """Check fit status across all points in the study."""
        eff_run = self.section_run(chains=chains, draws=draws, tune=tune)
        records = [
            p.check_fit(
                self.cfg.paths,
                self.cfg.stage,
                self.cfg.get_model(p.model_key),
                run=eff_run,
                prior_width=prior_width,
                mkchain_samples=mkchain_samples,
            )
            for p in self.points
        ]
        return pd.DataFrame(records)

    def print_fit_status(self, df: Optional[pd.DataFrame] = None) -> None:
        """Print human-readable summary of fit completion status across study points."""
        status_df = df if df is not None else self.check_fits()
        total_points = len(status_df)
        fitted_points = sum(status_df["is_fitted"]) if "is_fitted" in status_df else 0

        print("\n" + "=" * 70)
        print(f"Study Fits: {self.name} ({total_points} total points)")
        print(f"Directory: {self.study_dir}")
        print("=" * 70)

        display_cols = [
            "task_id",
            "point_id",
            "co_shift",
            "output_uuid",
            "is_fitted",
            "has_trace",
            "status",
        ]
        avail_cols = [c for c in display_cols if c in status_df.columns]
        print(status_df[avail_cols].to_string(index=False))

        print("-" * 70)
        if fitted_points == total_points:
            print(f"✓ All {total_points} fits are COMPLETED.")
        else:
            print(
                f"⏳ {fitted_points}/{total_points} fits completed ({total_points - fitted_points} pending)."
            )
        print("=" * 70 + "\n")

    def run_fits(
        self,
        save_trace: Optional[bool] = None,
        force: bool = False,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        prior_width: Optional[str] = None,
        mkchain_samples: Optional[int] = None,
        single_core: Optional[bool] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Execute Bayesian fits across all points in the study."""
        sqlite_path = self.study_dir / f"{self.name}.sqlite"
        init_study_db(sqlite_path)

        eff_run = self.section_run(
            chains=chains,
            draws=draws,
            tune=tune,
            single_core=single_core,
            save_trace=save_trace,
        )

        results: Dict[str, Any] = {}
        for p in self.points:
            model = self.cfg.get_model(p.model_key)
            fit_status = p.check_fit(
                self.cfg.paths,
                self.cfg.stage,
                model,
                run=eff_run,
                prior_width=prior_width,
                mkchain_samples=mkchain_samples,
            )
            if not force and fit_status.get("is_fitted", False):
                if verbose:
                    print(
                        f"[{p.point_id}] Fit {fit_status['output_uuid']} already exists. Skipping."
                    )
                record_study_point(
                    sqlite_path,
                    {
                        "point_id": p.point_id,
                        "task_id": p.task_id,
                        "model_key": p.model_key,
                        "co_shift": p.co_shift,
                        "ndbd_shift": p.ndbd_shift,
                        "co_cut": str(p.co_cut),
                        "output_uuid": fit_status["output_uuid"],
                        "status": "completed",
                    },
                )
                results[p.point_id] = {
                    "status": "SKIPPED",
                    "output_uuid": fit_status["output_uuid"],
                }
                continue

            if verbose:
                print(
                    f"[{p.point_id}] Executing fit for output UUID {fit_status['output_uuid']}..."
                )

            fit_res = p.run_fit(
                paths=self.cfg.paths,
                stage=self.cfg.stage,
                model=model,
                run=eff_run,
                prior_width=prior_width,
                mkchain_samples=mkchain_samples,
                force=force,
                study_dir=self.study_dir,
                verbose=verbose,
            )
            results[p.point_id] = fit_res

        return results

    def collect_results(
        self,
        output_csv: Optional[Union[str, Path]] = None,
        prior_width: Optional[str] = None,
        mkchain_samples: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
    ) -> pd.DataFrame:
        """Aggregate completed fit metrics across all study points into results.csv."""
        sqlite_path = self.study_dir / f"{self.name}.sqlite"
        init_study_db(sqlite_path)

        eff_run = self.section_run(chains=chains, draws=draws, tune=tune)

        records = []
        for p in self.points:
            fit_status = p.check_fit(
                self.cfg.paths,
                self.cfg.stage,
                self.cfg.get_model(p.model_key),
                run=eff_run,
                prior_width=prior_width,
                mkchain_samples=mkchain_samples,
            )
            if not fit_status.get("is_fitted", False):
                continue

            fit_prefix = fit_status["fit_prefix"]
            table, trace, data, metadata = read_fit(fit_prefix)

            row: Dict[str, Any] = {
                "point_id": p.point_id,
                "task_id": p.task_id,
                "model_key": p.model_key,
                "co_shift": p.co_shift,
                "ndbd_shift": p.ndbd_shift,
                "co_cut": str(p.co_cut),
                "ndbd_cutoff": str(p.ndbd_cutoff),
                "output_uuid": fit_status["output_uuid"],
                "has_trace": fit_status["has_trace"],
            }

            if trace is not None and hasattr(trace, "posterior"):
                for var in trace.posterior.data_vars:
                    vals = trace.posterior[var].values
                    row[f"{var}_mean"] = float(vals.mean())
                    row[f"{var}_std"] = float(vals.std())
                    row[f"{var}_q05"] = float(np.percentile(vals, 5))
                    row[f"{var}_q50"] = float(np.percentile(vals, 50))
                    row[f"{var}_q90"] = float(np.percentile(vals, 90))
                    row[f"{var}_q95"] = float(np.percentile(vals, 95))
            elif table is not None and hasattr(table, "index"):
                for comp_name in table.index:
                    if "integral" in table.columns:
                        row[f"{comp_name}_integral"] = float(table.loc[comp_name, "integral"])

            records.append(row)

            sqlite_rec = dict(row)
            sqlite_rec["status"] = "completed"
            record_study_point(sqlite_path, sqlite_rec)

        results_df = pd.DataFrame(records)
        target_csv = Path(output_csv) if output_csv else (self.study_dir / "results.csv")
        results_df.to_csv(target_csv, index=False)
        print(f"[INFO] Collected results for {len(results_df)} points to: {target_csv}")
        return results_df

    # --- Bias Toys ---

    def check_bias_toys(self, n_toys: Optional[int] = None) -> pd.DataFrame:
        """Check bias toy completion status across all study points."""
        bsec = self.section("bias")
        target_n = n_toys if n_toys is not None else int(bsec.get("n_toys", 200))

        records = [p.check_bias_toys(self.study_dir, n_toys=target_n) for p in self.points]
        return pd.DataFrame(records)

    def print_bias_status(
        self, df: Optional[pd.DataFrame] = None, n_toys: Optional[int] = None
    ) -> None:
        """Print human-readable summary of bias toy completion across study points."""
        status_df = df if df is not None else self.check_bias_toys(n_toys=n_toys)
        total_points = len(status_df)
        completed_points = sum(status_df["is_completed"]) if "is_completed" in status_df else 0

        print("\n" + "=" * 70)
        print(f"Bias Study Toys: {self.name} ({total_points} total points)")
        print(f"Directory: {self.study_dir}")
        print("=" * 70)

        display_cols = [
            "task_id",
            "point_id",
            "co_shift",
            "n_toys_completed",
            "n_toys_target",
            "is_completed",
            "status",
        ]
        avail_cols = [c for c in display_cols if c in status_df.columns]
        print(status_df[avail_cols].to_string(index=False))

        print("-" * 70)
        if completed_points == total_points:
            print(f"✓ All {total_points} bias toy tasks are COMPLETED.")
        else:
            print(f"⏳ {completed_points}/{total_points} bias toy tasks completed.")
        print("=" * 70 + "\n")

    def run_bias_toys(
        self,
        n_toys: Optional[int] = None,
        bias_min: Optional[float] = None,
        bias_max: Optional[float] = None,
        seed: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        target_accept: Optional[float] = None,
        fit_fn: Optional[Any] = None,
        force: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Execute bias toy fits across all points in the study."""
        bsec = self.section("bias")

        _n_toys = int(n_toys if n_toys is not None else bsec.get("n_toys", 200))
        _bias_min = float(bias_min if bias_min is not None else bsec.get("bias_min", 5.0))
        _bias_max = float(bias_max if bias_max is not None else bsec.get("bias_max", 200.0))
        _seed = int(seed if seed is not None else bsec.get("seed", 42))
        eff_run = self.section_run(
            "bias",
            default_chains=4,
            default_draws=2000,
            default_tune=500,
            default_single_core=True,
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
        )

        results = {}
        for p in self.points:
            if not force:
                st = p.check_bias_toys(self.study_dir, n_toys=_n_toys)
                if st["is_completed"]:
                    if verbose:
                        print(
                            f"[{p.point_id}] Bias toys completed ({st['n_toys_completed']} rows). Skipping."
                        )
                    results[p.point_id] = {"status": "SKIPPED", "task_csv": st["task_csv"]}
                    continue

            if verbose:
                print(
                    f"[{p.point_id}] Running {_n_toys} bias toys (injections in [{_bias_min}, {_bias_max}])..."
                )

            csv_path = p.run_bias_toys(
                paths=self.cfg.paths,
                stage=self.cfg.stage,
                model=self.cfg.get_model(p.model_key),
                study_dir=self.study_dir,
                run=eff_run,
                n_toys=_n_toys,
                bias_min=_bias_min,
                bias_max=_bias_max,
                seed=_seed,
                prior_width=bsec.get("prior_width"),
                mkchain_samples=(
                    int(bsec["mkchain_samples"])
                    if "mkchain_samples" in bsec and bsec["mkchain_samples"] is not None
                    else None
                ),
                fit_fn=fit_fn,
                force=force,
                verbose=verbose,
            )
            results[p.point_id] = {"status": "COMPLETED", "task_csv": str(csv_path)}

        return results

    def collect_bias_results(
        self,
        output_csv: Optional[Union[str, Path]] = None,
        xmin: Optional[float] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Merge bias task CSVs into results.csv and compute calibration parameters."""
        from qpym2.studies.toys import collect_bias_results

        return collect_bias_results(
            study=self,
            output_csv=output_csv,
            xmin=xmin,
            verbose=verbose,
        )

    # --- Sensitivity Toys ---

    def check_sens_toys(self, n_toys: Optional[int] = None) -> pd.DataFrame:
        """Check sensitivity toy completion status across all study points."""
        ssec = self.section("sens")
        target_n = n_toys if n_toys is not None else int(ssec.get("n_toys", 200))

        records = [p.check_sens_toys(self.study_dir, n_toys=target_n) for p in self.points]
        return pd.DataFrame(records)

    def print_sens_status(
        self, df: Optional[pd.DataFrame] = None, n_toys: Optional[int] = None
    ) -> None:
        """Print human-readable summary of sensitivity toy completion across study points."""
        status_df = df if df is not None else self.check_sens_toys(n_toys=n_toys)
        total_points = len(status_df)
        completed_points = sum(status_df["is_completed"]) if "is_completed" in status_df else 0

        print("\n" + "=" * 70)
        print(f"Sensitivity Study Toys: {self.name} ({total_points} total points)")
        print(f"Directory: {self.study_dir}")
        print("=" * 70)

        display_cols = [
            "task_id",
            "point_id",
            "co_shift",
            "n_toys_completed",
            "n_toys_target",
            "is_completed",
            "status",
        ]
        avail_cols = [c for c in display_cols if c in status_df.columns]
        print(status_df[avail_cols].to_string(index=False))

        print("-" * 70)
        if completed_points == total_points:
            print(f"✓ All {total_points} sensitivity toy tasks are COMPLETED.")
        else:
            print(f"⏳ {completed_points}/{total_points} sensitivity toy tasks completed.")
        print("=" * 70 + "\n")

    def run_sens_toys(
        self,
        n_toys: Optional[int] = None,
        seed: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        target_accept: Optional[float] = None,
        fit_fn: Optional[Any] = None,
        force: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Execute sensitivity toy fits across all points in the study."""
        ssec = self.section("sens")

        _n_toys = int(n_toys if n_toys is not None else ssec.get("n_toys", 200))
        _seed = int(seed if seed is not None else ssec.get("seed", 42))
        eff_run = self.section_run(
            "sens",
            default_chains=4,
            default_draws=2000,
            default_tune=500,
            default_single_core=True,
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
        )

        results = {}
        for p in self.points:
            if not force:
                st = p.check_sens_toys(self.study_dir, n_toys=_n_toys)
                if st["is_completed"]:
                    if verbose:
                        print(
                            f"[{p.point_id}] Sensitivity toys completed ({st['n_toys_completed']} rows). Skipping."
                        )
                    results[p.point_id] = {"status": "SKIPPED", "task_csv": st["task_csv"]}
                    continue

            if verbose:
                print(f"[{p.point_id}] Running {_n_toys} sensitivity toys (H0: ndbd=0)...")

            csv_path = p.run_sens_toys(
                paths=self.cfg.paths,
                stage=self.cfg.stage,
                model=self.cfg.get_model(p.model_key),
                study_dir=self.study_dir,
                run=eff_run,
                n_toys=_n_toys,
                seed=_seed,
                prior_width=ssec.get("prior_width"),
                mkchain_samples=(
                    int(ssec["mkchain_samples"])
                    if "mkchain_samples" in ssec and ssec["mkchain_samples"] is not None
                    else None
                ),
                fit_fn=fit_fn,
                force=force,
                verbose=verbose,
            )
            results[p.point_id] = {"status": "COMPLETED", "task_csv": str(csv_path)}

        return results

    def collect_sens_results(
        self,
        output_csv: Optional[Union[str, Path]] = None,
        bias_calibration: Optional[Union[str, Path, Dict[str, Any]]] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Merge sensitivity task CSVs and compute summary quantiles per point."""
        from qpym2.studies.toys import collect_sens_results

        return collect_sens_results(
            study=self,
            output_csv=output_csv,
            bias_calibration=bias_calibration,
            verbose=verbose,
        )

    # --- Systematics ---

    def check_syst(self, n_samples: Optional[int] = None) -> pd.DataFrame:
        """Check systematic task completion status across all study points."""
        from qpym2.studies.syst_runner import check_syst

        return check_syst(self, n_samples=n_samples)

    def print_syst_status(
        self, df: Optional[pd.DataFrame] = None, n_samples: Optional[int] = None
    ) -> None:
        """Print human-readable summary of systematic task completion across study points."""
        from qpym2.studies.syst_runner import print_syst_status

        return print_syst_status(self, df=df, n_samples=n_samples)

    def run_syst(
        self,
        n_samples: Optional[int] = None,
        seed: Optional[int] = None,
        chains: Optional[int] = None,
        draws: Optional[int] = None,
        tune: Optional[int] = None,
        target_accept: Optional[float] = None,
        stat_only: Optional[bool] = None,
        bias_calibration: Optional[Union[str, Path, Dict[str, Any]]] = None,
        fit_fn: Optional[Any] = None,
        save_traces: Optional[bool] = None,
        force: bool = False,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Execute systematic fits across all points in the study."""
        from qpym2.studies.syst_runner import run_syst

        return run_syst(
            study=self,
            n_samples=n_samples,
            seed=seed,
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
            stat_only=stat_only,
            bias_calibration=bias_calibration,
            fit_fn=fit_fn,
            save_traces=save_traces,
            force=force,
            verbose=verbose,
        )

    def collect_syst_results(
        self,
        bias_calibration: Optional[Union[str, Path, Dict[str, Any]]] = None,
        nominal_post: Optional[np.ndarray] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Merge systematic task CSVs, compute deltas against nominal, and update SQLite."""
        from qpym2.studies.syst_runner import collect_syst_results

        return collect_syst_results(
            study=self,
            bias_calibration=bias_calibration,
            nominal_post=nominal_post,
            verbose=verbose,
        )

    # --- Marginalisation ---

    def run_marginalization(
        self,
        exposure: Optional[float] = None,
        eff_mc: Optional[float] = None,
        psa_mean: Optional[float] = None,
        psa_sig: Optional[float] = None,
        n_smear: int = 200000,
        rng_seed: int = 42,
        extend_method: str = "skew_norm",
        bias_calibration: Optional[Union[str, Path, Dict[str, Any]]] = None,
        nominal_post: Optional[np.ndarray] = None,
        verbose: bool = True,
    ) -> Dict[str, Any]:
        """Execute full rate marginalisation, split-Gaussian smearing, and limit extraction."""
        from qpym2.studies.marginalize import run_marginalization

        return run_marginalization(
            study=self,
            exposure=exposure,
            eff_mc=eff_mc,
            psa_mean=psa_mean,
            psa_sig=psa_sig,
            n_smear=n_smear,
            rng_seed=rng_seed,
            extend_method=extend_method,
            bias_calibration=bias_calibration,
            nominal_post=nominal_post,
            verbose=verbose,
        )

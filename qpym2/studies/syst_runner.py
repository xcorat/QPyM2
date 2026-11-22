"""Systematics campaign runner, status reporting, and result aggregation dispatcher."""

import json
from pathlib import Path
from typing import Any, Dict, Optional, Union

import pandas as pd

from qpym2.storage.study import collect_study_results
from qpym2.studies import syst_bm, syst_co_shift, syst_lss, syst_mc, syst_template


def _resolve_category(study_or_spec: Any) -> str:
    """Normalize systematic category and optional subcommand from study spec or dict."""
    if hasattr(study_or_spec, "section"):
        ssec = study_or_spec.section("syst")
    elif isinstance(study_or_spec, dict):
        ssec = study_or_spec.get("syst") or {}
    else:
        scfg = getattr(study_or_spec, "syst", None)
        ssec = (
            {
                "category": getattr(scfg, "category", "bmmc"),
                "subcommand": getattr(scfg, "subcommand", None),
            }
            if scfg is not None
            else {}
        )
    category = str(ssec.get("category", "bmmc"))
    subcmd = ssec.get("subcommand")
    if category == "lss" and subcmd:
        category = f"lss_{subcmd}"
    return category


def check_syst(study: Any, n_samples: Optional[int] = None) -> pd.DataFrame:
    """Check systematic task completion status across all study points."""
    ssec = study.section("syst")
    category = _resolve_category(study)

    target_n = n_samples
    if target_n is None and "n_samples" in ssec and ssec["n_samples"] is not None:
        target_n = int(ssec["n_samples"])
    if target_n is None:
        target_n = 100

    datasets = list(ssec["datasets"]) if ssec.get("datasets") else None
    dq_mode = str(ssec.get("dq_mode", "pm1"))

    records = []
    if category in ("co_shift", "co_marg", "co_marginalization"):
        return syst_co_shift.check_syst_co_shift(study)

    for p in study.points:
        if category in ("lss_sscl", "lss_dq"):
            records.append(
                syst_lss.check_syst_lss(
                    p,
                    study.study_dir,
                    category=category,
                    datasets=datasets,
                    n_samples=target_n,
                    dq_mode=dq_mode,
                )
            )
        elif category in ("bmmc", "mc_stats", "bm_norm"):
            records.append(syst_mc.check_syst_mc(p, study.study_dir, n_samples=target_n))
        elif category == "bm_threshold":
            _var = str(ssec.get("variant", "Threshold250"))
            records.append(syst_bm.check_syst_bm_threshold(p, study.study_dir, variant=_var))
        elif category == "bm_binning":
            _vars = ssec.get("variants")
            records.append(syst_bm.check_syst_bm_binning(p, study.study_dir, variants=_vars))
        elif category in ("bin_size", "template_binning"):
            _sizes = ssec.get("bin_sizes")
            records.append(
                syst_template.check_syst_template_binning(p, study.study_dir, bin_sizes=_sizes)
            )
        else:
            records.append(syst_mc.check_syst_mc(p, study.study_dir, n_samples=target_n))

    return pd.DataFrame(records)


def print_syst_status(
    study: Any, df: Optional[pd.DataFrame] = None, n_samples: Optional[int] = None
) -> None:
    """Print human-readable summary of systematic task completion across study points."""
    status_df = df if df is not None else check_syst(study, n_samples=n_samples)
    total_points = len(status_df)
    completed_points = sum(status_df["is_completed"]) if "is_completed" in status_df else 0
    category = _resolve_category(study)

    print("\n" + "=" * 70)
    print(f"Systematic Study Tasks [{category}]: {study.name} ({total_points} total points)")
    print(f"Directory: {study.study_dir}")
    print("=" * 70)

    display_cols = [
        "task_id",
        "point_id",
        "co_shift",
        "n_samples_completed",
        "n_samples_target",
        "is_completed",
        "status",
    ]
    avail_cols = [c for c in display_cols if c in status_df.columns]
    print(status_df[avail_cols].to_string(index=False))

    print("-" * 70)
    if completed_points == total_points:
        print(f"✓ All {total_points} systematic tasks are COMPLETED.")
    else:
        print(f"⏳ {completed_points}/{total_points} systematic tasks completed.")
    print("=" * 70 + "\n")


def run_syst(
    study: Any,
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
    ssec = study.section("syst")
    category = _resolve_category(study)

    if category in ("co_shift", "co_marg", "co_marginalization"):
        return syst_co_shift.run_syst_co_shift(
            study,
            chains=chains,
            draws=draws,
            tune=tune,
            target_accept=target_accept,
            force=force,
            verbose=verbose,
        )

    _n_samples = int(n_samples if n_samples is not None else ssec.get("n_samples", 100))
    _seed = int(seed if seed is not None else ssec.get("seed", 42))
    _stat_only = bool(stat_only if stat_only is not None else ssec.get("stat_only", False))
    _bias_calib = (
        bias_calibration if bias_calibration is not None else ssec.get("bias_calibration")
    )
    _datasets = list(ssec.get("datasets") or []) or None
    _dq_mode = str(ssec.get("dq_mode", "pm1"))
    eff_run = study.section_run(
        "syst",
        default_chains=2,
        default_draws=2500,
        default_tune=500,
        default_single_core=True,
        chains=chains,
        draws=draws,
        tune=tune,
        target_accept=target_accept,
        save_trace=save_traces,
    )

    results = {}
    for p in study.points:
        if not force:
            if category in ("lss_sscl", "lss_dq"):
                st = syst_lss.check_syst_lss(
                    p,
                    study.study_dir,
                    category=category,
                    datasets=_datasets,
                    n_samples=_n_samples,
                    dq_mode=_dq_mode,
                )
            elif category == "bm_threshold":
                _var = str(ssec.get("variant", "Threshold250"))
                st = syst_bm.check_syst_bm_threshold(p, study.study_dir, variant=_var)
            elif category == "bm_binning":
                _vars = ssec.get("variants")
                st = syst_bm.check_syst_bm_binning(p, study.study_dir, variants=_vars)
            elif category in ("bin_size", "template_binning"):
                _sizes = ssec.get("bin_sizes")
                st = syst_template.check_syst_template_binning(p, study.study_dir, bin_sizes=_sizes)
            else:
                st = syst_mc.check_syst_mc(p, study.study_dir, n_samples=_n_samples)

            if st["is_completed"]:
                if verbose:
                    print(
                        f"[{p.point_id}] Systematic fits for '{category}' already completed. Skipping."
                    )
                results[p.point_id] = (Path(st["task_csv"]), Path(st["task_h5"]))
                continue

        point_model = study.cfg.get_model(p.model_key)

        if category in ("lss_sscl", "lss_dq"):
            _lss_path = ssec.get("lss_data_path")
            res = syst_lss.run_syst_lss(
                p,
                paths=study.cfg.paths,
                stage=study.cfg.stage,
                model=point_model,
                study_dir=study.study_dir,
                run=eff_run,
                category=category,
                datasets=_datasets,
                dq_mode=_dq_mode,
                n_samples=_n_samples,
                lss_data_path=_lss_path,
                seed=_seed,
                bias_calibration=_bias_calib,
                fit_fn=fit_fn,
                save_traces=eff_run.save_trace,
                force=force,
                verbose=verbose,
                spec=study.spec,
            )
        elif category == "bm_threshold":
            _var = str(ssec.get("variant", "Threshold250"))
            _mk_syst = str(ssec.get("model_key_syst", "tech_note_250"))
            _raw = ssec.get("results_raw_path")
            _dbias = ssec.get("dedicated_bias_csv")
            res = syst_bm.run_syst_bm_threshold(
                p,
                paths=study.cfg.paths,
                stage=study.cfg.stage,
                model=point_model,
                model_syst=study.cfg.get_model(_mk_syst),
                study_dir=study.study_dir,
                run=eff_run,
                variant=_var,
                results_raw_path=_raw,
                seed=_seed,
                bias_calibration=_bias_calib,
                dedicated_bias_csv=_dbias,
                fit_fn=fit_fn,
                save_traces=eff_run.save_trace,
                force=force,
                verbose=verbose,
                spec=study.spec,
            )
        elif category == "bm_binning":
            _vars = ssec.get("variants")
            _raw = ssec.get("results_raw_path")
            res = syst_bm.run_syst_bm_binning(
                p,
                paths=study.cfg.paths,
                stage=study.cfg.stage,
                model=point_model,
                study_dir=study.study_dir,
                run=eff_run,
                variants=_vars,
                results_raw_path=_raw,
                seed=_seed,
                bias_calibration=_bias_calib,
                fit_fn=fit_fn,
                save_traces=eff_run.save_trace,
                force=force,
                verbose=verbose,
                spec=study.spec,
            )
        elif category in ("bin_size", "template_binning"):
            _sizes = ssec.get("bin_sizes")
            res = syst_template.run_syst_template_binning(
                p,
                paths=study.cfg.paths,
                stage=study.cfg.stage,
                model=point_model,
                study_dir=study.study_dir,
                run=eff_run,
                bin_sizes=_sizes,
                seed=_seed,
                bias_calibration=_bias_calib,
                fit_fn=fit_fn,
                save_traces=eff_run.save_trace,
                force=force,
                verbose=verbose,
                spec=study.spec,
            )
        else:
            res = syst_mc.run_syst_mc(
                p,
                paths=study.cfg.paths,
                stage=study.cfg.stage,
                model=point_model,
                study_dir=study.study_dir,
                run=eff_run,
                n_samples=_n_samples,
                seed=_seed,
                stat_only=_stat_only,
                bias_calibration=_bias_calib,
                fit_fn=fit_fn,
                save_traces=eff_run.save_trace,
                force=force,
                verbose=verbose,
                spec=study.spec,
            )
        results[p.point_id] = res

    return results


def collect_syst_results(
    study: Any,
    bias_calibration: Optional[Union[str, Path, Dict[str, Any]]] = None,
    nominal_post: Optional[Any] = None,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Merge systematic task CSVs, compute deltas against nominal, and record summary."""
    ssec = study.section("syst")
    category = _resolve_category(study)

    if category in ("co_shift", "co_marg", "co_marginalization"):
        res = syst_co_shift.collect_syst_co_shift(
            study,
            bias_calibration=bias_calibration,
            verbose=verbose,
        )
        return {"results_df": pd.DataFrame(), "summary": res["summary"]}

    merged_df = collect_study_results(study.study_dir, study.name)
    if merged_df.empty:
        if verbose:
            print(f"[WARN] No systematic task CSV results found in {study.study_dir}/tasks.")
        return {"results_df": merged_df, "summary": {}}

    calib_dict: Dict[str, Any] = {}
    if isinstance(bias_calibration, dict):
        calib_dict = bias_calibration
    elif bias_calibration is not None:
        cpath = Path(bias_calibration)
        if not cpath.is_absolute():
            cpath = study.study_dir / cpath if (study.study_dir / cpath).exists() else Path(cpath)
        if cpath.exists():
            with open(cpath, "r", encoding="utf-8") as f:
                calib_dict = json.load(f)
    else:
        cfg_calib = ssec.get("bias_calibration")
        if cfg_calib:
            cpath = Path(str(cfg_calib))
            if not cpath.is_absolute():
                cpath = (
                    study.study_dir / cpath if (study.study_dir / cpath).exists() else Path(cpath)
                )
            if cpath.exists():
                with open(cpath, "r", encoding="utf-8") as f:
                    calib_dict = json.load(f)
        elif (study.study_dir / "bias_calibration.json").exists():
            with open(study.study_dir / "bias_calibration.json", "r", encoding="utf-8") as f:
                calib_dict = json.load(f)

    summaries: Dict[str, Any] = {}
    for p in study.points:
        point_df = merged_df[merged_df["point_id"] == p.point_id].copy()
        if point_df.empty:
            continue

        if category in ("lss_sscl", "lss_dq"):
            s_entry = syst_lss.collect_syst_lss(
                study, p, point_df, category, calib_dict, nominal_post, verbose=verbose
            )
        elif category == "bm_threshold":
            s_entry = syst_bm.collect_syst_bm_threshold(
                study, p, point_df, calib_dict, nominal_post, verbose=verbose
            )
        elif category == "bm_binning":
            s_entry = syst_bm.collect_syst_bm_binning(
                study, p, point_df, calib_dict, nominal_post, verbose=verbose
            )
        elif category in ("bin_size", "template_binning"):
            s_entry = syst_template.collect_syst_template_binning(
                study, p, point_df, calib_dict, nominal_post, verbose=verbose
            )
        else:
            s_entry = syst_mc.collect_syst_mc(
                study, p, point_df, calib_dict, nominal_post, verbose=verbose
            )

        if s_entry:
            summaries[p.point_id] = s_entry

    summary_file = study.study_dir / "syst_summary.json"
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summaries, f, indent=2)

    if verbose:
        print(
            f"[INFO] Saved systematic summary metrics for {len(summaries)} points: {summary_file}"
        )

    return {"results_df": merged_df, "summary": summaries}

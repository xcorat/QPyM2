import marimo

__generated_with = "0.25.1"
app = marimo.App(width="medium")


@app.cell
def _():
    from pathlib import Path

    import marimo as mo
    import pandas as pd
    from omegaconf import OmegaConf

    import qpym2.cfg as qpym2_cfg
    from qpym2.cfg.config_builders import (
        build_input_config,
        build_staging_config,
        get_artifact_store_dir,
        get_comp_cfg,
        get_h2uv_model,
        get_model_storage_coords,
        validate_staging_coverage,
    )
    from qpym2.cfg.hydra_adapter import (
        HydraConfigManager,
        get_config,
        get_data_root,
        resolve_config_dir,
        resolve_data_path,
    )

    return (
        HydraConfigManager,
        OmegaConf,
        Path,
        build_input_config,
        build_staging_config,
        get_artifact_store_dir,
        get_comp_cfg,
        get_config,
        get_data_root,
        get_h2uv_model,
        get_model_storage_coords,
        mo,
        pd,
        qpym2_cfg,
        resolve_config_dir,
        resolve_data_path,
        validate_staging_coverage,
    )


@app.cell
def _(mo, resolve_config_dir):
    default_config_dir, config_dir_source = resolve_config_dir()
    config_dir_input = mo.ui.text(
        value=str(default_config_dir),
        label="Config directory",
        full_width=True,
    )

    source_names = {
        "flag": "explicit config_dir",
        "QPYM2_CONFIG_DIR": "QPYM2_CONFIG_DIR environment variable",
        "data_dir": "<data dir>/config",
        "cwd": "./config in the current working directory",
        "repo": "repository config/ directory",
    }
    source_note = source_names.get(config_dir_source, config_dir_source)
    if config_dir_source == "cwd":
        source_notice = mo.callout(
            mo.md(
                f"Default config source: **{source_note}**. Confirm this is the intended config tree "
                "before relying on the results."
            ),
            kind="warn",
        )
    else:
        source_notice = mo.md(f"Default config source: **{source_note}**.")

    mo.vstack(
        [
            mo.md(
                """
                # QPyM2 Config Validation

                Inspect how QPyM2 locates, composes, resolves, and adapts its Hydra configuration.
                This notebook does not open ROOT/HDF5 inputs or write files. A configured path may
                be valid even when the corresponding data directory is not present on this machine.
                """
            ),
            config_dir_input,
            source_notice,
        ]
    )
    return (config_dir_input,)


@app.cell
def _(HydraConfigManager, Path, config_dir_input, mo, pd):
    config_dir = Path(config_dir_input.value).expanduser().resolve()
    HydraConfigManager.set_config_dir(config_dir)
    config_options = HydraConfigManager.list_options()
    config_defaults = HydraConfigManager.get_default_selections()

    def _choices(tier, fallback):
        choices = config_options.get(tier, [])
        return choices or [fallback]

    environment_options = _choices("environments", "local")
    staging_options = _choices("staging", "default")
    analysis_options = _choices("analysis", "base")

    def _preferred(tier, options, fallback):
        candidate = config_defaults.get(tier)
        return (
            candidate if candidate in options else fallback if fallback in options else options[0]
        )

    environment = mo.ui.dropdown(
        options=environment_options,
        value=_preferred("environment", environment_options, "local"),
        label="Environment",
    )
    staging = mo.ui.dropdown(
        options=staging_options,
        value=_preferred("staging", staging_options, "default"),
        label="Staging",
    )
    analysis = mo.ui.dropdown(
        options=analysis_options,
        value=_preferred("analysis", analysis_options, "base"),
        label="Analysis",
    )

    options_table = mo.ui.table(
        pd.DataFrame(
            [
                {"tier": tier, "available options": ", ".join(config_options.get(tier, []))}
                for tier in ("environments", "staging", "analysis")
            ]
        ),
        selection=None,
    )
    mo.vstack(
        [
            mo.md("## 1. Config tree and selections"),
            mo.md(
                "Model names are **not** a Hydra config tier in the current setup; they are entries "
                "under `models` in the selected analysis config."
            ),
            options_table,
            mo.hstack([environment, staging, analysis]),
        ]
    )
    return analysis, environment, staging


@app.cell
def _(analysis, config_dir_input, environment, get_config, mo, staging):
    try:
        cfg = get_config(
            config_dir=config_dir_input.value,
            environment=environment.value,
            staging=staging.value,
            analysis=analysis.value,
        )
        config_error = None
    except Exception as exc:
        cfg = None
        config_error = f"{type(exc).__name__}: {exc}"

    if cfg is None:
        config_result = mo.callout(
            mo.md(f"Could not compose the selected configuration: `{config_error}`"),
            kind="danger",
        )
    else:
        config_result = mo.callout(
            mo.md(
                f"Composed `{environment.value}` / `{staging.value}` / `{analysis.value}` "
                f"from `{config_dir_input.value}`."
            ),
            kind="success",
        )
    mo.vstack([mo.md("## 2. Compose configuration"), config_result])
    return cfg, config_error


@app.cell
def _(OmegaConf, cfg, mo, qpym2_cfg):
    if cfg is None:
        resolved_config_view = mo.md(
            "Configuration YAML is unavailable until composition succeeds."
        )
        config_versions = None
    else:
        config_yaml = OmegaConf.to_yaml(cfg, resolve=True)
        resolved_config_view = mo.accordion(
            {"Resolved composed YAML": mo.md(f"```yaml\n{config_yaml}\n```")}
        )
        config_versions = {
            "package": qpym2_cfg.__version__,
            "pipeline": str(cfg.get("pipeline", {}).get("version", "not configured")),
        }

    if config_versions is None:
        version_view = mo.md("")
    else:
        version_view = mo.md(
            f"Package version: **{config_versions['package']}** · "
            f"Configured pipeline version: **{config_versions['pipeline']}**. "
            "These labels are reported independently; they need not match."
        )
    mo.vstack([mo.md("## 3. Resolved values"), version_view, resolved_config_view])
    return (config_versions,)


@app.cell
def _(build_staging_config, cfg, get_data_root, get_model_storage_coords, mo, pd):
    def _result(label, check):
        try:
            detail = check()
            return {"check": label, "status": "PASS", "detail": str(detail)}
        except Exception as exc:
            return {
                "check": label,
                "status": "FAIL",
                "detail": f"{type(exc).__name__}: {exc}",
            }

    if cfg is None:
        validation_rows = [{"check": "Composition", "status": "FAIL", "detail": "No config loaded"}]
    else:

        def _model_keys():
            keys = list(cfg.models.keys())
            if not keys:
                raise ValueError("No models are defined")
            return keys

        validation_rows = [
            _result("Infrastructure data root is absolute", lambda: get_data_root(cfg)),
            _result(
                "Staging ROI and coverage are valid",
                lambda: build_staging_config(cfg)["coverage"],
            ),
            _result(
                "QROOT branches and output schema are configured",
                lambda: build_staging_config(cfg)["qroot"],
            ),
            _result(
                "At least one named model is configured",
                _model_keys,
            ),
            _result(
                "Default model resolves",
                lambda: get_model_storage_coords(cfg),
            ),
        ]

    validations = pd.DataFrame(validation_rows)
    mo.vstack(
        [
            mo.md("## 4. Structural and builder checks"),
            mo.md(
                "These checks call package config helpers only. They do not assert that configured "
                "input or output directories exist."
            ),
            mo.ui.table(validations, selection=None),
        ]
    )
    return (validations,)


@app.cell
def _(cfg, mo):
    model_options = list(cfg.models.keys()) if cfg is not None and cfg.get("models") else []
    if not model_options:
        model_options = ["(unavailable)"]

    model_key = mo.ui.dropdown(
        options=model_options,
        value=(
            str(cfg.default_model)
            if cfg is not None and cfg.get("default_model") in model_options
            else model_options[0]
        ),
        label="Model key (from analysis config)",
    )
    mo.vstack(
        [
            mo.md("## 5. Inspect model adapters"),
            model_key,
        ]
    )
    return (model_key,)


@app.cell
def _(
    build_input_config,
    build_staging_config,
    cfg,
    get_artifact_store_dir,
    get_comp_cfg,
    get_h2uv_model,
    get_model_storage_coords,
    mo,
    model_key,
    pd,
):
    adapter_rows = []
    adapter_details = {}
    if cfg is not None and model_key.value != "(unavailable)":
        _adapters = [
            ("Staging contract", lambda: build_staging_config(cfg)),
            ("Input config", lambda: build_input_config(cfg, model_key=model_key.value)),
            ("Model storage coordinates", lambda: get_model_storage_coords(cfg, model_key.value)),
            ("Component groups", lambda: get_comp_cfg(cfg, model_key=model_key.value)),
            ("Artifact store path", lambda: get_artifact_store_dir(cfg)),
        ]
        for _name, _builder in _adapters:
            try:
                _value = _builder()
                adapter_details[_name] = _value
                adapter_rows.append({"adapter": _name, "status": "PASS", "result": str(_value)})
            except Exception as exc:
                adapter_details[_name] = {"error": f"{type(exc).__name__}: {exc}"}
                adapter_rows.append(
                    {
                        "adapter": _name,
                        "status": "FAIL",
                        "result": f"{type(exc).__name__}: {exc}",
                    }
                )

        try:
            _hist_model = get_h2uv_model(cfg, model_key=model_key.value)
            adapter_details["H2UV histogram model"] = {
                key: getattr(_hist_model, key, None)
                for key in (
                    "name",
                    "esum_min",
                    "esum_max",
                    "threshold",
                    "bin_size",
                    "binsize",
                    "umin",
                    "umax",
                    "vmin",
                    "vmax",
                )
            }
            adapter_rows.append(
                {
                    "adapter": "H2UV histogram model",
                    "status": "PASS",
                    "result": str(adapter_details["H2UV histogram model"]),
                }
            )
        except Exception as exc:
            adapter_details["H2UV histogram model"] = {"error": f"{type(exc).__name__}: {exc}"}
            adapter_rows.append(
                {
                    "adapter": "H2UV histogram model",
                    "status": "FAIL",
                    "result": f"{type(exc).__name__}: {exc}",
                }
            )
    else:
        adapter_rows.append(
            {"adapter": "Config builders", "status": "SKIP", "result": "No usable model config"}
        )

    adapter_results = pd.DataFrame(adapter_rows)
    mo.vstack(
        [
            mo.ui.table(adapter_results, selection=None),
            mo.accordion({"Builder outputs": mo.md("```text\n" + str(adapter_details) + "\n```")}),
        ]
    )
    return (adapter_details,)


@app.cell
def _(
    cfg,
    model_key,
    mo,
    pd,
    resolve_data_path,
    validate_staging_coverage,
):
    if cfg is None or model_key.value == "(unavailable)":
        path_rows = [
            {"check": "Path and coverage checks", "status": "SKIP", "detail": "No usable config"}
        ]
    else:
        path_rows = []
        for _label, _path in [
            ("Absolute paths pass through", "/tmp/qpym2-config-validation"),
            ("Relative paths resolve against configured data root", "qpym2-config-validation"),
        ]:
            try:
                _resolved = resolve_data_path(cfg, _path)
                path_rows.append({"check": _label, "status": "PASS", "detail": _resolved})
            except Exception as exc:
                path_rows.append(
                    {
                        "check": _label,
                        "status": "FAIL",
                        "detail": f"{type(exc).__name__}: {exc}",
                    }
                )

        try:
            _coverage = validate_staging_coverage(cfg, model_key.value)
            path_rows.append(
                {
                    "check": "Staging coverage supports selected model",
                    "status": "PASS",
                    "detail": str(_coverage),
                }
            )
        except Exception as exc:
            path_rows.append(
                {
                    "check": "Staging coverage supports selected model",
                    "status": "FAIL",
                    "detail": f"{type(exc).__name__}: {exc}",
                }
            )

    path_results = pd.DataFrame(path_rows)
    mo.vstack(
        [
            mo.md("## 6. Path resolution and staging compatibility"),
            mo.ui.table(path_results, selection=None),
            mo.md(
                "Path resolution checks are string-level checks. They deliberately do not create "
                "directories or test access to experiment data."
            ),
        ]
    )
    return (path_results,)


@app.cell
def _(cfg, mo, model_key):
    run_override = mo.ui.checkbox(
        value=True,
        label="Compose a second config with a temporary bin-size override",
    )
    override_view = mo.vstack(
        [
            mo.md("## 7. Non-mutating override check"),
            mo.md(
                "The override is applied to a fresh Hydra composition and does not modify YAML files "
                "or the baseline `cfg` object."
            ),
            run_override,
        ]
    )
    mo.vstack(
        [
            override_view,
            mo.md(
                f"Selected model: `{model_key.value}`."
                if cfg is not None
                else "No selected model is available."
            ),
        ]
    )
    return (run_override,)


@app.cell
def _(analysis, cfg, environment, get_config, mo, model_key, run_override, staging):
    if cfg is None or model_key.value == "(unavailable)" or not run_override.value:
        override_result = mo.md("Override composition skipped.")
        override_summary = None
    else:
        _model = cfg.models[model_key.value]
        if "binning" not in _model or "bin_size" not in _model.binning:
            override_result = mo.callout(
                mo.md(f"`models.{model_key.value}.binning.bin_size` is not configured."),
                kind="warn",
            )
            override_summary = None
        else:
            _baseline_bin_size = float(_model.binning.bin_size)
            _override_bin_size = 1.0 if _baseline_bin_size != 1.0 else 2.0
            try:
                _override_cfg = get_config(
                    environment=environment.value,
                    staging=staging.value,
                    analysis=analysis.value,
                    overrides=[f"models.{model_key.value}.binning.bin_size={_override_bin_size:g}"],
                )
                override_summary = {
                    "model": model_key.value,
                    "baseline bin size": _baseline_bin_size,
                    "override bin size": float(
                        _override_cfg.models[model_key.value].binning.bin_size
                    ),
                    "baseline remains unchanged": float(
                        cfg.models[model_key.value].binning.bin_size
                    )
                    == _baseline_bin_size,
                }
                override_result = mo.md(f"```text\n{override_summary}\n```")
            except Exception as exc:
                override_summary = {"error": f"{type(exc).__name__}: {exc}"}
                override_result = mo.callout(mo.md(str(override_summary)), kind="danger")

    mo.vstack([override_result])
    return (override_summary,)


@app.cell
def _(mo):
    mo.vstack(
        [
            mo.md("## Notes"),
            mo.md(
                """
                - The current config has three Hydra selection tiers: `environments`, `staging`, and
                  `analysis`. Named models are under `cfg.models`; select them by model key, not by a
                  `models=` argument to `get_config()`.
                - `HydraConfigManager.set_config_dir()` is class-level state. This notebook sets it
                  to the directory shown above so option listing and composition use the same tree.
                  Restart the kernel if you want to clear that setting.
                - The config guides may describe the older four-tier layout. Treat the active YAML
                  files and `qpym2.cfg.hydra_adapter` as the runtime source of truth.
                - Run the focused tests from the repository root with
                  `pytest qpym2/tests/test_hydra_adapter.py qpym2/tests/test_config_composition.py`.
                """
            ),
        ]
    )
    return


if __name__ == "__main__":
    app.run()

"""ROOT writer for planned staging tasks."""

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import uuid

from qpym2.io.rdf import create_rdf
from qpym2.io.staging_contract import STAGING_TRANSFORMATION_ID


def _required_branches(staging_cfg):
    qroot = staging_cfg["qroot"]
    channels = [str(name).split("[", 1)[0] for name in qroot["channel_vars"]]
    return list(
        dict.fromkeys(
            [
                qroot["energy_var"],
                qroot["esum_var"],
                *channels,
                qroot["dataset_var"],
                qroot["time_var"],
            ]
        )
    )


def _input_info(path, tree_name, required_branches):
    """Validate a raw ROOT source and return its entry and file metadata."""
    from ROOT import TFile

    root_file = TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not open ROOT file: {path}")
    try:
        tree = root_file.Get(tree_name)
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError(f"ROOT tree {tree_name!r} is missing: {path}")
        available = {branch.GetName() for branch in tree.GetListOfBranches()}
        missing = sorted(set(required_branches) - available)
        if missing:
            raise ValueError(f"Required input branch(es) {missing} missing from {path}")
        entries = int(tree.GetEntries())
    finally:
        root_file.Close()

    stat = Path(path).stat()
    return {
        "path": str(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "entries": entries,
    }


def _contract(staging_cfg, task):
    return {
        "version": staging_cfg["version"],
        "transformations": [STAGING_TRANSFORMATION_ID],
        "input_tree": staging_cfg["qroot"]["tree_name"],
        "input_branches": _required_branches(staging_cfg),
        "output_tree": staging_cfg["treename"],
        "output_columns": staging_cfg["out_cols"],
        "coverage": staging_cfg["coverage"],
        "filters": list(task.filters),
    }


def _check_destination(task, contract, overwrite):
    output_path = Path(task.output_path)
    manifest_path = Path(f"{output_path}.staging.json")
    if not (output_path.exists() or manifest_path.exists()):
        return manifest_path
    if not overwrite:
        raise FileExistsError(
            f"Staging output or manifest already exists for {task.task_id}: "
            f"{output_path}; pass --overwrite to rebuild explicitly."
        )

    if manifest_path.is_file():
        try:
            old_contract = json.loads(manifest_path.read_text()).get("contract")
        except (OSError, json.JSONDecodeError):
            old_contract = None
        detail = (
            "same contract"
            if old_contract == contract
            else "different or unreadable contract"
        )
        print(f"[staging] explicitly rebuilding {output_path} ({detail})")
    else:
        print(f"[staging] explicitly rebuilding {output_path}; no manifest exists")
    return manifest_path


def _output_schema(path, tree_name, columns):
    """Reopen a staged file and validate its tree and branch schema."""
    from ROOT import TFile

    root_file = TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not reopen staged ROOT file: {path}")
    try:
        tree = root_file.Get(tree_name)
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError(f"Staged ROOT tree {tree_name!r} is missing: {path}")
        branches = {branch.GetName(): branch for branch in tree.GetListOfBranches()}
        if list(branches) != list(columns):
            raise ValueError(
                f"Staged branch schema mismatch in {path}: "
                f"expected {list(columns)}, found {list(branches)}"
            )
        schema = []
        for name in columns:
            leaves = branches[name].GetListOfLeaves()
            if not leaves or leaves.GetEntries() == 0:
                raise ValueError(f"Staged branch {name!r} has no leaf type: {path}")
            schema.append(
                {
                    "name": name,
                    "types": [
                        leaves.At(index).GetTypeName()
                        for index in range(leaves.GetEntries())
                    ],
                }
            )
        return int(tree.GetEntries()), schema
    finally:
        root_file.Close()


def _code_revision():
    repo = Path(__file__).resolve().parents[2]
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
        dirty = bool(
            subprocess.run(
                ["git", "status", "--porcelain"],
                cwd=repo,
                check=True,
                capture_output=True,
                text=True,
            ).stdout.strip()
        )
        return {"commit": revision, "working_tree_dirty": dirty}
    except (OSError, subprocess.CalledProcessError):
        return None


def _definitions(staging_cfg):
    qroot = staging_cfg["qroot"]
    energy = qroot["energy_var"]
    esum = qroot["esum_var"]
    ch1, ch2 = qroot["channel_vars"]
    return [
        ("ch1", ch1),
        ("ch2", ch2),
        ("ds", qroot["dataset_var"]),
        ("t", qroot["time_var"]),
        ("u0", f"{esum}/sqrt(2)"),
        ("v0", f"(2*{energy} - {esum})/sqrt(2)"),
    ]


def _publish(temporary_path, destination, overwrite):
    if overwrite:
        os.replace(temporary_path, destination)
    else:
        os.link(temporary_path, destination)
        temporary_path.unlink()


def _write_task(staging_cfg, task, input_metadata, manifest_path, overwrite, revision):
    output_path = Path(task.output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    token = uuid.uuid4().hex
    temporary_output = output_path.with_name(f".{output_path.name}.{token}.tmp.root")
    temporary_manifest = output_path.with_name(
        f".{output_path.name}.{token}.manifest.tmp"
    )
    contract = _contract(staging_cfg, task)

    try:
        try:
            selected_count = create_rdf(
                input_fname=(
                    task.input_paths[0]
                    if len(task.input_paths) == 1
                    else list(task.input_paths)
                ),
                input_treename=staging_cfg["qroot"]["tree_name"],
                output_fname=str(temporary_output),
                output_treename=staging_cfg["treename"],
                defs=_definitions(staging_cfg),
                filters=list(task.filters),
                output_cols=list(staging_cfg["out_cols"]),
            )
        except Exception as exc:
            raise RuntimeError(
                f"ROOT staging transformation or Snapshot failed for task {task.task_id} "
                f"from {task.input_paths} to {output_path}"
            ) from exc

        output_count, schema = _output_schema(
            temporary_output, staging_cfg["treename"], staging_cfg["out_cols"]
        )
        if output_count != selected_count:
            raise ValueError(
                f"Snapshot count mismatch for {task.task_id}: reported "
                f"{selected_count}, reopened tree has {output_count} entries"
            )

        manifest = {
            "contract": contract,
            "task": task.to_dict(),
            "sources": input_metadata,
            "output": {
                "path": str(output_path),
                "tree": staging_cfg["treename"],
                "schema": schema,
                "input_count": sum(source["entries"] for source in input_metadata),
                "selected_count": selected_count,
                "output_count": output_count,
            },
            "created_at": datetime.now(timezone.utc).isoformat(),
            "code_revision": revision,
        }
        with temporary_manifest.open("x") as stream:
            json.dump(manifest, stream, indent=2, sort_keys=True)
            stream.write("\n")

        # A missing sidecar signals an interrupted replacement; consumers do
        # not require manifests, but the next staging run will refuse it by default.
        if overwrite:
            manifest_path.unlink(missing_ok=True)
        _publish(temporary_output, output_path, overwrite)
        _publish(temporary_manifest, manifest_path, overwrite)
        return manifest
    finally:
        temporary_output.unlink(missing_ok=True)
        temporary_manifest.unlink(missing_ok=True)


def execute_staging(staging_cfg, tasks, overwrite=False):
    """Validate all task inputs, then stage tasks serially."""
    required = _required_branches(staging_cfg)
    prepared = []
    for task in tasks:
        contract = _contract(staging_cfg, task)
        manifest_path = _check_destination(task, contract, overwrite)
        metadata = []
        for source in task.input_paths:
            try:
                metadata.append(
                    _input_info(source, staging_cfg["qroot"]["tree_name"], required)
                )
            except Exception as exc:
                raise RuntimeError(
                    f"Invalid input for staging task {task.task_id}: {source}"
                ) from exc
        prepared.append((task, metadata, manifest_path))

    revision = _code_revision()
    results = []
    for task, metadata, manifest_path in prepared:
        try:
            results.append(
                _write_task(
                    staging_cfg, task, metadata, manifest_path, overwrite, revision
                )
            )
        except Exception as exc:
            if isinstance(exc, RuntimeError) and str(task.task_id) in str(exc):
                raise
            raise RuntimeError(f"Staging task {task.task_id} failed") from exc
    return results

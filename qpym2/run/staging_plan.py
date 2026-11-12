"""Pure source discovery and task planning for ROOT staging."""

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Optional

from qpym2.io.staging_contract import STAGING_TRANSFORMATION_ID


STAGING_ROLES = ("bkg_mc", "ndbd_mc", "data")


@dataclass(frozen=True)
class StagingTask:
    """One source file and its established staged output destination."""

    task_id: str
    role: str
    sources: tuple[str, ...]
    input_paths: tuple[str, ...]
    output_path: str
    filters: tuple[str, ...]

    def to_dict(self) -> dict:
        """Return a JSON-serializable task representation."""
        result = asdict(self)
        result["sources"] = list(self.sources)
        result["input_paths"] = list(self.input_paths)
        result["filters"] = list(self.filters)
        return result


def _require_file(path: Path, context: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Required {context} file is missing: {path}")
    return path.resolve()


def _filters(staging_cfg: dict, source_cfg: dict) -> tuple[str, ...]:
    filters = [str(staging_cfg["cuts"])]
    extra = source_cfg.get("extra_cuts")
    if extra and str(extra).strip().lower() != "true":
        filters.append(str(extra))
    return tuple(filters)


def build_staging_tasks(
    staging_cfg: dict,
    jags_fpath: str,
    include_roles: Optional[tuple[str, ...] | list[str]] = None,
    jags_reader: Optional[Callable] = None,
) -> list[StagingTask]:
    """Discover all required sources and build a deterministic staging plan.

    This function performs no writes and does not import or initialize ROOT.
    All selected source sets are validated before the task list is returned.
    """
    roles = tuple(STAGING_ROLES if include_roles is None else include_roles)
    unknown_roles = sorted(set(roles) - set(STAGING_ROLES))
    if unknown_roles:
        raise ValueError(f"Unknown staging role(s): {', '.join(unknown_roles)}")
    if len(set(roles)) != len(roles):
        raise ValueError("Staging roles must not be repeated.")

    tasks = []
    output_dir = Path(staging_cfg["outpath"])
    source_roles = staging_cfg["source_roles"]

    if "bkg_mc" in roles:
        if not jags_fpath:
            raise ValueError("A JAGS HDF5 path is required to discover background MC sources.")
        jags_path = _require_file(Path(jags_fpath), "background-model JAGS")
        if jags_reader is None:
            from qpym2.io.bkg_model import read_jagsh5

            jags_reader = read_jagsh5
        try:
            table, _ = jags_reader(str(jags_path))
            filenames = sorted({str(name) for name in table["fname"]})
        except Exception as exc:
            raise RuntimeError(
                f"Could not discover background MC sources from JAGS table {jags_path}"
            ) from exc
        if not filenames:
            raise ValueError(f"JAGS table contains no background MC sources: {jags_path}")

        role_cfg = source_roles["bkg_mc"]
        source_dir = Path(role_cfg["inpath"])
        source_files = []
        for filename in filenames:
            if Path(filename).name != filename:
                raise ValueError(
                    f"JAGS source name must be a filename, not a path: {filename!r}"
                )
            source_files.append(
                (filename, _require_file(source_dir / filename, "background MC source"))
            )
        for filename, source_path in source_files:
            tasks.append(
                StagingTask(
                    task_id=f"bkg_mc:{filename}",
                    role="bkg_mc",
                    sources=(filename,),
                    input_paths=(str(source_path),),
                    output_path=str(output_dir / filename),
                    filters=_filters(staging_cfg, role_cfg),
                )
            )

    if "ndbd_mc" in roles:
        role_cfg = source_roles["ndbd_mc"]
        source_dir = Path(role_cfg["inpath"])
        pattern = str(role_cfg["pattern"])
        matches = sorted(path for path in source_dir.glob(pattern) if path.is_file())
        if not matches:
            raise FileNotFoundError(
                f"NDBD source pattern {pattern!r} matched no files in {source_dir}"
            )
        resolved_matches = [path.resolve() for path in matches]
        tasks.append(
            StagingTask(
                task_id="ndbd_mc",
                role="ndbd_mc",
                sources=tuple(path.name for path in resolved_matches),
                input_paths=tuple(str(path) for path in resolved_matches),
                output_path=str(output_dir / str(role_cfg["out_fname"])),
                filters=_filters(staging_cfg, role_cfg),
            )
        )

    if "data" in roles:
        role_cfg = source_roles["data"]
        source_path = _require_file(
            Path(role_cfg["inpath"]) / str(role_cfg["fname"]), "reduced data source"
        )
        tasks.append(
            StagingTask(
                task_id="data:reduced",
                role="data",
                sources=(source_path.name,),
                input_paths=(str(source_path),),
                output_path=str(output_dir / str(role_cfg["out_fname"])),
                filters=_filters(staging_cfg, role_cfg),
            )
        )

    destinations = [task.output_path for task in tasks]
    if len(destinations) != len(set(destinations)):
        raise ValueError("Multiple staging tasks resolve to the same output path.")
    return tasks


def staging_preview(staging_cfg: dict, tasks: list[StagingTask]) -> dict:
    """Build the no-write preview payload for resolved staging tasks."""
    return {
        "contract_version": staging_cfg["version"],
        "transformations": [STAGING_TRANSFORMATION_ID],
        "coverage": staging_cfg["coverage"],
        "common_filter": staging_cfg["cuts"],
        "input_tree": staging_cfg["qroot"],
        "output_tree": staging_cfg["treename"],
        "output_columns": staging_cfg["out_cols"],
        "source_roles": staging_cfg["source_roles"],
        "output_paths": staging_cfg["output_paths"],
        "tasks": [task.to_dict() for task in tasks],
        "writes_performed": False,
    }

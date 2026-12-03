"""Collect minimal-runner toy CSVs into study-level outputs."""

import argparse
from pathlib import Path
from typing import Optional, Sequence

from omegaconf import OmegaConf

from qpym2.storage.study import collect_study_results, init_study_db


def collect(study_dir: Path):
    """Collect task CSVs using the study name declared in the YAML."""
    study_dir = study_dir.expanduser().resolve()
    study_file = next(
        (study_dir / name for name in ("study.yaml", "study.yml") if (study_dir / name).is_file()),
        None,
    )
    if study_file is None:
        raise FileNotFoundError(f"No study.yaml or study.yml found in {study_dir}")
    document = OmegaConf.to_container(OmegaConf.load(study_file), resolve=True)
    study = document.get("study") if isinstance(document, dict) else None
    study_name = str((study or {}).get("name") or study_dir.name)
    init_study_db(study_dir / f"{study_name}.sqlite")
    results = collect_study_results(study_dir, study_name)
    return study_name, results


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Collect minimal-runner study results.")
    parser.add_argument("--study-dir", required=True)
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    study_name, results = collect(Path(args.study_dir))
    study_dir = Path(args.study_dir).expanduser().resolve()
    print(f"Collected {len(results)} rows for {study_name} -> {study_dir / 'results.csv'}")


if __name__ == "__main__":
    main()

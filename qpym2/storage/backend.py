"""
Core storage backend routines for reading and writing templates, data, and fits.

Delegates storage layout and file access without modifying legacy qpym2/io modules.
"""

import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union
import h5py
import numpy as np
import pandas as pd

from qpym2.storage.metadata import (
    read_hdf5_metadata,
    read_metadata_attrs,
    write_metadata_attrs,
)
from qpym2.storage.paths import atomic_temp_path, fit_artifact_paths

HIST_DATASET_KEY = "hist"
DATA_DATASET_KEY = "data"
EDGES_GROUP_KEY = "hist_edges"
COMPONENTS_KEY = "components"


def _write_array_h5(
    path: Union[str, Path],
    array: np.ndarray,
    dataset_key: str,
    *,
    edges: Optional[Sequence[np.ndarray]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    overwrite: bool = False,
    label: str = "Artifact",
) -> Path:
    """Atomically write an array dataset, optional axis edges, and metadata to HDF5."""
    p = Path(path)
    if p.exists() and not overwrite:
        raise FileExistsError(f"{label} already exists: {p}. Pass overwrite=True to replace.")

    with atomic_temp_path(p, suffix=".h5") as tmp_path:
        with h5py.File(tmp_path, "w") as h5f:
            h5f.create_dataset(dataset_key, data=array)
            if edges is not None:
                egrp = h5f.create_group(EDGES_GROUP_KEY)
                for i, edge in enumerate(edges):
                    egrp.create_dataset(str(i), data=edge)
            if metadata:
                write_metadata_attrs(h5f, metadata)
        os.replace(tmp_path, p)

    return p


def _read_array_h5(
    path: Union[str, Path],
    dataset_key: str,
    *,
    label: str = "Artifact",
) -> Tuple[np.ndarray, Optional[List[np.ndarray]], Dict[str, Any]]:
    """Read an array dataset, optional axis edges, and metadata from HDF5."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"{label} file not found: {p}")

    with h5py.File(p, "r") as h5f:
        arr = h5f[dataset_key][:]
        edges = None
        if EDGES_GROUP_KEY in h5f:
            egrp = h5f[EDGES_GROUP_KEY]
            edges = [egrp[str(i)][:] for i in sorted(int(k) for k in egrp.keys())]
        metadata = read_metadata_attrs(h5f)

    return arr, edges, metadata


def write_template(
    path: Union[str, Path],
    hist: np.ndarray,
    edges: Optional[Sequence[np.ndarray]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    overwrite: bool = False,
) -> Path:
    """
    Write a composite template histogram and edges to HDF5.

    Args:
        path: Destination path (<component_name>_<input_UUID>.h5).
        hist: Numpy array representing the 2D template histogram.
        edges: Optional sequence of bin edge arrays.
        metadata: Optional metadata dictionary to persist in HDF5 attributes.
        overwrite: If True, overwrite existing file.

    Returns:
        Path to written file.
    """
    return _write_array_h5(
        path,
        hist,
        HIST_DATASET_KEY,
        edges=edges,
        metadata=metadata,
        overwrite=overwrite,
        label="Template",
    )


def read_template(
    path: Union[str, Path],
) -> Tuple[np.ndarray, Optional[List[np.ndarray]], Dict[str, Any]]:
    """
    Read a composite template histogram, edges, and metadata from HDF5.

    Args:
        path: Path to template HDF5 file.

    Returns:
        Tuple of (hist, edges, metadata).
    """
    return _read_array_h5(path, HIST_DATASET_KEY, label="Template")


def write_observed_data(
    path: Union[str, Path],
    data: np.ndarray,
    edges: Optional[Sequence[np.ndarray]] = None,
    metadata: Optional[Dict[str, Any]] = None,
    overwrite: bool = False,
) -> Path:
    """
    Write observed data (or blinded data) array and optional edges to HDF5.

    Args:
        path: Destination path (data.h5 or data_blinded.h5).
        data: Numpy array of observed data.
        edges: Optional sequence of bin edge arrays.
        metadata: Optional metadata dictionary.
        overwrite: If True, overwrite existing file.

    Returns:
        Path to written file.
    """
    return _write_array_h5(
        path,
        data,
        DATA_DATASET_KEY,
        edges=edges,
        metadata=metadata,
        overwrite=overwrite,
        label="Data",
    )


def read_observed_data(
    path: Union[str, Path],
) -> Tuple[np.ndarray, Optional[List[np.ndarray]], Dict[str, Any]]:
    """
    Read observed data array, edges, and metadata from HDF5.

    Args:
        path: Path to data.h5 or data_blinded.h5.

    Returns:
        Tuple of (data, edges, metadata).
    """
    return _read_array_h5(path, DATA_DATASET_KEY, label="Data")


def write_fit(
    path_prefix: Union[str, Path],
    table: pd.DataFrame,
    trace: Optional[Any] = None,
    data: Optional[np.ndarray] = None,
    metadata: Optional[Dict[str, Any]] = None,
    save_trace: bool = False,
    overwrite: bool = False,
    edges: Optional[Sequence[np.ndarray]] = None,
) -> Tuple[Path, Optional[Path]]:
    """
    Write fit results to <path_prefix>.h5 and optionally <path_prefix>.nc.

    Args:
        path_prefix: Destination file prefix without extension (e.g. output_dir / "fit_a3f81c9d04e2").
        table: Fitted components DataFrame.
        trace: ArviZ InferenceData posterior trace (optional).
        data: Observed data events array (optional).
        metadata: Metadata dictionary to persist.
        save_trace: If True, persist trace to <path_prefix>.nc via ArviZ.
        overwrite: Overwrite existing files if True.
        edges: Optional sequence of histogram bin edge arrays.

    Returns:
        Tuple of (h5_path, nc_path_or_None).
    """
    h5_path, nc_candidate = fit_artifact_paths(path_prefix)
    nc_path = nc_candidate if (save_trace and trace is not None) else None

    if h5_path.exists() and not overwrite:
        raise FileExistsError(f"Fit file already exists: {h5_path}")
    if nc_path and nc_path.exists() and not overwrite:
        raise FileExistsError(f"Trace file already exists: {nc_path}")

    with atomic_temp_path(h5_path, suffix=".h5") as tmp_h5:
        table.to_hdf(tmp_h5, key=COMPONENTS_KEY, mode="w")

        if data is not None:
            s = pd.Series([p for p in data])
            s.to_hdf(tmp_h5, key=DATA_DATASET_KEY, mode="a")

        if edges is not None or metadata:
            with h5py.File(tmp_h5, "a") as h5f:
                if edges is not None:
                    egrp = h5f.create_group(EDGES_GROUP_KEY)
                    for i, edge in enumerate(edges):
                        egrp.create_dataset(str(i), data=edge)
                if metadata:
                    write_metadata_attrs(h5f, metadata)

        if nc_path is not None:
            import arviz as az

            with atomic_temp_path(nc_path, suffix=".nc") as tmp_nc:
                az.to_netcdf(trace, str(tmp_nc))
                os.replace(tmp_nc, nc_path)

        os.replace(tmp_h5, h5_path)

    return h5_path, nc_path


def read_fit_edges(path_prefix: Union[str, Path]) -> Optional[List[np.ndarray]]:
    """Read persisted histogram bin edges from a fit HDF5 file, or None if absent."""
    h5_path, _ = fit_artifact_paths(path_prefix)
    if not h5_path.exists():
        raise FileNotFoundError(f"Fit HDF5 file not found: {h5_path}")
    with h5py.File(h5_path, "r") as h5f:
        if EDGES_GROUP_KEY not in h5f:
            return None
        egrp = h5f[EDGES_GROUP_KEY]
        return [egrp[str(i)][:] for i in sorted(int(k) for k in egrp.keys())]


def read_fit(
    path_prefix: Union[str, Path],
) -> Tuple[pd.DataFrame, Optional[Any], Optional[np.ndarray], Dict[str, Any]]:
    """
    Read fit results from <path_prefix>.h5 and <path_prefix>.nc (if trace exists).

    Args:
        path_prefix: Prefix or path to .h5 file.

    Returns:
        Tuple of (table, trace_or_None, data_or_None, metadata).
    """
    h5_path, nc_path = fit_artifact_paths(path_prefix)

    if not h5_path.exists():
        raise FileNotFoundError(f"Fit HDF5 file not found: {h5_path}")

    table = pd.read_hdf(h5_path, key=COMPONENTS_KEY)

    data = None
    try:
        data_s = pd.read_hdf(h5_path, key=DATA_DATASET_KEY)
        data = data_s.values
    except (KeyError, ValueError):
        pass

    metadata = read_hdf5_metadata(h5_path)

    trace = None
    if nc_path.exists():
        import arviz as az

        trace = az.from_netcdf(str(nc_path))

    return table, trace, data, metadata


def template_exists(path: Union[str, Path]) -> bool:
    """Check if template HDF5 file exists and is non-empty."""
    p = Path(path)
    return p.is_file() and p.stat().st_size > 0


def data_exists(path: Union[str, Path]) -> bool:
    """Check if observed data HDF5 file exists."""
    return Path(path).is_file()


def fit_exists(path_prefix: Union[str, Path], check_trace: bool = False) -> bool:
    """Check if fit results exist on disk."""
    h5_path, nc_path = fit_artifact_paths(path_prefix)
    if not h5_path.is_file():
        return False
    if check_trace:
        return nc_path.is_file()
    return True

"""
HDF5 file metadata serialization and retrieval routines for qpym2 storage.

Saves full resolved parameters, timestamps, and provenance into HDF5 file-level attributes.
"""

import json
from pathlib import Path
from typing import Any, Dict, Union
import h5py

from qpym2.storage.hasher import canonical_json


METADATA_JSON_KEY = "metadata_json"


def write_metadata_attrs(h5f: h5py.File, metadata: Dict[str, Any]) -> None:
    """Write metadata dictionary to an open HDF5 file's root attributes."""
    for k, v in metadata.items():
        if k != METADATA_JSON_KEY and isinstance(v, (str, int, float, bool)):
            h5f.attrs[k] = v
    h5f.attrs[METADATA_JSON_KEY] = canonical_json(metadata)


def read_metadata_attrs(h5f: h5py.File) -> Dict[str, Any]:
    """Read metadata dictionary from an open HDF5 file's root attributes."""
    if METADATA_JSON_KEY in h5f.attrs:
        raw_json = h5f.attrs[METADATA_JSON_KEY]
        if hasattr(raw_json, "item"):
            raw_json = raw_json.item()
        if isinstance(raw_json, bytes):
            raw_json = raw_json.decode("utf-8")
        return json.loads(raw_json)

    result: Dict[str, Any] = {}
    for k, v in h5f.attrs.items():
        if hasattr(v, "item"):
            v = v.item()
        if isinstance(v, bytes):
            result[k] = v.decode("utf-8")
        else:
            result[k] = v
    return result


def write_hdf5_metadata(fpath: Union[str, Path], metadata: Dict[str, Any]) -> None:
    """
    Write metadata dictionary to HDF5 file-level attributes.

    Stores the full dictionary as a canonical JSON string under 'metadata_json'
    and copies top-level primitive values directly to attrs for quick inspection.

    Args:
        fpath: Path to existing HDF5 file.
        metadata: Metadata dictionary to persist.
    """
    p = Path(fpath)
    if not p.exists():
        raise FileNotFoundError(f"Cannot write metadata: file {p} does not exist")

    with h5py.File(p, "a") as h5f:
        write_metadata_attrs(h5f, metadata)


def read_hdf5_metadata(fpath: Union[str, Path]) -> Dict[str, Any]:
    """
    Read metadata dictionary from HDF5 file-level attributes.

    Args:
        fpath: Path to HDF5 file.

    Returns:
        Metadata dictionary.
    """
    p = Path(fpath)
    if not p.exists():
        raise FileNotFoundError(f"Cannot read metadata: file {p} does not exist")

    with h5py.File(p, "r") as h5f:
        return read_metadata_attrs(h5f)

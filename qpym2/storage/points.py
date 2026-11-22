"""Point-level parameter resolution and storage coordinate bridge.

Single source of truth for the quantities that tie the on-disk archive
together: parameter coordinates, point cuts, and ``<input_UUID>`` derivation.
Input generation (:mod:`qpym2.storage.inputs`) and fit assembly
(:mod:`qpym2.storage.fits`) both consume these helpers so generated files are
always rediscovered identically.
"""

from pathlib import Path
from typing import Any, Dict, NamedTuple, Optional, Tuple, Union

from qpym2.cfg.model import Model
from qpym2.fit.transforms import USHIFTP
from qpym2.storage.hasher import compute_input_uuid
from qpym2.storage.paths import get_input_dir, get_parameter_dir
from qpym2.storage.schema import build_template_hash_dict

CONAME = "60Co"
NDBDNAME = "ndbd"


class ParameterUUIDs(NamedTuple):
    """Parameter-set UUIDs for one point: invariant, Co-60 shifted, NDBD shifted."""

    base: str
    co: str
    ndbd: str


def resolve_storage_dirs(
    fit_data_root: Union[str, Path],
    model: Model,
) -> Tuple[Path, Path]:
    """Resolve ``(param_dir, input_dir)`` for ``model`` under ``fit_data_root``."""
    param_dir = get_parameter_dir(
        fit_data_root,
        roi=model.roi,
        threshold=model.threshold,
        coord=model.coord,
        bin_size=model.bin_size,
    )
    return param_dir, get_input_dir(param_dir)


def is_co_source(name: Any) -> bool:
    """Return True for the 60Co source name variants used in staging/JAGS tables."""
    label = str(name)
    return CONAME in label or "co60" in label.lower()


def shift_transforms(shift_val: Optional[float]) -> Optional[Dict[str, Any]]:
    """Return the canonical transforms payload for an energy shift (None if zero)."""
    if not shift_val:
        return None
    return {"shift_type": USHIFTP, "shift_val": shift_val}


def template_params(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    transforms: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Return the canonical hashing payload for a template parameter set."""
    return build_template_hash_dict(staging_id=staging_id, cuts=cuts, transforms=transforms)


def parameter_uuid(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    transforms: Optional[Dict[str, Any]] = None,
) -> str:
    """Return the ``<input_UUID>`` for a template parameter set."""
    return compute_input_uuid(template_params(staging_id, cuts, transforms))


def resolve_parameter_uuids(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    co_shift: Optional[float] = 0.0,
    ndbd_shift: Optional[float] = 0.0,
) -> ParameterUUIDs:
    """Return the base, Co-60 shifted, and NDBD shifted parameter-set UUIDs.

    A zero shift reuses the base UUID, so invariant sources share one parameter
    set across shift variations.
    """
    base = parameter_uuid(staging_id, cuts)
    co = parameter_uuid(staging_id, cuts, shift_transforms(co_shift))
    ndbd = parameter_uuid(staging_id, cuts, shift_transforms(ndbd_shift))
    return ParameterUUIDs(base=base, co=co, ndbd=ndbd)


__all__ = [
    "CONAME",
    "NDBDNAME",
    "USHIFTP",
    "ParameterUUIDs",
    "is_co_source",
    "parameter_uuid",
    "resolve_parameter_uuids",
    "resolve_storage_dirs",
    "shift_transforms",
    "template_params",
]

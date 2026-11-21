"""
Point-level parameter resolution for the storage backend.

Single source of truth for the quantities that tie the on-disk archive
together: which cuts define a parameter point, and which ``<input_UUID>`` each
parameter variation maps to. Input generation
(:mod:`qpym2.storage.inputs`) and fit assembly (:mod:`qpym2.storage.fits`)
must both use these helpers, otherwise generated files cannot be rediscovered.
"""

from typing import Any, Dict, NamedTuple, Optional

from omegaconf import DictConfig

from qpym2.storage.hasher import compute_input_uuid
from qpym2.storage.schema import build_template_hash_dict

CONAME = '60Co'
NDBDNAME = 'ndbd'
USHIFTP = 'ushiftp'


class ParameterUUIDs(NamedTuple):
    """ Parameter-set UUIDs for one point: invariant, Co-60 shifted, NDBD shifted. """

    base: str
    co: str
    ndbd: str


def is_co_source(name: Any) -> bool:
    """ Return True for the 60Co source name variants used in staging/JAGS tables. """
    label = str(name)
    return CONAME in label or 'co60' in label.lower()


def resolve_point_cuts(
    cfg: DictConfig,
    co_cut: Optional[str] = None,
    ndbd_cutoff: Optional[str] = None,
) -> Dict[str, Optional[str]]:
    """ Resolve the cut dictionary that defines a parameter point.

    Keys of the analysis cut mappings (e.g. ``gamma10_v150``) are expanded to
    their cut expressions; unknown values are passed through as raw
    expressions.

    Args:
        cfg: Hydra configuration DictConfig.
        co_cut: Co-60 cut key or expression.
        ndbd_cutoff: NDBD cutoff key or expression.

    Returns:
        Mapping of cut role to cut expression.
    """
    cuts_cfg = getattr(cfg, 'cuts', None)
    co_cuts_dict = dict(getattr(cuts_cfg, 'co_cuts', {}) or {})
    ndbd_cuts_dict = dict(getattr(cuts_cfg, 'ndbd_cutoff', {}) or {})

    common_cuts: Dict[str, Optional[str]] = {}
    if co_cut and co_cut in co_cuts_dict:
        common_cuts['co_cut'] = co_cuts_dict[co_cut]
    elif co_cut and co_cut != 'None':
        common_cuts['co_cut'] = co_cut

    if ndbd_cutoff and ndbd_cutoff in ndbd_cuts_dict:
        common_cuts['ndbd_cutoff'] = ndbd_cuts_dict[ndbd_cutoff]
    elif ndbd_cutoff and ndbd_cutoff != 'None':
        common_cuts['ndbd_cutoff'] = ndbd_cutoff

    return common_cuts


def shift_transforms(shift_val: Optional[float]) -> Optional[Dict[str, Any]]:
    """ Return the canonical transforms payload for an energy shift (None if zero). """
    if not shift_val:
        return None
    return {'shift_type': USHIFTP, 'shift_val': shift_val}


def template_params(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    transforms: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """ Return the canonical hashing payload for a template parameter set. """
    return build_template_hash_dict(staging_id=staging_id, cuts=cuts, transforms=transforms)


def parameter_uuid(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    transforms: Optional[Dict[str, Any]] = None,
) -> str:
    """ Return the ``<input_UUID>`` for a template parameter set. """
    return compute_input_uuid(template_params(staging_id, cuts, transforms))


def resolve_parameter_uuids(
    staging_id: str,
    cuts: Optional[Dict[str, Optional[str]]] = None,
    co_shift: Optional[float] = 0.0,
    ndbd_shift: Optional[float] = 0.0,
) -> ParameterUUIDs:
    """ Return the base, Co-60 shifted, and NDBD shifted parameter-set UUIDs.

    A zero shift reuses the base UUID, so invariant sources share one parameter
    set across shift variations.
    """
    base = parameter_uuid(staging_id, cuts)
    co = parameter_uuid(staging_id, cuts, shift_transforms(co_shift))
    ndbd = parameter_uuid(staging_id, cuts, shift_transforms(ndbd_shift))
    return ParameterUUIDs(base=base, co=co, ndbd=ndbd)

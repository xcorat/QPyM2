"""Parameter-point specification for QPyM2."""

from dataclasses import dataclass
from typing import Any, Dict, Optional, Tuple, Union

from qpym2.cfg.model import Model


def normalize_optional_str(val: Any) -> Optional[str]:
    """Normalize ``None``, ``""``, ``"None"``, ``"none"``, and ``"null"`` to ``None``."""
    if val is None:
        return None
    s = str(val).strip()
    if s in ("", "None", "none", "null"):
        return None
    return s


def normalize_blinded(val: Any) -> Union[bool, str]:
    """Normalize boolean or custom-dataset blinding flag."""
    if isinstance(val, bool):
        return val
    if val is None:
        return False
    s = str(val).strip()
    low = s.lower()
    if low in ("", "false", "0", "no", "none", "null"):
        return False
    if low in ("true", "1", "yes"):
        return True
    return s


def _resolve_named_cut(value: Optional[str], mapping: Dict[str, str]) -> Optional[str]:
    norm = normalize_optional_str(value)
    if norm is None:
        return None
    if mapping and norm in mapping:
        return mapping[norm]
    return norm


@dataclass(frozen=True)
class Point:
    """Single physics evaluation point (cuts, energy shifts, ROI mask, blinding)."""

    co_cut: Optional[str] = None
    ndbd_cutoff: Optional[str] = None
    co_shift: float = 0.0
    ndbd_shift: float = 0.0
    skip_roi: Optional[Tuple[float, float]] = None
    blinded: Union[bool, str] = False
    suffix: Optional[str] = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "co_cut", normalize_optional_str(self.co_cut))
        object.__setattr__(self, "ndbd_cutoff", normalize_optional_str(self.ndbd_cutoff))
        object.__setattr__(self, "co_shift", float(self.co_shift))
        object.__setattr__(self, "ndbd_shift", float(self.ndbd_shift))
        object.__setattr__(self, "blinded", normalize_blinded(self.blinded))
        object.__setattr__(self, "suffix", normalize_optional_str(self.suffix))
        if self.skip_roi is not None:
            vals = tuple(float(x) for x in self.skip_roi)
            if len(vals) != 2:
                raise ValueError(f"skip_roi must have exactly 2 values, got {self.skip_roi!r}")
            object.__setattr__(self, "skip_roi", vals)

    def resolve_cuts(self, model: Model) -> Dict[str, str]:
        """Expand named cut keys against ``model`` while passing verbatim expressions through."""
        common_cuts: Dict[str, str] = {}
        resolved_co = _resolve_named_cut(self.co_cut, model.co_cuts)
        if resolved_co is not None:
            common_cuts["co_cut"] = resolved_co
        resolved_ndbd = _resolve_named_cut(self.ndbd_cutoff, model.ndbd_cutoffs)
        if resolved_ndbd is not None:
            common_cuts["ndbd_cutoff"] = resolved_ndbd
        return common_cuts

    @property
    def data_source(self) -> str:
        """Storage data source key corresponding to ``blinded``."""
        return "data_blinded" if self.blinded else "data"

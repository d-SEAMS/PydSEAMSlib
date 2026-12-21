"""Local water order in the engine used by this Python installation."""

import math

import numpy as np

from . import _yoda


def _water_order(frame, cutoff, *, angles):
    if angles and cutoff is None:
        cutoff_value = math.inf
    else:
        if (
            cutoff is None
            or isinstance(cutoff, (bool, np.bool_, str, bytes))
            or np.ndim(cutoff) != 0
            or np.asarray(cutoff).dtype == np.bool_
        ):
            raise ValueError("cutoff must be positive and finite")
        try:
            cutoff_value = float(cutoff)
        except (TypeError, ValueError) as exc:
            raise ValueError("cutoff must be positive and finite") from exc
        if not math.isfinite(cutoff_value) or cutoff_value <= 0.0:
            raise ValueError("cutoff must be positive and finite")
    xyz, cell = frame._order_geometry()
    out = np.empty(len(xyz), dtype=np.float64)
    _yoda._local_water_order(xyz, cell, angles, cutoff_value, out)
    return out


def tetrahedral_q(frame, cutoff):
    return _water_order(frame, cutoff, angles=True)


def local_structure_index(frame, cutoff):
    return _water_order(frame, cutoff, angles=False)

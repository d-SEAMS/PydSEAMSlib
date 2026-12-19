"""d-SEAMS ice states as an MDAnalysis analysis.

MDAnalysis is imported when the class is built, so importing this module
without MDAnalysis installed is fine.
"""

from __future__ import annotations

import math

import numpy as np

from pydseams.features import (
    ION_FEATURE_NAMES,
    ION_FRONT,
    ION_ICE,
    ION_LIQUID,
    ION_STATE_NAMES,
    STATE_NAMES,
    IceFeaturizer,
    ion_environment,
)
from pydseams.frame import Frame


def _box_from_dimensions(dimensions):
    if dimensions is None:
        raise ValueError("trajectory frame has no box dimensions")
    try:
        a, b, c, alpha, beta, gamma = (float(x) for x in dimensions)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("box dimensions must be six numbers") from exc
    if not all(math.isfinite(x) for x in (a, b, c, alpha, beta, gamma)):
        raise ValueError("box lengths and angles must be finite")
    if min(a, b, c) <= 0.0:
        raise ValueError("box lengths must be positive")
    if abs(alpha - 90.0) > 1e-6 or abs(beta - 90.0) > 1e-6 or abs(gamma - 90.0) > 1e-6:
        raise ValueError(
            "IceStates reads orthorhombic boxes; write the frame through "
            "MDAnalysis.transformations or pass a triclinic cell to Frame.from_arrays"
        )
    return [a, b, c]


def _is_bool(value):
    return isinstance(value, (bool, np.bool_))


def _finite_cutoff(cutoff):
    if _is_bool(cutoff):
        raise ValueError("cutoff must be finite and positive")
    try:
        value = float(cutoff)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("cutoff must be finite and positive") from exc
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError("cutoff must be finite and positive")
    return value


def _positive_k(k):
    if _is_bool(k):
        raise ValueError("k must be a positive integer")
    if isinstance(k, (int, np.integer)):
        ik = int(k)
    else:
        fk = float(k)
        if not math.isfinite(fk) or fk != math.trunc(fk):
            raise ValueError("k must be a positive integer")
        ik = int(fk)
    if ik < 1 or ik > 2147483647:
        raise ValueError("k must fit in a positive int32")
    return ik


class _IceFactory(type):
    def __instancecheck__(cls, instance):
        mark = getattr(instance, "_is_pydseams_ice_states", False)
        return bool(mark) or type.__instancecheck__(cls, instance)


def _analysis_base():
    from MDAnalysis.analysis.base import AnalysisBase

    return AnalysisBase


class IceStates(metaclass=_IceFactory):
    """Per-molecule ice state of an oxygen AtomGroup over a trajectory.

    Parameters
    ----------
    water : MDAnalysis.core.groups.AtomGroup
        The water oxygens (one atom per molecule).
    ions : MDAnalysis.core.groups.AtomGroup, optional
        Ions read against the assignment by their first water shell.
    cutoff : float, optional
        Neighbour cutoff in Angstrom. Default ``3.5``.
    k, ring_adjacent, chill
        As in :class:`pydseams.features.IceFeaturizer`.

    After ``run()``, ``results.states`` holds one ``int8`` row per frame
    with a :data:`pydseams.features.STATE_NAMES` code per oxygen,
    ``results.features`` the per-frame vector and ``results.names`` its
    labels; with ions, ``results.ion_states`` holds one row per frame with
    a :data:`pydseams.features.ION_STATE_NAMES` code per ion.
    """

    def __new__(
        cls, water, ions=None, cutoff=3.5, k=4, ring_adjacent=True, chill=True, **kwargs
    ):
        base = _analysis_base()

        class _IceStates(base):
            def __init__(self, water, ions, cutoff, k, ring_adjacent, chill, **kw):
                if not hasattr(water, "universe"):
                    raise TypeError("water must be an MDAnalysis AtomGroup")
                super().__init__(water.universe.trajectory, **kw)
                self.water = water
                self.ions = ions
                self.cutoff = _finite_cutoff(cutoff)
                self.k = _positive_k(k)
                self.ring_adjacent = bool(ring_adjacent)
                self.chill = bool(chill)
                self._is_pydseams_ice_states = True

            def _prepare(self):
                n_water = len(self.water)
                self._numbers = [1] * n_water
                if self.ions is not None and len(self.ions):
                    self._numbers = self._numbers + [2] * len(self.ions)
                self._states = []
                self._features = []
                self._ion_states = []
                self.results.names = None

            def _xyz(self, group, n, what):
                pos = np.asarray(group.positions, dtype=np.float64)
                if pos.shape != (n, 3):
                    raise ValueError(f"{what} positions must stay shape ({n}, 3)")
                if pos.size and not np.isfinite(pos).all():
                    raise ValueError(f"{what} positions contain NaN or infinity")
                return pos

            def _frame(self):
                ts = self.water.universe.trajectory.ts
                box = _box_from_dimensions(None if ts is None else ts.dimensions)
                if not (0.0 < self.cutoff < 0.5 * min(box)):
                    raise ValueError(
                        "cutoff must be finite and smaller than half the shortest edge"
                    )
                n_ions = 0 if self.ions is None else len(self.ions)
                pos = self._xyz(self.water, len(self.water), "water")
                if n_ions:
                    pos = np.concatenate(
                        [pos, self._xyz(self.ions, n_ions, "ions")], axis=0
                    )
                box_arr = np.asarray(box, dtype=np.float64)
                wrapped = np.remainder(pos, box_arr)
                if wrapped.size and not np.isfinite(wrapped).all():
                    raise ValueError("wrapped coordinates are not finite")
                wrapped = np.where(wrapped >= box_arr, 0.0, wrapped)
                return Frame.from_arrays(
                    np.ascontiguousarray(wrapped, dtype=np.float64),
                    list(box),
                    numbers=list(self._numbers),
                    cutoff=self.cutoff,
                )

            def _single_frame(self):
                frame = self._frame()
                feat = IceFeaturizer(
                    frame,
                    k=self.k,
                    ring_adjacent=self.ring_adjacent,
                    chill=self.chill,
                    ion_types=(),
                )
                x, states = feat.frame_features()
                names = list(feat.feature_names)
                x = np.asarray(x, dtype=float)
                if self.ions is not None and len(self.ions):
                    _, shell, fraction, ion_states = ion_environment(
                        frame, states, (2,), cutoff=self.cutoff
                    )
                    ion_x = np.array(
                        [
                            int((ion_states == ION_ICE).sum()),
                            int((ion_states == ION_FRONT).sum()),
                            int((ion_states == ION_LIQUID).sum()),
                            float(fraction[shell > 0].mean())
                            if (shell > 0).any()
                            else 0.0,
                        ],
                        dtype=float,
                    )
                    x = np.concatenate([x, ion_x])
                    names += list(ION_FEATURE_NAMES)
                    self._ion_states.append(np.asarray(ion_states, dtype=np.int8))
                if self.results.names is None:
                    self.results.names = names
                n_water = len(self.water)
                raw = np.asarray(states)
                if raw.ndim != 1 or raw.shape[0] < n_water:
                    raise ValueError("ice state length is shorter than the water group")
                self._states.append(np.array(raw[:n_water], dtype=np.int8, copy=True))
                self._features.append(np.array(x, dtype=np.float64, copy=True))
                if self._ion_states:
                    self._ion_states[-1] = np.array(
                        self._ion_states[-1], dtype=np.int8, copy=True
                    )

            def _conclude(self):
                n_frames = len(self._states)
                if len(self._features) != n_frames:
                    raise RuntimeError("per-frame result lists diverged")
                if n_frames:
                    states = np.stack(self._states)
                    features = np.stack(self._features)
                else:
                    n_water = len(self.water)
                    width = 0 if self.results.names is None else len(self.results.names)
                    states = np.zeros((0, n_water), dtype=np.int8)
                    features = np.zeros((0, width), dtype=np.float64)
                self.results.states = np.array(states, dtype=np.int8, copy=True)
                self.results.features = np.array(features, dtype=np.float64, copy=True)
                self.results.state_names = tuple(STATE_NAMES)
                if self._ion_states:
                    self.results.ion_states = np.array(
                        self._ion_states, dtype=np.int8, copy=True
                    )
                    self.results.ion_state_names = tuple(ION_STATE_NAMES)
                else:
                    for key in ("ion_states", "ion_state_names"):
                        if key in self.results:
                            del self.results[key]

        return _IceStates(water, ions, cutoff, k, ring_adjacent, chill, **kwargs)

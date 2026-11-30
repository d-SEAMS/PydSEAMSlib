# Copyright (c) d-SEAMS developers
"""d-SEAMS from the stable C API.

Positions are Angstrom, C-contiguous, and are not copied on the way in.
``box`` is three edge lengths or the nine LAMMPS numbers
``ox, oy, oz, lx, ly, lz, xy, xz, yz``.

Ice Ih (``input/traj/ice1h.lammpstrj``, every atom) is 128 hexagonal
waters and 256 primitive six-rings. ``core_counts.check`` asserts both.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from dseams import frames as _frames

if os.environ.get("DSEAMS_DOC_BUILD") == "1":

    class _DocCore:
        """Stand-in for the extension module while the book is built."""

        PUBLISHED = 0
        OVITO = 1
        CUTOFF = 0
        MUTUAL = 1

        class Frame:
            """A frame whose box may be three lengths or nine LAMMPS numbers."""

            def set_frame(self, positions, box):
                """Store positions and a cell. The documentation build does not call this."""

            def chill_plus(self, cutoff, graph, rule):
                """CHILL+ labels. The documentation build does not call this."""

            def q4q6(self, cutoff):
                """Local q4 and q6. The documentation build does not call this."""

            def neighbours(self, cutoff, graph):
                """Neighbour list. The documentation build does not call this."""

            def rings(self, cutoff, max_depth):
                """Ring census. The documentation build does not call this."""

        @staticmethod
        def version():
            """Engine version string."""
            return "docs"

        @staticmethod
        def set_num_threads(n):
            """Request worker threads."""

        @staticmethod
        def num_threads():
            """Worker threads the engine is using."""
            return 1

    _core = _DocCore()
else:
    from dseams import _core

PUBLISHED = _core.PUBLISHED
OVITO = _core.OVITO
CUTOFF = _core.CUTOFF
MUTUAL = _core.MUTUAL

__version__ = _core.version()


def version():
    """Engine version string.

    Returns
    -------
    str
        Version reported by the C library.
    """
    return _core.version()


def set_num_threads(n):
    """Request worker threads.

    Parameters
    ----------
    n : int
        Thread count.
    """
    return _core.set_num_threads(n)


def num_threads():
    """Worker threads the engine is using.

    Returns
    -------
    int
    """
    return _core.num_threads()


cages = _frames.cages
signature_cages = _frames.signature_cages
symmetry = _frames.symmetry


def _as_box(box):
    raw = np.ascontiguousarray(box, dtype=np.float64).reshape(-1)
    if raw.size not in (3, 9):
        raise ValueError("box is 3 lengths or 9 LAMMPS cell numbers")
    return raw


class Frame(_core.Frame):
    """A frame whose box may be three lengths, nine LAMMPS numbers, or an array."""

    def set_frame(self, positions, box):
        """Store positions and a cell.

        Parameters
        ----------
        positions : array_like
            Coordinates, shape ``(n, 3)``, in angstrom.
        box : array_like
            Three edge lengths or nine LAMMPS cell numbers.
        """
        pos = np.ascontiguousarray(positions, dtype=np.float64)
        super().set_frame(pos, _as_box(box))

    def _order_geometry(self):
        pos = np.empty((self.count(), 3), dtype=np.float64)
        box = np.empty(9, dtype=np.float64)
        self._copy_geometry(pos, box)
        ox, oy, oz, lx, ly, lz, xy, xz, yz = box
        cell = np.array([[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]])
        return pos - [ox, oy, oz], cell

    def tetrahedral_q(self, cutoff=3.5):
        """Angular order of four nearest sites, NaN when the cutoff excludes any."""
        from pydseams.liquid_order import tetrahedral_q

        return tetrahedral_q(self, cutoff)

    def local_structure_index(self, cutoff=3.7):
        """Variance in Å² of radial neighbour gaps through the first exterior site."""
        from pydseams.liquid_order import local_structure_index

        return local_structure_index(self, cutoff)


def _chill_rule(rule):
    """paper is the four closest neighbours. ovito is the whole cutoff shell."""
    if isinstance(rule, str):
        name = rule.strip().lower().replace("_", "-")
        if name in ("paper", "published", "chill+"):
            return PUBLISHED
        if name in ("ovito", "ovito-chill+"):
            return OVITO
        raise ValueError("rule is paper or ovito")
    return rule


def chill_plus(positions, box, rule=PUBLISHED, graph=CUTOFF, cutoff=3.5):
    """CHILL+ labels and the nine population counts.

    ``rule`` is ``paper`` (``PUBLISHED``, the default) or ``ovito``.
    Paper averages q_lm over the four closest neighbours. Ovito averages
    q_lm over every neighbour inside the cutoff.
    """
    pos = np.ascontiguousarray(positions, dtype=np.float64)
    frame = Frame()
    frame.set_frame(pos, _as_box(box))
    return frame.chill_plus(cutoff, graph, _chill_rule(rule))


def q4q6(positions, box, cutoff=3.5):
    """Local q4 and q6 on the cutoff shell.

    Parameters
    ----------
    positions : array_like
        Coordinates, shape ``(n, 3)``, in angstrom.
    box : array_like
        Three edge lengths or nine LAMMPS cell numbers.
    cutoff : float
        Neighbour cutoff in angstrom.

    Returns
    -------
    tuple of numpy.ndarray
        Local q4 and local q6, each of shape ``(n,)``.
    """
    pos = np.ascontiguousarray(positions, dtype=np.float64)
    frame = Frame()
    frame.set_frame(pos, _as_box(box))
    return frame.q4q6(cutoff)


def neighbours(positions, box, cutoff=3.5, graph=CUTOFF):
    """CSR neighbour list, self entries omitted."""
    pos = np.ascontiguousarray(positions, dtype=np.float64)
    frame = Frame()
    frame.set_frame(pos, _as_box(box))
    return frame.neighbours(cutoff, graph)


def rings(positions, box, cutoff=3.5, max_depth=6):
    """Ring sizes, symmetry labels, size histogram, and the six-ring atom fraction."""
    pos = np.ascontiguousarray(positions, dtype=np.float64)
    frame = Frame()
    frame.set_frame(pos, _as_box(box))
    return frame.rings(cutoff, max_depth)


@dataclass(frozen=True)
class HbondLifetime:
    """Hydrogen-bond correlation and survival at each lag.

    Attributes
    ----------
    lag_time : numpy.ndarray
        Lag times in the same unit as the frame spacing.
    intermittent : numpy.ndarray
        Fraction of starting bonds present at the lag, including reformed bonds.
    continuous : numpy.ndarray
        Fraction of starting bonds present at every saved frame through the lag.
    n_origins : numpy.ndarray
        Number of starting frames contributing at each lag, including empty
        frames.
    """

    lag_time: np.ndarray
    intermittent: np.ndarray
    continuous: np.ndarray
    n_origins: np.ndarray


def hbond_lifetime(edge_sets, *, dt, max_lag=0, origin_stride=1, directed=True):
    """Measure hydrogen-bond persistence from consecutive frames.

    Parameters
    ----------
    edge_sets : iterable of iterable of tuple of int
        One collection of (donor, acceptor) ids per saved frame. Keep the ids
        consistent across frames and include empty collections for frames
        without bonds. Duplicate edges in a frame count once.
    dt : float
        Positive, uniform time spacing between saved frames.
    max_lag : int, default=0
        Maximum lag in frames. Zero includes all lags.
    origin_stride : int, default=1
        Spacing between time origins in frames.
    directed : bool, default=True
        Preserve donor and acceptor roles. With False, either orientation
        represents the same pair.

    Returns
    -------
    HbondLifetime
        Intermittent correlation, continuous survival and time-origin counts
        on the same lag grid. The curves are NaN where the starting frames
        contain no bonds.
    """
    accumulator = _core.HbondLifetimeAccumulator(max_lag, origin_stride, dt, directed)
    for edges in edge_sets:
        accumulator.push(list(edges))
    lag_time, intermittent, continuous, n_origins = accumulator.curve()
    return HbondLifetime(
        np.asarray(lag_time, dtype=np.float64),
        np.asarray(intermittent, dtype=np.float64),
        np.asarray(continuous, dtype=np.float64),
        np.asarray(n_origins, dtype=np.uintp),
    )


def _reduced_cell(vectors):
    """LAMMPS lower-triangular cell and the rotation that puts coordinates in it."""
    cell = np.asarray(vectors, dtype=np.float64).reshape(3, 3)
    a, b, c = cell
    lx = float(np.linalg.norm(a))
    if lx <= 0.0:
        raise ValueError("cell vector a has zero length")
    ax = a / lx
    xy = float(np.dot(b, ax))
    by = b - xy * ax
    ly = float(np.linalg.norm(by))
    if ly <= 0.0:
        raise ValueError("cell vector b has zero height")
    bx = by / ly
    cx = np.cross(ax, bx)
    if np.dot(cx, c) < 0.0:
        bx = -bx
        xy = -xy
        cx = np.cross(ax, bx)
    xz = float(np.dot(c, ax))
    yz = float(np.dot(c, bx))
    lz = float(np.dot(c, cx))
    rot = np.vstack((ax, bx, cx))
    box = np.array([0.0, 0.0, 0.0, lx, ly, lz, xy, xz, yz], dtype=np.float64)
    return box, rot


def from_ase(atoms):
    """Positions and a LAMMPS cell from an ASE ``Atoms`` object."""
    box, rot = _reduced_cell(atoms.cell.array)
    pos = np.asarray(atoms.get_positions(), dtype=np.float64) @ rot.T
    return np.ascontiguousarray(pos), box


def from_mdanalysis(universe, select="all"):
    """Positions and a LAMMPS cell from an MDAnalysis universe or atom group."""
    group = (
        universe.select_atoms(select) if hasattr(universe, "select_atoms") else universe
    )
    dims = np.asarray(
        universe.dimensions if hasattr(universe, "dimensions") else group.dimensions,
        dtype=np.float64,
    )
    if dims.shape[0] < 6:
        raise ValueError("universe.dimensions needs lengths and angles")
    a, b, c, alpha, beta, gamma = (float(v) for v in dims[:6])
    rad = np.pi / 180.0
    alpha, beta, gamma = alpha * rad, beta * rad, gamma * rad
    sin_g = np.sin(gamma)
    if a <= 0.0 or b <= 0.0 or c <= 0.0 or abs(sin_g) < 1e-18:
        raise ValueError("box lengths and gamma must be positive")
    xy = b * np.cos(gamma)
    ly = b * sin_g
    xz = c * np.cos(beta)
    yz = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / sin_g
    tol = 1e-10 * max(a, b, c)
    if abs(xy) < tol:
        xy = 0.0
    if abs(xz) < tol:
        xz = 0.0
    if abs(yz) < tol:
        yz = 0.0
    lz2 = c * c - xz * xz - yz * yz
    if ly <= 0.0 or lz2 <= 0.0:
        raise ValueError("cell volume is not positive")
    box = np.array(
        [0.0, 0.0, 0.0, a, ly, float(np.sqrt(lz2)), xy, xz, yz], dtype=np.float64
    )
    pos = np.ascontiguousarray(group.positions, dtype=np.float64)
    return pos, box

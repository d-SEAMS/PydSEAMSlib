# Copyright (c) d-SEAMS developers
"""d-SEAMS from the stable C API.

Positions are Angstrom, C-contiguous, and are not copied on the way in.
``box`` is three edge lengths or the nine LAMMPS numbers
``ox, oy, oz, lx, ly, lz, xy, xz, yz``.

Ice Ih (``input/traj/ice1h.lammpstrj``, every atom) is 128 hexagonal
waters and 256 primitive six-rings. ``core_counts.check`` asserts both.
"""

from __future__ import annotations

from dataclasses import dataclass
from operator import index

import numpy as np

from . import _core
from . import frames as _frames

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


def _row(offsets, item):
    item = index(item)
    size = len(offsets) - 1
    if not -size <= item < size:
        raise IndexError("Voronoi row index out of range")
    item %= size
    return slice(int(offsets[item]), int(offsets[item + 1]))


@dataclass(frozen=True, eq=False)
class VoronoiCells:
    """Fully periodic Voronoi cells in input-site order.

    Attributes
    ----------
    volumes, surface_areas : numpy.ndarray
        Cell volumes in cubic angstroms and surface areas in square angstroms.
    site_offsets : numpy.ndarray
        Offsets delimiting the face rows of each site.
    face_areas, neighbours : numpy.ndarray
        Area in square angstroms and neighbour index of each face.
    shifts : numpy.ndarray
        Integer lattice shifts, shape ``(n_faces, 3)``, applied to neighbours.
    face_offsets : numpy.ndarray
        Offsets delimiting the vertices of each face.
    vertex_offsets : numpy.ndarray
        Outward-wound Cartesian vertex offsets from the site, in angstroms.

    Notes
    -----
    Each array is a read-only view of the native result and keeps it alive.
    A site can share faces with several images of the same neighbour or itself.
    """

    volumes: np.ndarray
    surface_areas: np.ndarray
    site_offsets: np.ndarray
    face_areas: np.ndarray
    neighbours: np.ndarray
    shifts: np.ndarray
    face_offsets: np.ndarray
    vertex_offsets: np.ndarray

    def __post_init__(self) -> None:
        for name in self.__dataclass_fields__:
            array = np.asarray(getattr(self, name))
            array.setflags(write=False)
            object.__setattr__(self, name, array)

    def cell_faces(self, site):
        """Return the face-row slice for a zero-based site index."""
        return _row(self.site_offsets, site)

    def face_vertices(self, face):
        """Return the Cartesian vertex offsets for a zero-based face index."""
        return self.vertex_offsets[_row(self.face_offsets, face)]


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
        if pos.ndim != 2 or pos.shape[1] != 3:
            raise ValueError("positions need shape (n, 3)")
        super().set_frame(pos, _as_box(box))

    def _order_geometry(self):
        pos = np.empty((self.count(), 3), dtype=np.float64)
        box = np.empty(9, dtype=np.float64)
        self._copy_geometry(pos, box)
        return pos, tuple(box.tolist())

    def voronoi(self, *, seed_radius=None):
        """Compute the ordinary 3D periodic Voronoi cells.

        Parameters
        ----------
        seed_radius : float, optional
            Initial search radius in angstroms. The default uses site density.

        Returns
        -------
        VoronoiCells
            Volumes, surface areas and image-resolved faces.
        """
        return VoronoiCells(*self._voronoi(0.0 if seed_radius is None else seed_radius))

    def tetrahedral_q(self, cutoff=3.5):
        """Angular order of four nearest sites, NaN when the cutoff excludes any."""
        from pydseams.liquid_order import tetrahedral_q

        return tetrahedral_q(self, cutoff)

    def local_structure_index(self, cutoff=3.7):
        """Variance in Å² of radial neighbour gaps through the first exterior site."""
        from pydseams.liquid_order import local_structure_index

        return local_structure_index(self, cutoff)


def voronoi(positions, box, *, seed_radius=None):
    """Compute the ordinary 3D periodic Voronoi cells of an array of sites.

    Parameters
    ----------
    positions : array_like
        Cartesian sites, shape ``(n, 3)``, in angstroms.
    box : array_like
        Three edge lengths or nine LAMMPS origin, length and tilt values.
    seed_radius : float, optional
        Initial search radius in angstroms. The default uses site density.

    Returns
    -------
    VoronoiCells
        Volumes, surface areas and image-resolved faces in input order.
    """
    frame = Frame()
    frame.set_frame(positions, box)
    return frame.voronoi(seed_radius=seed_radius)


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


@dataclass(frozen=True)
class HbondLifetimeFit:
    """Relaxation times fitted to hydrogen-bond correlation curves.

    Attributes
    ----------
    tau_c_int : float
        Trapezoidal integral of the intermittent correlation ``C_HB(t)``.
    tau_c_exp : float
        Single-exponential decay constant fitted to ``C_HB(t)``.
    tau_s_int : float
        Trapezoidal integral of the continuous survival ``S_HB(t)``.
    tau_s_exp : float
        Single-exponential decay constant fitted to ``S_HB(t)``.
    """

    tau_c_int: float
    tau_c_exp: float
    tau_s_int: float
    tau_s_exp: float


def hbond_lifetime_fit(
    edge_sets,
    *,
    dt,
    max_lag=0,
    origin_stride=1,
    directed=True,
    t_start=0.0,
    t_end=0.0,
):
    """Fit integrated and exponential relaxation times from frame edge sets.

    Parameters
    ----------
    edge_sets : iterable of iterable of tuple of int
        One collection of ``(donor, acceptor)`` IDs per saved frame.
    dt : float
        Positive, uniform time spacing between saved frames.
    max_lag : int, default=0
        Maximum lag in frames. Zero includes all lags.
    origin_stride : int, default=1
        Spacing between time origins in frames.
    directed : bool, default=True
        Preserve donor and acceptor roles.
    t_start : float, default=0.0
        Lower bound of the fit window (same units as ``dt``).
    t_end : float, default=0.0
        Upper bound of the fit window; ``0.0`` fits through the last lag.

    Returns
    -------
    HbondLifetimeFit
        Integrated and single-exponential relaxation times for ``C_HB`` and ``S_HB``.
    """
    accumulator = _core.HbondLifetimeAccumulator(max_lag, origin_stride, dt, directed)
    for edges in edge_sets:
        accumulator.push(list(edges))
    tau_c_int, tau_c_exp, tau_s_int, tau_s_exp = accumulator.fit(
        float(t_start), float(t_end)
    )
    return HbondLifetimeFit(
        float(tau_c_int),
        float(tau_c_exp),
        float(tau_s_int),
        float(tau_s_exp),
    )


@dataclass(frozen=True)
class UnwrappedCentres:
    """Unwrapped periodic molecule centres.

    Attributes
    ----------
    mol_ids : numpy.ndarray
        Molecule IDs in order of first occurrence in the input atom list.
    centres : numpy.ndarray
        Unwrapped coordinates in angstroms, shape (n_frames, n_molecules, 3).
    """

    mol_ids: np.ndarray
    centres: np.ndarray


def _cell_rows(cell):
    """Return one row of nine LAMMPS cell numbers for each cell."""
    boxes = np.atleast_2d(np.asarray(cell, dtype=np.float64))
    if boxes.ndim != 2:
        raise ValueError("provide one cell or one cell per frame")
    if boxes.shape[1] == 3:
        orthogonal = np.zeros((boxes.shape[0], 9))
        orthogonal[:, 3:6] = boxes
        boxes = orthogonal
    elif boxes.shape[1] != 9:
        raise ValueError("each cell needs three lengths or nine LAMMPS cell numbers")
    return np.ascontiguousarray(boxes)


def _trajectory_arrays(positions, cell):
    xyz = np.ascontiguousarray(positions, dtype=np.float64)
    if xyz.ndim != 3 or xyz.shape[2] != 3 or not all(xyz.shape[:2]):
        raise ValueError(
            "positions need shape (n_frames, n_atoms, 3) with frames and atoms"
        )
    boxes = _cell_rows(cell)
    if len(boxes) not in (1, len(xyz)):
        raise ValueError("provide one cell or one cell per frame")
    return xyz, boxes


def unwrap_positions(positions, cell):
    """Unwrap atom coordinates using the shortest periodic displacement.

    Parameters
    ----------
    positions : array_like
        Coordinates in angstroms, shape (n_frames, n_atoms, 3). Use the
        same atom order in every frame.
    cell : array_like
        One cell or one row per frame. A row contains three orthogonal
        lengths or nine LAMMPS numbers (ox, oy, oz, lx, ly, lz, xy, xz, yz).

    Returns
    -------
    numpy.ndarray
        Unwrapped coordinates with the same shape and units as positions.

    Notes
    -----
    Use saved frames close enough in time for each displacement to be
    resolved as a shortest periodic image.
    """
    xyz, boxes = _trajectory_arrays(positions, cell)
    unwrapped = np.empty_like(xyz)
    _core._unwrap_positions(xyz, boxes, unwrapped)
    return unwrapped


def unwrap_centres(positions, cell, *, mol_ids, masses=None):
    """Assemble periodic molecules and unwrap their centres across frames.

    Parameters
    ----------
    positions, cell : array_like
        Coordinates and periodic cells as in `unwrap_positions`.
    mol_ids : array_like of int
        One molecule ID per atom, with consistent atom order and
        molecule membership across frames. The first atom in each
        molecule supplies its periodic anchor.
    masses : array_like of float, optional
        One positive mass per atom. By default, all atoms have equal weight.

    Returns
    -------
    UnwrappedCentres
        Molecule IDs and unwrapped centres in angstroms.
    """
    xyz, boxes = _trajectory_arrays(positions, cell)
    ids = np.asarray(mol_ids)
    if ids.shape != (xyz.shape[1],) or ids.dtype.kind not in "iu":
        raise ValueError("mol_ids must have one integer per atom")
    limits = np.iinfo(np.intc)
    if np.any(ids < limits.min) or np.any(ids > limits.max):
        raise ValueError("mol_ids exceed the supported integer range")
    ids = np.ascontiguousarray(ids, dtype=np.intc)
    weights = np.empty(0) if masses is None else np.asarray(masses, dtype=np.float64)
    if masses is not None and weights.shape != ids.shape:
        raise ValueError("masses must have one value per atom")
    count = np.unique(ids).size
    molecule_ids = np.empty(count, dtype=np.intc)
    centres = np.empty((xyz.shape[0], count, 3))
    _core._unwrap_centres(
        xyz, boxes, ids, np.ascontiguousarray(weights), molecule_ids, centres
    )
    return UnwrappedCentres(molecule_ids, centres)


def _frame_rows(frames, name):
    """Yield consecutive frames of equal length as contiguous (n, 3) arrays."""
    size = None
    for number, frame in enumerate(frames, 1):
        rows = np.ascontiguousarray(frame, dtype=np.float64)
        if rows.ndim != 2 or rows.shape[1] != 3 or not len(rows):
            raise ValueError(f"each frame of {name} needs shape (n, 3) with n > 0")
        if size is None:
            size = len(rows)
        elif len(rows) != size:
            raise ValueError(
                f"frame {number} of {name} has {len(rows)} rows and the first has {size}"
            )
        yield rows
    if size is None:
        raise ValueError(f"{name} hold no frame")


@dataclass(frozen=True)
class MeanSquaredDisplacement:
    """Mean squared displacement at each lag.

    Attributes
    ----------
    lag_time : numpy.ndarray
        Lag times in the same unit as the frame spacing.
    total : numpy.ndarray
        Mean squared displacement in square angstroms.
    axial, lateral : numpy.ndarray
        Parts of ``total`` along the axis and perpendicular to it, in square
        angstroms.
    n_origins : numpy.ndarray
        Number of starting frames contributing at each lag.
    """

    lag_time: np.ndarray
    total: np.ndarray
    axial: np.ndarray
    lateral: np.ndarray
    n_origins: np.ndarray


@dataclass(frozen=True)
class MeanSquaredDisplacementFit:
    """Diffusion coefficients fitted to the mean squared displacement.

    Attributes
    ----------
    d_total : float
        Diffusion coefficient in three dimensions, a sixth of the slope.
    d_axial : float
        Diffusion coefficient along the axis, half of the slope.
    d_lateral : float
        Diffusion coefficient in the plane perpendicular to the axis, a
        quarter of the slope.
    alpha : float
        Exponent of the total displacement in time, from the slope of its
        logarithm against that of the lag time: one for diffusion and two for
        ballistic motion. NaN when the window holds fewer than two positive
        lags at which the particles have moved.

    Notes
    -----
    The coefficients are in square angstroms per unit of the frame spacing.
    """

    d_total: float
    d_axial: float
    d_lateral: float
    alpha: float


def _displacements(positions, dt, cell, max_lag, origin_stride, axis):
    direction = np.asarray(axis, dtype=np.float64)
    if direction.shape != (3,) or not np.isfinite(direction).all():
        raise ValueError("axis needs three finite numbers")
    if not direction.any():
        raise ValueError("axis must not be zero")
    boxes = np.empty((1, 0)) if cell is None else _cell_rows(cell)
    accumulator = None
    count = 0
    for count, xyz in enumerate(_frame_rows(positions, "positions"), 1):
        if accumulator is None:
            accumulator = _core.MsdAccumulator(
                len(xyz), max_lag, origin_stride, dt, direction.tolist()
            )
        if len(boxes) == 1:
            box = boxes[0]
        elif count <= len(boxes):
            box = boxes[count - 1]
        else:
            break
        accumulator.push(xyz, box)
    if len(boxes) not in (1, count):
        raise ValueError("provide one cell or one cell per frame")
    return accumulator


def mean_squared_displacement(
    positions,
    *,
    dt,
    cell=None,
    max_lag=0,
    origin_stride=1,
    axis=(0.0, 0.0, 1.0),
):
    """Measure the mean squared displacement over all time origins.

    Parameters
    ----------
    positions : iterable of array_like
        Coordinates in angstroms, one array of shape ``(n, 3)`` per saved
        frame, with the same particles in the same order. An array of shape
        ``(n_frames, n, 3)`` and a generator of frames both work.
    dt : float
        Positive, uniform time spacing between saved frames.
    cell : array_like, optional
        One cell or one row per frame, as in `unwrap_positions`. With a cell,
        the displacement between consecutive frames is the shortest periodic
        one. By default, the coordinates are taken as unwrapped.
    max_lag : int, default=0
        Maximum lag in frames. Zero includes all lags and keeps the coordinates
        of every time origin in memory.
    origin_stride : int, default=1
        Spacing between time origins in frames.
    axis : array_like, default=(0, 0, 1)
        Direction that splits the displacement into an axial and a lateral
        part. Its length does not matter.

    Returns
    -------
    MeanSquaredDisplacement
        Total, axial and lateral displacement and the number of time origins
        on the same lag grid.
    """
    curves = _displacements(positions, dt, cell, max_lag, origin_stride, axis).curve()
    lag_time, total, axial, lateral, n_origins = curves
    return MeanSquaredDisplacement(
        np.asarray(lag_time, dtype=np.float64),
        np.asarray(total, dtype=np.float64),
        np.asarray(axial, dtype=np.float64),
        np.asarray(lateral, dtype=np.float64),
        np.asarray(n_origins, dtype=np.uintp),
    )


def mean_squared_displacement_fit(
    positions,
    *,
    dt,
    cell=None,
    max_lag=0,
    origin_stride=1,
    axis=(0.0, 0.0, 1.0),
    t_start=0.0,
    t_end=0.0,
):
    """Fit diffusion coefficients to the mean squared displacement.

    Parameters
    ----------
    positions, dt, cell, max_lag, origin_stride, axis
        As in `mean_squared_displacement`.
    t_start : float, default=0.0
        Lower bound of the fit window (same units as ``dt``).
    t_end : float, default=0.0
        Upper bound of the fit window. With both bounds at zero, the window
        runs from a tenth to half of the longest lag, or over all positive lags
        when fewer than two lie there.

    Returns
    -------
    MeanSquaredDisplacementFit
        Total, axial and lateral diffusion coefficients and the exponent of
        the displacement in time.
    """
    accumulator = _displacements(positions, dt, cell, max_lag, origin_stride, axis)
    return MeanSquaredDisplacementFit(*accumulator.fit(float(t_start), float(t_end)))


@dataclass(frozen=True)
class Reorientation:
    """Rotational correlation of a set of vectors at each lag.

    Attributes
    ----------
    lag_time : numpy.ndarray
        Lag times in the same unit as the frame spacing.
    c1, c2 : numpy.ndarray
        Mean first and second Legendre polynomial of the cosine between a
        vector and the same vector one lag later. NaN at a lag without a pair
        of vectors that both have a direction.
    n_origins : numpy.ndarray
        Number of starting frames contributing at each lag.
    """

    lag_time: np.ndarray
    c1: np.ndarray
    c2: np.ndarray
    n_origins: np.ndarray


@dataclass(frozen=True)
class ReorientationFit:
    """Relaxation times of the rotational correlation.

    Attributes
    ----------
    tau1_int, tau2_int : float
        Trapezoidal integrals of ``C1(t)`` and ``C2(t)`` over all lags, up to
        the first zero of the curve.
    tau1_exp, tau2_exp : float
        Single-exponential decay constants fitted to ``C1(t)`` and ``C2(t)``
        in the window. NaN when the curve does not decay there or the window
        holds fewer than two lags.
    """

    tau1_int: float
    tau1_exp: float
    tau2_int: float
    tau2_exp: float


def _rotations(vectors, dt, max_lag, origin_stride):
    accumulator = None
    for rows in _frame_rows(vectors, "vectors"):
        if accumulator is None:
            accumulator = _core.ReorientationAccumulator(
                len(rows), max_lag, origin_stride, dt
            )
        accumulator.push(rows)
    return accumulator


def reorientation(vectors, *, dt, max_lag=0, origin_stride=1):
    """Measure how fast vectors lose their direction over all time origins.

    Parameters
    ----------
    vectors : iterable of array_like
        Dipoles, bonds or other molecule-fixed vectors, one array of shape
        ``(n, 3)`` per saved frame, with the same vectors in the same order.
        Their lengths do not matter. A vector of length zero has no direction
        and is left out where it stands.
    dt : float
        Positive, uniform time spacing between saved frames.
    max_lag : int, default=0
        Maximum lag in frames. Zero includes all lags and keeps the vectors of
        every time origin in memory.
    origin_stride : int, default=1
        Spacing between time origins in frames.

    Returns
    -------
    Reorientation
        First and second Legendre correlation and the number of time origins
        on the same lag grid.

    Notes
    -----
    The two atoms of a bond can lie on opposite sides of the cell. Use the
    shortest periodic vector between them: ``unwrap_positions([tails, heads],
    cell)`` returns the coordinates of one frame whose difference it is.
    """
    lag_time, c1, c2, n_origins = _rotations(
        vectors, dt, max_lag, origin_stride
    ).curve()
    return Reorientation(
        np.asarray(lag_time, dtype=np.float64),
        np.asarray(c1, dtype=np.float64),
        np.asarray(c2, dtype=np.float64),
        np.asarray(n_origins, dtype=np.uintp),
    )


def reorientation_fit(
    vectors, *, dt, max_lag=0, origin_stride=1, t_start=0.0, t_end=0.0
):
    """Fit relaxation times to the rotational correlation.

    Parameters
    ----------
    vectors, dt, max_lag, origin_stride
        As in `reorientation`.
    t_start : float, default=0.0
        Lower bound of the fit window (same units as ``dt``).
    t_end : float, default=0.0
        Upper bound of the fit window. With both bounds at zero, the window
        runs through the last lag.

    Returns
    -------
    ReorientationFit
        Integrated and single-exponential relaxation times of both curves.
    """
    accumulator = _rotations(vectors, dt, max_lag, origin_stride)
    return ReorientationFit(*accumulator.fit(float(t_start), float(t_end)))


def _reduced_cell(vectors):
    """LAMMPS lower-triangular cell and the rotation that puts coordinates in it."""
    cell = np.asarray(vectors, dtype=np.float64).reshape(3, 3)
    if not np.all(np.isfinite(cell)):
        raise ValueError("cell vectors must be finite")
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
    xz = float(np.dot(c, ax))
    yz = float(np.dot(c, bx))
    lz = float(np.dot(c, cx))
    # Flip the normal, not b. Positions use the same rot, so a left-handed
    # cell stays aligned with the stored LAMMPS tilt.
    if lz < 0.0:
        cx = -cx
        lz = -lz
    if lz <= 1e-12 * max(lx, ly):
        raise ValueError("cell volume is not positive")
    rot = np.vstack((ax, bx, cx))
    box = np.array([0.0, 0.0, 0.0, lx, ly, lz, xy, xz, yz], dtype=np.float64)
    return box, rot


def from_ase(atoms):
    """Positions and a LAMMPS cell from an ASE ``Atoms`` object."""
    pbc = np.asarray(getattr(atoms, "pbc", (True, True, True)), dtype=bool).reshape(-1)
    if pbc.size < 3 or not bool(np.all(pbc[:3])):
        raise ValueError("cell is not fully periodic")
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
    pos = np.array(group.positions, dtype=np.float64, copy=True, order="C")
    return pos, box

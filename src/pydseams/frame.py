"""User-facing one-frame handle.

Load a LAMMPS dump, an ASE ``Atoms``, or raw arrays, then call
:meth:`Frame.chill_plus` or :meth:`Frame.cages`. Classification does
not write files. Rings use the bonded graph (hydrogen bonds when
hydrogens are available, otherwise the cutoff neighbour list).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from . import _yoda as yoda
from . import config


class IceCounts(dict):
    """CHILL / CHILL+ histogram of ice labels on one frame.

    Keys are the ``AtomStateType`` names written by the classifier
    (``cubic``, ``hexagonal``, ``water``, ``interfacial``,
    ``clathrate``, ``interClathrate``, ``unclassified``, ``reCubic``,
    ``reHex``). Missing keys read as ``0`` via attribute access, so
    ``counts.cubic`` and ``counts['cubic']`` are equivalent.

    Notes
    -----
    ``repr`` omits zero-count labels.
    """

    def __missing__(self, key):
        return 0

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return self[name]

    def __repr__(self):
        parts = [f"{k}={v}" for k, v in sorted(self.items()) if v]
        return "IceCounts(" + ", ".join(parts) + ")"


@dataclass(frozen=True)
class DualOccupancy:
    """Radius and inside occupancy of the same guests in the same cages."""

    radius: object
    inside: object


class CageMatches(list):
    """Closed polyhedra returned by a signature search."""

    def __init__(self, cages, n_atoms):
        super().__init__(cages)
        self._n_atoms = n_atoms

    @property
    def n_atoms(self):
        """Number of distinct vertices found by the search."""
        return self._n_atoms


class CageScore:
    """Per-atom hexagonal-cage (HC) and double-diamond-cage (DDC) flags.

    A molecule in an HC is ice Ih; a molecule in a DDC is ice Ic.
    Membership is a boolean per analysed atom.

    Parameters
    ----------
    hc : sequence of bool
        True when the atom belongs to at least one hexagonal cage.
    ddc : sequence of bool
        True when the atom belongs to at least one double-diamond cage.

    Attributes
    ----------
    hc : list of bool
        Per-atom HC membership.
    ddc : list of bool
        Per-atom DDC membership.
    """

    def __init__(self, hc, ddc, union=None, n_six=None):
        hc = list(hc)
        ddc = list(ddc)
        if len(hc) != len(ddc):
            raise ValueError("hc and ddc must have the same length")
        self.hc = hc
        self.ddc = ddc
        self.union = union
        self.n_six = n_six

    @property
    def n_ih(self):
        """Number of atoms flagged HC (ice Ih)."""
        return sum(1 for flag in self.hc if flag)

    @property
    def n_ic(self):
        """Number of atoms flagged DDC (ice Ic)."""
        return sum(1 for flag in self.ddc if flag)

    @property
    def n_water(self):
        """Number of atoms in neither cage."""
        return sum(1 for h, d in zip(self.hc, self.ddc) if not h and not d)

    def __repr__(self):
        return f"CageScore(n_ih={self.n_ih}, n_ic={self.n_ic}, n_water={self.n_water})"


@dataclass(frozen=True)
class DensityProfile:
    """Cartesian number-density profile returned by :meth:`Frame.density`."""

    centres: tuple[float, ...]
    rho: tuple[float, ...]
    axis: str
    atom_type: int | None = None
    site_kind: str | None = None


@dataclass(frozen=True)
class ContactPairs:
    """Mutual nearest unlike ion pairs returned by :meth:`Frame.pairs`."""

    pairs: tuple[tuple[int, int], ...]
    count: int
    n_cation: int
    n_anion: int


@dataclass(frozen=True)
class DomainStats:
    """Largest connected site domain returned by :meth:`Frame.domain`."""

    site_kind: str
    n: int
    largest: int
    percolation: float


_NON_LAMMPS_SUFFIXES = frozenset(
    {".xyz", ".con", ".pdb", ".gro", ".dcd", ".xtc", ".trr"}
)


def _is_bool(value):
    return (
        isinstance(value, bool)
        or getattr(getattr(value, "dtype", None), "kind", "") == "b"
    )


def _is_lammps_path(filename):
    return (
        filename is not None
        and Path(filename).suffix.lower() not in _NON_LAMMPS_SUFFIXES
    )


def _frame_index(frame):
    """Use the project default when the caller omitted the frame."""
    if frame is None:
        return config.frame()
    return frame


def _positive_distance(value, label):
    if _is_bool(value):
        raise ValueError(f"{label} must be a positive finite distance")
    try:
        value = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be a positive finite distance") from exc
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{label} must be a positive finite distance")
    return value


def _histogram_bins(cutoff, binwidth):
    """Bin count for ``cutoff``.

    ``int(cutoff / binwidth)`` truncates quotients that land just below
    an integer (``12/0.05`` is ``239.99999999999997``). Only those
    near-integers are snapped; other quotients keep the truncated count.
    """
    cutoff = _positive_distance(cutoff, "cutoff")
    binwidth = _positive_distance(binwidth, "binwidth")
    ratio = cutoff / binwidth
    if not math.isfinite(ratio):
        raise ValueError("cutoff / binwidth is not finite")
    nearest = round(ratio)
    if abs(ratio - nearest) <= 1e-8 * max(1.0, abs(nearest)):
        ratio = nearest
    return max(1, int(ratio))


def _region_corners(region):
    if region is None:
        return [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    try:
        low, high = region
        low = [float(value) for value in low]
        high = [float(value) for value in high]
    except (TypeError, ValueError) as exc:
        raise ValueError("region must be two 3-vectors") from exc
    if len(low) != 3 or len(high) != 3:
        raise ValueError("region must be two 3-vectors")
    if any(not math.isfinite(value) for value in low + high):
        raise ValueError("region must be finite")
    return low, high


def _dump_geometry(box, box_low):
    """Return restricted-triclinic cell rows and the true cell origin."""
    if len(box) not in (3, 6):
        raise ValueError(
            "cell must be three box lengths or six LAMMPS bound spans and tilts"
        )
    xspan, yspan, zspan = (float(value) for value in box[:3])
    if len(box_low) < 3:
        raise ValueError("box origin must contain three coordinates")
    xlo_b, ylo_b, zlo_b = (float(value) for value in box_low[:3])
    xy, xz, yz = (
        (float(value) for value in box[3:6]) if len(box) == 6 else (0.0, 0.0, 0.0)
    )
    xmin = min(0.0, xy, xz, xy + xz)
    xmax = max(0.0, xy, xz, xy + xz)
    ymin = min(0.0, yz)
    ymax = max(0.0, yz)
    cell = (
        (xspan - xmax + xmin, 0.0, 0.0),
        (xy, yspan - ymax + ymin, 0.0),
        (xz, yz, zspan),
    )
    origin = (xlo_b - xmin, ylo_b - ymin, zlo_b)
    return cell, origin


def _cloud_from_positions(positions, cell, numbers, box_low=None, mol_ids=None):
    import numpy as np

    if len(positions) == 0:
        raise ValueError("no atoms to load")
    return yoda._make_cloud(
        np.ascontiguousarray(positions, dtype=np.float64),
        list(map(float, cell)),
        (0.0, 0.0, 0.0) if box_low is None else tuple(map(float, box_low[:3])),
        None if numbers is None else np.ascontiguousarray(numbers, dtype=np.intc),
        None if mol_ids is None else np.ascontiguousarray(mol_ids, dtype=np.intc),
    )


def _open_box(cloud):
    """Box lengths for which the minimum image is the free-space vector.

    A length must exceed twice the span. ``round(dx / L)`` is then zero
    for every pair in the cloud. A flat coordinate gets a length of 10.
    """
    if cloud.nop == 0:
        return [10.0, 10.0, 10.0]
    coords = (
        [pt.x for pt in cloud.pts],
        [pt.y for pt in cloud.pts],
        [pt.z for pt in cloud.pts],
    )
    spans = []
    for axis in coords:
        if any(not math.isfinite(value) for value in axis):
            raise ValueError("coordinates must be finite to open a non-periodic box")
        spans.append(max(axis) - min(axis))
    return [max(2.0 * span + 1.0, 10.0) for span in spans]


def _merge_neighbour_lists(parts):
    """Union of neighbour rows that each begin with the atom's own id."""
    if not parts:
        return []
    merged = []
    for row_i in range(len(parts[0])):
        seen = []
        known = set()
        for part in parts:
            for atom_id in part[row_i]:
                if atom_id not in known:
                    known.add(atom_id)
                    seen.append(atom_id)
        merged.append(seen)
    return merged


def _guess_lammps_type(filename, frame, region):
    frame = _frame_index(frame)
    low, high = _region_corners(region)
    sliced = region is not None
    for type_i in (2, 1):
        cloud = yoda.readLammpsTrjreduced(
            filename=filename,
            targetFrame=frame,
            typeI=type_i,
            isSlice=sliced,
            coordLow=list(low),
            coordHigh=list(high),
        )
        if cloud.nop > 0:
            return cloud, type_i
    raise ValueError(f"{filename} frame {frame} has no atoms of type 1 or 2")


class Frame:
    """One configuration: neighbours, rings, CHILL(+), and cage membership.

    Load a LAMMPS dump, an ASE ``Atoms``, or raw arrays, then call
    :meth:`chill_plus` or :meth:`cages`. Classification does not write
    files. Prefer :func:`pydseams.io.read`, :meth:`from_ase`, or
    :meth:`from_arrays` over constructing this class by filename.

    Parameters
    ----------
    filename : path-like, optional
        LAMMPS dump. Types 1 and 2 are treated as hydrogen and oxygen
        unless ``atom_type`` is set.
    frame : int, optional
        1-indexed frame. Default ``1``.
    atom_type : int or None, optional
        Species to analyse. ``None`` picks oxygen (type 2) if that type
        is present, otherwise type 1 (mW-style single-site dumps).
    cutoff : float, optional
        Neighbour cutoff in Angstroms. Default ``3.5``.
    bonded : {"auto", "hbond", "cutoff"}, optional
        Graph for rings. ``"auto"`` uses hydrogen bonds when hydrogens
        are available, otherwise the cutoff neighbour list.
    region : ((xlo, ylo, zlo), (xhi, yhi, zhi)) or None, optional
        Rectangular slice passed to
        :func:`pydseams._yoda.readLammpsTrjreduced`. An axis with
        ``lo == hi`` is unconstrained. The cloud's ``nop`` is the
        kept count.
    all_atoms : bool, optional
        Keep every LAMMPS atom type instead of filtering to
        ``atom_type``. ``atom_type`` still selects the species used by
        neighbour and ice analyses. Cannot be combined with ``region``.

    Raises
    ------
    ValueError
        If ``bonded`` is not one of ``auto``, ``hbond``, ``cutoff``, or
        if a LAMMPS dump has no atoms of type 1 or 2.
    TypeError
        If neither a filename nor a pre-built cloud is supplied.

    Notes
    -----
    Keyword-only ``cloud``, ``h_cloud``, and ``symbols`` are the
    constructor plumbing used by :meth:`from_ase` and
    :meth:`from_arrays`.
    """

    def __init__(
        self,
        filename=None,
        frame=None,
        atom_type=None,
        cutoff=None,
        bonded="auto",
        region=None,
        all_atoms=False,
        *,
        cloud=None,
        h_cloud=None,
        symbols=None,
        cell_rotation=None,
        periodic=True,
    ):
        if bonded not in ("hbond", "cutoff", "auto"):
            raise ValueError('bonded must be "hbond", "cutoff", or "auto"')
        if all_atoms and region is not None:
            raise ValueError("all_atoms and region cannot be combined")
        if frame is None:
            frame = config.frame()
        if cutoff is None:
            cutoff = config.cutoff()
        self.region = region
        self.filename = str(Path(filename).resolve()) if filename is not None else None
        self.frame = frame
        self._cutoff = _positive_distance(cutoff, "cutoff")
        self.all_atoms = bool(all_atoms)
        self.periodic = bool(periodic)
        self._h_cloud = h_cloud
        self._symbols = symbols
        self._cell_rotation = cell_rotation
        self._clear_graph_cache()
        self._classifier = None
        self._ring_updater = yoda.RingUpdater(6)
        self._affiliation_updater = None

        if cloud is not None:
            if cloud.nop == 0:
                raise ValueError("cloud has no atoms")
            self.cloud = cloud
            self.atom_type = (
                int(atom_type) if atom_type is not None else int(cloud.pts[0].c_type)
            )
        elif self.filename is not None:
            if self.all_atoms:
                self.cloud = self._read(frame)
                if self.cloud.nop == 0:
                    raise ValueError(f"{self.filename} frame {frame} has no atoms")
                if atom_type is not None:
                    self.atom_type = int(atom_type)
                else:
                    present = {int(pt.c_type) for pt in self.cloud.pts}
                    if 2 in present:
                        self.atom_type = 2
                    elif 1 in present:
                        self.atom_type = 1
                    else:
                        self.atom_type = int(self.cloud.pts[0].c_type)
            elif atom_type is None:
                self.cloud, self.atom_type = _guess_lammps_type(
                    self.filename, frame, region
                )
            else:
                self.atom_type = int(atom_type)
                self.cloud = self._read(frame)
                if self.cloud.nop == 0:
                    raise ValueError(
                        f"{self.filename} frame {frame} has no atoms of type {self.atom_type}"
                    )
        else:
            raise TypeError("Frame needs a filename, cloud=, from_ase, or from_arrays")

        if bonded == "auto":
            self.bonded = "hbond" if self._can_hbond() else "cutoff"
        else:
            self.bonded = bonded

    def _can_hbond(self):
        if self._h_cloud is not None:
            return self._h_cloud.nop > 0
        return _is_lammps_path(self.filename) and self.atom_type == 2

    def _read(self, frame):
        if self.all_atoms:
            return yoda.readLammpsTrj(
                filename=self.filename,
                targetFrame=frame,
                isSlice=False,
                coordLow=[0.0, 0.0, 0.0],
                coordHigh=[0.0, 0.0, 0.0],
            )
        low, high = _region_corners(self.region)
        return yoda.readLammpsTrjreduced(
            filename=self.filename,
            targetFrame=frame,
            typeI=self.atom_type,
            isSlice=self.region is not None,
            coordLow=list(low),
            coordHigh=list(high),
        )

    @classmethod
    def from_file(
        cls,
        filename,
        frame=None,
        atom_type=None,
        cutoff=None,
        bonded="auto",
        region=None,
        all_atoms=False,
    ):
        """Load a LAMMPS dump.

        Parameters
        ----------
        filename : path-like
            LAMMPS dump (``.lammpstrj``, ``.dump``, ``.lammps``).
        frame : int, optional
            1-indexed frame. Default ``1``.
        atom_type : int or None, optional
            Species to keep. ``None`` tries type 2 (oxygen) then type 1.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings.
        region : ((xlo, ylo, zlo), (xhi, yhi, zhi)) or None, optional
            Optional rectangular slice.
        all_atoms : bool, optional
            Keep every LAMMPS atom type. ``atom_type`` still selects the
            species used by neighbour and ice analyses. Cannot be combined
            with ``region``.

        Returns
        -------
        Frame
        """
        if all_atoms:
            return cls(
                filename,
                frame=frame,
                atom_type=atom_type,
                cutoff=cutoff,
                bonded=bonded,
                region=region,
                all_atoms=True,
            )
        return (
            cls(
                filename,
                frame=frame,
                atom_type=atom_type if atom_type is not None else 2,
                cutoff=cutoff,
                bonded=bonded,
                region=region,
            )
            if atom_type is not None
            else cls._from_file_guess(filename, frame, cutoff, bonded, region)
        )

    @classmethod
    def _from_file_guess(cls, filename, frame, cutoff, bonded, region):
        frame = _frame_index(frame)
        path = str(Path(filename).resolve())
        cloud, type_i = _guess_lammps_type(path, frame, region)
        return cls(
            filename=path,
            frame=frame,
            atom_type=type_i,
            cutoff=cutoff,
            bonded=bonded,
            region=region,
            cloud=cloud,
        )

    @classmethod
    def from_arrays(
        cls,
        positions,
        cell,
        numbers=None,
        cutoff=None,
        bonded="cutoff",
        box_low=None,
        *,
        mol_ids=None,
        hydrogen_positions=None,
        hydrogen_mol_ids=None,
    ):
        """Build a frame from ``(N, 3)`` positions and a periodic box.

        Parameters
        ----------
        positions : sequence of (x, y, z)
            Cartesian coordinates.
        cell : sequence of float
            Orthorhombic lengths ``[lx, ly, lz]`` or LAMMPS restricted
            triclinic bound spans and tilts ``[xspan, yspan, zspan, xy, xz, yz]``.
        numbers : sequence of int, optional
            Per-atom type codes stored as ``c_type``. Default ``1``.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings. Default ``"cutoff"``.
        box_low : sequence of float, optional
            Box origin. Default ``(0, 0, 0)``.

        mol_ids : sequence of int, optional
            Molecule ID for each analysed atom. Defaults to 1 through N.
        hydrogen_positions : sequence of (x, y, z), optional
            Hydrogen coordinates in the same Cartesian frame as positions.
        hydrogen_mol_ids : sequence of int, optional
            Parent molecule IDs, one per hydrogen. Required with hydrogen_positions.

        Returns
        -------
        Frame

        Raises
        ------
        ValueError
            If ``positions`` is empty or ``cell`` is not three or six values.
        """
        if (hydrogen_positions is None) != (hydrogen_mol_ids is None):
            raise ValueError(
                "hydrogen_positions and hydrogen_mol_ids must be supplied together"
            )
        h_cloud = None
        if hydrogen_positions is not None:
            if len(hydrogen_positions) != len(hydrogen_mol_ids):
                raise ValueError("hydrogen_mol_ids must match hydrogen_positions")
            if len(hydrogen_positions):
                h_cloud = _cloud_from_positions(
                    hydrogen_positions, cell, None, box_low, hydrogen_mol_ids
                )
        cloud = _cloud_from_positions(positions, cell, numbers, box_low, mol_ids)
        atom_type = yoda._single_atom_type(cloud)
        return cls(
            atom_type=atom_type,
            cutoff=cutoff,
            bonded=bonded,
            cloud=cloud,
            h_cloud=h_cloud,
        )

    @classmethod
    def from_xyz(
        cls, filename, cutoff=None, bonded="cutoff", atom_type=None, periodic=True
    ):
        """Load an XYZ file through :func:`pydseams._yoda.readXYZ`.

        Parameters
        ----------
        filename : path-like
            XYZ structure.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings. Default ``"cutoff"``.
        atom_type : int or None, optional
            Species recorded for single-type routines. ``None`` uses the
            first particle's ``c_type``. Several elements still enter the
            neighbour list.
        periodic : bool, optional
            When ``False``, the cutoff graph uses free-space distances.
            The stored box stays the bounding span. Default ``True``
            keeps the minimum image inside that span.

        Returns
        -------
        Frame

        Raises
        ------
        RuntimeError
            If this build has no ``readXYZ``.
        """
        if not hasattr(yoda, "readXYZ"):
            raise RuntimeError("this build has no readXYZ")
        cloud = yoda.readXYZ(str(filename))
        typ = atom_type
        if typ is None and cloud.nop > 0:
            typ = int(cloud.pts[0].c_type)
        return cls(
            filename=str(Path(filename).resolve()),
            atom_type=1 if typ is None else int(typ),
            cutoff=cutoff,
            bonded=bonded,
            cloud=cloud,
            periodic=periodic,
        )

    @classmethod
    def from_chemfiles(
        cls,
        filename,
        frame=None,
        type_filter=-1,
        cutoff=None,
        bonded="cutoff",
        atom_type=None,
    ):
        """Load PDB/GRO/DCD (or any chemfiles format) when chemfiles is linked.

        Parameters
        ----------
        filename : path-like
            Trajectory chemfiles can read.
        frame : int, optional
            1-indexed frame. Default ``1``.
        type_filter : int, optional
            Chemfiles type filter. ``-1`` keeps every type.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings. Default ``"cutoff"``.
        atom_type : int or None, optional
            Species to analyse. ``None`` uses the first particle's
            ``c_type``.

        Returns
        -------
        Frame

        Raises
        ------
        RuntimeError
            If chemfiles is not linked in this build of seams-core.
        """
        if not hasattr(yoda, "readChemfiles"):
            raise RuntimeError("chemfiles is not linked in this build of seams-core")
        if frame is None:
            frame = config.frame()
        cloud = yoda.readChemfiles(str(filename), int(frame), int(type_filter))
        typ = atom_type
        if typ is None and cloud.nop > 0:
            typ = int(cloud.pts[0].c_type)
        return cls(
            filename=str(Path(filename).resolve()),
            frame=frame,
            atom_type=1 if typ is None else int(typ),
            cutoff=cutoff,
            bonded=bonded,
            cloud=cloud,
        )

    @classmethod
    def from_con(
        cls, filename, frame=None, cutoff=None, bonded="cutoff", atom_type=None
    ):
        """Load an eOn ``.con`` file when readcon-core is linked.

        Parameters
        ----------
        filename : path-like
            eOn ``.con`` trajectory.
        frame : int, optional
            1-indexed frame. Default ``1``.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings. Default ``"cutoff"``.
        atom_type : int or None, optional
            Species to analyse. ``None`` uses the first particle's
            ``c_type``.

        Returns
        -------
        Frame

        Raises
        ------
        RuntimeError
            If readcon-core is not linked in this build of seams-core.
        """
        if not hasattr(yoda, "readCon"):
            raise RuntimeError("readcon-core is not linked in this build of seams-core")
        if frame is None:
            frame = config.frame()
        cloud = yoda.readCon(str(filename), int(frame))
        typ = atom_type
        if typ is None and cloud.nop > 0:
            typ = int(cloud.pts[0].c_type)
        return cls(
            filename=str(Path(filename).resolve()),
            frame=frame,
            atom_type=1 if typ is None else int(typ),
            cutoff=cutoff,
            bonded=bonded,
            cloud=cloud,
        )

    @classmethod
    def from_ase(cls, atoms, select="O", cutoff=None, bonded="auto"):
        """Load an ASE ``Atoms``. ``select`` is a symbol, atomic number, sequence, or None.

        Parameters
        ----------
        atoms : ase.Atoms
            Configuration with a nonsingular cell periodic in all three
            directions.
        select : str, int or sequence, optional
            Chemical symbol or atomic number of the species to analyse.
            Default ``"O"``. ``None`` keeps every atom. A sequence
            such as ``("O", "Na", "Cl")`` keeps the listed species and
            analyses the first, so ions ride along for
            :func:`pydseams.features.ion_environment`.
        cutoff : float, optional
            Neighbour cutoff in Angstroms. Default ``3.5``.
        bonded : {"auto", "hbond", "cutoff"}, optional
            Graph for rings. ``"auto"`` uses hydrogen bonds when the
            ``Atoms`` contain H and the selected analysis cloud excludes H;
            otherwise it uses the cutoff neighbour list. Explicit
            ``"hbond"`` also requires a heavy-atom selection.

        Returns
        -------
        Frame
        """
        from .aseio import frame_from_ase

        return frame_from_ase(cls, atoms, select=select, cutoff=cutoff, bonded=bonded)

    def to_ase(self):
        """ASE ``Atoms`` for this frame.

        Returns
        -------
        ase.Atoms
            Orthorhombic cell, ``pbc=True``. After :meth:`chill_plus`
            (or :meth:`chill`), ``arrays['ice_type']`` holds the labels.
            After :meth:`cages`, ``arrays['hc']`` and ``arrays['ddc']``
            hold the cage flags.
        """
        from .aseio import frame_to_ase

        return frame_to_ase(self)

    def to_solvis(self, expand_box=True):
        """``solvis.System`` for this frame.

        Parameters
        ----------
        expand_box : bool, optional
            Passed to ``solvis.system.System``. Default ``True``.

        Returns
        -------
        solvis.system.System

        Notes
        -----
        Optional extra: ``pip install 'pydseamslib[solvis]'``.
        """
        from .solvis import to_solvis

        return to_solvis(self, expand_box=expand_box)

    @property
    def n_atoms(self):
        """Number of particles in the analysed cloud (``cloud.nop``)."""
        return self.cloud.nop

    @property
    def box(self):
        """Engine box as lengths or LAMMPS restricted-triclinic values.

        Orthorhombic boxes have three lengths. Triclinic boxes have dump
        bound spans followed by ``xy``, ``xz``, and ``yz`` tilts.
        """
        return list(self.cloud.box)

    @property
    def positions(self):
        """List of ``(x, y, z)`` coordinates for the analysed particles."""
        return [(pt.x, pt.y, pt.z) for pt in self.cloud.pts]

    @property
    def cutoff(self):
        """Neighbour radius in angstroms. Changing it clears cached graphs."""
        return self._cutoff

    @cutoff.setter
    def cutoff(self, value):
        radius = _positive_distance(value, "cutoff")
        if radius != self._cutoff:
            self._cutoff = radius
            self._clear_graph_cache()

    @property
    def neighbor_list(self):
        """Cutoff neighbour list.

        One atom type uses :func:`pydseams._yoda.neighListO`. Several types
        use the union of like and unlike lists from
        :func:`pydseams._yoda.neighList`. Rows are atom IDs within
        :attr:`cutoff`. :attr:`periodic` ``False`` widens the box for that
        call so a molecule is not wrapped across its bounding span, then
        restores the span.
        """
        if self._nlist is None:
            cloud = self.cloud
            saved_box = None
            if not self.periodic:
                saved_box = list(cloud.box)
                cloud.box = _open_box(cloud)
            try:
                types = sorted({int(pt.c_type) for pt in cloud.pts})
                if len(types) <= 1:
                    if types and int(self.atom_type) not in types:
                        raise ValueError(
                            f"atom_type {self.atom_type} is not present in the cloud"
                        )
                    self._nlist = yoda.neighListO(
                        rcutoff=self.cutoff, yCloud=cloud, typeI=self.atom_type
                    )
                else:
                    parts = [
                        yoda.neighList(
                            rcutoff=self.cutoff, yCloud=cloud, typeI=ti, typeJ=tj
                        )
                        for i, ti in enumerate(types)
                        for tj in types[i:]
                    ]
                    self._nlist = _merge_neighbour_lists(parts)
            finally:
                if saved_box is not None:
                    cloud.box = saved_box
        return self._nlist

    @property
    def hbonds(self):
        """Hydrogen-bond neighbour list.

        Uses :meth:`hbonds_from_donors` when
        an ASE hydrogen cloud is attached, otherwise
        :func:`pydseams._yoda.populateHbonds` on the LAMMPS dump.

        Raises
        ------
        ValueError
            If no hydrogens are available (arrays-only frame, or
            ``bonded='hbond'`` without H).
        """
        if self._hbonds is None:
            if self._h_cloud is not None:
                self._hbonds = self.hbonds_from_donors(range(self._h_cloud.nop))
            elif _is_lammps_path(self.filename):
                self._hbonds = yoda.populateHbonds(
                    filename=self.filename,
                    yCloud=self.cloud,
                    nList=self.neighbor_list,
                    targetFrame=self.frame,
                    Htype=1,
                )
            else:
                raise ValueError(
                    "Hydrogen-bond analysis needs hydrogens. Pass ASE Atoms "
                    "that include H, a LAMMPS dump with H, or set bonded='cutoff'."
                )
        return self._hbonds

    def directed_hbonds(
        self,
        donor_types=None,
        acceptor_types=None,
        *,
        hydrogen_type=1,
        cutoff=None,
        dist=2.42,
        angle=30.0,
        exclude_same_mol=True,
    ):
        """Return unique ordered donor–acceptor heavy-atom pairs.

        Parameters
        ----------
        donor_types, acceptor_types : sequence of int, optional
            Species allowed to donate and accept, respectively. Each
            defaults to the selected analysis species. For mixed-site
            frames, pass the corresponding heavy-atom species codes.
        hydrogen_type : int, default=1
            Hydrogen species code for a LAMMPS dump. Hydrogen coordinates
            supplied separately to an array or ASE frame are identified
            by their cloud rather than this species code.
        cutoff : float, optional
            Donor–acceptor distance in angstroms, defaults to the frame
            neighbour cutoff.
        dist : float, default=2.42
            Acceptor–hydrogen distance cutoff in angstroms.
        angle : float, default=30.0
            Acceptor-centred angle cutoff in degrees, with zero for a
            linear hydrogen bond.
        exclude_same_mol : bool, default=True
            Exclude pairs sharing a molecule ID.

        Returns
        -------
        list of list of int
            Sorted unique ``[donor_atom_id, acceptor_atom_id]`` pairs.
            Multiple hydrogens joining the same ordered pair count once.
            The identifiers match the heavy-atom IDs in :attr:`hbonds`.
            Preserve atom order and selection across trajectory frames
            when passing these pairs to :func:`pydseams.hbond_lifetime`.

        Notes
        -----
        The frame must be periodic and contain hydrogen coordinates.
        For ASE, select heavy atoms only; for mixed LAMMPS configurations,
        use ``all_atoms=True``. The kernel assigns hydrogens to the nearest
        heavy atom of the same molecule before applying the donor filter.
        """
        if not self.periodic:
            raise ValueError("directed hydrogen bonds require a periodic cell")
        if self._symbols is not None and "H" in self._symbols:
            raise ValueError("select heavy atoms only for directed hydrogen bonds")
        hydro = self._h_cloud
        if hydro is None:
            if not _is_lammps_path(self.filename):
                raise ValueError("directed hydrogen bonds require hydrogen coordinates")
            if not self.all_atoms:
                if int(self.atom_type) == int(hydrogen_type):
                    raise ValueError(
                        "select heavy atoms only for directed hydrogen bonds"
                    )
                hydro = yoda.readLammpsTrjreduced(
                    filename=self.filename,
                    targetFrame=self.frame,
                    typeI=int(hydrogen_type),
                    isSlice=False,
                    coordLow=[0.0, 0.0, 0.0],
                    coordHigh=[0.0, 0.0, 0.0],
                )
                if hydro.nop <= 0:
                    raise ValueError(
                        "directed hydrogen bonds require hydrogen coordinates"
                    )
        elif hydro.nop <= 0:
            raise ValueError("directed hydrogen bonds require hydrogen coordinates")
        angle = float(angle)
        if not math.isfinite(angle):
            raise ValueError("angle cutoff must be finite")
        return yoda._directed_hbond_pairs(
            self.cloud,
            hydro,
            [self.atom_type] if donor_types is None else list(donor_types),
            [self.atom_type] if acceptor_types is None else list(acceptor_types),
            hydrogen_type,
            _positive_distance(self.cutoff if cutoff is None else cutoff, "cutoff"),
            _positive_distance(dist, "dist"),
            angle,
            exclude_same_mol,
        )

    def load_frame(self, frame):
        """Reload a later (or earlier) frame from the same trajectory file.

        Parameters
        ----------
        frame : int
            1-indexed frame to read.

        Raises
        ------
        ValueError
            If this ``Frame`` was built from arrays or ASE and has no
            trajectory path.

        Notes
        -----
        Clears cached neighbours, hydrogen bonds, rings, and cages.
        """
        if self.filename is None:
            raise ValueError("load_frame needs a trajectory file")
        if self._h_cloud is not None:
            raise ValueError("load_frame cannot refresh an attached hydrogen cloud")
        frame = _frame_index(frame)
        cloud = self._read(frame)
        if cloud.nop == 0:
            raise ValueError(f"{self.filename} frame {frame} has no atoms")
        self.frame = frame
        self.cloud = cloud
        self._clear_graph_cache()

    def _clear_graph_cache(self):
        self._nlist = None
        self._hbonds = None
        self._rings = None
        self._cages = None

    @property
    def bonds_by_index(self):
        """Index-based bonded graph used for rings.

        Hydrogen-bond list when :attr:`bonded` is ``"hbond"``, otherwise
        the cutoff neighbour list. Converted with
        :func:`pydseams._yoda.neighbourListByIndex`.
        """
        source = self.neighbor_list if self.bonded == "cutoff" else self.hbonds
        return yoda.neighbourListByIndex(yCloud=self.cloud, nList=source)

    @property
    def rings(self):
        """Primitive rings up to size 6 on :attr:`bonds_by_index`.

        Computed by :class:`pydseams._yoda.RingUpdater` and cached.
        """
        if self._rings is None:
            from ._citations import please_cite

            please_cite("franzblau_rings")
            self._rings = self._ring_updater.update(self.bonds_by_index)
        return self._rings

    @property
    def rings_recomputed_sources(self):
        """Sources recomputed by the last :class:`~pydseams._yoda.RingUpdater` pass."""
        return self._ring_updater.lastRecomputedSources()

    def _count_ice(self):
        return IceCounts(yoda._ice_counts(self.cloud))

    @property
    def ice_labels(self):
        """Integer ice labels in frame order.

        CHILL and CHILL+ set these labels. Cubic ice is 0, hexagonal
        ice is 1, and liquid water is 2.

        Returns
        -------
        numpy.ndarray
            An independent one-dimensional array. Changes to the
            array have no effect on the frame.
        """
        return yoda._ice_labels(self.cloud)

    def chill_plus(self, *, graph="cutoff", rule="published"):
        """Classify this frame with CHILL+ and return a population histogram.

        Parameters
        ----------
        graph : {"cutoff", "mutual"}, optional
            Use the cutoff list or the mutual four-nearest oxygen graph.
        rule : {"published", "ovito"}, optional
            Choose the published classification or the OVITO rule.

        Returns
        -------
        IceCounts
            Histogram of CHILL+ labels on this frame. Read the
            individual labels from :attr:`ice_labels`.
        """
        if rule not in ("published", "ovito"):
            raise ValueError('rule must be "published" or "ovito"')
        from ._citations import please_cite

        please_cite("chill_plus")
        if graph == "cutoff":
            return IceCounts(
                yoda._chill_plus(self.cloud, self.neighbor_list, rule == "ovito")
            )
        if graph == "mutual":
            return IceCounts(
                yoda._chill_plus_mutual(
                    self.cloud, self.cutoff, self.atom_type, rule == "ovito"
                )
            )
        raise ValueError('graph must be "cutoff" or "mutual"')

    def ring_census(self, max_size=8, *, graph=None):
        """Count primitive rings using the frame bond graph or a cutoff graph."""
        from .band import ring_census

        return ring_census(self, max_size, graph=graph)

    def shell_symmetry(self, shell_rmsd=0.12):
        """Label shells as hexagonal (0), cubic (1), mixed (2), or other (-1)."""
        from ._native.frames import symmetry

        positions, box = self._restricted_arrays()
        return symmetry(positions, box, shell_rmsd)

    def chill(self):
        """CHILL labels for every analysed atom. Does not write a file.

        Calls :func:`pydseams._yoda.getCorrel` then
        :func:`pydseams._yoda.getIceTypeNoPrint` on
        :attr:`neighbor_list`. Mutates ``cloud.pts[].iceType``.

        Returns
        -------
        IceCounts
            Histogram of CHILL labels on this frame.
        """
        yoda.getCorrel(yCloud=self.cloud, nList=self.neighbor_list, isSlice=False)
        yoda.getIceTypeNoPrint(
            yCloud=self.cloud, nList=self.neighbor_list, isSlice=False
        )
        return self._count_ice()

    def classify_chill_plus(self):
        """Alias of :meth:`chill_plus`."""
        return self.chill_plus()

    def classify_chill(self):
        """Alias of :meth:`chill`."""
        return self.chill()

    def cages(self, seeded=True, k=4, candidate_cutoff=None, ring_adjacent=False):
        """Ice score: HC = Ih, DDC = Ic, neither = water.

        Parameters
        ----------
        seeded : bool, optional
            ``True`` (default) is the hysteresis construction: mutual
            four-nearest seeds, union-graph completion
            (:meth:`seeded_affiliation`). ``False`` is cutoff-graph
            affiliation on this frame's six-rings
            (:meth:`cage_affiliation`).
        k : int, optional
            Neighbours kept in the seeded k-nearest graphs. Default
            ``4``.
        ring_adjacent : bool, optional
            Ring completion of the seeded assignment (fill the last vertex
            of a six-ring whose other vertices carry a label). Default
            ``False``.
        candidate_cutoff : float or None, optional
            Candidate-list cutoff for the k-nearest graphs. ``None``
            uses :attr:`cutoff` ``+ 1.5``.

        Returns
        -------
        CageScore
            Per-atom HC/DDC flags. Cached as ``_cages`` for
            :meth:`to_ase`.
        """
        if seeded:
            score = self.seeded_affiliation(
                k=k, candidate_cutoff=candidate_cutoff, ring_adjacent=ring_adjacent
            )
        else:
            aff = self.cage_affiliation()
            n = self.n_atoms
            hc = [False] * n
            ddc = [False] * n
            for ring, is_hc, is_ddc in zip(aff["six_rings"], aff["hc"], aff["ddc"]):
                for atom in ring:
                    if 0 <= atom < n:
                        hc[atom] = hc[atom] or bool(is_hc)
                        ddc[atom] = ddc[atom] or bool(is_ddc)
            score = CageScore(hc, ddc)
        self._cages = score
        return score

    def cages_by_signature(self, signature, max_ring_size=None, *, edge=None):
        """Closed polyhedra matching a ring-size census.

        Parameters
        ----------
        signature : str
            Comma list (``4:6,6:8``) or named table entry
            (``sodalite``, ``alpha``, ``512``, ``51262``, ``hc``,
            ``ddc``). Named ``hc`` and ``ddc`` use the TUM finders.
        max_ring_size : int or None, optional
            Franzblau depth. ``None`` uses the largest face size in
            the signature. An explicit edge window uses the signature depth.
        edge : str, optional
            Search the cutoff graph with a face-edge window in angstroms
            (for example ``"2.65,3.15"``), or pass ``"none"`` to omit the
            window. The default uses this frame's bond graph.

        Returns
        -------
        CageMatches
            Sequence of dictionaries with a signature, faces, vertex
            indices and certificates.
        """
        if edge is None:
            graph = self.bonds_by_index
        elif edge == "none":
            if not self.periodic:
                raise ValueError(
                    "an edge window requires a three-dimensional periodic cell"
                )
            graph = yoda.neighbourListByIndex(self.cloud, self.neighbor_list)
        else:
            if not self.periodic:
                raise ValueError(
                    "an edge window requires a three-dimensional periodic cell"
                )
            graph = yoda.neighbourListByIndex(self.cloud, self.neighbor_list)
            max_ring_size = None
        cages, n_atoms = yoda._signature_cages(
            self.cloud, graph, str(signature), max_ring_size, edge
        )
        return CageMatches(cages, n_atoms)

    def cage_affiliation(self):
        """Order-free per-ring HC/DDC flags on this frame's six-rings.

        Uses :class:`pydseams._yoda.AffiliationUpdater` on the
        cutoff-or-hbond six-rings.

        Returns
        -------
        dict
            ``six_rings`` (list of 6-cycles), ``hc`` and ``ddc``
            (per-ring bools), and ``reclassified`` (updater delta).
        """
        six = [r for r in self.rings if len(r) == 6]
        if self._affiliation_updater is None:
            self._affiliation_updater = yoda.AffiliationUpdater()
        hc, ddc = self._affiliation_updater.update(six, self.bonds_by_index)
        return {
            "six_rings": six,
            "hc": list(hc),
            "ddc": list(ddc),
            "reclassified": self._affiliation_updater.lastReclassified(),
        }

    def seeded_affiliation(self, k=4, candidate_cutoff=None, ring_adjacent=False):
        """Seeded (hysteresis) per-atom cage flags.

        Strict-graph seeds from a mutual k-nearest list, permissive
        completion on the union k-nearest list. Delegates to
        :func:`pydseams._yoda.seededCageAffiliation`.

        Parameters
        ----------
        k : int, optional
            Neighbours kept in each k-nearest graph. Default ``4``.
        candidate_cutoff : float or None, optional
            Candidate-list cutoff. ``None`` uses :attr:`cutoff`
            ``+ 1.5``.
        ring_adjacent : bool, optional
            Fill the last vertex of any union-graph six-ring whose other
            vertices carry a label, repeated to a fixed point. A frame
            with no accepted ring stays empty. Default ``False``.

        Returns
        -------
        CageScore
        """
        cut = self.cutoff + 1.5 if candidate_cutoff is None else candidate_cutoff
        mutual, union_knn = yoda.kNearestNeighbourPair(
            self.cloud, k, cut, self.atom_type
        )
        strict = yoda.neighbourListByIndex(self.cloud, mutual)
        union = yoda.neighbourListByIndex(self.cloud, union_knn)
        six_s = [r for r in yoda.ringNetwork(strict, 6) if len(r) == 6]
        six_u = [r for r in yoda.ringNetwork(union, 6) if len(r) == 6]
        hc, ddc = yoda.seededCageAffiliation(six_s, strict, six_u, union, ring_adjacent)
        return CageScore(hc, ddc, union=union, n_six=len(six_u))

    def fingerprint(self, hops=2, max_ring_size=7, colour_types=False):
        """Label-independent topology keys of the bonded graph.

        Parameters
        ----------
        hops : int, optional
            Bonds from the centre in each local key. Default ``2``.
        max_ring_size : int, optional
            Largest primitive ring counted in the census. Default ``7``.
        colour_types : bool, optional
            Colour vertices by ``c_type`` (atom type or atomic number), so
            species never match across types. Default ``False``.

        Returns
        -------
        pydseams._yoda.FrameFingerprint
            ``key`` names the frame (same for any relabelling of the same
            bonded graph), ``atomKeys`` one class per atom, ``classes`` the
            histogram, ``ringCensus[s]`` the primitive rings of size ``s``.
            ``method`` is ``"nauty"`` when the engine links nauty, else
            ``"wl"``.
        """
        rows = self.bonds_by_index
        colours = (
            [int(p.c_type) for p in self.cloud.pts][: len(rows)] if colour_types else []
        )
        return yoda.topologyFingerprint(rows, int(hops), int(max_ring_size), colours)

    def ion_environment(self, ion_types, k=4, ring_adjacent=True, cutoff=None):
        """Class every ion by its first water shell against the seeded cages.

        Parameters
        ----------
        ion_types : iterable of int
            ``c_type`` codes of the ions (LAMMPS types, or atomic numbers
            for frames built through ASE).
        k : int, optional
            Neighbours kept in the seeded k-nearest graphs. Default
            ``4``.
        ring_adjacent : bool, optional
            Passed to :meth:`seeded_affiliation`. Default ``True``.
        cutoff : float, optional
            First-shell radius in Angstrom. Default ``self.cutoff``.

        Returns
        -------
        pydseams._yoda.IonEnvironment
            ``ion`` (cloud indices), ``shell``, ``iceFraction``, ``state``
            (:class:`pydseams._yoda.IonState`) and the counts ``nIce``,
            ``nFront``, ``nLiquid``.
        """
        score = self.seeded_affiliation(k=k, ring_adjacent=ring_adjacent)
        ice = [bool(h or d) for h, d in zip(score.hc, score.ddc)]
        wanted = {int(t) for t in ion_types}
        ions = [i for i, p in enumerate(self.cloud.pts) if p.c_type in wanted]
        return yoda.ionEnvironment(
            self.cloud,
            ice,
            ions,
            int(self.atom_type),
            float(self.cutoff if cutoff is None else cutoff),
        )

    def hydration_shell_rings(self, ion_types, k=4, ring_adjacent=True, cutoff=None):
        """Rings of the water network through each ion's first shell.

        Parameters
        ----------
        ion_types : iterable of int
            ``c_type`` codes of the ions, as in :meth:`ion_environment`.
        k, ring_adjacent, cutoff
            As in :meth:`ion_environment`.

        Returns
        -------
        tuple
            ``(env, census)``: the :class:`pydseams._yoda.IonEnvironment`
            and a list with one row per ion, ``census[i][s]`` counting the
            primitive rings of size ``s`` (up to six, the rings
            :attr:`rings` keeps) with a vertex in ion ``i``'s shell. An ion
            is not a vertex of the network, so the rings it would have
            closed are gone; the shell census measures how far the network
            survives around it.
        """
        env = self.ion_environment(
            ion_types, k=k, ring_adjacent=ring_adjacent, cutoff=cutoff
        )
        rings = self.rings
        return env, [
            list(yoda.shellRingCensus(rings, list(shell), 6)) for shell in env.members
        ]

    def topology_library(
        self, label, hops=2, max_ring_size=7, colour_types=False, library=None
    ):
        """Add this frame's local keys to a key library under ``label``.

        Returns the :class:`pydseams._yoda.KeyLibrary` (a new one unless
        ``library`` is given). ``yoda.writeLibrary`` turns it into text.
        """
        lib = library if library is not None else yoda.KeyLibrary()
        yoda.addToLibrary(
            lib, self.fingerprint(hops, max_ring_size, colour_types), str(label)
        )
        return lib

    def classify_topology(self, library, hops=2, max_ring_size=7, colour_types=False):
        """Name every analysed atom by one key library, or by several at
        different hop counts.

        Parameters
        ----------
        library : pydseams._yoda.KeyLibrary, str, or a sequence of them
            A library or its text form from ``yoda.writeLibrary``. A
            sequence of libraries built at different ``hops`` names each
            atom by the deepest library that holds its key, so a molecule
            whose wide neighbourhood is disturbed still gets a name from
            its inner shells; ``hops`` is then ignored.
        hops, max_ring_size, colour_types
            As in :meth:`fingerprint`; ``colour_types`` must match the
            colouring the libraries were built with.

        Returns
        -------
        pydseams._yoda.LibraryMatch
            ``labels`` per atom (``""`` when no reference matches),
            ``counts`` per label, ``depth`` per atom (the hops of the
            library that named it, ``0`` when none) and ``matched``.
        """

        def as_lib(obj):
            return yoda.readLibrary(obj) if isinstance(obj, str) else obj

        if isinstance(library, (str, yoda.KeyLibrary)):
            return yoda.matchLibrary(
                self.fingerprint(hops, max_ring_size, colour_types), as_lib(library)
            )
        libs = [as_lib(item) for item in library]
        rows = self.bonds_by_index
        colours = (
            [int(p.c_type) for p in self.cloud.pts][: len(rows)] if colour_types else []
        )
        return yoda.matchLibraries(rows, libs, int(max_ring_size), colours)

    def guest_occupancy(self, cages, guest_types, radius=4.0):
        """Place guests (methane, THF, ions) in enumerated cages.

        Parameters
        ----------
        cages : sequence of sequences of int
            Vertex indices into ``self.cloud.pts`` for each cage.
        guest_types : iterable of int
            ``c_type`` codes of the guests (LAMMPS types, or atomic
            numbers for frames built through ASE).
        radius : float, optional
            A guest belongs to the nearest cage centroid within this
            distance in Angstrom. Default ``4.0``, about the radius of a
            5^12 cage.

        Returns
        -------
        pydseams._yoda.GuestOccupancy
            ``guestsPerCage``, ``cageOfGuest`` (``-1`` when free),
            ``centreDistance`` and the counts ``occupied``, ``multiply``
            and ``free``.
        """
        wanted = {int(t) for t in guest_types}
        guests = [i for i, p in enumerate(self.cloud.pts) if p.c_type in wanted]
        return yoda.guestOccupancy(
            self.cloud, [list(map(int, c)) for c in cages], guests, float(radius)
        )

    def guest_occupancy_both(
        self, signature, guest_types, radius=4.0, max_ring_size=None
    ):
        """Radius and ray-parity occupancy of guests in signature cages.

        The cages are :meth:`cages_by_signature` on the bonded graph. The
        radius assignment is :func:`pydseams._yoda.guestOccupancy` (nearest
        periodic cage centroid within ``radius``); the inside assignment is
        :func:`pydseams._yoda.guestOccupancyInside` (the guest lies inside
        the cage's fan-triangulated faces).

        Parameters
        ----------
        signature : str
            Cage signature, for example ``"512"``.
        guest_types : iterable of int
            ``c_type`` codes of the guests.
        radius : float, optional
            Radius of the centroid assignment in Angstrom. Default ``4.0``.
        max_ring_size : int, optional
            Largest primitive ring searched. Default ``8``.

        Returns
        -------
        DualOccupancy
            ``radius`` and ``inside``, each a
            :class:`pydseams._yoda.GuestOccupancy` on the same cages, in
            the order :func:`pydseams._yoda.findBySignature` returns them.
        """
        depth = 8 if max_ring_size is None else int(max_ring_size)
        rings = yoda.ringNetwork(self.bonds_by_index, depth)
        found = yoda.findBySignature(rings, self.bonds_by_index, str(signature))
        cages = [list(map(int, c["vertices"])) for c in found]
        faces = [list(map(int, c["faces"])) for c in found]
        wanted = {int(t) for t in guest_types}
        guests = [i for i, p in enumerate(self.cloud.pts) if p.c_type in wanted]
        return DualOccupancy(
            radius=yoda.guestOccupancy(self.cloud, cages, guests, float(radius)),
            inside=yoda.guestOccupancyInside(
                self.cloud, [list(map(int, r)) for r in rings], faces, guests
            ),
        )

    def prism_counts(self, max_depth=6, shape_matching=False, *, graph=None):
        """Return (perfect, imperfect) prism counts by basal ring size.

        The default uses the frame's bonded graph. Pass ``graph="mutual"``
        for the mutual four-nearest-neighbour graph used by the CLI.
        Both graphs enumerate primitive rings through max_depth. Shape
        matching enables recognition of deformed prisms. Results stay in memory.
        """
        if graph == "mutual":
            return yoda._mutualPrismCounts(
                self.cloud, self.cutoff, self.atom_type, max_depth, shape_matching
            )
        if graph is not None:
            raise ValueError('graph must be None or "mutual"')
        return yoda._prismCounts(
            self.cloud, self.bonds_by_index, max_depth, shape_matching
        )

    def find_prisms(self, output_dir="output/", max_depth=6, shape_matching=False):
        """Identify prism blocks and write engine output under ``output_dir``.

        Parameters
        ----------
        output_dir : path-like, optional
            Directory passed to :func:`pydseams._yoda.prismAnalysis`.
            Default ``"output/"``.
        max_depth : int, optional
            Largest ring size considered. Default ``6``.
        shape_matching : bool, optional
            Enable TUM shape matching inside the prism search.

        Notes
        -----
        This path writes files. :meth:`chill_plus` and :meth:`cages`
        do not.
        """
        depth = int(max_depth)
        if depth < 3:
            raise ValueError("max_depth must be at least 3")
        indexed = self.bonds_by_index
        rings = self.rings if depth == 6 else yoda.ringNetwork(indexed, depth)
        out = str(output_dir)
        if out and not out.endswith("/"):
            out += "/"
        yoda.prismAnalysis(
            path=out,
            rings=rings,
            nList=indexed,
            yCloud=self.cloud,
            maxDepth=depth,
            atomID=0,
            firstFrame=self.frame,
            currentFrame=self.frame,
            doShapeMatching=shape_matching,
        )

    def monolayer_rings(self, output_dir, sheet_area, max_depth=4):
        """Classify quasi-2D polygon rings and compute their coverage.

        Parameters
        ----------
        output_dir : path-like
            Directory for :func:`pydseams._yoda.polygonRingAnalysis`.
        sheet_area : float
            Sheet area passed to the engine.
        max_depth : int, optional
            Largest ring size. Default ``4``.

        Returns
        -------
        dict
            Ring counts and XY coverage keyed by ring size. The same
            values are written to ``topoMonolayer/coverageAreaXY.dat``.
        """
        return yoda._monolayer_rings(
            self.cloud,
            self.bonds_by_index,
            max_depth,
            sheet_area,
            str(output_dir) + "/",
            self.frame,
        )

    def rdf(self, type_i, type_j, cutoff=12.0, binwidth=0.05):
        """Partial 3D radial distribution function.

        Parameters
        ----------
        type_i : int
            First species type code (``c_type``).
        type_j : int
            Second species type code (``c_type``).
        cutoff : float, optional
            RDF cutoff in Angstroms. Default ``12.0``.
        binwidth : float, optional
            Histogram width. Default ``0.05``.

        Returns
        -------
        r, g : list of float
            Bin centres and ``g_IJ(r)`` from
            :func:`pydseams._yoda.partialRdf`.
        """
        nbin = _histogram_bins(cutoff, binwidth)
        return yoda.partialRdf(
            yCloud=self.cloud,
            typeI=type_i,
            typeJ=type_j,
            rmax=cutoff,
            nbins=nbin,
        )

    def cn(self, type_i, type_j, cutoff, binwidth=0.05):
        """Site-site coordination number integrated to ``cutoff``.

        Uses :func:`pydseams._yoda.partialRdfHist` and
        :func:`pydseams._yoda.coordinationNumber` with
        ``rho_J = nJ / dumpVolume``.
        """
        nbin = _histogram_bins(cutoff, binwidth)
        hist = yoda.partialRdfHist(
            yCloud=self.cloud,
            typeI=type_i,
            typeJ=type_j,
            rmax=cutoff,
            nbins=nbin,
        )
        return yoda.coordinationNumber(h=hist, rMax=cutoff)

    def running_cn(self, type_i, type_j, cutoff=12.0, binwidth=0.05):
        """Running site-site coordination number.

        Parameters
        ----------
        type_i : int
            First species type code (``c_type``).
        type_j : int
            Second species type code (``c_type``).
        cutoff : float, optional
            Histogram cutoff in Angstroms. Default ``12.0``.
        binwidth : float, optional
            Histogram width. Default ``0.05``.

        Returns
        -------
        list of float
            Running CN at each bin outer edge from
            :func:`pydseams._yoda.partialRdfHist` and
            :func:`pydseams._yoda.runningCN` with
            ``rho_J = nJ / dumpVolume``.
        """
        nbin = _histogram_bins(cutoff, binwidth)
        hist = yoda.partialRdfHist(
            yCloud=self.cloud,
            typeI=type_i,
            typeJ=type_j,
            rmax=cutoff,
            nbins=nbin,
        )
        rho_j = (hist.nJ / hist.volume) if hist.volume > 0.0 else 0.0
        return yoda.runningCN(h=hist, rhoJ=rho_j)

    def density(self, bins=None, axis="z", atom_type=0, *, table=None, kind=None):
        """Cartesian number density by particle type or mapped site kind.

        Parameters
        ----------
        bins : int or None, optional
            Number of equal-width slabs. ``None`` uses about 0.1 Angstrom
            spacing along the selected restricted-cell axis.
        axis : {"x", "y", "z", 0, 1, 2}, optional
            Profile axis. Default ``"z"``.
        atom_type : int, optional
            Particle type to count; ``0`` counts every particle. Ignored when
            ``table`` and ``kind`` are supplied.
        table, kind : optional
            A :class:`pydseams._yoda.SiteTable` and matching
            :class:`pydseams._yoda.SiteKind` for a chemistry-resolved profile.

        Returns
        -------
        DensityProfile
        """
        axis_names = ("x", "y", "z")
        if isinstance(axis, str):
            try:
                axis_index = axis_names.index(axis.lower())
            except ValueError as exc:
                raise ValueError('axis must be "x", "y", "z", 0, 1, or 2') from exc
        else:
            axis_index = int(axis)
            if axis_index not in (0, 1, 2):
                raise ValueError('axis must be "x", "y", "z", 0, 1, or 2')

        if (table is None) != (kind is None):
            raise ValueError("table and kind must be supplied together")
        if bins is None:
            cell, _ = _dump_geometry(self.cloud.box, self.cloud.boxLow)
            bins = max(1, round(abs(cell[axis_index][axis_index]) / 0.1))
        bins = int(bins)
        if bins < 1:
            raise ValueError("bins must be positive")

        site_kind = None
        selected_type = int(atom_type)
        if table is None:
            raw = yoda.densityZ(self.cloud, selected_type, bins, axis_index)
        else:
            raw = yoda.densityZ(self.cloud, table, kind, bins, axis_index)
            selected_type = None
            site_kind = getattr(kind, "name", str(kind).rsplit(".", 1)[-1])
        return DensityProfile(
            centres=tuple(raw.z),
            rho=tuple(raw.rho),
            axis=axis_names[axis_index],
            atom_type=selected_type,
            site_kind=site_kind,
        )

    def ion_cloud(self, table):
        """One COM vertex per ion molecule.

        Parameters
        ----------
        table : pydseams._yoda.SiteTable
            Type-to-kind map. Cation molecules restamp to type 1,
            anions to type 2.
        """
        return yoda.ionCloud(src=self.cloud, table=table)

    def pairs(self, table):
        """Mutual nearest cation-anion pairs in an ion COM cloud.

        Pair indices refer to the ion cloud returned by :meth:`ion_cloud`.
        """
        ions = self.ion_cloud(table)
        pairs = tuple(
            (int(cation), int(anion))
            for cation, anion in yoda.mutualNearestUnlike(ions, 1, 2)
        )
        n_cation = sum(1 for point in ions.pts if point.c_type == 1)
        n_anion = sum(1 for point in ions.pts if point.c_type == 2)
        return ContactPairs(
            pairs=pairs,
            count=len(pairs),
            n_cation=n_cation,
            n_anion=n_anion,
        )

    def domain(self, table, kind, cutoff=None):
        """Largest cutoff-connected component of a mapped site subset."""
        if isinstance(kind, str):
            try:
                kind = getattr(yoda.Kind, kind)
            except AttributeError as exc:
                raise ValueError(f"unknown site kind {kind!r}") from exc
        selected = set(yoda.indicesOf(self.cloud, table, kind))
        mask = [index in selected for index in range(self.n_atoms)]
        by_index = yoda.getNewNeighbourListByIndex(
            self.cloud,
            self.cutoff if cutoff is None else float(cutoff),
        )
        by_id = [[self.cloud.pts[index].atomID for index in row] for row in by_index]
        raw = yoda.largestDomain(self.cloud, by_id, mask)
        site_kind = getattr(kind, "name", str(kind).rsplit(".", 1)[-1])
        return DomainStats(
            site_kind=site_kind,
            n=int(raw.subset),
            largest=int(raw.largest),
            percolation=float(raw.percolation),
        )

    def hbonds_from_donors(self, donor_hs, h_cloud=None, dist=2.42, angle=30.0):
        """Hydrogen-bond network from an explicit donor-H index list.

        Parameters
        ----------
        donor_hs : sequence of int
            ``hCloud`` indices. Each H is paired with the heavy atom
            that shares its ``molID``.
        h_cloud : PointCloudDouble, optional
            Hydrogen cloud. Defaults to the ASE hydrogen cloud.
        dist, angle : float, optional
            Acceptor-H distance and acceptor-centered O-O-H angle.
        """
        hydro = h_cloud if h_cloud is not None else self._h_cloud
        if hydro is None:
            raise ValueError(
                "hbonds_from_donors needs a hydrogen cloud. Pass h_cloud "
                "or build the Frame from ASE Atoms that include H."
            )
        donors = [int(item) for item in donor_hs]
        limit = int(hydro.nop)
        if any(item < 0 or item >= limit for item in donors):
            raise IndexError(f"donor H index outside 0..{limit - 1}")
        dist = _positive_distance(dist, "dist")
        angle = float(angle)
        if not math.isfinite(angle):
            raise ValueError("angle cutoff must be finite")
        return yoda.populateHbondsFromDonors(
            yCloud=self.cloud,
            hCloud=hydro,
            nList=self.neighbor_list,
            donorHs=donors,
            distCutoff=dist,
            angleCutoff=angle,
        )

    def rdf_2d(self, output_dir, cutoff=12.0, binwidth=0.05):
        """2D radial distribution function for identical atom types.

        Parameters
        ----------
        output_dir : path-like
            Directory for :func:`pydseams._yoda.rdf2Danalysis_AA`.
        cutoff : float, optional
            RDF cutoff in Angstroms. Default ``12.0``.
        binwidth : float, optional
            Histogram width. Default ``0.05``.

        Returns
        -------
        r, g : list of float
            Bin centres and ``g(r)`` for this frame. The engine also
            appends them to ``topoMonolayer/rdf.dat``.
        """
        return yoda._rdf_2d(self.cloud, str(output_dir) + "/", cutoff, binwidth)

    def steinhardt(self, order_l=6):
        """Local and neighbour-averaged Steinhardt parameters.

        Parameters
        ----------
        order_l : int, optional
            Degree ``l`` (3, 4, or 6). Default ``6``.

        Returns
        -------
        dict
            ``ql`` and ``ql_bar`` lists from
            :func:`pydseams._yoda.steinhardtQl`.
        """
        result = yoda.steinhardtQl(
            yCloud=self.cloud, nList=self.neighbor_list, orderL=order_l
        )
        return {"ql": list(result.ql), "ql_bar": list(result.qlBar)}

    def _order_geometry(self):
        if not self.periodic:
            raise ValueError("liquid order requires a three-dimensional periodic cell")
        return self._restricted_arrays()

    def tetrahedral_q(self, cutoff=3.5):
        """Per-site angular order of the four closest selected particles.

        Returns NaN for sites with fewer than four neighbours inside the
        cutoff (angstroms) or a coincident neighbour. Pass None to use the
        four closest sites at any distance. The engine uses SEAMS_PRODUCT
        for the six cosines and SEAMS_SUM for the squared angular terms.
        """
        from .liquid_order import tetrahedral_q

        return tetrahedral_q(self, cutoff)

    def voronoi(self, *, seed_radius=None):
        """Compute cell volumes and image-resolved faces of selected sites.

        Parameters
        ----------
        seed_radius : float, optional
            Initial search radius in angstroms. The default uses site density.

        Returns
        -------
        pydseams.VoronoiCells
            Cells in frame order. The frame must be periodic in three dimensions.
        """
        from ._native import voronoi

        positions, box = self._restricted_arrays()
        return voronoi(positions, box, seed_radius=seed_radius)

    def _restricted_arrays(self):
        if not self.periodic:
            raise ValueError("this analysis requires a three-dimensional periodic cell")
        return yoda._frame_arrays(self.cloud)

    def local_structure_index(self, cutoff=3.7):
        """Per-site variance of successive neighbour-distance gaps, in Å².

        The last gap reaches the closest site outside the shell. Sites with
        no interior or no exterior neighbour return NaN. Compute on water
        oxygens for the Shiratani–Sasai LSI. A site exactly at the cutoff
        is the first exterior neighbour.
        """
        from .liquid_order import local_structure_index

        return local_structure_index(self, cutoff)

    def steinhardt_voronoi(self, order_l=6, cutoff=None):
        """Voronoi facet-area weighted Steinhardt parameters.

        Parameters
        ----------
        order_l : int, optional
            Degree ``l``. Default ``6``.
        cutoff : float or None, optional
            Candidate cutoff for the Voronoi pass. ``None`` uses
            :attr:`cutoff`.

        Returns
        -------
        dict
            ``ql`` and ``ql_bar`` lists from
            :func:`pydseams._yoda.steinhardtQlVoronoi`.
        """
        result = yoda.steinhardtQlVoronoi(
            yCloud=self.cloud,
            candidateCutoff=cutoff if cutoff is not None else self.cutoff,
            orderL=order_l,
        )
        return {"ql": list(result.ql), "ql_bar": list(result.qlBar)}

    def classify_templates(self, k_neigh=12):
        """IRA/Horn overlay onto FCC, HCP, BCC, and SC neighbour shells.

        Parameters
        ----------
        k_neigh : int, optional
            Neighbours in each template shell. Default ``12``.

        Returns
        -------
        list of dict
            Each hit has ``name``, ``rmsd``, and ``kind``.
        """
        hits = yoda.classifyTemplates(self.cloud, self.neighbor_list, k_neigh)
        rows = []
        for h in hits:
            name = h.name
            kind = name or getattr(h.kind, "name", str(h.kind))
            rows.append({"name": name, "rmsd": h.rmsd, "kind": kind})
        return rows

    def soap(self, iatom=None, n_max=3, l_max=6, rcut=None, route=None):
        """SOAP power spectrum of one particle, or of every particle.

        Parameters
        ----------
        iatom : int or None, optional
            Particle index. ``None`` (default) computes every particle
            via :func:`pydseams._yoda.soapSpectrumAll`.
        n_max : int, optional
            Radial basis size. Default ``3``.
        l_max : int, optional
            Angular momentum cutoff. Default ``6``.
        rcut : float or None, optional
            SOAP cutoff. ``None`` uses :attr:`cutoff`.
        route : {None, "component", "angle"}, optional
            How the harmonics of a neighbour are taken. ``"component"`` uses
            the components of each bond and is the faster route. ``"angle"``
            uses its two angles and sums over the spherical harmonics of the
            library. The two agree to rounding.
            ``None`` (default) follows the environment
            variable ``SEAMS_SOAP``, which names one of the two and is
            ``component`` when unset.

        Returns
        -------
        list of float or list of list of float
            One spectrum, or one spectrum per particle.

        Raises
        ------
        ValueError
            If ``route`` is not one of the three values.
        """
        routes = {
            None: yoda.SoapRoute.process,
            "component": yoda.SoapRoute.component,
            "angle": yoda.SoapRoute.angle,
        }
        if route not in routes:
            raise ValueError(
                f"route must be None, 'component' or 'angle', not {route!r}"
            )
        r = _positive_distance(self.cutoff if rcut is None else rcut, "rcut")
        n_max = int(n_max)
        l_max = int(l_max)
        if n_max < 1 or l_max < 0:
            raise ValueError("n_max must be >= 1 and l_max must be >= 0")
        if iatom is None:
            return [
                list(spec)
                for spec in yoda.soapSpectrumAll(
                    self.cloud, self.neighbor_list, n_max, l_max, r, routes[route]
                )
            ]
        iatom = int(iatom)
        if iatom < 0 or iatom >= self.n_atoms:
            raise IndexError(f"iatom {iatom} outside 0..{self.n_atoms - 1}")
        return list(
            yoda.soapSpectrum(
                self.cloud, iatom, self.neighbor_list, n_max, l_max, r, routes[route]
            )
        )

    def voronoi_features(self, cutoff=None):
        """Per-atom ``[q4, q6, q8]`` from one Voronoi-weighted pass.

        Parameters
        ----------
        cutoff : float or None, optional
            Candidate cutoff. ``None`` uses :attr:`cutoff`.

        Returns
        -------
        list of list of float
            One ``[q4, q6, q8]`` row per particle from
            :func:`pydseams._yoda.voronoiFeatures`.
        """
        cut = self.cutoff if cutoff is None else cutoff
        return [list(row) for row in yoda.voronoiFeatures(self.cloud, cut)]

    def fit_classifier(self, X, y, labels=None):
        """Fit a :class:`pydseams._yoda.LinearClassifier` on feature rows.

        Parameters
        ----------
        X : sequence of sequence of float
            Feature matrix.
        y : sequence of int
            Integer class labels.
        labels : sequence of str, optional
            Human-readable class names stored on the classifier.

        Returns
        -------
        pydseams._yoda.LinearClassifier
            Fitted classifier, also stored on the frame.
        """
        clf = yoda.LinearClassifier()
        if labels is not None:
            clf.labels = list(labels)
        clf.fit(X, y)
        self._classifier = clf
        return clf

    def predict_class(self, x):
        """Predict a class for one feature row.

        Parameters
        ----------
        x : sequence of float
            Feature vector matching the last :meth:`fit_classifier`
            fit.

        Returns
        -------
        int
            Predicted class index.

        Raises
        ------
        RuntimeError
            If :meth:`fit_classifier` has not been called.
        """
        if self._classifier is None:
            raise RuntimeError("fit_classifier must be called first")
        return self._classifier.predict(x)


def read(filename, **kwargs):
    """Load a trajectory. Format follows the suffix.

    Thin wrapper around :func:`pydseams.io.read`.

    Parameters
    ----------
    filename : path-like
        Trajectory or structure file.
    **kwargs
        Forwarded to :func:`pydseams.io.read` (``frame``, ``cutoff``,
        ``bonded``, ``atom_type``, ``region``, ...).

    Returns
    -------
    Frame
    """
    from .io import read as _read

    return _read(filename, **kwargs)

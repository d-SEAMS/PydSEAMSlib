"""Suffix dispatch onto the compiled I/O readers.

The compiled module stays thin. This helper picks LAMMPS, XYZ,
chemfiles, or readcon from the path suffix and returns a
:class:`~pydseams.frame.Frame`.
"""

from __future__ import annotations

import math
import operator
import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ._native import _core
from .frame import Frame

_CHEMFILES = {".pdb", ".gro", ".dcd", ".xtc", ".trr"}
_LAMMPS = {".lammpstrj", ".dump", ".lammps"}
_NAMED_KEYS = {
    "atom_name",
    "topology",
    "residue_name",
    "hydrogen_names",
    "cutoff",
    "bonded",
}


def _is_bool(value):
    return (
        isinstance(value, bool)
        or getattr(getattr(value, "dtype", None), "kind", "") == "b"
    )


def _frame_window(start, stop, stride):
    """Check a window of frames and return its bounds as integers."""
    bounds = "start and stop must be nonnegative and stride must be positive"
    if _is_bool(start) or _is_bool(stride) or _is_bool(stop):
        raise ValueError(bounds)
    try:
        start, stride = operator.index(start), operator.index(stride)
        stop = None if stop is None else operator.index(stop)
    except TypeError as exc:
        raise ValueError(bounds) from exc
    if start < 0 or stride < 1 or (stop is not None and stop < 0):
        raise ValueError(bounds)
    return start, stop, stride


def _site_index(raw, ordinal, n_sites):
    if _is_bool(raw):
        raise ValueError(f"residue {ordinal} has a non-integer atom index")
    try:
        index = operator.index(raw)
    except TypeError as exc:
        raise ValueError(f"residue {ordinal} has a non-integer atom index") from exc
    if not 0 <= index < n_sites:
        raise ValueError(f"residue {ordinal} atom index {index} is outside the frame")
    return index


def _site_labels(site):
    found = []
    for attr in ("symbol", "name", "atom_name"):
        value = getattr(site, attr, None)
        if isinstance(value, str):
            for item in (value, value.strip()):
                if item and item not in found:
                    found.append(item)
    return found


def _cell_vectors_are_rows(version):
    """Whether this readcon release gives the cell vectors of a trajectory as rows.

    From 0.27.3 on, ``lattice_vectors`` holds the vectors a, b and c one per
    row. Every release before it copies the matrix of Chemfiles, which holds
    them as columns.
    """
    release = re.match(r"(\d+)\.(\d+)\.(\d+)", version)
    if release is None:
        raise RuntimeError(f"cannot read the readcon version {version!r}")
    return tuple(int(part) for part in release.groups()) >= (0, 27, 3)


def iter_trajectory(
    path,
    *,
    atom_name,
    topology=None,
    residue_name=None,
    hydrogen_names=(),
    start=0,
    stop=None,
    stride=1,
    cutoff=None,
    bonded="auto",
):
    """Read periodic frames selected by atom and residue names.

    Parameters
    ----------
    path : str or path-like
        Trajectory to read through Chemfiles. Install the ``readcon`` extra
        to use the ReadCon adapter.
    atom_name : str
        Name of the centre atom. Each selected residue must contain one
        matching centre.
    topology : str or path-like, optional
        Labelled topology with the same atom count and order as the
        trajectory. Provide it for coordinate-only formats such as XTC
        and TRR.
    residue_name : str, optional
        Name of the residue to select. By default, consider all residues.
    hydrogen_names : str or sequence of str, optional
        Hydrogen sites in each selected residue. Include these sites for
        the hydrogen-bond graph.
    start, stop, stride : int, optional
        Zero-based start, exclusive stop and positive step in frames.
        By default, read every frame.
    cutoff : float, optional
        Neighbour cutoff in angstroms. By default, use the configured cutoff.
    bonded : {"auto", "hbond", "cutoff"}, optional
        Neighbour graph. By default, select the hydrogen-bond graph when
        hydrogen coordinates are available.

    Yields
    ------
    Frame
        Selected centres and their hydrogens in angstroms. Each frame
        retains the periodic cell and the one-based trajectory frame number.
    """
    try:
        import readcon
        from ase.cell import Cell
        from ase.geometry import wrap_positions
    except ImportError as exc:
        raise RuntimeError(
            "named-site trajectories need ase and the readcon extra"
        ) from exc

    from .aseio import _dump_box

    start, stop, stride = _frame_window(start, stop, stride)
    if isinstance(hydrogen_names, str):
        hydrogen_names = (hydrogen_names,)
    else:
        try:
            hydrogen_names = tuple(hydrogen_names)
        except TypeError as exc:
            raise ValueError("hydrogen_names must be strings") from exc
    if any(not isinstance(item, str) or not item for item in hydrogen_names):
        raise ValueError("hydrogen_names must be non-empty strings")
    hydrogens = set(hydrogen_names)
    if cutoff is not None:
        if _is_bool(cutoff):
            raise ValueError("cutoff must be a positive finite distance")
        try:
            cutoff = float(cutoff)
        except (TypeError, ValueError) as exc:
            raise ValueError("cutoff must be a positive finite distance") from exc
        if not math.isfinite(cutoff) or cutoff <= 0.0:
            raise ValueError("cutoff must be a positive finite distance")
    if bonded not in {"auto", "hbond", "cutoff"}:
        raise ValueError('bonded must be "auto", "hbond", or "cutoff"')
    if atom_name in hydrogens:
        raise ValueError("centre and hydrogen names must be distinct")
    vectors_are_rows = _cell_vectors_are_rows(readcon.__version__)
    filename = os.fsdecode(os.fspath(path))
    total = readcon.read_chemfiles_nsteps(filename)
    limit = total if stop is None else min(stop, total)
    source = None if topology is None else os.fsdecode(os.fspath(topology))
    for first in range(start, limit, stride * 32):
        stop_index = min(first + stride * 32, limit)
        expected = range(first, stop_index, stride)
        batch = list(
            readcon.read_chemfiles(
                filename,
                topology=source,
                skip=first,
                step=stride,
                stop=stop_index,
            )
        )
        if len(batch) != len(expected):
            raise RuntimeError(
                f"reader returned {len(batch)} frames for [{first}:{stop_index}:{stride}]; expected {len(expected)}"
            )
        for index, raw in zip(expected, batch):
            residues = raw.metadata.get("chemfiles_residues", [])
            sites = raw.atoms
            centres, donors, centre_ids, donor_ids = [], [], [], []
            for ordinal, residue in enumerate(residues, 1):
                if residue_name is not None and residue["name"] != residue_name:
                    continue
                members = residue["atoms"]
                found = []
                selected = []
                for raw_index in members:
                    site = _site_index(raw_index, ordinal, len(sites))
                    labels = _site_labels(sites[site])
                    if atom_name in labels:
                        found.append(site)
                    elif any(name in labels for name in hydrogens):
                        selected.append(site)
                if not found:
                    if residue_name is None:
                        continue
                    raise ValueError(
                        "selected atom name must identify one centre per residue"
                    )
                if len(found) != 1:
                    raise ValueError(
                        "selected atom name must identify one centre per residue"
                    )
                centres.append(found[0])
                centre_ids.append(ordinal)
                missing = hydrogens.difference(
                    label for site in selected for label in _site_labels(sites[site])
                )
                if missing:
                    names = ", ".join(sorted(missing))
                    raise ValueError(
                        f"residue {ordinal} lacks requested hydrogen sites: {names}"
                    )
                if len(hydrogens) > 1:
                    counts = dict.fromkeys(hydrogens, 0)
                    for site in selected:
                        hits = [
                            name
                            for name in hydrogens
                            if name in _site_labels(sites[site])
                        ]
                        if len(hits) != 1:
                            raise ValueError(
                                f"residue {ordinal} hydrogen labels are ambiguous"
                            )
                        counts[hits[0]] += 1
                    if any(value != 1 for value in counts.values()):
                        raise ValueError(
                            f"residue {ordinal} must contain exactly one of each hydrogen site"
                        )
                donors.extend(selected)
                donor_ids.extend([ordinal] * len(selected))
            if not centres or (hydrogens and not donors):
                raise ValueError(
                    "no matching sites; check the atom names and the labelled topology"
                )
            pbc = raw.metadata.get("pbc", (False, False, False))
            try:
                flags = tuple(bool(flag) for flag in pbc)
            except TypeError as exc:
                raise ValueError("pbc must be three booleans") from exc
            if len(flags) != 3 or not all(flags):
                raise ValueError(
                    "trajectory analysis needs a three-dimensional periodic cell"
                )
            raw_lat = np.asarray(raw.metadata["lattice_vectors"], dtype=float)
            if getattr(raw_lat, "shape", None) != (3, 3) or not np.all(
                np.isfinite(raw_lat)
            ):
                raise ValueError("lattice_vectors must be a finite 3x3 matrix")
            lattice = Cell(raw_lat if vectors_are_rows else raw_lat.T)
            restricted, rotation = lattice.standard_form("lower")
            restricted = np.array(restricted, dtype=float, copy=True)
            rotation = np.asarray(rotation, dtype=float)
            if restricted.shape != (3, 3) or rotation.shape != (3, 3):
                raise ValueError(
                    "periodic cell must be a finite right-handed 3x3 lattice"
                )
            if not np.all(np.isfinite(restricted)) or not np.all(np.isfinite(rotation)):
                raise ValueError(
                    "periodic cell must be a finite right-handed 3x3 lattice"
                )
            signs = np.where(np.diag(restricted) < 0.0, -1.0, 1.0)
            if np.any(signs < 0.0):
                restricted = restricted * signs
                rotation = rotation * signs[:, None]
            if np.any(np.diag(restricted) <= 0.0) or not np.all(
                np.isfinite(restricted)
            ):
                raise ValueError(
                    "periodic cell must be right-handed and non-degenerate"
                )
            xyz = wrap_positions(raw.coords_array(), lattice) @ rotation.T
            box, low = _dump_box(restricted, (0.0, 0.0, 0.0))
            frame = Frame.from_arrays(
                xyz[centres],
                box,
                box_low=low,
                mol_ids=centre_ids,
                hydrogen_positions=xyz[donors] if donors else None,
                hydrogen_mol_ids=donor_ids if donors else None,
                cutoff=cutoff,
                bonded=bonded,
            )
            frame.frame = index + 1
            frame.cloud.currentFrame = frame.frame
            frame._cell_rotation = rotation
            yield frame


@dataclass(frozen=True)
class TrajectoryArrays:
    """Frames of a trajectory with the same atom in the same row.

    Attributes
    ----------
    positions : numpy.ndarray
        Coordinates in angstroms, shape ``(n_frames, n_atoms, 3)``.
    cells : numpy.ndarray
        Nine LAMMPS cell numbers of each frame, shape ``(n_frames, 9)``: the
        origin, the edge lengths, and the tilt factors xy, xz and yz.
    atom_ids, mol_ids, types : numpy.ndarray
        ID, molecule ID and type of the atom in each row, in ascending order
        of the atom IDs.
    """

    positions: np.ndarray
    cells: np.ndarray
    atom_ids: np.ndarray
    mol_ids: np.ndarray
    types: np.ndarray


def read_trajectory(path, *, atom_type=None, start=0, stop=None, stride=1):
    """Read frames into arrays that hold the same atom in the same row.

    A dump may list its atoms in another order in each frame. Here the rows
    follow the atom IDs, as `unwrap_positions`, `mean_squared_displacement`
    and the other functions of trajectories need them.

    Parameters
    ----------
    path : str or path-like
        LAMMPS dump, or another trajectory that this build can read.
    atom_type : int, optional
        LAMMPS type of the atoms to read. By default, read every atom.
    start, stop, stride : int, optional
        Zero-based start, exclusive stop and positive step in frames.
        By default, read every frame.

    Returns
    -------
    TrajectoryArrays
        Positions and cells of the frames, and the identity of each row.

    Raises
    ------
    ValueError
        If a frame holds an atom ID twice, or if a later frame has other atom
        IDs than the first or gives an atom another molecule ID or type.

    Notes
    -----
    In a dump without an ``id`` column, the IDs count the lines of a frame, so
    the lines have to keep their order. Without a ``mol`` column, the molecule
    ID of an atom is its atom ID.
    """
    start, stop, stride = _frame_window(start, stop, stride)
    kept = -1
    if atom_type is not None:
        try:
            kept = operator.index(atom_type)
        except TypeError as exc:
            raise ValueError("atom_type must be a positive LAMMPS type") from exc
        if _is_bool(atom_type) or kept < 1:
            raise ValueError("atom_type must be a positive LAMMPS type")
    filename = os.fsencode(path)
    total = _core._path_nframes(filename)
    window = range(start, total if stop is None else min(stop, total), stride)
    if not window:
        raise ValueError(f"the window holds none of the {total} frames")
    frame = _core.Frame()
    cells = np.empty((len(window), 9))
    positions = atom_ids = mol_ids = types = None
    for row, index in enumerate(window):
        count = frame._read(filename, index + 1, kept)
        xyz = np.empty((count, 3))
        ids, molecules, kinds = np.empty((3, count), dtype=np.intc)
        frame._copy_geometry(xyz, cells[row])
        frame._copy_identity(ids, molecules, kinds)
        order = np.argsort(ids, kind="stable")
        ids, molecules, kinds = ids[order], molecules[order], kinds[order]
        repeated = ids[1:][ids[1:] == ids[:-1]]
        if len(repeated):
            raise ValueError(f"frame {index + 1} holds atom ID {repeated[0]} twice")
        if positions is None:
            positions = np.empty((len(window), count, 3))
            atom_ids, mol_ids, types = ids, molecules, kinds
        elif not np.array_equal(ids, atom_ids):
            raise ValueError(
                f"frame {index + 1} has other atom IDs than frame {start + 1}"
            )
        for name, now, first in (
            ("molecule ID", molecules, mol_ids),
            ("type", kinds, types),
        ):
            changed = np.flatnonzero(now != first)
            if len(changed):
                atom = changed[0]
                raise ValueError(
                    f"atom {ids[atom]} has {name} {now[atom]} in frame {index + 1} "
                    f"and {first[atom]} in frame {start + 1}"
                )
        positions[row] = xyz[order]
    return TrajectoryArrays(positions, cells, atom_ids, mol_ids, types)


def read(path, frame=1, **kwargs):
    """Load one configuration. Format follows the file suffix.

    Parameters
    ----------
    path : path-like
        Trajectory or structure file.
    frame : int, optional
        1-indexed frame for multi-frame formats (LAMMPS, chemfiles,
        ``.con``). Ignored for XYZ. Default ``1``.
    **kwargs
        Forwarded to the matching :class:`~pydseams.frame.Frame`
        constructor (``cutoff``, ``bonded``, ``atom_type``,
        ``region``, ``all_atoms``, ...). ``all_atoms=True`` retains every
        LAMMPS type for mixed-site analyses such as ionic pairs and domains.

    Returns
    -------
    Frame
        Analysable configuration.

    Notes
    -----
    Suffix dispatch:

    * ``.xyz`` -- :meth:`Frame.from_xyz`
    * ``.con`` -- :meth:`Frame.from_con`
    * ``.pdb``, ``.gro``, ``.dcd``, ``.xtc``, ``.trr`` --
      :meth:`Frame.from_chemfiles`
    * otherwise -- :meth:`Frame.from_file` (LAMMPS dump)

    ``.lammpstrj``, ``.dump``, and ``.lammps`` take the LAMMPS path.
    Builds without chemfiles or readcon raise ``RuntimeError`` when
    those suffixes are used.
    """
    if _is_bool(frame):
        raise ValueError("frame is one-indexed")
    try:
        frame = operator.index(frame)
    except TypeError as exc:
        raise ValueError("frame is one-indexed") from exc
    if frame < 1:
        raise ValueError("frame is one-indexed")
    if "atom_name" in kwargs:
        extra = sorted(set(kwargs) - _NAMED_KEYS)
        if extra:
            raise TypeError("named-site read does not accept: " + ", ".join(extra))
        result = next(
            iter_trajectory(path, start=frame - 1, stop=frame, **kwargs), None
        )
        if result is None:
            raise IndexError("frame index outside trajectory")
        return result
    suffix = Path(path).suffix.lower()
    if suffix == ".xyz":
        return Frame.from_xyz(path, **kwargs)
    if suffix == ".con":
        return Frame.from_con(path, frame=frame, **kwargs)
    if suffix in _CHEMFILES:
        return Frame.from_chemfiles(path, frame=frame, **kwargs)
    return Frame.from_file(path, frame=frame, **kwargs)


def has_chemfiles():
    """True when this build links the compiled Chemfiles reader."""
    return bool(available_readers()["chemfiles"])


def has_readcon():
    """True when this build can read an eOn ``.con`` file through readcon-core."""
    return bool(available_readers()["readcon"])


def available_readers():
    """Report which compiled I/O readers this build linked.

    Returns
    -------
    dict of str to bool
        ``lammps`` is always ``True``. ``xyz``, ``chemfiles``, and
        ``readcon`` are ``True`` when the matching :mod:`pydseams._yoda`
        symbol exists (``readXYZ``, ``readChemfiles``, ``readCon``).
    """
    from . import _yoda as yoda

    return {
        "lammps": True,
        "xyz": hasattr(yoda, "readXYZ"),
        "chemfiles": hasattr(yoda, "readChemfiles"),
        "readcon": hasattr(yoda, "readCon"),
    }

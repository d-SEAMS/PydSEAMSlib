# Copyright (c) d-SEAMS developers
"""Frame handle over libseams_lang.

The classifiers, rings, cages, Steinhardt parameters, prisms, monolayer
rings, and the in-plane RDF are the C API. This module only owns the
frame pointer and the buffers those calls fill.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from .frames import _frame

_NAMES = (
    "cubic",
    "hexagonal",
    "water",
    "interfacial",
    "clathrate",
    "interClathrate",
    "unclassified",
    "reCubic",
    "reHex",
)


class IceCounts(dict):
    """CHILL+ histogram. Missing names read as 0."""

    def __missing__(self, key):
        return 0

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return self[name]

    def __repr__(self):
        parts = [f"{key}={value}" for key, value in sorted(self.items()) if value]
        return "IceCounts(" + ", ".join(parts) + ")"


class CageScore:
    """Per-atom hexagonal-cage and double-diamond flags.

    ``n_ih`` counts atoms in a hexagonal cage, ``n_ic`` atoms in a
    double-diamond cage, and ``n_water`` atoms in neither. An atom in
    both contributes to ``n_ih`` and ``n_ic``.
    """

    def __init__(self, hc, ddc):
        self.hc = [bool(flag) for flag in hc]
        self.ddc = [bool(flag) for flag in ddc]

    @property
    def n_ih(self):
        return sum(1 for flag in self.hc if flag)

    @property
    def n_ic(self):
        return sum(1 for flag in self.ddc if flag)

    @property
    def n_water(self):
        return sum(1 for hc, ddc in zip(self.hc, self.ddc) if not hc and not ddc)

    @property
    def n_both(self):
        return sum(1 for hc, ddc in zip(self.hc, self.ddc) if hc and ddc)

    def __repr__(self):
        return f"CageScore(n_ih={self.n_ih}, n_ic={self.n_ic}, n_water={self.n_water})"


class Frame:
    """One configuration. Classification calls libseams_lang."""

    def __init__(self, native, symbols=None, cutoff=3.5):
        self._native = native
        self._symbols = list(symbols) if symbols is not None else None
        self.cutoff = float(cutoff)
        self._labels = None
        self._cages = None
        # pydseamslib 2.11.1 uses the hydrogen-bond list for rings when
        # the dump is type-2 oxygen. Other frames stay on the cutoff list.
        self._bonded = "cutoff"

    def close(self):
        self._native.close()

    @property
    def n_atoms(self):
        return self._native.count()

    @property
    def positions(self):
        """Coordinates, shape ``(n, 3)``."""
        output = np.zeros((self.n_atoms, 3), dtype=np.float64)
        self._native.copy_positions(output)
        return output

    @property
    def box(self):
        raw = np.asarray(self._native.box(), dtype=np.float64)
        if np.any(raw[6:] != 0.0):
            return raw
        return raw[3:6].copy()

    def chill_plus(self, graph="cutoff"):
        """Published CHILL+ histogram. Index names match the C label order."""
        labels, counts = self._native.chill_plus(self.cutoff, graph)
        self._labels = [
            _NAMES[int(label)] if 0 <= int(label) < len(_NAMES) else "unclassified"
            for label in labels
        ]
        named = IceCounts({name: int(counts[i]) for i, name in enumerate(_NAMES)})
        return named

    def voronoi(self, *, seed_radius=None):
        """Return periodic cell volumes and the geometry of their faces."""
        from . import voronoi

        return voronoi(self.positions, self._native.box(), seed_radius=seed_radius)

    def cages(self, seeded=True, k=4, ring_adjacent=False):
        """Hexagonal and double-diamond membership from seams_frame_cages."""
        graph = "seeded" if seeded else "cutoff"
        per, _ = self._native.cages(self.cutoff, graph, k, ring_adjacent)
        hc = [int(code_) in (1, 3) for code_ in per]
        ddc = [int(code_) in (2, 3) for code_ in per]
        self._cages = CageScore(hc, ddc)
        return self._cages

    def cages_by_signature(self, signature, max_ring_size=None, edge=None):
        """Closed cages of one ring census.

        Each dict has ``signature`` and ``vertices`` (atom indices of
        that cage). ``n_atoms`` on the list is the number of distinct
        vertices across the cages.

        ``edge`` is the face-edge window. ``None`` keeps ``2.65,3.15``
        in the coordinate units of the file. ``"none"`` leaves the cage
        bound to the face census, the same string as ``--cage-edge``.
        """
        del max_ring_size  # the C search picks the depth from the signature
        spec = str(signature)
        _, found_n, vertices = self._native.signature(
            self.cutoff, "cutoff", spec, "" if edge is None else str(edge), True
        )
        found = [{"signature": spec, "vertices": cage} for cage in vertices]

        class _Found(list):
            n_atoms = found_n

        out = _Found(found)
        out.n_atoms = found_n
        return out

    def steinhardt(self, order_l=6):
        """Local q_l and the Lechner-Dellago average from seams_frame_steinhardt."""
        ql, qlbar = self._native.steinhardt(self.cutoff, int(order_l))
        return {"ql": ql, "ql_bar": qlbar}

    def ring_census(self, max_size=8, graph=None):
        """Primitive rings by size. ``counts[i]`` from seams_frame_rings.

        ``graph`` is ``"hbond"`` or ``"cutoff"``. The default is the
        frame's bonded list: hydrogen bonds for a type-2 oxygen dump,
        and the cutoff list otherwise.
        """
        which = self._bonded if graph is None else graph
        depth = int(max_size)
        counts = self._native.rings(self.cutoff, str(which), depth)
        return {
            size: int(counts[size]) for size in range(3, depth + 1) if int(counts[size])
        }

    def rdf_2d(self, output_dir, cutoff=12.0, binwidth=0.05):
        """In-plane g(r) from seams_frame_rdf2d.

        A frame with no atoms returns the bin centres and a zero ``g(r)``
        of that length. The engine reads the first point of an empty
        cloud, so this method does not call it.
        """
        return self._native.rdf_2d(cutoff, binwidth, os.fsencode(output_dir))

    def monolayer_rings(self, output_dir, sheet_area, max_depth=4):
        """Quasi-2D ring counts from seams_frame_monolayer.

        Coverage is the number the C writer stores in
        ``topoMonolayer/coverageAreaXY.dat``.
        """
        depth = int(max_depth)
        counts = self._native.monolayer(
            self.cutoff, depth, float(sheet_area), os.fsencode(output_dir)
        )
        report = Path(output_dir) / "topoMonolayer" / "coverageAreaXY.dat"
        if not report.is_file():
            return {
                size: {"count": int(counts[size]), "coverage_xy": 0.0}
                for size in range(3, depth + 1)
            }
        text = report.read_text(encoding="utf-8").splitlines()
        if not text or not text[-1].split():
            return {
                size: {"count": int(counts[size]), "coverage_xy": 0.0}
                for size in range(3, depth + 1)
            }
        fields = text[-1].split()[1:]
        found = {}
        for size, number, area in zip(fields[::3], fields[1::3], fields[2::3]):
            found[int(size)] = {"count": int(number), "coverage_xy": float(area)}
        return found

    def find_prisms(self, output_dir="output/", max_depth=6, shape_matching=False):
        """Prism census from seams_frame_prisms. The return is the C rows.

        A frame with no atoms returns one zero row for each ring size from
        3 through ``max_depth``. The engine reads the first point while
        removing axial drift, so this method does not call it.
        """
        if shape_matching:
            raise NotImplementedError(
                "shape_matching is not implemented; the census would ignore it"
            )
        rows = self._native.prisms(self.cutoff, int(max_depth), os.fsencode(output_dir))
        return [
            {"size": size, "perfect": perfect, "imperfect": imperfect}
            for size, perfect, imperfect in rows
        ]

    def to_ase(self):
        """ASE Atoms for this frame, with ice labels and cage flags when set."""
        import ase
        from ase import Atoms

        del ase
        n = self.n_atoms
        symbols = self._symbols if self._symbols is not None else ["O"] * n
        cell = np.asarray(self.box, dtype=float).reshape(-1)
        if cell.size == 9:
            lx, ly, lz, xy, xz, yz = cell[3:9]
            matrix = [[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]]
        else:
            matrix = cell
        atoms = Atoms(symbols=symbols, positions=self.positions, cell=matrix, pbc=True)
        if self._labels is not None:
            atoms.arrays["ice_type"] = np.array(self._labels, dtype=object)
        if self._cages is not None:
            atoms.arrays["hc"] = np.array(self._cages.hc)
            atoms.arrays["ddc"] = np.array(self._cages.ddc)
        atoms.info["dseams_n_atoms"] = n
        return atoms

    def to_solvis(self, expand_box=True):
        """solvis System around :meth:`to_ase`. solvis-tools must be installed."""
        try:
            from solvis.system import System
        except ImportError as exc:
            raise ImportError("solvis interop needs solvis-tools") from exc
        return System(self.to_ase(), expand_box=expand_box)


def read(filename, frame=1, atom_type=None, all_atoms=False, **kwargs):
    """Read one frame with seams_frame_read.

    ``atom_type`` keeps that LAMMPS species. ``all_atoms`` keeps every
    atom. Otherwise the library guesses oxygen, which is what the
    tutorials do when they omit the type.
    """
    del kwargs
    if all_atoms:
        filt = -1
    elif atom_type is None:
        filt = 0
    else:
        filt = int(atom_type)
    from . import _lang

    out = Frame(_lang.Frame.read(os.fsencode(filename), int(frame), filt))
    # 2.11.1 sets bonded="hbond" when the analysed species is LAMMPS type 2.
    if filt == 2:
        out._bonded = "hbond"
    return out


def _select_mask(atoms, select):
    if select is None:
        return np.ones(len(atoms), dtype=bool)
    symbols = np.array(atoms.get_chemical_symbols())
    if isinstance(select, str):
        return symbols == select
    if isinstance(select, (list, tuple, set, frozenset)):
        wanted = {item if isinstance(item, str) else int(item) for item in select}
        return np.array(
            [
                sym in wanted or int(z) in wanted
                for sym, z in zip(symbols, atoms.numbers)
            ]
        )
    return np.array([int(z) == int(select) for z in atoms.numbers])


def from_ase(atoms, select="O", cutoff=None, bonded="auto"):
    """Frame for one ASE species. The coordinates go through seams_frame_from_arrays."""
    if bonded not in ("auto", "cutoff", "hbond"):
        raise ValueError("bonded is auto, hbond, or cutoff")
    if bonded == "hbond":
        raise ValueError(
            "bonded='hbond' needs hydrogen coordinates this frame does not store"
        )
    if not hasattr(atoms, "get_positions"):
        raise TypeError("from_ase expects an ASE Atoms object")
    keep = _select_mask(atoms, select)
    if not np.any(keep):
        raise ValueError(f"no atoms matched select={select!r}")
    from pydseams import _native as dseams

    pbc = np.asarray(getattr(atoms, "pbc", (True, True, True)), dtype=bool).reshape(-1)
    if pbc.size < 3 or not bool(np.all(pbc[:3])):
        raise ValueError("cell is not fully periodic")
    box, rot = dseams._reduced_cell(atoms.cell.array)
    positions = np.ascontiguousarray(
        np.asarray(atoms.get_positions(), dtype=np.float64) @ rot.T, dtype=np.float64
    )[keep]
    symbols = [sym for sym, yes in zip(atoms.get_chemical_symbols(), keep) if yes]
    return Frame(
        _frame(positions, box),
        symbols=symbols,
        cutoff=3.5 if cutoff is None else cutoff,
    )


def to_solvis(frame, expand_box=True):
    return frame.to_solvis(expand_box=expand_box)

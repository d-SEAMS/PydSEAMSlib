# Copyright (c) d-SEAMS developers
"""Ring, cage, and symmetry analysis of NumPy coordinate arrays."""

from __future__ import annotations

import numpy as np


def _box9(box):
    lengths = np.asarray(box, dtype=np.float64).reshape(-1)
    if lengths.size == 9:
        return np.ascontiguousarray(lengths)
    if lengths.size != 3:
        raise ValueError("box must be 3 lengths or 9 LAMMPS cell numbers")
    raw = np.zeros(9, dtype=np.float64)
    raw[3:6] = lengths
    return raw


def _frame(positions, box):
    from . import _lang

    pos = np.ascontiguousarray(positions, dtype=np.float64)
    if pos.ndim != 2 or pos.shape[1] != 3:
        raise ValueError("positions need shape (n, 3)")
    return _lang.Frame.from_arrays(pos, _box9(box))


def rings(positions, box, cutoff=3.5, max_depth=6, graph="cutoff"):
    """Primitive-ring histogram. Index ``i`` counts rings of size ``i``."""
    counts = _frame(positions, box).rings(cutoff, graph, max_depth)
    return np.asarray(counts, dtype=np.int32)


def cages(positions, box, cutoff=3.5, graph="seeded", k=4):
    """Per-atom cage code and the four population counts."""
    per_atom, populations = _frame(positions, box).cages(cutoff, graph, k, False)
    return np.asarray(per_atom, dtype=np.int32), tuple(populations)


def signature_cages(positions, box, spec="512", cutoff=3.5, graph="cutoff"):
    """Closed cages whose ring census matches ``spec``. Returns (n_cages, n_atoms)."""
    n_cages, n_atoms, _ = _frame(positions, box).signature(
        cutoff, graph, spec, "", False
    )
    return n_cages, n_atoms


def symmetry(positions, box, shell_rmsd=0.12):
    """Per-atom shell label. 0 ice Ih, 1 ice Ic, 2 stacking-disordered, -1 otherwise."""
    labels = _frame(positions, box).symmetry(shell_rmsd)
    return np.asarray(labels, dtype=np.int32)

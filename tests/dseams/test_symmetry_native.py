# Copyright (c) d-SEAMS developers
"""Local symmetry matching, templates, and ice Ic classification via pydseams."""

from __future__ import annotations

import unittest

import numpy as np

import pydseams as ds
from pydseams import _native as dseams
from pydseams._native import _core

_TEMPLATES = {
    "ice-Ih": 0,
    "ice-Ic": 1,
    "ice-Isd": 2,
    "5^12": 3,
    "5^12 6^2": 4,
    "5^12 6^4": 5,
    "ring-5": 6,
    "ring-6": 7,
}
_NAMES = {value: key for key, value in _TEMPLATES.items()}
_CRYSTALS = {"ih": 0, "ic": 1, "isd": 2}


class SymmetryNativeTest(unittest.TestCase):
    def test_ring_template_match_and_point_group(self):
        ring = _core._symmetry_template(_TEMPLATES["ring-6"]).copy()
        # Swap two atoms. The match still has to name the hexagon.
        ring[[0, 1]] = ring[[1, 0]]
        ident, rmsd, _haus, rot, trans, perm = _core._symmetry_match(ring)
        self.assertEqual(_NAMES.get(ident), "ring-6")
        self.assertLessEqual(rmsd, 1e-6)
        self.assertEqual(rot.shape, (3, 3))
        self.assertEqual(trans.shape, (3,))
        self.assertEqual(perm.shape, (6,))

        group = _core._symmetry_point_group(
            _core._symmetry_template(_TEMPLATES["ring-6"])
        )
        backend = _core._symmetry_backend()
        if backend == "ira":
            self.assertIsNotNone(group)
            self.assertEqual(group[0], "D6h")

    def test_ice_ic_classify_space_group_and_pydseams_surface(self):
        lattice, xyz = _core._symmetry_crystal(_CRYSTALS["ic"])
        labels = _core._symmetry_classify(xyz, lattice)
        self.assertTrue(np.all(labels == 1), f"ice Ic labels {labels}")

        tight = _core._symmetry_classify(xyz, lattice, shell_rmsd=0.05)
        self.assertTrue(np.all(tight == 1), f"tight ice Ic labels {tight}")

        # Exercise the installed pydseams and native frame symmetry surfaces.
        box = (
            float(lattice[0, 0]),
            float(lattice[1, 1]),
            float(lattice[2, 2]),
        )
        native_labels = dseams.symmetry(xyz, box, shell_rmsd=0.05)
        self.assertTrue(np.all(native_labels == 1), f"native labels {native_labels}")
        frame_labels = ds.from_arrays(xyz, box).shell_symmetry(shell_rmsd=0.05)
        self.assertTrue(
            np.all(np.asarray(frame_labels) == 1), f"frame labels {frame_labels}"
        )

        space = _core._symmetry_space_group(lattice, xyz)
        if space is not None:
            self.assertEqual(space[0], 227)


if __name__ == "__main__":
    unittest.main()

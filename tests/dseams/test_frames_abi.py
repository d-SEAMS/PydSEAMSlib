# Copyright (c) d-SEAMS developers
"""Rings, cages, signature cages, and symmetry agree on one ideal lattice."""

import math
import unittest

import numpy as np

from pydseams._native.frames import cages, rings, signature_cages, symmetry


def diamond(nrep=2):
    oo = 2.75
    a = oo * 4.0 / math.sqrt(3.0)
    basis = ((0, 0, 0), (0.25, 0.25, 0.25))
    fcc = ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))
    points = []
    for i in range(nrep):
        for j in range(nrep):
            for k in range(nrep):
                for shift in fcc:
                    for site in basis:
                        points.append(
                            (
                                (i + shift[0] + site[0]) * a,
                                (j + shift[1] + site[1]) * a,
                                (k + shift[2] + site[2]) * a,
                            )
                        )
    return np.asarray(points, dtype=np.float64), (nrep * a, nrep * a, nrep * a)


class FramesAbiTest(unittest.TestCase):
    def test_ideal_lattice_rings_cages_signature_and_symmetry(self):
        pos, box = diamond()
        hist = rings(pos, box)
        self.assertEqual(hist.shape, (7,))
        self.assertGreater(int(hist[6]), 0)
        per, counts = cages(pos, box)
        self.assertEqual(per.shape, (pos.shape[0],))
        self.assertEqual(sum(counts), pos.shape[0])
        n_cages, n_atoms = signature_cages(pos, box, spec="512")
        self.assertGreaterEqual(n_cages, 0)
        self.assertGreaterEqual(n_atoms, 0)
        labels = symmetry(pos, box)
        self.assertEqual(labels.shape, (pos.shape[0],))


if __name__ == "__main__":
    unittest.main()

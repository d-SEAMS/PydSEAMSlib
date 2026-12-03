# Copyright (c) d-SEAMS developers
"""Count prisms in the published square ice nanotube."""

import pydseams as ds

frame = ds.read("dump-240-square.lammpstrj", atom_type=2, bonded="hbond")
print(frame.n_atoms, frame.prism_counts(max_depth=6))

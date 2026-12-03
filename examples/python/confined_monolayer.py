# Copyright (c) d-SEAMS developers
"""Measure square-ring coverage in the published water monolayer."""

import pydseams as ds

frame = ds.read(
    "dump-6-320-310.lammpstrj",
    atom_type=2,
    bonded="hbond",
    region=([0, 0, 0], [50, 0, 0]),
)
counts = frame.monolayer_rings("monolayer", sheet_area=50.0**2, max_depth=4)
print(f"Selected oxygens: {frame.n_atoms}")
for size, row in counts.items():
    print(f"{size}-rings: {row['count']}, xy coverage: {row['coverage_xy']:.2f}%")

# Copyright (c) d-SEAMS developers
"""Count CHILL+ labels and primitive rings in ice Ih and sII."""

import os
from collections import Counter
from pathlib import Path

import pydseams as ds

ROOT = Path(
    os.environ.get(
        "SEAMS_CORE_SRC",
        Path(__file__).resolve().parents[2] / "subprojects" / "seams-core",
    )
)
CUTOFF_ANGSTROM = 3.5


def census(trajectory):
    """Read a LAMMPS frame and count ice labels and rings by size."""
    frame = ds.read(trajectory, cutoff=CUTOFF_ANGSTROM)
    return frame.n_atoms, frame.chill_plus(), Counter(map(len, frame.rings))


def check():
    """Verify the reference counts for both crystals.

    >>> check()
    hexagonal 128
    rings6 256
    clathrate 136
    rings5 144
    """
    ds.set_num_threads(1)
    n, counts, rings = census(ROOT / "input/traj/ice1h.lammpstrj")
    if n != 128 or counts.hexagonal != 128 or rings[6] != 256:
        raise SystemExit(f"ice Ih {n} {counts} {rings}")
    print("hexagonal", counts.hexagonal)
    print("rings6", rings[6])

    n, counts, rings = census(ROOT / "input/traj/genice_sII.lammpstrj")
    if n != 136 or counts.clathrate != 136 or rings[5] != 144 or rings[6] != 16:
        raise SystemExit(f"sII {n} {counts} {rings}")
    print("clathrate", counts.clathrate)
    print("rings5", rings[5])


if __name__ == "__main__":
    check()

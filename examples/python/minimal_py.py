#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Read the GenIce sI cell, then neighbours, q6, CHILL+, and rings."""

import os
import sys
from pathlib import Path

import numpy as np

import pydseams as ds
from pydseams import _native as dseams


def main():
    if len(sys.argv) > 1:
        path = Path(sys.argv[1])
    else:
        root = Path(
            os.environ.get(
                "SEAMS_CORE_SRC",
                Path(__file__).resolve().parents[2] / "subprojects" / "seams-core",
            )
        )
        path = root / "input" / "traj" / "genice_sI.lammpstrj"
    ds.set_num_threads(1)
    frame = ds.read(path, atom_type=1, cutoff=3.5, bonded="cutoff")
    if frame.n_atoms != 46:
        raise SystemExit(f"atom count {frame.n_atoms}")
    if len(frame.neighbor_list) != 46:
        raise SystemExit("neighbour rows")
    q6 = frame.steinhardt(6)["ql"]
    mean = float(np.mean(q6))
    counts = frame.chill_plus()
    hist = frame.ring_census(max_size=6)
    if (
        counts.clathrate != 46
        or hist.get(5, 0) != 48
        or hist.get(6, 0) != 54
        or mean <= 0.5
    ):
        raise SystemExit("result")
    print(
        "python example ok",
        dseams.version(),
        "rings",
        hist[5] + hist[6],
    )


if __name__ == "__main__":
    main()

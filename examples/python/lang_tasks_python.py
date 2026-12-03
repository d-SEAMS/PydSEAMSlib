#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Count neighbour entries, primitive rings, and CHILL+ labels in ice Ih."""

import argparse
import os
from pathlib import Path

import pydseams as ds

LABEL_ORDER = (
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_path = (
        Path(os.environ.get("DSEAMS_ROOT", ".")) / "input/traj/ice1h.lammpstrj"
    )
    parser.add_argument("trajectory", nargs="?", type=Path, default=default_path)
    args = parser.parse_args()

    frame = ds.read(args.trajectory, atom_type=1, cutoff=3.5, bonded="cutoff")
    directed_pairs = sum(len(row) - 1 for row in frame.neighbor_list)
    max_ring_size = 6
    rings = frame.ring_census(max_size=max_ring_size)
    counts = frame.chill_plus()
    ring_text = " ".join(str(rings.get(size, 0)) for size in range(max_ring_size + 1))
    chill_text = " ".join(str(counts[label]) for label in LABEL_ORDER)
    print(f"pairs {directed_pairs} rings {ring_text} chill {chill_text}")


if __name__ == "__main__":
    main()

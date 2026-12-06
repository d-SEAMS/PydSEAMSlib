#!/usr/bin/env python3
# Copyright (c) d-SEAMS developers
"""Eight-atom CHILL+, order, rings, cages, and readers through pydseams."""

import math
import os
import tempfile
from pathlib import Path

import numpy as np

import pydseams as ds
from pydseams import _native as dseams


def diamond():
    a = 2.75 * 4.0 / math.sqrt(3.0)
    fcc = ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))
    basis = ((0, 0, 0), (0.25, 0.25, 0.25))
    xyz = []
    for shift in fcc:
        for site in basis:
            xyz.extend((shift[i] + site[i]) * a for i in range(3))
    return xyz, a


def via_pydseams(xyz, edge):
    pos = np.asarray(xyz, dtype=np.float64).reshape(8, 3)
    box = np.asarray([edge, edge, edge], dtype=np.float64)
    ds.set_num_threads(1)
    if ds.num_threads() != 1:
        raise SystemExit("dseams thread width")
    frame = ds.from_arrays(pos, box, bonded="cutoff")
    counts = frame.chill_plus()
    q6 = frame.steinhardt(6)["ql"]
    if counts.cubic != 8 or frame.n_atoms != 8 or len(q6) != 8:
        raise SystemExit("dseams counts")
    if float(np.mean(q6)) <= 0.3:
        raise SystemExit("dseams q6")
    print("python api ok pydseams", ds.__version__)

    chill_counts = frame.chill()
    order = frame.steinhardt(6)
    q6bar_mean = float(np.mean(order["ql_bar"]))
    if q6bar_mean <= 0.0:
        raise SystemExit("native lechner-dellago")
    print(f"python call q6bar {q6bar_mean:.12g}")
    print(f"python call cubic {chill_counts.cubic}")

    cages = frame.cages()
    print(f"python call cages {cages.n_ih} {cages.n_ic} {cages.n_water} 0")

    native = dseams.Frame()
    native.set_frame(pos, box)
    knn_off, _knn_col = native._knn(4, 3.5, 0, True)
    if len(knn_off) != 9:
        raise SystemExit("native knn")

    cn = frame.cn(1, 1, cutoff=3.5, binwidth=3.5 / 8.0)
    print(f"python call cn {cn:.12g}")

    radii, rdf = frame.rdf(1, 1, cutoff=6.0, binwidth=6.0 / 8.0)
    if len(radii) == 0 or len(rdf) != len(radii):
        raise SystemExit("native rdf")
    running = frame.running_cn(1, 1, cutoff=6.0, binwidth=6.0 / 8.0)
    if len(running) == 0:
        raise SystemExit("native running_cn")
    density = frame.density(bins=4, axis="z")
    if len(density.centres) != 4 or len(density.rho) != 4:
        raise SystemExit("native density")

    fp = frame.fingerprint(hops=2)
    if not fp.key:
        raise SystemExit("native fingerprint key")

    cation_table = ds.parse_site_spec("1=cationHead")
    pairs = frame.pairs(cation_table)
    if pairs.n_cation != 8 or pairs.n_anion != 0:
        raise SystemExit("native pairs")

    water_table = ds.parse_site_spec("1=waterO")
    domain = frame.domain(water_table, ds.SiteKind.waterO, cutoff=3.5)
    if domain.n != 8 or domain.largest <= 0:
        raise SystemExit("native domains")

    prisms = frame.prism_counts(max_depth=6)
    if not isinstance(prisms, dict) or 6 not in prisms:
        raise SystemExit("native prisms")
    with tempfile.TemporaryDirectory() as tmp:
        sheet = frame.monolayer_rings(tmp, sheet_area=100.0, max_depth=6)
        print(f"python call sheet {sheet.get(6, {}).get('count', 0)}")

    cycles = native._ring_cycles(3.5, 0, dseams.CUTOFF, 6)
    if not cycles or len(cycles[0]) <= 0:
        raise SystemExit("native ring vertices")
    print(f"python call vert {len(cycles[0])} {cycles[0][0]}")

    root = Path(
        os.environ.get(
            "SEAMS_CORE_SRC",
            Path(__file__).resolve().parents[2] / "subprojects" / "seams-core",
        )
    )
    expect = {
        "input/traj/ice1h.lammpstrj": (128, -1),
        "input/traj/genice_sI.lammpstrj": (46, 1),
        "input/xyz/configuration.xyz": (256, -1),
        "input/eon/tiny_multi_cuh2.con": (None, -1),
        "input/traj/genice_sH.lammpstrj": (136, 1),
    }
    for rel, (count, filt) in expect.items():
        path = root / rel
        if rel.endswith(".con") and not ds.has_readcon():
            continue
        loader = dseams.Frame()
        got = loader._read(os.fsencode(path), 1, filt)
        if count is not None and got != count:
            raise SystemExit(f"native read {rel} {got}")
        if got <= 0:
            raise SystemExit(f"native read empty {rel}")

    guest = dseams.Frame()
    guest._read(os.fsencode(root / "input/traj/genice_sI.lammpstrj"), 1, 1)
    n_cages, n_atoms = guest._signature("512", 3.5, 0, dseams.CUTOFF)
    if n_cages != 2 or n_atoms != 40:
        raise SystemExit(f"native signature {n_cages} {n_atoms}")
    print(f"python call sig {n_cages} {n_atoms}")
    print("python api ok native", dseams.version())


def main():
    xyz, edge = diamond()
    via_pydseams(xyz, edge)


if __name__ == "__main__":
    main()

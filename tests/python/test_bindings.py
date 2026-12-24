"""Basic sanity checks for pydseams bindings."""

import json
import os
import re
import subprocess
import sys

import pydseams
from pydseams import _yoda as yoda


def test_version():
    assert hasattr(pydseams, "__version__")
    # [[[cog
    # import tomllib
    # version = tomllib.load(open("pyproject.toml", "rb"))["project"]["version"]
    # cog.outl(f'    assert pydseams.__version__ == "{version}"')
    # ]]]
    assert pydseams.__version__ == "2.20.3"
    # [[[end]]]


def test_import_yoda():
    assert hasattr(yoda, "PointDouble")
    assert hasattr(yoda, "PointCloudDouble")


def test_native_aliases_are_private():
    assert not hasattr(pydseams, "yoda")
    assert not hasattr(pydseams, "cyoda")
    assert "_native" not in pydseams.__all__
    assert "_yoda" not in pydseams.__all__


def test_point_double_construction():
    pt = yoda.PointDouble()
    pt.x = 1.0
    pt.y = 2.0
    pt.z = 3.0
    assert pt.x == 1.0
    assert pt.y == 2.0
    assert pt.z == 3.0


def test_native_classes_print_their_values():
    pt = yoda.PointDouble()
    pt.x, pt.y, pt.z = 1.0, 0.1, -2.5e-9
    pt.c_type, pt.molID, pt.atomID, pt.inSlice = 1, 2, 3, True
    assert (
        str(pt) == "x: 1.0 y: 0.1 z: -2.5e-09 type: 1 molID: 2 atomID: 3 inSlice: True"
    )
    for cls in (yoda.PointDouble, yoda.Result, yoda.SteinhardtQl):
        assert re.fullmatch(rf"<{cls.__name__} mem_loc:[0-9a-f]+>", repr(cls()))


def test_pointcloud_double_construction():
    pcd = yoda.PointCloudDouble()
    pcd.nop = 0
    assert pcd.nop == 0


def test_readlammps_exists():
    assert hasattr(yoda, "readLammpsTrjreduced")


def test_neighlist_exists():
    assert hasattr(yoda, "neighListO")


def test_populate_hbonds_exists():
    assert hasattr(yoda, "populateHbonds")


def test_partial_rdf_exists():
    assert hasattr(yoda, "partialRdf")


def test_v240_symbols_exist():
    assert hasattr(yoda, "neighListPair")
    assert hasattr(yoda, "partialRdfHist")
    assert hasattr(yoda, "coordinationNumber")
    assert hasattr(yoda, "runningCN")
    assert hasattr(yoda, "firstMinimumBin")
    assert hasattr(yoda, "SiteTable")
    assert hasattr(yoda, "SiteKind")
    assert hasattr(yoda, "SiteFamily")
    assert yoda.Kind is yoda.SiteKind
    assert yoda.Family is yoda.SiteFamily
    assert hasattr(yoda, "parseSiteSpec")
    assert hasattr(yoda, "ionCloud")
    assert hasattr(yoda, "populateHbondsFromDonors")
    assert hasattr(yoda, "donatedHydrogenBond")


def test_ring_network_exists():
    assert hasattr(yoda, "ringNetwork")
    assert hasattr(yoda, "RingUpdater")


def test_lookup_table_q4_vec_length():
    result = yoda.lookupTableQ4Vec(angles=[0.7, 1.2])
    assert len(result) == 9


def test_lookup_table_q4_matches_vec():
    angles = [0.7, 1.2]
    vec = yoda.lookupTableQ4Vec(angles=angles)
    for m in range(9):
        single = yoda.lookupTableQ4(m=m, angles=angles)
        assert single == vec[m]


def test_chill_plus_ozaki_ii_repro_parity():
    """Verify SEAMS_PRODUCT=ozaki-ii + SEAMS_SUM=repro matches fp64/left CHILL+."""
    script = """
import json
import math
import pydseams

oo = 2.75
a = oo * 4.0 / math.sqrt(3.0)
nrep = 2
basis = ((0, 0, 0), (0.25, 0.25, 0.25))
fcc = ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))
pts = [
    [(i + s[0] + b[0]) * a, (j + s[1] + b[1]) * a, (k + s[2] + b[2]) * a]
    for i in range(nrep)
    for j in range(nrep)
    for k in range(nrep)
    for s in fcc
    for b in basis
]
box = [nrep * a, nrep * a, nrep * a]

diamond = pydseams.Frame.from_arrays(pts, box)
diamond_counts = dict(diamond.chill_plus())
diamond_labels = diamond.ice_labels.tolist()

perturbed_pts = [list(p) for p in pts]
perturbed_pts[0] = [
    perturbed_pts[0][0] + 0.55,
    perturbed_pts[0][1] + 0.35,
    perturbed_pts[0][2] + 0.25,
]
perturbed = pydseams.Frame.from_arrays(perturbed_pts, box)
perturbed_counts = dict(perturbed.chill_plus())
perturbed_labels = perturbed.ice_labels.tolist()

print(
    json.dumps(
        {
            "diamond": {"counts": diamond_counts, "labels": diamond_labels},
            "perturbed": {"counts": perturbed_counts, "labels": perturbed_labels},
        }
    )
)
"""

    def run_mode(product: str, summation: str) -> dict:
        env = os.environ.copy()
        env["SEAMS_PRODUCT"] = product
        env["SEAMS_SUM"] = summation
        env["DSEAMS_NO_CITE"] = "1"
        proc = subprocess.run(
            [sys.executable, "-c", script],
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        return json.loads(proc.stdout)

    baseline = run_mode("fp64", "left")
    ozaki = run_mode("ozaki-ii", "repro")

    assert ozaki["diamond"]["counts"] == baseline["diamond"]["counts"]
    assert ozaki["diamond"]["labels"] == baseline["diamond"]["labels"]
    assert ozaki["diamond"]["counts"]["cubic"] == 64
    assert ozaki["perturbed"]["counts"] == baseline["perturbed"]["counts"]
    assert ozaki["perturbed"]["labels"] == baseline["perturbed"]["labels"]
    assert sum(ozaki["perturbed"]["counts"].values()) == 64

    for product, reduction in (("dot2", "neumaier"), ("repro", "repro")):
        result = run_mode(product, reduction)
        for fixture in ("diamond", "perturbed"):
            assert result[fixture]["counts"] == baseline[fixture]["counts"]
            assert result[fixture]["labels"] == baseline[fixture]["labels"]

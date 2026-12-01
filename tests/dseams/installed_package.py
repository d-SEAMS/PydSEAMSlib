# Copyright (c) d-SEAMS developers
"""Checks on an installed pydseamslib: version, compatibility imports, libseams_lang.

Not named test_* so the in-tree unittest run, which has no installed
libseams_lang, does not collect it. The wheel and conda tests pass it
to pytest by path.
"""

import math

import numpy as np

from pydseams import _native as dseams


def diamond(nrep=3):
    a = 2.75 * 4.0 / math.sqrt(3.0)
    fcc = ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))
    basis = ((0, 0, 0), (0.25, 0.25, 0.25))
    points = [
        ((i + f[0] + b[0]) * a, (j + f[1] + b[1]) * a, (k + f[2] + b[2]) * a)
        for i in range(nrep)
        for j in range(nrep)
        for k in range(nrep)
        for f in fcc
        for b in basis
    ]
    length = nrep * a
    return np.asarray(points, dtype=np.float64), (length, length, length)


def test_version():
    assert dseams.__version__ == dseams.version()
    parts = dseams.__version__.split(".")
    assert len(parts) == 3 and all(part.isdigit() for part in parts)


def test_one_installed_python_interface():
    from importlib.metadata import distribution
    from importlib.util import find_spec

    import pydseams

    package = distribution("pydseamslib")
    installed_names = {path.parts[0] for path in package.files or ()}
    assert "pydseams" in installed_names
    assert not {"dseams", "pydseamslib", "seams"} & installed_names
    assert find_spec("dseams") is None
    assert find_spec("pydseamslib") is None
    assert pydseams.__version__ == dseams.__version__
    assert callable(pydseams.read)
    assert not hasattr(pydseams, "userframe")


def test_language_extension_is_installed():
    from importlib.machinery import EXTENSION_SUFFIXES
    from pathlib import Path

    from pydseams._native import _lang

    path = Path(_lang.__file__).resolve()
    assert path.parent == Path(dseams.__file__).resolve().parent
    assert path.name.endswith(tuple(EXTENSION_SUFFIXES)), path


def test_frame_api_parity():
    """dseams.Frame, dseams.userframe.Frame and the 2.11 pydseams.Frame agree on cubic ice."""
    import os

    import pydseams
    from pydseams._native import userframe
    from pydseams import frame as frame211

    assert pydseams.Frame is frame211.Frame
    for name in (
        "chill_plus",
        "cages",
        "cages_by_signature",
        "steinhardt",
        "ring_census",
        "rdf_2d",
        "monolayer_rings",
        "find_prisms",
    ):
        assert callable(getattr(userframe.Frame, name)), name
    for name in (
        "chill_plus",
        "cages",
        "cages_by_signature",
        "steinhardt",
        "rdf_2d",
        "monolayer_rings",
        "find_prisms",
    ):
        assert callable(getattr(pydseams.Frame, name)), name
    for name in ("set_frame", "count", "chill_plus", "q4q6", "neighbours", "rings"):
        assert callable(getattr(dseams.Frame, name)), name

    pos, box = diamond(nrep=2)
    core = dseams.Frame()
    core.set_frame(pos, box)
    labels, counts = core.chill_plus()
    assert int(counts[0]) == len(pos)
    assert np.all(labels == 0)

    path = _write_dump(pos, box[0])
    try:
        legacy = userframe.read(path, all_atoms=True)
        try:
            named = legacy.chill_plus()
        finally:
            legacy.close()
        frame = pydseams.read(path, all_atoms=True)
        named211 = frame.chill_plus()
    finally:
        os.unlink(path)
    assert named["cubic"] == int(counts[0])
    assert named211["cubic"] == int(counts[0])


def _write_dump(pos, length):
    import os
    import tempfile

    fd, path = tempfile.mkstemp(suffix=".lammpstrj")
    os.close(fd)
    lines = [
        "ITEM: TIMESTEP",
        "0",
        "ITEM: NUMBER OF ATOMS",
        str(len(pos)),
        "ITEM: BOX BOUNDS pp pp pp",
        f"0 {length}",
        f"0 {length}",
        f"0 {length}",
        "ITEM: ATOMS id type x y z",
    ]
    for i, (x, y, z) in enumerate(pos, start=1):
        lines.append(f"{i} 1 {x:.8f} {y:.8f} {z:.8f}")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def test_cubic_ice_shell_and_cages():
    pos, box = diamond()
    labels = dseams.symmetry(pos, box)
    assert labels.shape == (len(pos),)
    # Every site of a perfect diamond lattice is ice Ic.
    assert np.all(labels == 1), np.unique(labels, return_counts=True)
    per, (n_hex, n_cubic, _n_water, _n_both) = dseams.cages(pos, box)
    assert per.shape == (len(pos),)
    assert n_cubic == len(pos)
    assert n_hex == 0

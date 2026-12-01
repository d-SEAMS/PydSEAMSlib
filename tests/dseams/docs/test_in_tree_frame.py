# Copyright (c) d-SEAMS developers
"""The tutorial job imports the package matching the source tree.

PyPI ``pydseamslib`` 2.11.1 has no ``dseams.userframe``, its ``chill_plus``
has no ``graph`` argument, and it labels the mixed TIP4P dump 12
interClathrate and 238 water. This file fails when that package is the
one on ``sys.path``.
"""

import inspect
import tomllib
from pathlib import Path


def test_frame_is_the_in_tree_package():
    import pydseams
    from pydseams import _native as dseams
    from pydseams._native import userframe

    project = Path(__file__).resolve().parents[3] / "pyproject.toml"
    with project.open("rb") as stream:
        expected_version = tomllib.load(stream)["project"]["version"]
    assert dseams.__version__ == expected_version
    assert pydseams.__version__ == expected_version
    assert "graph" in inspect.signature(userframe.Frame.chill_plus).parameters
    assert "edge" in inspect.signature(userframe.Frame.cages_by_signature).parameters

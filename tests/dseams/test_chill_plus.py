"""Classify a periodic cubic ice crystal through the compiled Python binding."""

import math

import numpy as np
import pytest

import pydseams
from pydseams._native import _lang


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


@pytest.mark.parametrize("rule", ["published", "ovito"])
def test_public_chill_plus_rule(rule):
    pos, box = diamond()
    frame = pydseams.from_arrays(pos, box)
    counts = frame.chill_plus(rule=rule)
    np.testing.assert_array_equal(frame.ice_labels, np.zeros(len(pos), dtype=int))
    assert sum(counts.values()) == len(pos)


def test_language_chill_plus_rule_text():
    pos, box = diamond()
    frame = _lang.Frame.from_arrays(pos, np.array([0, 0, 0, *box, 0, 0, 0]))
    for rule in ("chill+", "ovito-chill+", 'rule = "ovito-chill+"\n'):
        labels, counts = frame.chill_plus(3.5, "cutoff", rule)
        np.testing.assert_array_equal(labels, np.zeros(len(pos), dtype=int))
        assert sum(counts) == len(pos)
    with pytest.raises(RuntimeError, match=r"unknown CHILL\+ rule"):
        frame.chill_plus(3.5, "cutoff", "not-a-rule")

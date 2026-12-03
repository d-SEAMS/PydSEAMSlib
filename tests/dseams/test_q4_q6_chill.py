# Copyright (c) d-SEAMS developers
"""Check fused and separate order calculations through the compiled binding."""

import math

import numpy as np
import pytest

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


def test_fused_q4_q6_chill_matches_separate_order():
    pos, box = diamond()
    frame = _lang.Frame.from_arrays(pos, np.array([0, 0, 0, *box, 0, 0, 0]))
    cutoff = 3.5
    fused = frame.q4_q6(cutoff, include_chill=True)
    np.testing.assert_array_equal(fused["labels"], np.zeros(len(pos), dtype=int))
    assert fused["counts"][0] == len(pos)
    assert fused["q4"][0] == pytest.approx(0.5091750772, abs=1e-8, rel=0)
    assert fused["q6"][0] == pytest.approx(0.6285393611, abs=1e-8, rel=0)
    np.testing.assert_allclose(fused["q4bar"], fused["q4"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(fused["q6bar"], fused["q6"], atol=1e-12, rtol=0)

    separate = frame.q4_q6(cutoff)
    for column in ("q4", "q6", "q4bar", "q6bar"):
        np.testing.assert_allclose(separate[column], fused[column], atol=1e-12, rtol=0)

    local = frame.q4_q6(cutoff, average=False)
    assert set(local) == {"q4", "q6"}
    for column in local:
        np.testing.assert_allclose(local[column], fused[column], atol=1e-12, rtol=0)

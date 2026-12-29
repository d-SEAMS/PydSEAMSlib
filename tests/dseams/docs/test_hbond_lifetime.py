# Copyright (c) d-SEAMS developers
"""The published binding preserves native hydrogen-bond lifetime semantics."""

import numpy as np

import pydseams as dseams


def test_break_and_return():
    result = dseams.hbond_lifetime(
        iter([[(1, 2), (1, 2)], [], [(1, 2)]]), dt=0.5, max_lag=2
    )
    np.testing.assert_array_equal(result.lag_time, [0.0, 0.5, 1.0])
    np.testing.assert_array_equal(result.n_origins, [3, 2, 1])
    np.testing.assert_array_equal(result.intermittent, [1.0, 0.0, 1.0])
    np.testing.assert_array_equal(result.continuous, [1.0, 0.0, 0.0])


def test_curves_worked_by_hand():
    # Bond (1, 2) stands in every frame. Bond (3, 4) breaks in the second frame
    # and returns. Bond (5, 6) breaks in the third frame for good.
    frames = [
        [(1, 2), (3, 4), (5, 6)],
        [(1, 2), (5, 6)],
        [(1, 2), (3, 4)],
        [(1, 2), (3, 4)],
    ]
    result = dseams.hbond_lifetime(frames, dt=0.5)
    # The origins of the four lags hold 9, 7, 5 and 3 bonds.
    np.testing.assert_allclose(
        result.intermittent, [1, 5 / 7, 3 / 5, 2 / 3], rtol=1e-14
    )
    np.testing.assert_allclose(result.continuous, [1, 5 / 7, 2 / 5, 1 / 3], rtol=1e-14)


def test_direction_reversal():
    frames = [[(10, 20)], [(20, 10)]]
    directed = dseams.hbond_lifetime(frames, dt=1.0, directed=True)
    undirected = dseams.hbond_lifetime(frames, dt=1.0, directed=False)
    np.testing.assert_array_equal(directed.intermittent, [1.0, 0.0])
    np.testing.assert_array_equal(undirected.intermittent, [1.0, 1.0])


def test_lifetime_fit():
    fit = dseams.hbond_lifetime_fit(
        [[(1, 2)], [(1, 2)], []], dt=0.5, max_lag=2, directed=True
    )
    assert np.isfinite(fit.tau_c_int) and fit.tau_c_int > 0.0
    assert np.isfinite(fit.tau_s_int) and fit.tau_s_int > 0.0

# Copyright (c) d-SEAMS developers
"""The published binding preserves native hydrogen-bond lifetime semantics."""

import numpy as np
import pytest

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


def test_one_frame_has_only_lag_zero():
    result = dseams.hbond_lifetime([{(1, 2)}], dt=0.5)
    np.testing.assert_array_equal(result.lag_time, [0.0])
    np.testing.assert_array_equal(result.n_origins, [1])
    np.testing.assert_array_equal(result.intermittent, [1.0])
    np.testing.assert_array_equal(result.continuous, [1.0])
    with pytest.raises(RuntimeError, match="at least two lag points"):
        dseams.hbond_lifetime_fit([{(1, 2)}], dt=0.5)


def test_frames_without_bonds_have_no_curve():
    result = dseams.hbond_lifetime([[], [], []], dt=0.5)
    np.testing.assert_array_equal(result.n_origins, [3, 2, 1])
    assert np.isnan(result.intermittent).all()
    assert np.isnan(result.continuous).all()


def test_no_frame_is_refused():
    with pytest.raises(RuntimeError, match="no frames"):
        dseams.hbond_lifetime([], dt=0.5)
    with pytest.raises(RuntimeError, match="at least two lag points"):
        dseams.hbond_lifetime_fit([], dt=0.5)


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"dt": 0.0}, ValueError, "dt must be finite and > 0"),
        ({"dt": -0.5}, ValueError, "dt must be finite and > 0"),
        ({"dt": np.nan}, ValueError, "dt must be finite and > 0"),
        ({"dt": np.inf}, ValueError, "dt must be finite and > 0"),
        ({"origin_stride": 0}, ValueError, "origin_stride must be > 0"),
        ({"max_lag": 2**64 - 1}, RuntimeError, "max_lag is too large"),
        ({"max_lag": -1}, TypeError, None),
        ({"max_lag": -(2**63)}, TypeError, None),
        ({"max_lag": 2**64}, TypeError, None),
        ({"origin_stride": -1}, TypeError, None),
        ({"origin_stride": 2**64}, TypeError, None),
    ],
)
def test_bad_arguments_are_refused(arguments, error, message):
    call = {"dt": 0.5, **arguments}
    for function in (dseams.hbond_lifetime, dseams.hbond_lifetime_fit):
        with pytest.raises(error, match=message):
            function([[(1, 2)], [(1, 2)]], **call)

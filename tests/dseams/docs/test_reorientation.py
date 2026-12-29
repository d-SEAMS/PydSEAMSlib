# Copyright (c) d-SEAMS developers
"""Rotational correlations and relaxation times against exact rotations."""

import numpy as np
import pytest

import pydseams as dseams


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


def _turning(n_frames, angle, lengths=(1.0,)):
    """Vectors in the xy plane that turn about z by `angle` in each frame."""
    turned = angle * np.arange(n_frames)
    unit = np.stack([np.cos(turned), np.sin(turned), np.zeros(n_frames)], axis=1)
    return unit[:, None, :] * np.asarray(lengths)[None, :, None]


def test_constant_rotation():
    # The lengths of the vectors do not enter.
    vectors = _turning(12, 0.3, lengths=(1.0, 0.957, 2.35e-3, 4.1e4))
    result = dseams.reorientation(iter(vectors), dt=0.5)
    cosine = np.cos(0.3 * np.arange(12))
    _close(result.lag_time, 0.5 * np.arange(12))
    _close(result.c1, cosine)
    _close(result.c2, 0.5 * (3.0 * cosine**2 - 1.0))
    np.testing.assert_array_equal(result.n_origins, np.arange(12, 0, -1))


def test_rotational_diffusion_returns_its_relaxation_times():
    # Debye: tau_1 = 1 / (2 D) and tau_2 = 1 / (6 D).
    rng = np.random.default_rng(777)
    n_rotors, n_steps, dt, d_rot = 1200, 160, 0.02, 0.5
    unit = rng.normal(size=(n_rotors, 3))
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    frames = [unit]
    for _ in range(1, n_steps):
        turn = rng.normal(0.0, np.sqrt(2.0 * d_rot * dt), size=(n_rotors, 3))
        angle = np.linalg.norm(turn, axis=1, keepdims=True)
        about = turn / angle
        unit = (
            unit * np.cos(angle)
            + np.cross(about, unit) * np.sin(angle)
            + about * np.sum(about * unit, axis=1, keepdims=True) * (1 - np.cos(angle))
        )
        unit /= np.linalg.norm(unit, axis=1, keepdims=True)
        frames.append(unit)
    fit = dseams.reorientation_fit(frames, dt=dt, max_lag=80, t_start=0.02, t_end=0.8)
    assert fit.tau1_exp == pytest.approx(1.0 / (2.0 * d_rot), rel=0.06)
    assert fit.tau2_exp == pytest.approx(1.0 / (6.0 * d_rot), rel=0.06)
    assert fit.tau1_exp / fit.tau2_exp == pytest.approx(3.0, rel=0.08)


def test_vectors_without_a_direction_are_left_out():
    turning = _turning(6, 0.4)
    still = np.zeros((6, 1, 3))
    alone = dseams.reorientation(turning, dt=1.0)
    joined = dseams.reorientation(np.concatenate([still, turning], axis=1), dt=1.0)
    _close(joined.c1, alone.c1)
    _close(joined.c2, alone.c2)
    # Without the fourth frame's direction, the turning vector loses one of its
    # three pairs at lag 3. The other vector keeps all of them.
    broken = np.concatenate([turning, _turning(6, 0.0)], axis=1)
    broken[3, 0] = 0.0
    result = dseams.reorientation(broken, dt=1.0)
    assert result.c1[5] == pytest.approx((np.cos(2.0) + 1.0) / 2.0)
    assert result.c1[3] == pytest.approx((2.0 * np.cos(1.2) + 3.0) / 5.0)
    # Lags without any pair stay on the grid.
    empty = dseams.reorientation(still, dt=1.0)
    assert np.isnan(empty.c1).all() and np.isnan(empty.c2).all()
    assert len(empty.lag_time) == 6


def test_a_bond_across_a_face_needs_its_shortest_vector():
    # Two bonds turn about z in a tilted cell. The second lies across a face in
    # the first frame, and both cross faces later.
    edges = np.array([[10.0, 0.0, 0.0], [3.0, 9.0, 0.0], [-2.0, 1.0, 8.0]])
    cell = [0.0, 0.0, 0.0, 10.0, 9.0, 8.0, 3.0, -2.0, 1.0]
    bonds = _turning(8, 0.3, lengths=(1.0, 1.0))
    drift = np.arange(8)[:, None, None] * np.array([[0.8, -0.3, 0.6], [0.1, 0.5, -0.9]])
    tails = np.array([[0.4, 0.3, 0.5], [0.95, 0.5, 0.2]]) @ edges + drift

    def inside(xyz):
        return xyz @ np.linalg.inv(edges) % 1.0 @ edges

    ends = np.stack([inside(tails), inside(tails + bonds)], axis=1)
    apart = ends[:, 1] - ends[:, 0]
    assert np.linalg.norm(apart[0], axis=1).tolist() == pytest.approx([1.0, 9.0])
    joined = [np.diff(dseams.unwrap_positions(pair, cell), axis=0)[0] for pair in ends]
    exact = np.cos(0.3 * np.arange(8))
    _close(joined, bonds)
    _close(dseams.reorientation(joined, dt=1.0).c1, exact)
    # Neither the coordinates as they are nor the unwrapped path of each atom
    # gives the direction of the second bond.
    paths = dseams.unwrap_positions(ends.reshape(8, 4, 3), cell)
    for wrong in (apart, paths[:, 2:] - paths[:, :2]):
        assert np.abs(dseams.reorientation(wrong, dt=1.0).c1 - exact).max() > 0.1


def test_lags_and_origins_can_be_limited():
    vectors = _turning(11, 0.3)
    short = dseams.reorientation(vectors, dt=0.5, max_lag=3)
    _close(short.c1, np.cos(0.3 * np.arange(4)))
    sparse = dseams.reorientation(vectors, dt=0.5, origin_stride=4)
    np.testing.assert_array_equal(
        sparse.n_origins, [sum(o + lag <= 10 for o in (0, 4, 8)) for lag in range(11)]
    )


def test_integral_ends_where_the_curve_does():
    # Half a turn: C1 falls from 1 to -1 and crosses zero after half a step,
    # C2 stays 1.
    fit = dseams.reorientation_fit([[[0, 0, 1.0]], [[0, 0, -1.0]]], dt=4.0)
    assert fit.tau1_int == pytest.approx(1.0)
    assert fit.tau2_int == pytest.approx(4.0)
    assert np.isnan(fit.tau1_exp) and np.isnan(fit.tau2_exp)


def test_exponential_decay_returns_its_time():
    # One origin and a vector whose cosine with its first direction decays with
    # the time 3.
    times = 0.5 * np.arange(9)
    cosine = np.exp(-times / 3.0)
    vectors = np.stack([np.sqrt(1.0 - cosine**2), np.zeros(9), cosine], axis=1)
    call = {"vectors": vectors[:, None, :], "dt": 0.5, "origin_stride": 20}
    whole = dseams.reorientation_fit(**call)
    assert whole.tau1_exp == pytest.approx(3.0, rel=1e-12)
    trapezoids = 0.5 * np.sum(0.5 * (cosine[1:] + cosine[:-1]))
    assert whole.tau1_int == pytest.approx(trapezoids, rel=1e-12)
    # The window bounds the fit and leaves the integral.
    part = dseams.reorientation_fit(**call, t_start=1.0, t_end=2.5)
    assert part.tau1_exp == pytest.approx(3.0, rel=1e-12)
    assert part.tau1_int == whole.tau1_int
    assert part.tau2_exp != pytest.approx(whole.tau2_exp, rel=1e-3)
    between = dseams.reorientation_fit(**call, t_start=0.1, t_end=0.4)
    assert np.isnan(between.tau1_exp) and np.isnan(between.tau2_exp)
    assert between.tau1_int == whole.tau1_int


def test_one_frame_is_its_own_origin():
    frame = np.array([[0.0, 0.0, 1.0], [2.0, 0.0, 0.0]])
    result = dseams.reorientation([frame], dt=0.25)
    assert result.lag_time.tolist() == [0.0]
    assert result.c1.tolist() == [1.0]
    assert result.c2.tolist() == [1.0]
    assert result.n_origins.tolist() == [1]
    with pytest.raises(RuntimeError, match="at least two lag points"):
        dseams.reorientation_fit([frame], dt=0.25)


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"vectors": []}, ValueError, "vectors hold no frame"),
        ({"vectors": np.zeros((4, 3))}, ValueError, r"shape \(n, 3\)"),
        ({"vectors": np.zeros((2, 0, 3))}, ValueError, r"shape \(n, 3\)"),
        (
            {"vectors": [np.ones((2, 3)), np.ones((3, 3))]},
            ValueError,
            "frame 2 of vectors has 3 rows and the first has 2",
        ),
        ({"vectors": np.full((2, 1, 3), np.inf)}, RuntimeError, "non-finite number"),
        ({"dt": -1.0}, ValueError, "dt must be finite and > 0"),
        ({"origin_stride": 0}, ValueError, "origin_stride must be > 0"),
        ({"max_lag": 2**64 - 1}, RuntimeError, "max_lag is too large"),
        ({"max_lag": -1}, TypeError, "incompatible function arguments"),
        ({"max_lag": 2**64}, TypeError, "incompatible function arguments"),
        ({"origin_stride": -(2**63)}, TypeError, "incompatible function arguments"),
    ],
)
def test_bad_arguments_are_refused(arguments, error, message):
    call = {"vectors": np.ones((3, 2, 3)), "dt": 1.0, **arguments}
    for function in (dseams.reorientation, dseams.reorientation_fit):
        with pytest.raises(error, match=message):
            function(**call)


@pytest.mark.parametrize(
    "window, error, message",
    [
        ((0.0, np.inf), ValueError, "fit window must be finite"),
        ((1.0, 0.5), RuntimeError, "invalid fit time window"),
        ((-1.0, 0.5), RuntimeError, "invalid fit time window"),
    ],
)
def test_bad_fit_windows_are_refused(window, error, message):
    with pytest.raises(error, match=message):
        dseams.reorientation_fit(
            np.ones((5, 2, 3)), dt=1.0, t_start=window[0], t_end=window[1]
        )

# Copyright (c) d-SEAMS developers
"""Mean squared displacements and diffusion coefficients against exact motion."""

import numpy as np
import pytest

import pydseams as dseams

TILTED = np.array([0.0, 0.0, 0.0, 8.0, 9.0, 10.0, 1.2, -0.8, 0.6])
AXIS = np.array([1.0, 1.0, 2.0])
ALONG = AXIS / np.linalg.norm(AXIS)
ACROSS = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)


def _wrap(xyz, cell):
    """Put (..., 3) coordinates into the cell of nine LAMMPS numbers."""
    cell = np.asarray(cell, dtype=np.float64)
    vectors = np.array(
        [
            [cell[3], 0.0, 0.0],
            [cell[6], cell[4], 0.0],
            [cell[7], cell[8], cell[5]],
        ]
    )
    fractions = np.linalg.solve(vectors.T, (xyz - cell[:3]).reshape(-1, 3).T).T
    fractions -= np.floor(fractions)
    return (fractions @ vectors + cell[:3]).reshape(xyz.shape)


def _close(actual, expected, atol=1e-11):
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=atol)


def _ballistic(n_frames=30, dt=0.2, along=1.5, across=0.9):
    """One particle at constant velocity: `along` the axis and `across` it."""
    times = np.arange(n_frames) * dt
    velocity = along * ALONG + across * ACROSS
    return (velocity * times[:, None])[:, None, :]


def test_constant_velocity_in_a_tilted_cell():
    unwrapped = _ballistic()
    wrapped = _wrap(unwrapped, TILTED)
    assert np.abs(wrapped - unwrapped).max() > 1.0
    result = dseams.mean_squared_displacement(wrapped, dt=0.2, cell=TILTED, axis=AXIS)
    times = 0.2 * np.arange(30)
    _close(result.lag_time, times)
    _close(result.axial, (1.5 * times) ** 2)
    _close(result.lateral, (0.9 * times) ** 2)
    _close(result.total, result.axial + result.lateral)
    np.testing.assert_array_equal(result.n_origins, np.arange(30, 0, -1))
    fit = dseams.mean_squared_displacement_fit(
        wrapped, dt=0.2, cell=TILTED, axis=AXIS, t_start=0.2, t_end=4.0
    )
    assert fit.alpha == pytest.approx(2.0, abs=1e-10)


def test_brownian_walk_returns_its_diffusion_coefficients():
    rng = np.random.default_rng(12345)
    n_particles, n_steps, dt = 500, 240, 0.05
    d_axial, d_lateral = 0.90, 0.20
    sigma_axial = np.sqrt(2.0 * d_axial * dt)
    sigma_lateral = np.sqrt(2.0 * d_lateral * dt)
    shape = (n_steps, n_particles, 1)
    steps = (
        rng.normal(0.0, sigma_axial, size=shape) * ALONG
        + rng.normal(0.0, sigma_lateral, size=shape) * ACROSS
        + rng.normal(0.0, sigma_lateral, size=shape) * np.cross(ALONG, ACROSS)
    )
    steps[0] = 0.0
    cell = [0.0, 0.0, 0.0, 12.0, 12.0, 12.0, 2.0, 0.0, 0.0]
    fit = dseams.mean_squared_displacement_fit(
        _wrap(np.cumsum(steps, axis=0), cell),
        dt=dt,
        cell=cell,
        max_lag=80,
        axis=AXIS,
        t_start=0.25,
        t_end=2.0,
    )
    assert fit.d_axial == pytest.approx(d_axial, rel=0.05)
    assert fit.d_lateral == pytest.approx(d_lateral, rel=0.05)
    assert fit.d_total == pytest.approx((d_axial + 2.0 * d_lateral) / 3.0, rel=0.05)
    assert fit.alpha == pytest.approx(1.0, abs=0.05)


def test_motion_along_the_axis_has_no_lateral_part():
    positions = (ALONG * np.arange(12.0)[:, None])[:, None, :]
    result = dseams.mean_squared_displacement(
        positions, dt=1.0, cell=[50.0, 50.0, 50.0], axis=AXIS
    )
    _close(result.lateral, 0.0, atol=1e-24)
    _close(result.axial, result.total)
    assert result.total[-1] == pytest.approx(121.0)


def test_unwrapped_coordinates_need_no_cell():
    unwrapped = _ballistic()
    wrapped = _wrap(unwrapped, TILTED)
    with_cell = dseams.mean_squared_displacement(wrapped, dt=0.2, cell=TILTED)
    without = dseams.mean_squared_displacement(iter(unwrapped), dt=0.2)
    _close(without.total, with_cell.total)
    _close(without.axial, with_cell.axial)
    # Wrapped coordinates without their cell jump at every face they cross.
    jumping = dseams.mean_squared_displacement(wrapped, dt=0.2)
    assert np.abs(jumping.total - with_cell.total).max() > 1.0


def test_each_frame_has_its_own_cell():
    unwrapped = _ballistic()
    scale = 1.0 + 0.01 * np.sin(0.2 * np.arange(len(unwrapped)))
    cells = TILTED * scale[:, None]
    wrapped = np.stack([_wrap(xyz, cell) for xyz, cell in zip(unwrapped, cells)])
    result = dseams.mean_squared_displacement(wrapped, dt=0.2, cell=cells, axis=AXIS)
    truth = dseams.mean_squared_displacement(unwrapped, dt=0.2, axis=AXIS)
    _close(result.total, truth.total)
    _close(result.axial, truth.axial)
    fixed = dseams.mean_squared_displacement(wrapped, dt=0.2, cell=TILTED, axis=AXIS)
    assert np.abs(fixed.total - truth.total).max() > 1e-3


def test_lags_and_origins_can_be_limited():
    rng = np.random.default_rng(7)
    positions = np.cumsum(rng.normal(size=(11, 4, 3)), axis=0)
    every = dseams.mean_squared_displacement(positions, dt=0.5)
    short = dseams.mean_squared_displacement(positions, dt=0.5, max_lag=3)
    _close(short.total, every.total[:4])
    np.testing.assert_array_equal(short.lag_time, [0.0, 0.5, 1.0, 1.5])
    sparse = dseams.mean_squared_displacement(positions, dt=0.5, origin_stride=4)
    np.testing.assert_array_equal(
        sparse.n_origins, [sum(o + lag <= 10 for o in (0, 4, 8)) for lag in range(11)]
    )
    moved = positions[4:] - positions[:-4]
    expected = np.mean(np.sum(moved[[0, 4]] ** 2, axis=2))
    assert sparse.total[4] == pytest.approx(expected, rel=1e-13)


def test_fit_without_two_moved_lags_has_no_exponent():
    # The first lag moves by 1e-11 and is left out of the logarithmic fit.
    positions = np.array([[[0.0, 0.0, 0.0]], [[1e-11, 0.0, 0.0]], [[2.0, 0.0, 0.0]]])
    fit = dseams.mean_squared_displacement_fit(
        positions, dt=1.0, origin_stride=10, axis=(1.0, 0.0, 0.0), t_end=2.0
    )
    assert np.isnan(fit.alpha)
    assert fit.d_total == pytest.approx(1.0 / 3.0, abs=1e-12)
    assert fit.d_axial == pytest.approx(1.0, abs=1e-12)


def test_default_fit_window():
    # One origin, so the curve is the squared distance from the first frame. It
    # grows by 6 per lag up to the fifth of ten lags and faster after it.
    squared = np.array(
        [0.0, 6.0, 12.0, 18.0, 24.0, 30.0, 90.0, 180.0, 300.0, 440.0, 600.0]
    )
    positions = np.sqrt(squared)[:, None, None] * ALONG
    fit = dseams.mean_squared_displacement_fit(positions, dt=0.5, origin_stride=20)
    assert fit.d_total == pytest.approx(2.0, rel=1e-12)
    assert fit.alpha == pytest.approx(1.0, abs=1e-12)
    # Two lags are too few for that window, and the fit takes both of them.
    positions = np.sqrt([0.0, 1.0, 3.0])[:, None, None] * ALONG
    fit = dseams.mean_squared_displacement_fit(positions, dt=1.0, origin_stride=20)
    assert fit.d_total == pytest.approx(2.0 / 6.0, rel=1e-12)


def test_one_frame_has_no_displacement():
    frame = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    result = dseams.mean_squared_displacement([frame], dt=0.25, cell=[10.0, 10.0, 10.0])
    assert result.lag_time.tolist() == [0.0]
    assert result.total.tolist() == [0.0]
    assert result.n_origins.tolist() == [1]
    with pytest.raises(RuntimeError, match="at least two lag points"):
        dseams.mean_squared_displacement_fit([frame], dt=0.25)


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"positions": []}, ValueError, "positions hold no frame"),
        ({"positions": np.zeros((4, 3))}, ValueError, r"shape \(n, 3\)"),
        ({"positions": np.zeros((2, 0, 3))}, ValueError, r"shape \(n, 3\)"),
        (
            {"positions": [np.zeros((2, 3)), np.zeros((1, 3))]},
            ValueError,
            "frame 2 of positions has 1 rows and the first has 2",
        ),
        (
            {"positions": np.full((2, 1, 3), np.nan)},
            RuntimeError,
            "a coordinate is not finite",
        ),
        ({"dt": 0.0}, ValueError, "dt must be finite and > 0"),
        ({"dt": np.nan}, ValueError, "dt must be finite and > 0"),
        ({"origin_stride": 0}, ValueError, "origin_stride must be > 0"),
        ({"axis": (0.0, 0.0, 0.0)}, ValueError, "axis must not be zero"),
        ({"axis": (0.0, np.inf, 0.0)}, ValueError, "axis needs three finite numbers"),
        ({"axis": (0.0, 1.0)}, ValueError, "axis needs three finite numbers"),
        ({"cell": np.ones((2, 3))}, ValueError, "one cell or one cell per frame"),
        ({"cell": np.ones((4, 3))}, ValueError, "one cell or one cell per frame"),
        ({"cell": [1.0, 1.0]}, ValueError, "three lengths or nine"),
        ({"cell": [5.0, -5.0, 5.0]}, RuntimeError, "periodic box is invalid"),
    ],
)
def test_bad_arguments_are_refused(arguments, error, message):
    call = {"positions": np.zeros((3, 2, 3)), "dt": 1.0, **arguments}
    for function in (
        dseams.mean_squared_displacement,
        dseams.mean_squared_displacement_fit,
    ):
        with pytest.raises(error, match=message):
            function(**call)


@pytest.mark.parametrize("name", ["max_lag", "origin_stride"])
@pytest.mark.parametrize("value", [-1, -(2**63), 2**64])
def test_sizes_outside_the_range_are_refused(name, value):
    with pytest.raises(TypeError):
        dseams.mean_squared_displacement(np.zeros((3, 2, 3)), dt=1.0, **{name: value})


def test_lags_that_cannot_be_stored_are_refused():
    with pytest.raises(RuntimeError, match="max_lag is too large"):
        dseams.mean_squared_displacement(np.zeros((3, 2, 3)), dt=1.0, max_lag=2**64 - 1)


@pytest.mark.parametrize(
    "window, error, message",
    [
        ((np.nan, 1.0), ValueError, "fit window must be finite"),
        ((1.0, 0.5), RuntimeError, "invalid fit time window"),
        ((-1.0, 0.5), RuntimeError, "invalid fit time window"),
        ((0.1, 0.2), RuntimeError, "fewer than two lag points"),
    ],
)
def test_bad_fit_windows_are_refused(window, error, message):
    with pytest.raises(error, match=message):
        dseams.mean_squared_displacement_fit(
            np.zeros((5, 2, 3)), dt=1.0, t_start=window[0], t_end=window[1]
        )

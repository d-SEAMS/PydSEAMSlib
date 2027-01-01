# Copyright (c) d-SEAMS developers
"""Exercise periodic unwrapping through the installed Python extension."""

import numpy as np
import pytest

import pydseams as ds


def _wrap_triclinic(xyz: np.ndarray, box9: np.ndarray) -> np.ndarray:
    """Wrap (..., 3) Cartesian coordinates into primary restricted-triclinic cell."""
    ox, oy, oz, lx, ly, lz, xy, xz, yz = map(float, box9)
    sz = (xyz[..., 2] - oz) / lz
    sy = (xyz[..., 1] - oy - yz * sz) / ly
    sx = (xyz[..., 0] - ox - xy * sy - xz * sz) / lx
    sx -= np.floor(sx)
    sy -= np.floor(sy)
    sz -= np.floor(sz)
    out = np.empty_like(xyz)
    out[..., 0] = ox + lx * sx + xy * sy + xz * sz
    out[..., 1] = oy + ly * sy + yz * sz
    out[..., 2] = oz + lz * sz
    return out


def test_triclinic_and_time_varying_box_unwrapping_oracle():
    n_frames = 40
    n_mols = 5
    mols = np.repeat(np.arange(1, n_mols + 1, dtype=np.int32), 3)
    masses = np.tile([15.9994, 1.00794, 1.00794], n_mols)
    m_tot = 15.9994 + 2.0 * 1.00794

    rel = np.array(
        [[0.0, 0.0, 0.0], [0.75695, 0.0, 0.58588], [-0.75695, 0.0, 0.58588]],
        dtype=np.float64,
    )
    com_offset = (masses[:3, None] * rel).sum(axis=0) / m_tot

    rng = np.random.default_rng(2026)
    boxes = np.zeros((n_frames, 9), dtype=np.float64)
    for f in range(n_frames):
        # Slowly breathing triclinic box (NPT-like) where step << halfMin.
        scale = 1.0 + 0.01 * np.sin(0.2 * f)
        boxes[f] = [
            0.0,
            0.0,
            0.0,
            11.0 * scale,
            12.0 * scale,
            13.0 * scale,
            2.5,
            -1.5,
            2.0,
        ]

    s0 = rng.uniform(0.15, 0.85, size=(n_mols, 3))
    r0 = np.column_stack(
        [
            boxes[0, 3] * s0[:, 0] + boxes[0, 6] * s0[:, 1] + boxes[0, 7] * s0[:, 2],
            boxes[0, 4] * s0[:, 1] + boxes[0, 8] * s0[:, 2],
            boxes[0, 5] * s0[:, 2],
        ]
    )
    vel = np.array(
        [
            [1.6, -1.4, 1.8],
            [-1.9, 1.7, -1.5],
            [1.2, 2.0, -1.3],
            [-1.1, -1.6, 2.1],
            [2.2, 0.8, 1.5],
        ],
        dtype=np.float64,
    )

    # Construct true trajectory by integrating displacements and wrapping each frame.
    wrapped_atoms = np.zeros((n_frames, 3 * n_mols, 3), dtype=np.float64)
    true_com = np.zeros((n_frames, n_mols, 3), dtype=np.float64)
    for f in range(n_frames):
        for m in range(n_mols):
            o_pos = r0[m] + vel[m] * f
            true_com[f, m] = o_pos + com_offset
            for a in range(3):
                wrapped_atoms[f, 3 * m + a] = _wrap_triclinic(o_pos + rel[a], boxes[f])

    res = ds.unwrap_centres(wrapped_atoms, boxes, mol_ids=mols, masses=masses)
    assert np.array_equal(res.mol_ids, np.arange(1, n_mols + 1))
    assert np.allclose(res.centres, true_com, atol=1e-10)


_SKEWED_CELL = np.array(
    [
        0.0,
        0.0,
        0.0,
        18.03850526,
        10.63623724,
        11.40838967,
        -8.77049545,
        6.89505882,
        2.90161048,
    ]
)
_SKEWED_EUCLID_STEP = np.array([3.42737868, 3.53897334, -3.29810805])


def _rounded_fractional_image(delta: np.ndarray, box9: np.ndarray) -> np.ndarray:
    _ox, _oy, _oz, lx, ly, lz, xy, xz, yz = map(float, box9)
    h = np.array([[lx, xy, xz], [0.0, ly, yz], [0.0, 0.0, lz]])
    s = np.linalg.solve(h, delta)
    return h @ (s - np.round(s))


def test_skewed_triclinic_unwrap_takes_euclidean_image_across_cell_change():
    box0 = _SKEWED_CELL
    lx, ly = box0[3], box0[4]
    assert abs(box0[6]) <= lx / 2 and abs(box0[7]) <= lx / 2 and abs(box0[8]) <= ly / 2
    raw = np.array([-16.98407757, -4.19565342, 8.11028162])
    frac = _rounded_fractional_image(raw, box0)
    assert np.linalg.norm(frac - _SKEWED_EUCLID_STEP) == pytest.approx(lx, abs=1e-7)

    scale = 1.03
    box1 = box0.copy()
    box1[3:] *= scale
    boxes = np.stack([box0, box0, box1])
    u0 = np.array([4.1, 2.7, 5.3])
    u1 = u0 + _SKEWED_EUCLID_STEP
    u2 = u1 + scale * _SKEWED_EUCLID_STEP
    truth = np.stack([u0, u1, u2])[:, None, :]
    wrapped = np.stack([_wrap_triclinic(truth[f], boxes[f]) for f in range(3)])
    raw2 = wrapped[2, 0] - u1
    assert np.linalg.norm(
        _rounded_fractional_image(raw2, box1) - scale * _SKEWED_EUCLID_STEP
    ) == pytest.approx(scale * lx, abs=1e-7)

    out = ds.unwrap_positions(wrapped, boxes)
    assert np.allclose(out, truth, atol=1e-9)


def test_one_frame_keeps_its_coordinates():
    atoms = np.array(
        [[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [9.5, 5.0, 5.0], [0.5, 5.0, 5.0]]]
    )
    cell = [10.0, 10.0, 10.0]
    np.testing.assert_array_equal(ds.unwrap_positions(atoms, cell), atoms)
    centres = ds.unwrap_centres(atoms, cell, mol_ids=[7, 7, 3, 3])
    np.testing.assert_array_equal(centres.mol_ids, [7, 3])
    # The second molecule lies across a face of the cell, and so does its centre.
    expected = [[[2.5, 3.5, 4.5], [10.0, 5.0, 5.0]]]
    np.testing.assert_allclose(centres.centres, expected, rtol=1e-14)


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"positions": np.zeros((0, 2, 3))}, ValueError, "with frames and atoms"),
        ({"positions": np.zeros((3, 0, 3))}, ValueError, "with frames and atoms"),
        ({"positions": np.zeros((2, 3))}, ValueError, "with frames and atoms"),
        ({"positions": np.full((3, 2, 3), np.nan)}, RuntimeError, "is not finite"),
        ({"cell": np.ones((2, 3))}, ValueError, "one cell or one cell per frame"),
        ({"cell": [1.0, 1.0]}, ValueError, "three lengths or nine"),
        ({"cell": [5.0, -5.0, 5.0]}, RuntimeError, "periodic box is invalid"),
    ],
)
def test_bad_trajectories_are_refused(arguments, error, message):
    call = {"positions": np.zeros((3, 2, 3)), "cell": [5.0, 5.0, 5.0], **arguments}
    with pytest.raises(error, match=message):
        ds.unwrap_positions(**call)
    with pytest.raises(error, match=message):
        ds.unwrap_centres(**call, mol_ids=[1, 1])


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"mol_ids": [1]}, ValueError, "one integer per atom"),
        ({"mol_ids": [1.0, 1.0]}, ValueError, "one integer per atom"),
        ({"mol_ids": [2**31, 1]}, ValueError, "supported integer range"),
        ({"masses": [1.0]}, ValueError, "one value per atom"),
        ({"masses": [1.0, 0.0]}, RuntimeError, "masses must be finite and positive"),
        ({"masses": [1.0, np.nan]}, RuntimeError, "masses must be finite and positive"),
    ],
)
def test_bad_molecules_are_refused(arguments, error, message):
    call = {"mol_ids": [1, 1], **arguments}
    with pytest.raises(error, match=message):
        ds.unwrap_centres(np.zeros((3, 2, 3)), [5.0, 5.0, 5.0], **call)

# Copyright (c) d-SEAMS developers
"""Rows of a trajectory follow the atom IDs, whatever the order of the lines."""

import numpy as np
import pytest

import pydseams as dseams

EDGE = 12.0
CUBE = "ITEM: BOX BOUNDS pp pp pp\n" + 3 * f"0 {EDGE}\n"
IDS = np.arange(1, 13)
MOLECULES = np.repeat([1, 2, 3, 4], 3)
TYPES = np.tile([2, 1, 1], 4)
TURNS = np.array([0.35, -0.2, 0.5, 0.1])


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


def _moving_waters(n_frames):
    """Unwrapped atoms of four waters that drift, and turn about their dipoles."""
    time = np.arange(n_frames)
    start = np.array([[2, 2, 6], [7, 2, 6], [2, 7, 6], [7, 7, 6]], dtype=float)
    drift = np.array(
        [[0.9, 0.1, -0.3], [-0.7, 0.5, 0.2], [0.2, -0.8, 0.6], [0.4, 0.4, -0.9]]
    )
    oxygen = start + time[:, None, None] * drift
    angle = np.outer(time, TURNS)
    arm = np.stack([np.cos(angle), np.sin(angle), np.zeros_like(angle)], axis=-1)
    along = np.array([0.0, 0.0, 0.586])
    sites = [oxygen, oxygen + 0.757 * arm + along, oxygen - 0.757 * arm + along]
    return np.stack(sites, axis=2).reshape(n_frames, 12, 3)


def _numbers(values):
    return " ".join(f"{value:.17g}" for value in values)


def _write_dump(
    path, positions, *, ids=IDS, mols=MOLECULES, types=TYPES, orders=None, box=CUBE
):
    """Write a dump. Identities and the box are given once or for each frame."""
    shape = positions.shape[:2]
    names = [np.broadcast_to(column, shape) for column in (ids, mols, types)]
    boxes = [box] * shape[0] if isinstance(box, str) else box
    with open(path, "w") as out:
        for frame, xyz in enumerate(positions):
            order = range(shape[1]) if orders is None else orders[frame]
            out.write(f"ITEM: TIMESTEP\n{frame}\nITEM: NUMBER OF ATOMS\n{len(order)}\n")
            out.write(boxes[frame] + "ITEM: ATOMS id mol type x y z\n")
            for atom in order:
                name = " ".join(str(column[frame, atom]) for column in names)
                out.write(f"{name} {_numbers(xyz[atom])}\n")
    return path


@pytest.mark.parametrize(
    "ids", [IDS, 1000 + 7 * np.arange(12)], ids=["counted", "gaps"]
)
def test_the_order_of_the_lines_does_not_matter(tmp_path, ids):
    truth = _moving_waters(8)
    wrapped = truth % EDGE
    rng = np.random.default_rng(2026)
    orders = [rng.permutation(12) for _ in truth]
    assert len({tuple(order) for order in orders}) == len(truth)
    path = _write_dump(tmp_path / "mixed.lammpstrj", wrapped, ids=ids, orders=orders)

    data = dseams.read_trajectory(path)
    np.testing.assert_array_equal(data.atom_ids, ids)
    np.testing.assert_array_equal(data.mol_ids, MOLECULES)
    np.testing.assert_array_equal(data.types, TYPES)
    _close(data.positions, wrapped)
    _close(data.cells, np.tile([0, 0, 0, EDGE, EDGE, EDGE, 0, 0, 0], (8, 1)))

    # Every atom starts inside the cell, so unwrapping returns the true paths.
    paths = dseams.unwrap_positions(data.positions, data.cells)
    _close(paths, truth)
    centres = dseams.unwrap_centres(data.positions, data.cells, mol_ids=data.mol_ids)
    np.testing.assert_array_equal(centres.mol_ids, [1, 2, 3, 4])
    _close(centres.centres, truth.reshape(8, 4, 3, 3).mean(axis=2))
    moved = dseams.mean_squared_displacement(data.positions, dt=0.5, cell=data.cells)
    known = dseams.mean_squared_displacement(truth, dt=0.5)
    _close([moved.total, moved.axial], [known.total, known.axial])
    assert known.total[1] > 0.1

    # The hydrogens turn at a constant rate about dipoles that keep their direction.
    oxygen, first, second = paths[:, ::3], paths[:, 1::3], paths[:, 2::3]
    across = dseams.reorientation(first - second, dt=0.5)
    _close(across.c1, np.cos(np.outer(np.arange(8), TURNS)).mean(axis=1))
    assert across.c1[4] < 0.9
    _close(dseams.reorientation(first + second - 2 * oxygen, dt=0.5).c1, np.ones(8))


@pytest.mark.parametrize(
    "column, frame, atoms, value, message",
    [
        ("ids", 2, [4], [99], "frame 3 has other atom IDs than frame 1"),
        ("ids", 1, [4], [4], "frame 2 holds atom ID 4 twice"),
        ("types", 1, [4], [3], "atom 5 has type 3 in frame 2 and 1 in frame 1"),
        # The two atoms trade places, so the frame holds the same molecules.
        ("mols", 1, [0, 3], [2, 1], "atom 1 has molecule ID 2 in frame 2 and 1 in"),
    ],
)
def test_a_changed_identity_is_refused(tmp_path, column, frame, atoms, value, message):
    identity = {"ids": IDS, "mols": MOLECULES, "types": TYPES}
    changed = np.tile(identity[column], (3, 1))
    changed[frame, atoms] = value
    wrapped = _moving_waters(3) % EDGE
    path = _write_dump(tmp_path / "changed.lammpstrj", wrapped, **{column: changed})
    with pytest.raises(ValueError, match=message):
        dseams.read_trajectory(path)
    # A frame outside the window is not compared.
    window = {"stride": 2} if frame == 1 else {"stop": 2}
    data = dseams.read_trajectory(path, **window)
    _close(data.positions, np.delete(wrapped, frame, axis=0))


def test_a_missing_atom_is_refused(tmp_path):
    orders = [range(12), range(12), range(11)]
    path = _write_dump(
        tmp_path / "short.lammpstrj", _moving_waters(3) % EDGE, orders=orders
    )
    # The first frame of the window sets the identity.
    with pytest.raises(ValueError, match="frame 3 has other atom IDs than frame 2"):
        dseams.read_trajectory(path, start=1)


def test_a_window_of_frames(tmp_path):
    wrapped = _moving_waters(9) % EDGE
    path = _write_dump(tmp_path / "window.lammpstrj", wrapped)
    data = dseams.read_trajectory(path, start=1, stop=7, stride=2)
    _close(data.positions, wrapped[1:7:2])
    assert data.cells.shape == (3, 9)
    _close(dseams.read_trajectory(path, start=6, stop=100).positions, wrapped[6:])
    with pytest.raises(ValueError, match="the window holds none of the 9 frames"):
        dseams.read_trajectory(path, start=9)
    with pytest.raises(ValueError, match="the window holds none of the 9 frames"):
        dseams.read_trajectory(path, start=4, stop=4)


def test_atoms_of_one_type(tmp_path, tip4p):
    wrapped = _moving_waters(3) % EDGE
    path = _write_dump(tmp_path / "waters.lammpstrj", wrapped)
    data = dseams.read_trajectory(path, atom_type=2)
    np.testing.assert_array_equal(data.atom_ids, IDS[::3])
    np.testing.assert_array_equal(data.types, [2, 2, 2, 2])
    _close(data.positions, wrapped[:, ::3])
    with pytest.raises(RuntimeError, match="frame has no atoms"):
        dseams.read_trajectory(path, atom_type=7)
    assert dseams.read_trajectory(tip4p, atom_type=2, stop=1).positions.shape[1] == 250


def test_a_tilted_cell_that_changes(tmp_path):
    # LAMMPS writes the bounds of the tilted box, then its tilt factors.
    cells = np.array(
        [
            [-1.5, 2.0, 0.25, 11.0, 12.0, 13.0, 2.5, -1.5, 2.0],
            [-1.4, 1.9, 0.5, 11.2, 11.9, 13.1, -2.5, 1.5, -2.0],
        ]
    )
    boxes = []
    for x, y, z, lx, ly, lz, xy, xz, yz in cells:
        shifts = (0.0, xy, xz, xy + xz)
        rows = [
            (x + min(shifts), x + lx + max(shifts), xy),
            (y + min(0.0, yz), y + ly + max(0.0, yz), xz),
            (z, z + lz, yz),
        ]
        lines = "".join(_numbers(row) + "\n" for row in rows)
        boxes.append("ITEM: BOX BOUNDS xy xz yz pp pp pp\n" + lines)
    truth = _moving_waters(2)
    path = _write_dump(tmp_path / "tilted.lammpstrj", truth, box=boxes)
    data = dseams.read_trajectory(path)
    _close(data.cells, cells)
    _close(data.positions, truth)


def test_dumps_without_identity_columns(tmp_path):
    path = tmp_path / "plain.lammpstrj"
    head = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n3\n" + CUBE
    path.write_text(head + "ITEM: ATOMS type x y z\n2 1 1 1\n1 2 1 1\n1 1 2 1\n")
    data = dseams.read_trajectory(path)
    np.testing.assert_array_equal(data.atom_ids, [1, 2, 3])
    np.testing.assert_array_equal(data.mol_ids, [1, 2, 3])
    np.testing.assert_array_equal(data.types, [2, 1, 1])


@pytest.mark.parametrize(
    "window",
    [{"start": -1}, {"stop": -1}, {"stride": 0}, {"start": True}, {"stride": 1.5}],
)
def test_bad_windows_are_refused(tip4p, window):
    with pytest.raises(ValueError, match="start and stop must be nonnegative"):
        dseams.read_trajectory(tip4p, **window)


@pytest.mark.parametrize("atom_type", [0, -1, True, 1.5, "2"])
def test_bad_atom_types_are_refused(tip4p, atom_type):
    with pytest.raises(ValueError, match="atom_type must be a positive LAMMPS type"):
        dseams.read_trajectory(tip4p, atom_type=atom_type)


def test_a_missing_file_is_refused(tmp_path):
    with pytest.raises(RuntimeError, match="cannot read path"):
        dseams.read_trajectory(tmp_path / "absent.lammpstrj")

"""Periodic Voronoi geometry through the installed Python bindings."""

import numpy as np
import pytest

import pydseams


def test_periodic_faces_and_result_lifetime():
    frame = pydseams.Frame.from_arrays([[0.3, 0.0, 2.8]], [3.0, 3.0, 3.0])
    cells = frame.voronoi()
    volumes = cells.volumes
    faces = cells.cell_faces(0)
    np.testing.assert_allclose(volumes, [27.0])
    np.testing.assert_allclose(cells.surface_areas, [54.0])
    np.testing.assert_array_equal(cells.neighbours[faces], np.zeros(6, dtype=int))
    np.testing.assert_allclose(cells.face_areas[faces], np.full(6, 9.0))
    np.testing.assert_array_equal(np.abs(cells.shifts[faces]).sum(axis=1), np.ones(6))
    for face in range(faces.start, faces.stop):
        vertices = cells.face_vertices(face)
        assert vertices.shape == (4, 3)
        np.testing.assert_allclose(vertices @ cells.shifts[face], np.full(4, 1.5))
    assert not volumes.flags.writeable
    del cells, frame
    np.testing.assert_allclose(volumes, [27.0])


def test_periodic_voronoi_on_pydseams_frames():
    frame = pydseams.Frame.from_arrays([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]], [6.0] * 3)
    cells = frame.voronoi()
    np.testing.assert_allclose(cells.volumes, [108.0, 108.0])
    for site in range(2):
        neighbours = cells.neighbours[cells.cell_faces(site)]
        assert np.count_nonzero(neighbours == 1 - site) == 2
    with pytest.raises(IndexError, match="out of range"):
        cells.cell_faces(2)


def test_frame_and_array_voronoi_use_the_same_triclinic_cell():
    positions = np.array([[4.2, -5.0, 4.7], [6.0, -3.5, 5.3], [7.1, -2.7, 4.8]])
    box = (4.0, -5.0, 4.0, 5.0, 4.0, 3.0, 1.0, -0.5, 0.25)
    frame = pydseams.Frame.from_arrays(
        positions,
        [6.5, 4.25, 3.0, 1.0, -0.5, 0.25],
        box_low=[3.5, -5.0, 4.0],
    )
    actual = frame.voronoi()
    expected = pydseams.voronoi(positions, box)
    np.testing.assert_allclose(actual.volumes, expected.volumes)
    np.testing.assert_allclose(actual.volumes.sum(), 60.0)
    np.testing.assert_array_equal(actual.neighbours, expected.neighbours)
    np.testing.assert_array_equal(actual.shifts, expected.shifts)


def test_small_seed_can_reach_long_periodic_axis():
    frame = pydseams.Frame.from_arrays([[0.3, 0.0, 2.8]], [3.0, 3.0, 30.0])
    cells = frame.voronoi(seed_radius=1.25)
    np.testing.assert_allclose(cells.volumes, [270.0])
    assert len(cells.face_areas) == 6

# Copyright (c) d-SEAMS developers

import numpy as np
import pytest

import pydseams as ds


def test_primitive_rings_symmetrize_csr():
    offsets = np.array([0, 4, 4, 5, 6, 6], dtype=np.int32)
    columns = np.array([0, 1, 1, 3, 1, 2], dtype=np.int32)
    assert ds.primitive_rings(offsets, columns, max_size=6) == [[0, 1, 2, 3]]
    assert ds.primitive_rings(offsets, columns, max_size=3) == []
    assert ds.primitive_rings([0], []) == []


def test_primitive_rings_exclude_a_cycle_with_a_shortcut():
    assert ds.primitive_rings([0, 3, 4, 5, 5], [1, 2, 3, 2, 3]) == [
        [0, 1, 2],
        [0, 2, 3],
    ]


@pytest.mark.parametrize(
    "offsets, columns", [([0, 1], [-1]), ([0, 1], [2]), ([0, 2, 1], [0])]
)
def test_primitive_rings_reject_invalid_csr(offsets, columns):
    with pytest.raises(ValueError):
        ds.primitive_rings(offsets, columns)


@pytest.mark.parametrize("max_size", [2, 13])
def test_primitive_rings_reject_invalid_size_limits(max_size):
    with pytest.raises(ValueError):
        ds.primitive_rings([0], [], max_size=max_size)

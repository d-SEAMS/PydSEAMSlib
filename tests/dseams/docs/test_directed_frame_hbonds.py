# Copyright (c) d-SEAMS developers
"""Directed edges from the public Frame retain donor and acceptor identities."""

import numpy as np
import pytest

import pydseams as ds


def two_waters(reverse=False):
    hydrogens = (
        [[6.0, 5.0, 5.0], [5.0, 4.0, 5.0], [8.8, 5.0, 5.0], [7.8, 6.0, 5.0]]
        if reverse
        else [[4.0, 5.0, 5.0], [5.0, 4.0, 5.0], [6.8, 5.0, 5.0], [7.8, 6.0, 5.0]]
    )
    return ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        numbers=[8, 8],
        mol_ids=[10, 20],
        hydrogen_positions=hydrogens,
        hydrogen_mol_ids=[10, 10, 20, 20],
    )


def test_directed_pairs_follow_donor_role():
    first = two_waters().directed_hbonds()
    second = two_waters(reverse=True).directed_hbonds()
    np.testing.assert_array_equal(first, [[2, 1]])
    np.testing.assert_array_equal(second, [[1, 2]])
    curve = ds.hbond_lifetime([first, second], dt=1.0, directed=True)
    np.testing.assert_array_equal(curve.intermittent, [1.0, 0.0])
    np.testing.assert_array_equal(curve.continuous, [1.0, 0.0])


def test_directed_pair_crosses_periodic_cell():
    frame = ds.from_arrays(
        [[0.4, 5.0, 5.0], [17.6, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        mol_ids=[1, 2],
        hydrogen_positions=[[18.6, 5.0, 5.0]],
        hydrogen_mol_ids=[2],
    )
    np.testing.assert_array_equal(frame.directed_hbonds(), [[2, 1]])


def test_directed_pairs_select_donor_and_acceptor_types():
    frame = ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        numbers=[8, 7],
        mol_ids=[10, 20],
        hydrogen_positions=[[6.0, 5.0, 5.0]],
        hydrogen_mol_ids=[10],
    )
    np.testing.assert_array_equal(frame.directed_hbonds([8], [7]), [[1, 2]])
    assert not frame.directed_hbonds([7], [8])


def test_directed_pair_crosses_skew_cell():
    frame = ds.from_arrays(
        [[5.0, 0.4, 5.0], [8.0, 17.6, 5.0]],
        [23.0, 20.0, 20.0, 3.0, 0.0, 0.0],
        mol_ids=[1, 2],
        hydrogen_positions=[[8.0, 18.6, 5.0]],
        hydrogen_mol_ids=[2],
    )
    np.testing.assert_array_equal(frame.directed_hbonds(), [[2, 1]])


def test_directed_pairs_count_each_ordered_heavy_pair_once():
    frame = ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        mol_ids=[1, 2],
        hydrogen_positions=[[6.0, 5.0, 5.1], [6.0, 5.0, 4.9]],
        hydrogen_mol_ids=[1, 1],
    )
    assert frame.directed_hbonds() == [[1, 2]]


def test_directed_pairs_require_hydrogens():
    frame = ds.from_arrays([[5.0, 5.0, 5.0]], [20.0, 20.0, 20.0])
    with pytest.raises(ValueError, match="hydrogen coordinates"):
        frame.directed_hbonds()

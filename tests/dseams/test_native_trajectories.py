# Copyright (c) d-SEAMS developers
"""Trajectory reading and signature-cage checks on seams-core fixtures."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from pydseams import _native as dseams
from pydseams._native import _core


def engine_root() -> Path:
    env = os.environ.get("SEAMS_CORE_SRC")
    root = (
        Path(env)
        if env
        else Path(__file__).resolve().parents[2] / "subprojects" / "seams-core"
    )
    if not (root / "include" / "seams.h").is_file():
        raise RuntimeError(f"include/seams.h was not found under {root}")
    return root


def test_read_known_trajectories() -> None:
    root = engine_root()
    expect = {
        "input/traj/ice1h.lammpstrj": 128,
        "input/traj/genice_sI.lammpstrj": 46,
        "input/xyz/configuration.xyz": 256,
    }
    for rel, count in expect.items():
        path = root / rel
        if not path.is_file():
            pytest.fail(f"missing {rel}")
        frame = dseams.Frame()
        assert frame._read(os.fsencode(path), 1, -1) == count
        assert frame.count() == count
        if path.suffix == ".lammpstrj":
            assert _core._path_nframes(os.fsencode(path)) >= 1


def test_signature_on_si() -> None:
    path = engine_root() / "input/traj/genice_sI.lammpstrj"
    frame = dseams.Frame()
    frame._read(os.fsencode(path), 1, 1)
    n_cages, n_atoms = frame._signature("512", 3.5, 0, dseams.CUTOFF)
    assert n_cages == 2
    assert n_atoms == 40

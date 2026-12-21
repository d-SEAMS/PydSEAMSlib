"""The Python methods use the same shell conventions on both frame types."""

import numpy as np
import pytest

from pydseams import Frame, _native


def frames(x):
    xyz = np.zeros((len(x), 3))
    xyz[:, 0] = x
    yield Frame.from_arrays(xyz, [64.0] * 3, numbers=np.arange(len(x)) % 2 + 1)
    native = _native.Frame()
    native.set_frame(xyz, [-2, -1, 0, 64, 64, 64, 0, 0, 0])
    yield native


def test_four_nearest_uses_an_inclusive_radius():
    for frame in frames([0, 1, 2, 3, 4, 5]):
        assert np.isnan(frame.tetrahedral_q(np.nextafter(4.0, 0.0))[0])
        assert frame.tetrahedral_q(4.0)[0] == pytest.approx(-3.0, abs=2e-15)
        assert frame.tetrahedral_q(None)[0] == pytest.approx(-3.0, abs=2e-15)


def test_local_structure_index_keeps_the_first_exterior_site_in_dense_shells():
    for frame in frames([*range(15), 16, 20]):
        # Thirteen unit gaps and one gap of two. The radius 16 is exterior.
        assert frame.local_structure_index(16.0)[0] == pytest.approx(
            13 / 196, abs=1e-16
        )
        assert frame.local_structure_index(4.0)[0] == 0.0
        assert np.isnan(frame.local_structure_index(1.0)[0])
        assert np.isnan(frame.local_structure_index(21.0)[0])


def test_coincident_bonds_have_no_angle():
    for frame in frames([0, 0, 1, 2, 3, 4]):
        assert np.isnan(frame.tetrahedral_q(None)[:2]).all()


@pytest.mark.parametrize(
    "bad_cutoff",
    [
        0,
        -1.0,
        True,
        np.bool_(True),
        np.array(True),
        "3.5",
        float("nan"),
        float("inf"),
        [3.5],
    ],
)
def test_water_order_rejects_invalid_cutoffs(bad_cutoff):
    for frame in frames([0, 1, 2, 3, 4, 5]):
        with pytest.raises(ValueError, match="cutoff"):
            frame.tetrahedral_q(bad_cutoff)
        with pytest.raises(ValueError, match="cutoff"):
            frame.local_structure_index(bad_cutoff)


def test_lsi_rejects_none_cutoff_and_small_or_nonperiodic_frames():
    for frame in frames([0, 1, 2, 3, 4, 5]):
        with pytest.raises(ValueError, match="cutoff"):
            frame.local_structure_index(None)

    for frame in frames([0.0, 1.0]):
        assert np.isnan(frame.tetrahedral_q(None)).all()
        assert np.isnan(frame.local_structure_index(3.7)).all()

    periodic = Frame.from_arrays(np.zeros((5, 3)), [64.0] * 3)
    nonperiodic = Frame(cloud=periodic.cloud, periodic=False)
    with pytest.raises(ValueError, match="periodic"):
        nonperiodic.tetrahedral_q()
    with pytest.raises(ValueError, match="periodic"):
        nonperiodic.local_structure_index()

import numpy as np
import pytest
from test_features import _cubic_diamond

from pydseams.adapters import IceStates, ice_states
from pydseams.features import STATE_IC, STATE_WATER


class _Particles:
    def __init__(self, pos, types):
        self.positions = pos
        self.particle_types = types
        self.props = {}

    def create_property(self, name, data):
        self.props[name] = np.asarray(data)


class _Data:
    def __init__(self, pos, types, cell):
        self.particles = _Particles(pos, types)
        self.particles_ = self.particles
        self.cell = cell


def test_ovito_modifier_paints_a_cubic_lattice_and_skips_other_types():
    pos, cell = _cubic_diamond(4)
    guest = np.array([[0.7, 0.7, 0.7]])
    allpos = np.vstack([pos, guest])
    types = np.array([1] * len(pos) + [2])
    ovcell = np.column_stack([np.diag(cell), np.zeros(3)])
    data = _Data(allpos, types, ovcell)
    ice_states(0, data, oxygen_type=1, cutoff=3.5)
    out = data.particles.props["Ice state"]
    assert out.shape == (len(pos) + 1,)
    assert out[-1] == -1
    assert (out[:-1] == STATE_IC).mean() > 0.9
    assert (out[:-1] != STATE_WATER).all() or (out[:-1] == STATE_WATER).sum() < len(
        pos
    ) // 10


def test_ovito_cell_box_uses_dump_bound_spans_for_tilt():
    from pydseams.adapters._ovito import _cell_box

    # OVITO columns: a=(10,0,0), b=(2,8,0), c=(1,1,6), origin=0
    h = np.array(
        [
            [10.0, 2.0, 1.0, 0.0],
            [0.0, 8.0, 1.0, 0.0],
            [0.0, 0.0, 6.0, 0.0],
        ]
    )
    box, box_low = _cell_box(h)
    xy, xz, yz = 2.0, 1.0, 1.0
    xmin = min(0.0, xy, xz, xy + xz)
    xmax = max(0.0, xy, xz, xy + xz)
    ymin = min(0.0, yz)
    ymax = max(0.0, yz)
    assert box == [10.0 + xmax - xmin, 8.0 + ymax - ymin, 6.0, xy, xz, yz]
    assert box_low == [xmin, ymin, 0.0]


@pytest.mark.parametrize("lies", ["straight", "tilted", "left-handed", "half turn"])
def test_ovito_modifier_turns_the_positions_with_the_cell(lies):
    from pydseams.adapters._ovito import _upright

    pos, cell = _cubic_diamond(4)
    columns = np.diag(np.asarray(cell, dtype=float))
    turn, _ = np.linalg.qr([[1.0, 2.0, 3.0], [0.0, 1.0, 4.0], [5.0, 6.0, 0.0]])
    turn = turn * np.sign(np.linalg.det(turn))
    if lies == "tilted":
        # A quarter of the edge is a lattice vector: the crystal is the same.
        columns[0, 1:] = cell[0] / 4.0
    elif lies == "left-handed":
        columns = columns[:, [1, 0, 2]]
    elif lies == "half turn":
        # Every edge stays on its axis, two of them point the other way.
        turn = np.diag([1.0, -1.0, -1.0])
    corner = np.array([3.0, -2.0, 5.0])
    ovcell = turn @ np.column_stack([columns, corner])
    before = ovcell.copy()
    data = _Data((pos + corner) @ turn.T, np.ones(len(pos), dtype=int), ovcell)
    ice_states(0, data, cutoff=3.5)
    assert (data.particles.props["Ice state"] == STATE_IC).all()
    assert np.array_equal(data.particles.positions, (pos + corner) @ turn.T)
    assert np.array_equal(ovcell, before)

    # Each atom keeps its place in the cell, as fractions of the edges.
    upright, back = _upright(ovcell)
    sites = data.particles.positions.T
    np.testing.assert_allclose(
        np.linalg.solve(upright[:, :3], back @ sites - upright[:, 3:]),
        np.linalg.solve(ovcell[:, :3], sites - ovcell[:, 3:]),
        atol=1e-12,
    )


def test_mdanalysis_ice_states_over_a_two_frame_lattice():
    mda = pytest.importorskip("MDAnalysis")
    pos, cell = _cubic_diamond(4)
    n = len(pos)
    u = mda.Universe.empty(n, trajectory=True)
    u.add_TopologyAttr("names", ["O"] * n)
    u.add_TopologyAttr("types", ["O"] * n)
    from MDAnalysis.coordinates.memory import MemoryReader

    coords = np.array([pos, pos], dtype=np.float32)
    dims = np.array(
        [[cell[0], cell[1], cell[2], 90.0, 90.0, 90.0]] * 2, dtype=np.float32
    )
    u.trajectory = MemoryReader(coords, dimensions=dims)
    an = IceStates(u.atoms, cutoff=3.5).run()
    assert an.results.states.shape == (2, n)
    assert (an.results.states[0] == STATE_IC).mean() > 0.9
    assert an.results.features.shape[0] == 2
    assert "n_ic" in an.results.names or any("ic" in s for s in an.results.names)

import pytest

from pydseams import iter_trajectory, read
from pydseams.io import _cell_vectors_are_rows


class _TransposedCell:
    """A readcon frame whose cell matrix has rows and columns exchanged."""

    def __init__(self, frame):
        self._frame = frame

    def __getattr__(self, name):
        return getattr(self._frame, name)

    @property
    def metadata(self):
        entries = dict(self._frame.metadata)
        entries["lattice_vectors"] = [
            list(row) for row in zip(*entries["lattice_vectors"])
        ]
        return entries


@pytest.fixture(params=["installed", "other"])
def cell_layout(request, monkeypatch):
    """The cell layout of the installed readcon, then the one of the other releases."""
    if request.param == "installed":
        return
    import readcon

    read_chemfiles = readcon.read_chemfiles
    rows = _cell_vectors_are_rows(readcon.__version__)
    monkeypatch.setattr(readcon, "__version__", "0.27.2" if rows else "0.27.3")
    monkeypatch.setattr(
        readcon,
        "read_chemfiles",
        lambda *args, **kwargs: map(_TransposedCell, read_chemfiles(*args, **kwargs)),
    )


@pytest.mark.parametrize(
    ("version", "rows"),
    [
        ("0.23.2", False),
        ("0.27.2", False),
        ("0.27.3", True),
        ("0.28.0-rc.1", True),
        ("1.0.0", True),
    ],
)
def test_cell_layout_follows_the_readcon_release(version, rows):
    assert _cell_vectors_are_rows(version) is rows


def test_unreadable_readcon_version_is_refused():
    with pytest.raises(RuntimeError, match="readcon version"):
        _cell_vectors_are_rows("unknown")


def test_topologized_water_sites(tmp_path):
    sites = [
        (1, "WAT", "O", 0.50),
        (1, "WAT", "H1", 0.59),
        (2, "WAT", "O", 0.78),
        (2, "WAT", "H1", 0.69),
        (3, "ION", "NA", 0.90),
    ]
    gro = tmp_path / "sites.gro"
    with gro.open("w") as f:
        for step in range(2):
            f.write(f"water t= {step}.0\n{len(sites)}\n")
            for i, (resid, resname, name, x) in enumerate(sites, 1):
                f.write(
                    f"{resid:5d}{resname:<5}{name:>5}{i:5d}{x + step * 0.01:8.3f}{0.5:8.3f}{0.5:8.3f}\n"
                )
            f.write("   2.00000   2.00000   2.00000\n")
    options = {"atom_name": "O", "residue_name": "WAT", "hydrogen_names": ("H1",)}
    frames = list(iter_trajectory(gro, **options))
    assert len(frames) == 2
    assert frames[0].positions[0][0] == pytest.approx(5.0)
    assert frames[1].positions[0][0] == pytest.approx(5.1)
    assert frames[0].n_atoms == 2
    assert [p.molID for p in frames[0].cloud.pts] == [1, 2]
    assert 2 in list(frames[0].hbonds[0])[1:]
    assert read(gro, frame=2, **options).positions == frames[1].positions


def test_xtc_selection_preserves_tilt_and_frame_numbers(tmp_path, cell_layout):
    import struct

    import numpy as np

    # XTC stores at most nine sites as uncompressed XDR coordinate triples.
    # Both off-diagonal terms and the raw atom ordering must survive selection.
    cell = [2.0, 0.0, 0.0, 0.4, 2.0, 0.0, 0.1, 0.2, 2.0]
    sites = [("SOLX", "OW"), ("SOL", "OW"), ("SOL", "HW1"), ("SOL", "HW2")]
    gro = tmp_path / "water.gro"
    records = [
        f"{1 if r == 'SOLX' else 2:5d}{r:<5}{a:>5}{i:5d}{0.2:8.3f}{0.2:8.3f}{0.2:8.3f}"
        for i, (r, a) in enumerate(sites, 1)
    ]
    gro.write_text(
        "\n".join(["labelled sites", "4", *records, "2 2 2 0 0 .4 0 .1 .2", ""])
    )
    xtc = tmp_path / "water.xtc"
    with xtc.open("wb") as stream:
        for i in range(68):
            xyz = [
                0.9,
                0.9,
                0.9,
                0.5 + i * 0.001,
                0.5,
                0.5,
                0.6,
                0.5,
                0.5,
                0.5,
                0.6,
                0.5,
            ]
            stream.write(struct.pack(">3if9fi12f", 1995, 4, i, i * 0.5, *cell, 4, *xyz))
    opts = {
        "topology": gro,
        "residue_name": "SOL",
        "atom_name": "OW",
        "hydrogen_names": ("HW1", "HW2"),
    }
    frames = list(iter_trajectory(xtc, start=1, stop=68, stride=2, **opts))
    assert [f.frame for f in frames] == list(range(2, 69, 2))
    assert all(f.n_atoms == 1 and f._h_cloud.nop == 2 for f in frames)
    assert np.allclose(frames[-1].positions, [[5.67, 5.0, 5.0]])
    assert np.allclose(list(frames[-1].cloud.box)[3:], [4.0, 1.0, 2.0])


def test_incomplete_named_hydrogens(tmp_path):
    sites = [(1, "O"), (1, "H1"), (1, "H2"), (2, "O"), (2, "H1")]
    path = tmp_path / "incomplete.gro"
    atoms = [
        f"{resid:5d}{'WAT':<5}{name:>5}{i:5d}{0.5:8.3f}{0.5:8.3f}{0.5:8.3f}"
        for i, (resid, name) in enumerate(sites, 1)
    ]
    path.write_text("\n".join(["incomplete WAT", "5", *atoms, "2 2 2", ""]))
    with pytest.raises(ValueError, match="H2"):
        list(iter_trajectory(path, atom_name="O", hydrogen_names=("H1", "H2")))

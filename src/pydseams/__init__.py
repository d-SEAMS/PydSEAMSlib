"""d-SEAMS Python front end.

Install the ``pydseamslib`` distribution and import ``pydseams``.
:class:`~pydseams.frame.Frame` represents one configuration from a
trajectory, coordinates, or ASE. The remaining functions analyse
arrays and frame sequences.

Load a frame from coordinates and classify ice::

    import pydseams as ds
    a = 2.75 * 4 / 3**0.5
    basis = (
        (0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5),
        (0.25, 0.25, 0.25), (0.75, 0.75, 0.25),
        (0.75, 0.25, 0.75), (0.25, 0.75, 0.75),
    )
    xyz = [
        [(i + x) * a, (j + y) * a, (k + z) * a]
        for i in range(3) for j in range(3) for k in range(3)
        for x, y, z in basis
    ]
    frame = ds.from_arrays(xyz, [3 * a, 3 * a, 3 * a])
    print(frame.chill_plus())
    print(frame.cages())

ASE ``Atoms`` work the same way::

    frame = ds.from_ase(atoms)          # default: oxygen
    atoms = frame.to_ase()
"""

from . import config
from ._citations import enable_atexit_citations as _enable_atexit_citations
from ._citations import format_bibtex as _format_bibtex

_enable_atexit_citations()
from ._native import (
    HbondLifetime,
    HbondLifetimeFit,
    MeanSquaredDisplacement,
    MeanSquaredDisplacementFit,
    Reorientation,
    ReorientationFit,
    UnwrappedCentres,
    VoronoiCells,
    hbond_lifetime,
    hbond_lifetime_fit,
    mean_squared_displacement,
    mean_squared_displacement_fit,
    num_threads,
    reorientation,
    reorientation_fit,
    set_num_threads,
    unwrap_centres,
    unwrap_positions,
    voronoi,
)
from ._yoda import SiteFamily, SiteKind, SiteTable
from ._yoda import parseSiteSpec as _parse_site_spec
from .bond_network import primitive_rings
from .frame import (
    CageMatches,
    CageScore,
    ContactPairs,
    DensityProfile,
    DomainStats,
    Frame,
    IceCounts,
    read,
)
from .io import (
    TrajectoryArrays,
    available_readers,
    has_chemfiles,
    has_readcon,
    iter_trajectory,
    read_trajectory,
)

__version__ = "2.20.4"

# Drop-in name used in the 2.0 docs and tests
Trajectory = Frame


def citation_bibtex(include_always=True):
    """BibTeX entries of the papers recorded in this process.

    :meth:`~pydseams.frame.Frame.chill_plus` and
    :attr:`~pydseams.frame.Frame.rings` record the papers of their methods.

    Parameters
    ----------
    include_always : bool, optional
        Include the d-SEAMS paper, which applies to every analysis.
        Default ``True``.

    Returns
    -------
    str
        The d-SEAMS paper first, then one entry for each recorded method.
        Blank lines separate the entries.
    """
    return _format_bibtex(include_always)


def parse_site_spec(spec):
    """Read a :class:`SiteTable` from text.

    Parameters
    ----------
    spec : str
        Comma-separated ``type=kind`` entries such as
        ``"1=cationHead,2=anion"``, where ``type`` is a LAMMPS type and
        ``kind`` a member of :class:`SiteKind`. The entry
        ``family=name`` sets a member of :class:`SiteFamily`.

    Returns
    -------
    SiteTable
        Site kind of each listed type. The other types are ``unspecified``.

    Raises
    ------
    ValueError
        If an entry is not ``key=value``, a type is not an integer, or a
        kind or family does not exist.
    """
    return _parse_site_spec(spec)


def from_ase(atoms, select="O", cutoff=None, bonded="auto"):
    """Build a :class:`~pydseams.frame.Frame` from an ASE ``Atoms``.

    Parameters
    ----------
    atoms : ase.Atoms
        Configuration with a nonsingular cell periodic in all three directions.
    select : str, int or sequence, optional
        Chemical symbol or atomic number of the species to analyse.
        Default ``"O"``. ``None`` keeps every atom. A sequence such as
        ``("O", "Na", "Cl")`` keeps the listed species and analyses the
        first, so ions stay in the cloud for
        :func:`pydseams.features.ion_environment`.
    cutoff : float, optional
        Neighbour cutoff in Angstroms. Default ``SEAMS_CUTOFF`` or ``3.5``.
    bonded : {"auto", "hbond", "cutoff"}, optional
        Graph for rings. ``"auto"`` uses hydrogen bonds when the
        ``Atoms`` contain H and the selected analysis cloud excludes H;
        otherwise it uses the cutoff neighbour list. Explicit ``"hbond"``
        also requires a heavy-atom selection.

    Returns
    -------
    Frame
        Analysable oxygen (or selected-species) configuration.

    Raises
    ------
    ImportError
        If ASE is not installed (``pip install 'pydseamslib[ase]'``).
    TypeError
        If ``atoms`` is not an ASE ``Atoms``.
    ValueError
        If the cell is singular, is not fully periodic, or ``select`` matches
        no atom, or if ``bonded="hbond"`` selects hydrogen.
    """
    return Frame.from_ase(
        atoms,
        select=select,
        cutoff=config.cutoff() if cutoff is None else cutoff,
        bonded=bonded,
    )


def from_mdanalysis(universe, select="all"):
    """Build a frame from the active snapshot of an MDAnalysis object.

    Parameters
    ----------
    universe : MDAnalysis.Universe or MDAnalysis.AtomGroup
        Positions and a three-dimensional periodic cell.
    select : str, optional
        MDAnalysis selection applied to the supplied universe or group.

    Returns
    -------
    Frame
        Selected positions and the periodic cell.
    """
    from ._native import from_mdanalysis as _coordinates

    positions, box = _coordinates(universe, select)
    ox, oy, oz, lx, ly, lz, xy, xz, yz = box
    xlo = min(0.0, xy, xz, xy + xz)
    xhi = max(0.0, xy, xz, xy + xz)
    spans = (lx + xhi - xlo, ly + abs(yz), lz, xy, xz, yz)
    return Frame.from_arrays(
        positions, spans, box_low=(ox + xlo, oy + min(0.0, yz), oz)
    )


def from_arrays(
    positions,
    cell,
    numbers=None,
    cutoff=None,
    bonded="cutoff",
    *,
    mol_ids=None,
    hydrogen_positions=None,
    hydrogen_mol_ids=None,
    box_low=None,
):
    """Build a :class:`~pydseams.frame.Frame` from coordinates and box lengths.

    Parameters
    ----------
    positions : sequence of (x, y, z)
        Cartesian coordinates, shape ``(N, 3)``.
    cell : sequence of float
        Three orthorhombic box lengths or six LAMMPS restricted-triclinic
        bound spans and tilts.
    numbers : sequence of int, optional
        Per-atom type codes stored as ``c_type``. Default ``1`` for
        every particle.
    cutoff : float, optional
        Neighbour cutoff in Angstroms. Default ``SEAMS_CUTOFF`` or ``3.5``.
    bonded : {"auto", "hbond", "cutoff"}, optional
        Graph for rings. Default ``"cutoff"``.
    box_low : sequence of float, optional
        Box origin. Default ``(0, 0, 0)``.
    mol_ids : sequence of int, optional
        Molecule ID for each analysed atom. Defaults to 1 through N.
    hydrogen_positions : sequence of (x, y, z), optional
        Hydrogen coordinates in the same Cartesian frame as positions.
    hydrogen_mol_ids : sequence of int, optional
        Parent molecule IDs, one per hydrogen. Required with hydrogen_positions.

    Returns
    -------
    Frame

    Raises
    ------
    ValueError
        If ``positions`` is empty or ``cell`` is not three or six values.
    """
    return Frame.from_arrays(
        positions,
        cell,
        numbers=numbers,
        cutoff=config.cutoff() if cutoff is None else cutoff,
        bonded=bonded,
        box_low=box_low,
        mol_ids=mol_ids,
        hydrogen_positions=hydrogen_positions,
        hydrogen_mol_ids=hydrogen_mol_ids,
    )


def from_chemfiles(path, frame=1, **kwargs):
    """Build a :class:`~pydseams.frame.Frame` through chemfiles.

    Parameters
    ----------
    path : path-like
        Trajectory chemfiles can read (PDB, GRO, DCD, ...).
    frame : int, optional
        1-indexed frame. Default ``1``.
    **kwargs
        Forwarded to :meth:`Frame.from_chemfiles` (``cutoff``,
        ``bonded``, ``atom_type``, ``type_filter``).

    Returns
    -------
    Frame

    Raises
    ------
    RuntimeError
        If this build of seams-core did not link chemfiles.
    """
    return Frame.from_chemfiles(path, frame=frame, **kwargs)


def from_con(path, frame=1, **kwargs):
    """Build a :class:`~pydseams.frame.Frame` from an eOn ``.con`` file.

    Parameters
    ----------
    path : path-like
        eOn ``.con`` trajectory.
    frame : int, optional
        1-indexed frame. Default ``1``.
    **kwargs
        Forwarded to :meth:`Frame.from_con` (``cutoff``, ``bonded``,
        ``atom_type``).

    Returns
    -------
    Frame

    Raises
    ------
    RuntimeError
        If this build of seams-core did not link readcon-core.
    """
    return Frame.from_con(path, frame=frame, **kwargs)


def from_xyz(path, **kwargs):
    """Build a :class:`~pydseams.frame.Frame` from an XYZ file.

    Parameters
    ----------
    path : path-like
        XYZ structure.
    **kwargs
        Forwarded to :meth:`Frame.from_xyz` (``cutoff``, ``bonded``,
        ``atom_type``).

    Returns
    -------
    Frame

    Raises
    ------
    RuntimeError
        If this build of seams-core has no ``readXYZ``.
    """
    return Frame.from_xyz(path, **kwargs)


def to_solvis(frame, expand_box=True):
    """Wrap a :class:`~pydseams.frame.Frame` as a ``solvis.System``.

    Parameters
    ----------
    frame : Frame
        Configuration to view. Converted through :meth:`Frame.to_ase`.
    expand_box : bool, optional
        Passed to ``solvis.system.System``. Default ``True``.

    Returns
    -------
    solvis.system.System

    Raises
    ------
    ImportError
        If solvis is not installed (``pip install 'pydseamslib[solvis]'``).
    """
    from .solvis import to_solvis as _to

    return _to(frame, expand_box=expand_box)


__all__ = [
    "CageMatches",
    "CageScore",
    "ContactPairs",
    "DensityProfile",
    "DomainStats",
    "Frame",
    "HbondLifetime",
    "HbondLifetimeFit",
    "IceCounts",
    "MeanSquaredDisplacement",
    "MeanSquaredDisplacementFit",
    "Reorientation",
    "ReorientationFit",
    "SiteFamily",
    "SiteKind",
    "SiteTable",
    "Trajectory",
    "TrajectoryArrays",
    "UnwrappedCentres",
    "VoronoiCells",
    "__version__",
    "available_readers",
    "citation_bibtex",
    "from_arrays",
    "from_ase",
    "from_chemfiles",
    "from_con",
    "from_mdanalysis",
    "from_xyz",
    "has_chemfiles",
    "has_readcon",
    "hbond_lifetime",
    "hbond_lifetime_fit",
    "iter_trajectory",
    "mean_squared_displacement",
    "mean_squared_displacement_fit",
    "num_threads",
    "parse_site_spec",
    "primitive_rings",
    "read",
    "read_trajectory",
    "reorientation",
    "reorientation_fit",
    "set_num_threads",
    "to_solvis",
    "unwrap_centres",
    "unwrap_positions",
    "voronoi",
]

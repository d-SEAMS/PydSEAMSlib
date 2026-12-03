=========================
Analyse NumPy coordinates
=========================


Build a periodic ice Ic crystal from coordinates, classify each oxygen,
and compare the local order with the rings and cages. The example uses
only oxygen positions and constructs the cutoff graph from distances.

.. code:: bash

    python -m pip install pydseamslib

Build and classify the unit cell
--------------------------------

Use the eight fractional coordinates of the diamond cubic unit cell.
A nearest-neighbour distance of 2.75 Å sets the cell edge. Convert the
fractional coordinates to Cartesian coordinates in angstroms before
passing them and the three box lengths to ``pydseams.from_arrays``.

.. code:: python

    import math

    import numpy as np
    import pydseams as ds

    oxygen_spacing = 2.75
    edge = 4 * oxygen_spacing / math.sqrt(3)
    sites = np.array([
        [0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5],
        [0.25, 0.25, 0.25], [0.75, 0.75, 0.25],
        [0.75, 0.25, 0.75], [0.25, 0.75, 0.75],
    ])
    cutoff = 3.5
    unit_cell = ds.from_arrays(sites * edge, [edge] * 3, cutoff=cutoff)
    counts = unit_cell.chill_plus()
    q6 = np.asarray(unit_cell.steinhardt(6)["ql"])
    assert unit_cell.n_atoms == counts.cubic == 8
    assert abs(q6.mean() - 0.628539) < 1e-5
    assert all(len(row) - 1 == 4 for row in unit_cell.neighbor_list)
    print(f"Cubic oxygens: {counts.cubic}")
    print(f"Mean local q6: {q6.mean():.6f}")

::

    Cubic oxygens: 8
    Mean local q6: 0.628539

Each oxygen has four neighbours within 3.5 Å. The first entry of each
neighbour row is the centre oxygen's ID, so subtract one when counting
neighbours. ``chill_plus()`` returns a population histogram.
``steinhardt(6)["ql"]`` gives the local value for each oxygen in frame order.

Count rings and cages in a supercell
------------------------------------

Tile the cell three times along each axis. Each side of the supercell
exceeds twice the 3.5 Å cutoff, so each pair in the ring and cage graph
has one periodic image within the cutoff.

.. code:: python

    repetitions = 3
    translations = np.indices((repetitions,) * 3).reshape(3, -1).T
    positions = ((translations[:, None, :] + sites) * edge).reshape(-1, 3)
    box = [repetitions * edge] * 3
    crystal = ds.from_arrays(positions, box, cutoff=cutoff)

    rings = crystal.ring_census(6, graph="cutoff")
    cages = crystal.cages(seeded=False)
    pentagonal = crystal.cages_by_signature("512", edge="none")
    shell = crystal.shell_symmetry()

    assert rings == {6: 432}
    assert (cages.n_ih, cages.n_ic, cages.n_water) == (0, 216, 0)
    assert len(pentagonal) == 0
    assert np.all(shell == 1)
    print(f"Six-membered rings: {rings[6]}")
    print(f"Oxygens in double-diamond cages: {cages.n_ic}")
    print(f"Cages with twelve pentagonal faces: {len(pentagonal)}")

::

    Six-membered rings: 432
    Oxygens in double-diamond cages: 216
    Cages with twelve pentagonal faces: 0

The ring census reports unique rings through size six. The count
``cages.n_ic`` is the number of oxygens belonging to double-diamond cages.
The separate signature query looks for a cage with twelve pentagonal
faces, a motif absent from this crystal. A shell label of ``1`` indicates
local ice Ic symmetry.

Use coordinates already in ASE
------------------------------

Install the ASE extra with ``python -m pip install 'pydseamslib[ase]'``.
Pass a periodic ASE ``Atoms`` object to ``pydseams.from_ase``. This example
converts the supercell to ASE and applies the OVITO CHILL+ rule.

.. code:: python

    from ase import Atoms

    atoms = Atoms("O" * len(positions), positions=positions, cell=box, pbc=True)
    ase_frame = ds.from_ase(atoms, cutoff=cutoff)
    assert ase_frame.n_atoms == len(atoms)
    assert ase_frame.chill_plus(rule="ovito").cubic == 216

For more examples, see `Primitive rings <rings.rst>`_ and
`Bond-orientational order parameters <order-parameters.rst>`_.

References
----------

The d-SEAMS software paper describes the structural analyses
:cite:p:`goswamiDSEAMSDeferredStructural2020`. The incremental ring and cage
work describes how these analyses carry across frames
:cite:p:`goswamiDSEAMSIncremental`. The CHILL+ classification follows
:cite:t:`Nguyen2015`.

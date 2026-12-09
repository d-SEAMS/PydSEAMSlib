=====================================
Native array bindings for maintainers
=====================================


This page describes the implementation adapters used by the engine tests. For a user-facing analysis, use `the Python API <python.rst>`_.

Analyse a single frame
----------------------

These calls run directly against ``pip install pydseamslib``, in a box
three cells wide so that topological cage and primitive-ring calls are
not clipped by the minimum-image cutoff:

.. code:: python

    import math

    from pydseams import _native as dseams
    import numpy as np

    edge = 2.75 * 4.0 / math.sqrt(3.0)
    sites = (
        (0, 0, 0),
        (0.5, 0.5, 0),
        (0.5, 0, 0.5),
        (0, 0.5, 0.5),
        (0.25, 0.25, 0.25),
        (0.75, 0.75, 0.25),
        (0.75, 0.25, 0.75),
        (0.25, 0.75, 0.75),
    )
    positions = np.array(
        [
            [(i + x) * edge, (j + y) * edge, (k + z) * edge]
            for i in range(3)
            for j in range(3)
            for k in range(3)
            for x, y, z in sites
        ]
    )
    box = (3 * edge, 3 * edge, 3 * edge)
    labels, counts = dseams.chill_plus(positions, box)
    q4, q6 = dseams.q4q6(positions, box)
    offsets, cols = dseams.neighbours(positions, box)
    sizes, symmetry, hist, fraction = dseams.rings(positions, box)
    per_atom, (n_hex, n_cubic, n_water, n_both) = dseams.cages(positions, box)
    n_cages, n_atoms = dseams.signature_cages(positions, box, spec="512")
    shell = dseams.symmetry(positions, box)
    assert len(labels) == 216 and int(counts.sum()) == 216
    assert len(q4) == 216 and len(q6) == 216
    assert len(offsets) == 217
    assert n_hex + n_cubic + n_water + n_both == 216
    assert (n_cages, n_atoms) == (0, 0)
    assert len(shell) == 216

``dseams.cages`` returns a per-atom code and ``(n_hex, n_cubic, n_water, n_both)``.
``dseams.signature_cages`` counts closed polyhedra whose ring census
matches ``spec`` and returns ``(n_cages, n_atoms)``. ``dseams.symmetry``
returns the shell label: ``0`` ice Ih, ``1`` ice Ic, ``2`` stacking-disordered,
and ``-1`` otherwise.

``box`` accepts three lengths or nine LAMMPS numbers (``ox, oy, oz, lx, ly, lz, xy, xz, yz``).
``dseams.PUBLISHED`` (``"paper"``) averages :math:`q_{lm}` over the four closest
neighbours; ``dseams.OVITO`` (``"ovito"``) averages :math:`q_{lm}` over every
neighbour inside the cutoff. ``dseams.CUTOFF`` and ``dseams.MUTUAL`` select
the neighbour graph for ``chill_plus`` and ``neighbours``. ``dseams.cages``
and ``dseams.signature_cages`` take a graph name (``"seeded"`` or
``"cutoff"``). ``dseams.symmetry`` takes ``shell_rmsd`` (default ``0.12``), a
scale-free residual ceiling. ``dseams.set_num_threads`` and
``dseams.num_threads`` configure OpenMP threads. ``dseams.version`` returns
the engine version.
``dseams.Frame.set_frame`` stores one configuration and ``dseams.Frame.count``
returns the number of points.

Unwrap a trajectory
-------------------

Use ``unwrap_positions`` for atom coordinates and ``unwrap_centres`` for
molecular centres. Supply
positions in angstroms in the same atom order in every frame.

.. code:: python

    from pydseams import unwrap_positions

    wrapped = [[[9.0, 2.0, 2.0]], [[1.0, 2.0, 2.0]], [[3.0, 2.0, 2.0]]]
    xyz = unwrap_positions(wrapped, (10.0, 10.0, 10.0))
    print(xyz[:, 0, 0].tolist())

The particle crosses the periodic boundary once. The unwrapped x
coordinates are ``[9.0, 11.0, 13.0]``.

For ``unwrap_centres(positions, cell, mol_ids=..., masses=...)``, pass one
molecule ID per atom. Omit the masses for geometric centres. The result
contains ``mol_ids`` in order of first appearance and ``centres`` with shape
``(n_frames, n_molecules, 3)``.

Adapters and utilities
----------------------

``dseams.from_ase(atoms)`` rotates an ASE cell into the LAMMPS frame and
returns ``(positions, box)`` where ``box`` is the nine-number cell vector.
``dseams.from_mdanalysis(universe, select="all")`` reads
``universe.dimensions`` and atom positions into the same format.

``cages``, ``signature_cages``, and ``symmetry`` use the compiled
language-frame API.
``chill_plus``, ``q4q6``, ``neighbours``, ``rings``, and ``dseams.Frame`` call
``libseams``.

Symbol reference
----------------

``CUTOFF``
~~~~~~~~~~

- **Purpose**: Graph id of the cutoff neighbour list (``0``).

- **Parameters**: none

- **Returns**: Integer constant.

- **Units**: dimensionless

``MUTUAL``
~~~~~~~~~~

- **Purpose**: Graph id of the mutual k-nearest neighbour list (``1``).

- **Parameters**: none

- **Returns**: Integer constant.

- **Units**: dimensionless

``OVITO``
~~~~~~~~~

- **Purpose**: CHILL+ rule (``1``) that averages :math:`q_{lm}` over every neighbour inside the cutoff.

- **Parameters**: none

- **Returns**: Integer constant.

- **Units**: dimensionless

``PUBLISHED``
~~~~~~~~~~~~~

- **Purpose**: CHILL+ rule (``0``) that averages :math:`q_{lm}` over the four closest neighbours.

- **Parameters**: none

- **Returns**: Integer constant.

- **Units**: dimensionless

``dseams.Frame``
~~~~~~~~~~~~~~~~

- **Purpose**: Single-snapshot handle holding coordinates and box dimensions for in-place ``dseams`` classifiers.

- **Parameters**: none

- **Returns**: A ``dseams.Frame`` instance.

- **Ownership**: Owns its underlying C ``seams_system`` and frees it on destruction.

- **Errors**: Methods raise ``RuntimeError`` with the engine error string when a C call fails.

``dseams.Frame.set_frame``
~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Store positions and a simulation cell on a ``dseams.Frame``. ``positions`` has shape (n, 3). ``box`` is 3 edge lengths or 9 LAMMPS numbers.

- **Parameters**: ``positions``, ``box``

- **Returns**: ``None``.

- **Ownership**: Copies coordinates into the frame's ``seams_system``.

- **Errors**: Raises ``ValueError`` if ``box`` is not 3 or 9 numbers; ``RuntimeError`` if the C call fails.

- **Units**: coordinates in angstrom

``dseams.Frame.count``
~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Number of points stored on a ``dseams.Frame``.

- **Parameters**: ``self``

- **Returns**: Atom count (``int``).

- **Units**: dimensionless count

``dseams.Frame.chill_plus``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: CHILL+ labels and nine population counts for the frame.

- **Parameters**: ``self``, ``cutoff=3.5`` (float), ``graph=CUTOFF`` (int), ``rule=PUBLISHED`` (int)

- **Returns**: ``(labels, counts)`` (``tuple`` of NumPy arrays owned by the caller).

- **Errors**: ``RuntimeError`` on engine failure.

- **Units**: ``cutoff`` in angstrom

``dseams.Frame.q4q6``
~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Local Steinhardt :math:`q_4` and :math:`q_6` on the cutoff shell.

- **Parameters**: ``self``, ``cutoff=3.5`` (float)

- **Returns**: ``(q4, q6)`` (``tuple`` of NumPy arrays owned by the caller).

- **Errors**: ``RuntimeError`` on engine failure.

- **Units**: ``cutoff`` in angstrom; ``q4`` and ``q6`` are dimensionless

``dseams.Frame.neighbours``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: CSR neighbour list of a ``dseams.Frame``, omitting self entries.

- **Parameters**: ``self``, ``cutoff=3.5`` (float), ``graph=CUTOFF`` (int)

- **Returns**: ``(offsets, columns)`` (``tuple`` of NumPy arrays owned by the caller).

- **Errors**: ``RuntimeError`` on engine failure.

- **Units**: ``cutoff`` in angstrom

``dseams.Frame.rings``
~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Primitive ring sizes, symmetry labels, size histogram, and six-ring fraction.

- **Parameters**: ``self``, ``cutoff=3.5`` (float), ``max_depth=6`` (int)

- **Returns**: ``(sizes, symmetry, histogram, fraction)`` (``tuple``).

- **Errors**: ``RuntimeError`` on engine failure.

- **Units**: ``cutoff`` in angstrom

``cages``
~~~~~~~~~

- **Purpose**: Score hexagonal and double-diamond cage membership.
  ``graph`` is the string ``"seeded"`` (default) or ``"cutoff"``.

- **Parameters**: ``positions``, ``box``, ``cutoff=3.5``, ``graph="seeded"``, ``k=4``

- **Returns**: ``(per_atom, (n_hex, n_cubic, n_water, n_both))``.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom; counts are dimensionless

``chill_plus``
~~~~~~~~~~~~~~

- **Purpose**: Label each atom with CHILL+.

- **Parameters**: ``positions``, ``box``, ``rule=PUBLISHED``, ``graph=CUTOFF``, ``cutoff=3.5``

- **Returns**: ``(labels, counts)`` NumPy arrays owned by the caller.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom

``from_ase``
~~~~~~~~~~~~

- **Purpose**: Convert an ASE ``Atoms`` object into positions and a 9-element LAMMPS cell vector.

- **Parameters**: ``atoms``

- **Returns**: ``(positions, box)`` NumPy arrays.

- **Errors**: ``ValueError`` on degenerate cell vectors.

- **Units**: positions and box lengths in angstrom

``from_mdanalysis``
~~~~~~~~~~~~~~~~~~~

- **Purpose**: Extract positions and a 9-element LAMMPS cell vector from an MDAnalysis universe or atom group.

- **Parameters**: ``universe``, ``select="all"``

- **Returns**: ``(positions, box)`` NumPy arrays.

- **Errors**: ``ValueError`` if ``dimensions`` has fewer than 6 values or zero volume.

- **Units**: positions in angstrom; cell angles in degrees

``neighbours``
~~~~~~~~~~~~~~

- **Purpose**: Build a cutoff or mutual k-nearest neighbour list as CSR arrays.

- **Parameters**: ``positions``, ``box``, ``cutoff=3.5``, ``graph=CUTOFF``

- **Returns**: ``(offsets, columns)`` NumPy arrays.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom

``num_threads``
~~~~~~~~~~~~~~~

- **Purpose**: Query the OpenMP thread count used by ``dseams``.

- **Parameters**: none

- **Returns**: Integer thread count.

- **Units**: dimensionless thread count

``set_num_threads``
~~~~~~~~~~~~~~~~~~~

- **Purpose**: Set the process-global OpenMP thread count for ``dseams`` (``0`` restores the library default).

- **Parameters**: ``n`` (int)

- **Returns**: ``None``.

- **Units**: dimensionless thread count

``q4q6``
~~~~~~~~

- **Purpose**: Local Steinhardt :math:`q_4` and :math:`q_6` on the cutoff shell.

- **Parameters**: ``positions``, ``box``, ``cutoff=3.5``

- **Returns**: ``(q4, q6)`` NumPy arrays.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom; ``q4`` and ``q6`` are dimensionless

``rings``
~~~~~~~~~

- **Purpose**: Compute primitive-ring sizes, symmetry, histogram, and six-ring fraction.

- **Parameters**: ``positions``, ``box``, ``cutoff=3.5``, ``max_depth=6``

- **Returns**: ``(sizes, symmetry, histogram, fraction)``.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom; ``max_depth`` is dimensionless

``signature_cages``
~~~~~~~~~~~~~~~~~~~

- **Purpose**: Count closed cages matching a ring-census specification string.
  ``spec`` defaults to ``"512"``. ``graph`` is the string ``"cutoff"`` by default.

- **Parameters**: ``positions``, ``box``, ``spec="512"``, ``cutoff=3.5``, ``graph="cutoff"``

- **Returns**: ``(n_cages, n_atoms)`` tuple of integers.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates and ``cutoff`` in angstrom

``symmetry``
~~~~~~~~~~~~

- **Purpose**: Shell classification code (``0`` Ih, ``1`` Ic, ``2`` stacking-disordered, ``-1`` other).

- **Parameters**: ``positions``, ``box``, ``shell_rmsd=0.12``

- **Returns**: Integer NumPy array of length ``n_atoms``.

- **Errors**: ``ValueError`` on invalid ``box``; ``RuntimeError`` on engine failure.

- **Units**: coordinates in angstrom; ``shell_rmsd`` is a dimensionless scale-free residual ceiling

``version``
~~~~~~~~~~~

- **Purpose**: Return the underlying engine version string.

- **Parameters**: none

- **Returns**: Version string (``str``).

``userframe.Frame``
~~~~~~~~~~~~~~~~~~~

- **Purpose**: File-backed frame handle backed by ``libseams_lang``.

- **Parameters**: ``native``, ``symbols=None``, ``cutoff=3.5``

- **Ownership**: Owns the ``seams_frame`` pointer; ``close()`` or deletion frees it.

``userframe.read``
~~~~~~~~~~~~~~~~~~

- **Purpose**: Read one trajectory frame with ``seams_frame_read``.

- **Parameters**: ``filename``, ``frame=1``, ``atom_type=None``, ``all_atoms=False``, ``\*\*kwargs``.
  Extra keywords are ignored.

- **Returns**: A ``userframe.Frame``.

- **Errors**: ``RuntimeError`` on I/O or parser failure.

``userframe.from_ase``
~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Create a ``userframe.Frame`` from an ASE ``Atoms`` selection.

- **Parameters**: ``atoms``, ``select="O"``, ``cutoff=None``, ``bonded="auto"``

- **Returns**: A ``userframe.Frame``.

- **Errors**: ``TypeError`` if ``atoms`` has no positions; ``ValueError`` if ``select`` matches nothing.

``userframe.Frame.n_atoms``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Number of atoms stored on the frame.

- **Returns**: Integer atom count.

``userframe.Frame.positions``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Copy of the atomic coordinates stored on the frame.

- **Returns**: ``(n, 3)`` NumPy float64 array in angstrom.

``userframe.Frame.box``
~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Simulation cell stored on the frame.

- **Returns**: Three edge lengths, or nine LAMMPS numbers when tilts are non-zero, in angstrom.

``userframe.Frame.chill_plus``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: CHILL+ histogram for this frame.

- **Parameters**: ``self``, ``graph="cutoff"``

- **Returns**: ``userframe.IceCounts`` mapping label name to population count.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.cages``
~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Hexagonal and double-diamond cage membership.

- **Parameters**: ``self``, ``seeded=True``, ``k=4``, ``ring_adjacent=False``

- **Returns**: ``userframe.CageScore``.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.cages_by_signature``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Enumerate closed polyhedra matching a ring-census signature.

- **Parameters**: ``self``, ``signature``, ``max_ring_size=None``, ``edge=None``

- **Returns**: List of dicts (``{"signature": ..., "vertices": [...]}``) with ``.n_atoms`` giving the distinct vertex count.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.steinhardt``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Local :math:`q_l` and Lechner-Dellago averaged :math:`\bar{q}_l`.

- **Parameters**: ``self``, ``order_l=6``

- **Returns**: Dictionary with ``"ql"`` and ``"ql_bar"`` lists.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.ring_census``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Primitive-ring counts grouped by ring size.

- **Parameters**: ``self``, ``max_size=8``, ``graph=None``

- **Returns**: Dictionary ``{size: count}`` (zero counts omitted).

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.rdf_2d``
~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: In-plane 2D radial distribution function :math:`g(r)`.

- **Parameters**: ``self``, ``output_dir``, ``cutoff=12.0``, ``binwidth=0.05``

- **Returns**: ``(radii, values)`` lists; also writes output under ``output_dir``.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.monolayer_rings``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Quasi-2D monolayer ring counts and areal coverage.

- **Parameters**: ``self``, ``output_dir``, ``sheet_area``, ``max_depth=4``

- **Returns**: Dictionary ``{size: {"count": n, "coverage_xy": area}}``; writes ``topoMonolayer`` under ``output_dir``.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.find_prisms``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Quasi-1D prism census.

- **Parameters**: ``self``, ``output_dir="output/"``, ``max_depth=6``, ``shape_matching=False``

- **Returns**: List of ``{"size": ..., "perfect": ..., "imperfect": ...}`` rows.

- **Errors**: ``RuntimeError`` on engine failure.

``userframe.Frame.to_ase``
~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Convert this frame to an ASE ``Atoms`` object with ``ice_type``, ``hc``, and ``ddc`` arrays when computed.

- **Returns**: ``ase.Atoms``.

- **Errors**: ``ImportError`` when ASE is not installed.

``userframe.Frame.to_solvis``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Wrap the frame as a ``solvis.System`` via ``to_ase``.

- **Parameters**: ``expand_box=True``

- **Returns**: ``solvis.system.System``.

- **Errors**: ``ImportError`` when ``solvis-tools`` is not installed.

``userframe.to_solvis``
~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Wrap a ``userframe.Frame`` as a ``solvis.System`` via ``to_ase``.

- **Parameters**: ``frame``, ``expand_box=True``

- **Returns**: ``solvis.system.System``.

- **Errors**: ``ImportError`` when ``solvis-tools`` is not installed.

``userframe.Frame.close``
~~~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Free the underlying ``seams_frame`` handle immediately (safe to call multiple times).

- **Returns**: ``None``.

``userframe.IceCounts``
~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Dictionary subclass holding CHILL+ population counts; missing labels return ``0``.

``userframe.CageScore``
~~~~~~~~~~~~~~~~~~~~~~~

- **Purpose**: Per-atom hexagonal-cage (``hc``) and double-diamond-cage (``ddc``) boolean flags, with dimensionless count properties ``n_ih``, ``n_ic``, ``n_water``, and ``n_both``.

- **Parameters**: ``hc``, ``ddc``

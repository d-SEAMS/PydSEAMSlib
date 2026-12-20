==============
Python surface
==============


Quick lookup of ``Frame``, ``IceCounts``, ``CageScore``, ``DensityProfile``,
``ContactPairs``, ``DomainStats``, ``read``, the ASE helpers, and
``pydseams.features``.

See the :doc:`../api` for full signatures.

Frame
-----

``pydseams.frame.Frame`` is the single-snapshot handle. Load a LAMMPS
dump, an ASE ``Atoms``, or raw coordinate arrays, then call
classification, density, pairing, or domain methods. Prefer
``pydseams.io.read``, ``Frame.from_ase``, or ``Frame.from_arrays`` over
constructing ``Frame`` directly.

``Trajectory`` is an alias of ``Frame``.

Constructors
~~~~~~~~~~~~

.. table::

    +--------------------------+--------------------------------------------------------+
    | name                     | role                                                   |
    +==========================+========================================================+
    | ``Frame.from_file``      | LAMMPS dump; guesses type 2 then type 1                |
    +--------------------------+--------------------------------------------------------+
    | ``Frame.from_ase``       | ASE ``Atoms``; ``select="O"``, ``None``, or a sequence |
    +--------------------------+--------------------------------------------------------+
    | ``Frame.from_arrays``    | ``(N, 3)`` positions and box lengths or tilts          |
    +--------------------------+--------------------------------------------------------+
    | ``Frame.from_xyz``       | XYZ via ``yoda.readXYZ``                               |
    +--------------------------+--------------------------------------------------------+
    | ``Frame.from_chemfiles`` | PDB / GRO / DCD when chemfiles is linked               |
    +--------------------------+--------------------------------------------------------+
    | ``Frame.from_con``       | eOn ``.con`` when readcon-core is linked               |
    +--------------------------+--------------------------------------------------------+

Package-level aliases: ``pydseams.from_ase``, ``from_arrays``,
``from_xyz``, ``from_chemfiles``, ``from_con``.

``from_arrays(numbers=...)`` stores one integer type code per analysed
atom as ``c_type``. Use the same codes when selecting species in later
analyses.

``pydseams.iter_trajectory`` selects sites by residue and atom name
across multiple frames. For XTC and TRR, supply a matching labelled
topology and install the ``readcon`` extra. See
`Count hydrogen bonds in water <../tutorials/hydrogen-bonds.rst>`_
for an example with water oxygens and hydrogens.

Geometry and graphs
~~~~~~~~~~~~~~~~~~~

.. table::

    +---------------------+---------------------------------------------------------+
    | name                | role                                                    |
    +=====================+=========================================================+
    | ``n_atoms``         | analysed particle count (``cloud.nop``)                 |
    +---------------------+---------------------------------------------------------+
    | ``box``             | three lengths or six LAMMPS restricted-triclinic values |
    +---------------------+---------------------------------------------------------+
    | ``positions``       | list of ``(x, y, z)``                                   |
    +---------------------+---------------------------------------------------------+
    | ``neighbor_list``   | cutoff neighbour list (``yoda.neighListO``)             |
    +---------------------+---------------------------------------------------------+
    | ``hbonds``          | hydrogen-bond neighbour list                            |
    +---------------------+---------------------------------------------------------+
    | ``directed_hbonds`` | unique ordered donor–acceptor atom-ID pairs             |
    +---------------------+---------------------------------------------------------+
    | ``rings``           | primitive rings up to size 6                            |
    +---------------------+---------------------------------------------------------+
    | ``load_frame``      | reload a later frame from the same file                 |
    +---------------------+---------------------------------------------------------+

``box`` is three lengths for an orthorhombic frame. Triclinic frames use
dump bound spans followed by ``xy``, ``xz``, and ``yz`` tilts.

Classification
~~~~~~~~~~~~~~

.. table::

    +---------------------------+-------------------------------------------------------------------+
    | name                      | role                                                              |
    +===========================+===================================================================+
    | ``chill_plus``            | CHILL+ ice labels; no files written                               |
    +---------------------------+-------------------------------------------------------------------+
    | ``chill``                 | CHILL ice labels; no files written                                |
    +---------------------------+-------------------------------------------------------------------+
    | ``classify_chill_plus``   | alias of ``chill_plus``                                           |
    +---------------------------+-------------------------------------------------------------------+
    | ``classify_chill``        | alias of ``chill``                                                |
    +---------------------------+-------------------------------------------------------------------+
    | ``cages``                 | hexagonal / double-diamond membership; seeded hysteresis; ``k=4`` |
    +---------------------------+-------------------------------------------------------------------+
    | ``seeded_affiliation``    | seeded flags; ``ring_adjacent`` completes six-rings               |
    +---------------------------+-------------------------------------------------------------------+
    | ``cage_affiliation``      | cutoff-graph per-ring flags                                       |
    +---------------------------+-------------------------------------------------------------------+
    | ``ion_environment``       | first-shell ice class of every ion                                |
    +---------------------------+-------------------------------------------------------------------+
    | ``hydration_shell_rings`` | rings of the water network through each ion's shell, by size      |
    +---------------------------+-------------------------------------------------------------------+
    | ``guest_occupancy``       | guests placed in enumerated cages by periodic centroids           |
    +---------------------------+-------------------------------------------------------------------+
    | ``classify_topology``     | atoms named by one key library, or by several at different hops   |
    +---------------------------+-------------------------------------------------------------------+

``cages`` with ``seeded=True`` runs the hysteresis construction
(``seeded_affiliation``); ``seeded=False`` uses cutoff-graph affiliation
on six-rings. Passing ``ring_adjacent=True`` fills the last vertex of a
six-ring whose other five vertices carry a label. ``IceFeaturizer`` and
``Frame.ion_environment`` enable ``ring_adjacent=True`` by default.

Export and descriptors
~~~~~~~~~~~~~~~~~~~~~~

.. table::

    +------------------------+--------------------------------------------------------+
    | name                   | role                                                   |
    +========================+========================================================+
    | ``to_ase``             | ASE ``Atoms``; needs ``pydseamslib[ase]``              |
    +------------------------+--------------------------------------------------------+
    | ``to_solvis``          | solvis ``System``; needs ``pydseamslib[solvis]``       |
    +------------------------+--------------------------------------------------------+
    | ``steinhardt``         | local and neighbour-averaged ``ql``                    |
    +------------------------+--------------------------------------------------------+
    | ``soap``               | SOAP power spectrum                                    |
    +------------------------+--------------------------------------------------------+
    | ``voronoi_features``   | per-atom ``[q4, q6, q8]``                              |
    +------------------------+--------------------------------------------------------+
    | ``rdf``                | in-memory partial 3D RDF (``yoda.partialRdf``)         |
    +------------------------+--------------------------------------------------------+
    | ``cn``                 | site-site CN to a cutoff (``yoda.coordinationNumber``) |
    +------------------------+--------------------------------------------------------+
    | ``running_cn``         | running site-site CN (``yoda.runningCN``)              |
    +------------------------+--------------------------------------------------------+
    | ``density``            | Cartesian number density by particle type or site kind |
    +------------------------+--------------------------------------------------------+
    | ``ion_cloud``          | ion COM vertices (``yoda.ionCloud``)                   |
    +------------------------+--------------------------------------------------------+
    | ``pairs``              | mutual nearest unlike ion pairs                        |
    +------------------------+--------------------------------------------------------+
    | ``domain``             | largest cutoff-connected component of a site kind      |
    +------------------------+--------------------------------------------------------+
    | ``hbonds_from_donors`` | H-bond net from an explicit H-index list               |
    +------------------------+--------------------------------------------------------+

``find_prisms``, ``monolayer_rings``, and ``rdf_2d`` write engine output
files. ``Frame.rdf`` computes in memory without writing files.

IceCounts
---------

``pydseams.frame.IceCounts`` is the histogram returned by
``chill_plus`` and ``chill``.

Keys are the ``AtomStateType`` names (``cubic``, ``hexagonal``, ``water``,
``interfacial``, ``clathrate``, ``interClathrate``, ``unclassified``,
``reCubic``, ``reHex``). Missing keys read as ``0`` via attribute access,
so ``counts.cubic`` and ``counts["cubic"]`` are equivalent. ``repr`` omits
zero-count labels.

``frame.ice_labels`` holds the integer labels in atom order. Call
``frame.chill_plus()`` or ``frame.chill()`` to populate them. Cubic ice is
0, hexagonal ice is 1 and water is 2. The array is an independent copy.

The :doc:`cubic ice example </lang/task-python>` checks 64 individual
labels with reproducible products and sums.

CageScore
---------

``pydseams.frame.CageScore`` is the per-atom score returned by ``cages``.

A molecule in a hexagonal cage (HC) is ice Ih; a molecule in a
double-diamond cage (DDC) is ice Ic.

.. table::

    +-------------+-----------------------------------+
    | name        | role                              |
    +=============+===================================+
    | ``hc``      | per-atom hexagonal-cage flag      |
    +-------------+-----------------------------------+
    | ``ddc``     | per-atom double-diamond-cage flag |
    +-------------+-----------------------------------+
    | ``n_ih``    | number of atoms flagged HC        |
    +-------------+-----------------------------------+
    | ``n_ic``    | number of atoms flagged DDC       |
    +-------------+-----------------------------------+
    | ``n_water`` | number of atoms in neither cage   |
    +-------------+-----------------------------------+

Features
--------

``pydseams.features`` turns a ``Trajectory`` into per-frame vectors and
per-molecule states for kinetic models.

.. table::

    +--------------------------+---------------------------------------------------+
    | name                     | role                                              |
    +==========================+===================================================+
    | ``IceFeaturizer``        | per-frame vector and per-molecule states          |
    +--------------------------+---------------------------------------------------+
    | ``ion_environment``      | first-shell ice class of each ion                 |
    +--------------------------+---------------------------------------------------+
    | ``ion_features``         | per-frame ion summary                             |
    +--------------------------+---------------------------------------------------+
    | ``discretize_nmax``      | bin ``n_max`` for a Markov state model            |
    +--------------------------+---------------------------------------------------+
    | ``to_deeptime``          | time-lagged independent component analysis (TICA) |
    +--------------------------+---------------------------------------------------+
    | ``to_pyemma_featurizer`` | register the vector with PyEMMA                   |
    +--------------------------+---------------------------------------------------+

See the `features how-to <../howto/features.rst>`_ for a complete
walkthrough.

.. automodule:: pydseams.features
   :members:
   :member-order: bysource
   :no-index:

Site-analysis records
---------------------

``DensityProfile``, ``ContactPairs``, and ``DomainStats`` are immutable
records returned by ``Frame.density``, ``Frame.pairs``, and ``Frame.domain``.

.. table::

    +--------------------+--------------------------------------------------------------+
    | record             | fields                                                       |
    +====================+==============================================================+
    | ``DensityProfile`` | ``centres``, ``rho``, ``axis``, ``atom_type``, ``site_kind`` |
    +--------------------+--------------------------------------------------------------+
    | ``ContactPairs``   | ``pairs``, ``count``, ``n_cation``, ``n_anion``              |
    +--------------------+--------------------------------------------------------------+
    | ``DomainStats``    | ``site_kind``, ``n``, ``largest``, ``percolation``           |
    +--------------------+--------------------------------------------------------------+

Use a site table when the analysis is chemistry-resolved. The
`ion structure tutorial <../tutorials/ion-structure.rst>`_ explains how
to select sites and interpret the pair and domain counts.

.. code:: python

    import pydseams as ds

    frame = ds.from_arrays(
        [[1.0, 1.0, 1.0], [2.2, 1.0, 1.0], [7.0, 7.0, 7.0], [8.2, 7.0, 7.0]],
        [12.0, 12.0, 12.0],
        numbers=[1, 2, 1, 2],
    )
    sites = ds.parse_site_spec("1=polar,2=apolar")
    profile = frame.density(bins=4, table=sites, kind=ds.SiteKind.polar)
    domain = frame.domain(sites, ds.SiteKind.polar, cutoff=3.5)

    ions = ds.parse_site_spec("1=cationHead,2=anion")
    pairs = frame.pairs(ions)
    print(profile.site_kind, domain.largest, pairs.count)

read
----

``pydseams.io.read`` is the suffix-dispatching loader.
``pydseams.available_readers`` reports which compiled readers your build
linked. ``pydseams.has_chemfiles`` is true when PDB, GRO, and DCD are
linked. ``pydseams.has_readcon`` is true when eOn ``.con`` is linked.

.. table::

    +-----------------------------------------------+--------------------------+
    | suffix                                        | constructor              |
    +===============================================+==========================+
    | ``.xyz``                                      | ``Frame.from_xyz``       |
    +-----------------------------------------------+--------------------------+
    | ``.con``                                      | ``Frame.from_con``       |
    +-----------------------------------------------+--------------------------+
    | ``.pdb``, ``.gro``, ``.dcd``                  | ``Frame.from_chemfiles`` |
    +-----------------------------------------------+--------------------------+
    | ``.lammpstrj``, ``.dump``, ``.lammps``, other | ``Frame.from_file``      |
    +-----------------------------------------------+--------------------------+

Common keyword arguments: ``frame`` (1-indexed), ``cutoff`` (Angstroms,
default 3.5), ``bonded`` (``"auto"``, ``"hbond"``, ``"cutoff"``), ``atom_type``,
``region``, and ``all_atoms``. ``all_atoms=True`` retains every LAMMPS type
for mixed-site analyses; ``atom_type`` selects the species used by
neighbour and ice methods. ``all_atoms=True`` cannot be combined with
``region``. For LAMMPS readers, ``bonded="auto"`` uses hydrogen bonds when
hydrogens are available.

``region`` is ``(lo, hi)`` passed to ``yoda.readLammpsTrjreduced``. ``nop`` is
the kept count. An axis with ``lo == hi`` is unconstrained, so
``([0, 0, 0], [50, 0, 0])`` slices ``x`` only. ``yoda.readLammpsTrjO`` keeps
every atom of the type and only sets ``inSlice``.

Builds without chemfiles or readcon raise ``RuntimeError`` when those
suffixes are used.

ASE
---

``pydseams.from_ase`` and ``Frame.from_ase`` build a ``Frame`` from an ASE
``Atoms`` object, and ``Frame.to_ase`` converts it back.

Install with ``pip install 'pydseamslib[ase]'``. The cell must be
nonsingular and periodic in all three directions. General cells are
rotated into LAMMPS restricted-triclinic form for analysis; ``to_ase``
restores the imported cell orientation and displacement. ``select``
accepts a symbol, an atomic number, ``None`` (every atom), or a sequence
such as ``("O", "Na", "Cl")`` (default ``select="O"``). A sequence keeps
all listed species and analyses the first, so ions remain in the cloud
for ``pydseams.features.ion_environment``.

For ASE input, ``bonded="auto"`` uses hydrogen bonds only when the input
contains ``H`` and the selected analysis cloud excludes ``H``. Thus
``select=None`` uses cutoff bonding, and explicit ``bonded="hbond"``
requires a heavy-atom selection such as ``select="O"``.

``to_ase`` writes ``arrays["ice_type"]`` after CHILL and
``arrays["hc"]`` / ``arrays["ddc"]`` after ``cages()``. A frame loaded from a
LAMMPS dump without element symbols uses ``O`` as the fallback species.

See the `ASE how-to <../howto/ase.rst>`_ for worked examples.
``pydseams.to_solvis`` wraps the same ``Atoms`` object when
``pydseamslib[solvis]`` is installed.

Trajectory and cell analyses
----------------------------

.. table::

    +------------------------------------------------------------+------------------------------------------------------------+
    | Task                                                       | Call                                                       |
    +============================================================+============================================================+
    | Compute continuous or intermittent hydrogen-bond lifetimes | ``pydseams.hbond_lifetime``                                |
    +------------------------------------------------------------+------------------------------------------------------------+
    | Unwrap sites or centres across periodic frames             | ``pydseams.unwrap_positions``, ``pydseams.unwrap_centres`` |
    +------------------------------------------------------------+------------------------------------------------------------+
    | Find volumes, surfaces, and image-resolved faces           | ``Frame.voronoi`` or ``pydseams.voronoi``                  |
    +------------------------------------------------------------+------------------------------------------------------------+
    | Count primitive rings from a frame                         | ``Frame.ring_census``                                      |
    +------------------------------------------------------------+------------------------------------------------------------+
    | Compare cutoff and mutual-neighbour CHILL+                 | ``Frame.chill_plus(graph="mutual")``                       |
    +------------------------------------------------------------+------------------------------------------------------------+
    | Label hexagonal and cubic shells                           | ``Frame.shell_symmetry``                                   |
    +------------------------------------------------------------+------------------------------------------------------------+

Requires Python 3.11 or later.

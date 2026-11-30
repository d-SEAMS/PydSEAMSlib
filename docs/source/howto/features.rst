====================================
Features for kinetic models and ions
====================================



Problem
-------

You have a nucleation trajectory and want one feature vector per frame
for a Markov state model or committor fit, one integer state per
molecule per frame, and the first-shell ice class of each ion when ions
are present.

Per-frame features
------------------

Create a multi-frame trajectory (or load an existing LAMMPS dump with
``Trajectory``) and pass it to ``IceFeaturizer``:

.. code:: python

    from pathlib import Path
    import tempfile
    from pydseams import Trajectory
    from pydseams.features import IceFeaturizer, discretize_nmax

    a = 2.75 * 4 / 3**0.5
    basis = (
        (0, 0, 0),
        (0.5, 0.5, 0),
        (0.5, 0, 0.5),
        (0, 0.5, 0.5),
        (0.25, 0.25, 0.25),
        (0.75, 0.75, 0.25),
        (0.75, 0.25, 0.75),
        (0.25, 0.75, 0.75),
    )
    xyz = [
        [(i + x) * a, (j + y) * a, (k + z) * a]
        for i in range(3)
        for j in range(3)
        for k in range(3)
        for x, y, z in basis
    ]
    L = 3 * a
    header = (
        f"ITEM: NUMBER OF ATOMS\n{len(xyz)}\n"
        f"ITEM: BOX BOUNDS pp pp pp\n0 {L}\n0 {L}\n0 {L}\n"
        "ITEM: ATOMS id mol type x y z\n"
    )
    body = "".join(
        f"{idx} {idx} 1 {x:.6f} {y:.6f} {z:.6f}\n"
        for idx, (x, y, z) in enumerate(xyz, start=1)
    )
    dump_text = f"ITEM: TIMESTEP\n0\n{header}{body}ITEM: TIMESTEP\n100\n{header}{body}"

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "nucleation.lammpstrj"
        path.write_text(dump_text, encoding="utf-8")
        traj = Trajectory(str(path), frame=1, atom_type=1, cutoff=3.5)
        feat = IceFeaturizer(traj, ring_adjacent=True)
        X, S = feat.transform()
        print("shape:", X.shape, S.shape)
        print("features:", feat.feature_names)

``IceFeaturizer`` calls ``Frame.seeded_affiliation`` on each frame with
``ring_adjacent=True`` by default, filling the last vertex of any
six-ring whose other five vertices carry a label. ``Frame.cages`` and
``Frame.seeded_affiliation`` leave ``ring_adjacent=False`` unless passed
explicitly.

``X`` records cage counts (``n_ice``, ``n_ic``, ``n_ih``, ``n_mixed``), the
largest connected cage cluster ``n_max`` and cluster count, cubicity,
``chill_plus`` counts on the cutoff graph, the largest bulk ``chill_plus``
cluster, and the six-ring count. ``S`` records ``STATE_WATER``, ``STATE_IC``,
``STATE_IH``, or ``STATE_MIXED`` per molecule. Both arrays are plain NumPy
and deterministic.

deeptime
--------

Look up the ``n_max`` column by name and bin it into integer states. Each
state records how many thresholds the largest cluster size reaches.

.. code:: python

    column = feat.feature_names.index("n_max")
    dtrajs = discretize_nmax(X[:, column], edges=[10, 50, 150, 400])
    print("discrete states:", dtrajs)

For a longer trajectory, install ``deeptime`` and fit a time-lagged
independent component analysis (TICA) model. The matrix must have more
frames than the lag. Here ``X_long`` is the feature matrix from that
trajectory and the lag is five saved frames.

.. code:: text

    from pydseams.features import to_deeptime

    tica = to_deeptime(X_long, lagtime=5)
    projection = tica.transform(X_long)

PyEMMA
------

With PyEMMA installed, ``to_pyemma_featurizer`` registers the per-frame
vector as a custom feature:

.. code:: text

    from pydseams.features import to_pyemma_featurizer

    featurizer = to_pyemma_featurizer(feat, topology="nucleation.pdb")

PyEMMA is in maintenance mode; ``deeptime`` is its successor.

Ions
----

Ions sit outside the hydrogen-bond network. Cage assignment runs on
water alone, and each ion is classified against the water assignment in
its first hydration shell.

With ASE, pass a sequence to ``from_ase`` so water and ions remain in the
same cloud; the first entry is the analysed water species and the
remaining species keep their atomic numbers as ``c_type``:

.. code:: text

    frame = ds.from_ase(atoms, select=("O", "Na", "Cl"), bonded="cutoff")

With a LAMMPS dump or ``from_arrays``, retain all species (``all_atoms=True``
when reading a file) and pass the ion ``c_type`` codes as ``ion_types``:

.. code:: python

    import pydseams as ds
    from pydseams.features import ION_ICE, IceFeaturizer, ion_environment

    brine_xyz = xyz + [[1.5 * a, 1.5 * a, 1.5 * a]]
    numbers = [1] * len(xyz) + [3]
    brine = ds.from_arrays(brine_xyz, [L, L, L], numbers=numbers)
    brine_feat = IceFeaturizer(brine, ion_types=(3,))
    x_brine, states = brine_feat.frame_features()
    ions, shell, fraction, ion_states = ion_environment(brine, states, (3,))
    trapped = ions[ion_states == ION_ICE]
    print("ion shell size:", shell, "fraction:", fraction, "trapped:", trapped)

``ion_environment`` returns the ion indices, first-shell water counts
within ``cutoff``, ice fraction of each shell, and per-ion classes:
``ION_ICE`` (every shell water is ice), ``ION_LIQUID`` (none is ice), or
``ION_FRONT`` (mixed). Setting ``ion_types`` on ``IceFeaturizer`` appends
``n_ion_ice``, ``n_ion_front``, ``n_ion_liquid``, and ``ion_shell_ice`` to the
feature vector.

``Frame.ion_environment`` runs the compiled path for the same first-shell
classification (with ``ring_adjacent=True`` by default) and exposes each
ion's shell members in ``members``.

``Frame.hydration_shell_rings`` counts primitive rings of the water
network that pass through each ion's first shell, grouped by ring size:

.. code:: python

    env, census = brine.hydration_shell_rings((3,))
    for ion, row in zip(env.ion, census):
        print("ion", ion, "six-rings through shell:", row[6])

``Frame.guest_occupancy`` assigns guests (such as methane, THF, or ions)
to enumerated cages by nearest periodic cage centroid within a cutoff
radius, reporting occupied, multiply occupied, and free cages.

See also
--------

`Classify ice <../tutorials/classify-ice.rst>`_
    ``cages`` / ``seeded_affiliation``

`Classify ASE Atoms <ase.rst>`_
    ``from_ase`` sequence ``select``

`Python surface <../reference/python.rst>`_
    live names

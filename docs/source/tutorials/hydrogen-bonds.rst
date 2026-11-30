=============================
Count hydrogen bonds in water
=============================


Start with a pair of waters in a periodic box. Count the hydrogen
bond between them, then repeat the same analysis on a trajectory.

.. code:: bash

    python -m pip install 'pydseamslib==2.15.0'

Build and check a two-water frame
---------------------------------

Pass the oxygen positions, box lengths, and hydrogen positions in
angstroms. The molecule IDs attach each hydrogen to its parent water.
Here one O-H bond points from the second water towards the first.

.. code:: python

    import pydseams as ds


    def water_pairs(frame):
        """Return each unordered hydrogen-bond pair once."""
        return {
            tuple(sorted((row[0], partner)))
            for row in frame.hbonds
            for partner in row[1:]
        }


    frame = ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        numbers=[8, 8],
        mol_ids=[1, 2],
        hydrogen_positions=[
            [4.0, 5.0, 5.0],
            [5.0, 4.0, 5.0],
            [6.8, 5.0, 5.0],
            [7.8, 6.0, 5.0],
        ],
        hydrogen_mol_ids=[1, 1, 2, 2],
        bonded="hbond",
    )
    pairs = water_pairs(frame)
    print(f"{len(pairs)} hydrogen-bonded water pair")
    assert pairs == {(1, 2)}

Expected output:

::

    1 hydrogen-bonded water pair

Each row of ``frame.hbonds`` starts with its centre oxygen's atom ID.
The other entries are bonded oxygen IDs. For frames built from arrays,
these IDs start at 1 and follow selection order. The molecule IDs
passed to ``from_arrays`` assign hydrogens to their parent oxygens.
Both ends list each bond, so taking a set of sorted pairs gives a
single pair for each connection.

Count pairs across a labelled trajectory
----------------------------------------

For a GROMACS XTC or TRR, supply the matching GRO topology. Its atom
order must match the trajectory. In this example ``SOL`` is the water
residue name, ``OW`` is oxygen, and ``HW1`` and ``HW2`` are hydrogen. Use
the corresponding names from your topology.

.. code:: bash

    python -m pip install 'pydseamslib[readcon]==2.15.0'

.. code:: python

    def count_water_bonds(trajectory_path, topology_path):
        frames = ds.iter_trajectory(
            trajectory_path,
            topology=topology_path,
            residue_name="SOL",
            atom_name="OW",
            hydrogen_names=("HW1", "HW2"),
            bonded="hbond",
        )
        for frame in frames:
            yield frame.frame, len(water_pairs(frame))

Save these Python blocks together, then call
``list(count_water_bonds("water.xtc", "water.gro"))`` with your paths.
The result gives the frame number and unique pair count for each saved
frame.

Measure how long pairs persist
------------------------------

Save one pair collection per frame, including empty frames. The
intermittent curve measures presence at the two ends of a lag. The
continuous curve requires presence at every saved frame in between.
Here the pair breaks and reforms across three frames saved every 0.5 ps.

.. code:: python

    from dseams import hbond_lifetime


    lifetime = hbond_lifetime([pairs, set(), pairs], dt=0.5, directed=False)
    assert lifetime.lag_time.tolist() == [0.0, 0.5, 1.0]
    assert lifetime.intermittent.tolist() == [1.0, 0.0, 1.0]
    assert lifetime.continuous.tolist() == [1.0, 0.0, 0.0]

At a lag of 1 ps the bond has reformed, while its continuous survival is
zero. Use ``directed=False`` for the unordered pairs from ``water_pairs``.
For a trajectory, pass ``(water_pairs(frame) for frame in frames)`` with
the actual saved-frame spacing as ``dt``. Keep the selected residues in
the same order across frames so the oxygen IDs track the same pairs.
Use ``max_lag`` in frames to limit the calculation to
the time scales of interest. A break and reunion between consecutive
saved frames is invisible to both curves.

For ring sizes on the same H-bond graph, see
`Primitive rings <rings.rst>`_.

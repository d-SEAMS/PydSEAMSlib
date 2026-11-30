=============================
Count hydrogen bonds in water
=============================


Start with a pair of waters in a periodic box. Count the hydrogen
bond between them, then repeat the same analysis on a trajectory.

.. code:: bash

    python -m pip install 'pydseamslib==2.14.3'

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

Each row of ``frame.hbonds`` starts with the centre oxygen atom ID.
The remaining entries are bonded oxygen IDs. Both ends list the
bond, so counting all row entries would include the centres and list
each pair twice. The sorted pairs give connectivity without a donor
direction.

Count pairs across a labelled trajectory
----------------------------------------

For a GROMACS XTC or TRR, supply the matching GRO topology. Its atom
order must match the trajectory. In this example ``SOL`` is the water
residue name, ``OW`` is oxygen, and ``HW1`` and ``HW2`` are hydrogen. Use
the corresponding names from your topology.

.. code:: bash

    python -m pip install 'pydseamslib[readcon]==2.14.3'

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
The result gives the frame number and unique pair count for each
saved frame. A count measures the population; a survival curve follows
the same bond identities over time. Save trajectories with hydrogens
at the cadence needed to resolve the breaks you want to study.

For ring sizes on the same H-bond graph, see
`Primitive rings <rings.rst>`_.

==============================================
Track rings and cage affiliation across frames
==============================================


Use one trajectory object to follow primitive rings and cage affiliation
through consecutive frames. The d-SEAMS v2 manuscript describes the
incremental algorithms :cite:p:`goswamiDSEAMSIncremental`. This walkthrough
checks the updates against a fresh calculation on every frame.

Get the trajectory
------------------

The example is a periodic cubic-ice trajectory with 4096 mW sites of
LAMMPS type 1. Download the release's data-fetching script and use it to
check the trajectory's SHA-256.

.. code:: bash

    python -m pip install pydseamslib
    mkdir -p input
    curl -fsSLo input/fetch.py \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.16.0/input/fetch.py
    python input/fetch.py mW_cubic.lammpstrj

Compare carried updates with fresh analyses
-------------------------------------------

Save the following as ``compare_updates.py``. Both calculations use the
same distance-cutoff graph. Reloading the carried frame invalidates its
frame-local results while keeping the state used to update the ring and
cage analyses.

.. code:: python

    import pydseams as ds

    path = "input/traj/mW_cubic.lammpstrj"
    selection = {"atom_type": 1, "cutoff": 3.5, "bonded": "cutoff"}
    carried = ds.read(path, frame=1, **selection)

    print("frame rings ring_sources six_rings hc_rings ddc_rings reclassified")
    for frame_number in (1, 2, 3):
        if frame_number != 1:
            carried.load_frame(frame_number)
        fresh = ds.read(path, frame=frame_number, **selection)
        carried_cages = carried.cage_affiliation()
        fresh_cages = fresh.cage_affiliation()

        assert carried.rings == fresh.rings
        for field in ("six_rings", "hc", "ddc"):
            assert carried_cages[field] == fresh_cages[field], (frame_number, field)

        print(
            frame_number,
            len(carried.rings),
            carried.rings_recomputed_sources,
            len(carried_cages["six_rings"]),
            sum(carried_cages["hc"]),
            sum(carried_cages["ddc"]),
            carried_cages["reclassified"],
        )

.. code:: bash

    python compare_updates.py

The first line after the header has 8192 primitive rings, all of size
six. Its full ring search visits all 4096 sites. ``ring_sources`` counts
the sites from which the updater actually searched for rings. Compare
it with 4096 on subsequent frames to see how much of the search was
reused. Likewise, ``reclassified`` counts the six-rings reconsidered by
the affiliation updater. The ``hc_rings`` and ``ddc_rings`` columns count
rings affiliated with hexagonal or double-diamond cages. A complete cage
contains several rings, so use these columns to compare ring affiliation.

Keep the site selection, ordering, and graph settings consistent when
reloading frames. Use a new frame object for a different selection or
trajectory. For the timing protocol used in the v2 study, see the
reproducibility archive :cite:p:`goswamiDSEAMSIncrementalArchive` and the
`native benchmark instructions <https://docs.dseams.info/howto/benchmarks.html#incremental-updates>`_.

==========================================
Measure periodic Voronoi volumes and faces
==========================================


Use a periodic Voronoi tessellation to measure how much volume each
selected site gets and which sites share a face. This example uses
the oxygen positions of 128 waters in an ice Ih frame. Each selected
site has equal weight in the tessellation.

.. code:: bash

    python -m pip install pydseamslib
    curl -fsSLo ice-ih.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.16.0/input/traj/ice1h.lammpstrj

Measure volume and order on the same sites
------------------------------------------

Save the example as ``measure_cells.py``. The dump contains only oxygen
sites of type 1. Its coordinates and periodic box lengths are in
angstroms. The box is orthorhombic, so its volume in Å³ is the product
of its three lengths. Check that the cells fill the box before
interpreting the per-site results.

.. code:: python

    import numpy as np
    import pydseams as ds

    frame = ds.read("ice-ih.lammpstrj", atom_type=1, cutoff=3.5)
    cells = frame.voronoi()
    box_volume = np.prod(frame.box)
    np.testing.assert_allclose(cells.volumes.sum(), box_volume)

    cutoff_q6 = frame.steinhardt(6)["ql"]
    voronoi_q6 = frame.steinhardt_voronoi(6)["ql"]
    data = np.column_stack((np.arange(frame.n_atoms), cells.volumes, cutoff_q6, voronoi_q6))
    np.savetxt(
        "oxygen-cells.csv",
        data,
        delimiter=",",
        header="site_index,volume_A3,q6_cutoff,q6_voronoi",
        comments="",
        fmt=("%d", "%.6f", "%.6f", "%.6f"),
    )
    print(f"{frame.n_atoms} oxygen cells")
    print(f"Box volume: {box_volume:.2f} Å³")
    print(f"Mean q6: {np.mean(cutoff_q6):.6f} (cutoff), {np.mean(voronoi_q6):.6f} (Voronoi)")

.. code:: bash

    python measure_cells.py

::

    128 oxygen cells
    Box volume: 4158.66 Å³
    Mean q6: 0.625855 (cutoff), 0.489923 (Voronoi)

``oxygen-cells.csv`` has one row per selected oxygen. ``site_index`` is the
zero-based position in that selection and ``volume_A3`` is the cell volume
in Å³. Both q6 columns contain local order parameters from ``ql``. The
return value ``ql_bar`` contains the neighbour-averaged order.
``q6_cutoff`` gives equal weight to neighbours within 3.5 Å.
``q6_voronoi`` weights each bond by its shared face area. Its search starts
at 3.5 Å and can expand to find faces beyond that distance.

Inspect a face across the periodic boundary
-------------------------------------------

Append this block to the script to find a face whose neighbour is a
translated image. The face list stores the same index for all images
of one site. Its shift triple identifies the copy across the boundary.

.. code:: python

    crossings = np.flatnonzero(np.any(cells.shifts != 0, axis=1))
    face = crossings[0]
    site = np.searchsorted(cells.site_offsets, face, side="right") - 1
    shift = cells.shifts[face]
    neighbour = cells.neighbours[face]
    vertices = cells.face_vertices(face)
    print(f"Site {site} meets image {tuple(int(x) for x in shift)} of site {neighbour}")
    print(f"Face area: {cells.face_areas[face]:.2f} Å², vertices: {len(vertices)}")

The shift multiplies the lattice vectors. In this orthorhombic box,
it corresponds to the Cartesian translation ``shift * frame.box``.

A single site in a periodic cubic box illustrates the meaning of the
shift: the six faces touch translated images of that same site, not
six additional atoms in the input frame.

.. figure:: ../_static/voronoi-one-site.svg
   :alt: A cubic cell centred on one site and its six translated neighbours.

   The one-site periodic cell has six image faces. Each face has the same neighbour index but a different lattice shift.

The vertices are Cartesian offsets from the centre site. Add its
position to draw the face.

Choose sites for your own trajectory
------------------------------------

To analyse a water-filled pore, decide whether framework atoms should
participate before computing the cells. With an oxygen-only selection,
water cells can extend until they meet another water image, including
into empty space or through the framework. To make the framework bound
the water cells, include its sites when computing the tessellation and
select the water rows from the result. The inverse cell volume gives
the number density assigned to the generator, in Å⁻³. Keep the site
selection fixed when comparing densities across frames.

References
----------

Cite the d-SEAMS software paper :cite:p:`goswamiDSEAMSDeferredStructural2020`
when reporting this analysis. :cite:t:`rycroftVoro2009` describes a
reference implementation for periodic Voronoi geometry.
:cite:t:`mickelFaceArea2013` explain why weighting bond order by face
area gives different results from choosing neighbours by a distance cutoff.

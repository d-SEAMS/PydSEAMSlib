===================================
Bond-orientational order parameters
===================================


``Frame.steinhardt(order_l)`` computes the local Steinhardt parameter
:math:`q_l(i)` and its Lechner-Dellago neighbour-averaged counterpart
:math:`\bar{q}_l(i)` for every atom on the cutoff neighbour list. Supported
degrees are 3, 4, 6, 8, and 12.

Prerequisites
-------------

.. code:: bash

    pip install pydseamslib
    mkdir -p input/traj
    curl -fsSLo input/traj/exampleTraj.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/exampleTraj.lammpstrj
    curl -fsSLo input/traj/ice1h.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/ice1h.lammpstrj

Compute Steinhardt parameters
-----------------------------

.. code:: python

    import pydseams as ds

    frame = ds.read("input/traj/exampleTraj.lammpstrj", atom_type=2)
    q3 = frame.steinhardt(3)
    mean_ql = sum(q3["ql"]) / len(q3["ql"])
    mean_ql_bar = sum(q3["ql_bar"]) / len(q3["ql_bar"])
    print(f"mean q3={mean_ql:.6f} mean q3_bar={mean_ql_bar:.6f}")
    assert len(q3["ql"]) == 250
    assert round(float(mean_ql), 6) == 0.374897
    assert round(float(mean_ql_bar), 6) == 0.187542

``q3["ql"]`` and ``q3["ql_bar"]`` are the per-atom arrays. On
``exampleTraj.lammpstrj``, their means are 0.374897 and 0.187542.

Use Voronoi neighbours and cell volumes
---------------------------------------

Cutoff-based order weights every neighbour equally. For a
Voronoi-weighted value, use ``frame.steinhardt_voronoi(order_l=6)``.
Each shared face contributes to the orientation sum in proportion to
its area. For a per-site volume or the geometry of the faces, use
``frame.voronoi()`` on a fully periodic frame.

Start with one site in a 3 Å cube. Its six neighbours are images of
the same site. Each row in ``shifts`` gives one of the six lattice
translations.

.. code:: python

    from pydseams import voronoi

    cells = voronoi([[0.3, 0.0, 2.8]], [3.0, 3.0, 3.0])
    faces = cells.cell_faces(0)
    print(f"volume = {cells.volumes[0]:.0f} Å³, faces = {faces.stop - faces.start}")
    assert cells.face_vertices(faces.start).shape == (4, 3)

::

    volume = 27 Å³, faces = 6

Read the oxygen sites in the downloaded ice Ih trajectory. The cell
volumes partition the orthorhombic box. Compare the cutoff-based and
facet-weighted order on the same sites.

.. code:: python

    import numpy as np
    import pydseams as ds

    frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
    cells = frame.voronoi()
    np.testing.assert_allclose(cells.volumes.sum(), np.prod(frame.box))
    cutoff_q6 = frame.steinhardt(6)["ql"]
    facet_q6 = frame.steinhardt_voronoi(6)["ql"]
    assert len(cells.volumes) == len(cutoff_q6) == len(facet_q6) == 128
    print(f"{len(cells.volumes)} oxygen cells")
    print(f"mean q6 (cutoff) = {np.mean(cutoff_q6):.6f}")
    print(f"mean q6 (Voronoi) = {np.mean(facet_q6):.6f}")

Both calculations yield one order parameter for each of the 128
oxygen sites. The means can differ because the two calculations
choose and weight neighbours differently. For a mixture or a pore, the selected sites define
the tessellation. Water-only cells can extend into empty pore space or
the framework. Include wall sites when you want those sites to bound
the water cells. Voronoi-weighted order measures orientation, whereas
the inverse volume measures the number density assigned to a site.

The `periodic Voronoi tutorial <voronoi.rst>`_ exports the two
order parameters with the volume of each site and inspects a boundary
face.

Definition
----------

The local parameter for atom :math:`i` is



.. math::

    q_l(i) = \sqrt{\frac{4\pi}{2l+1} \sum_{m=-l}^{l} |q_{lm}(i)|^2}

with complex bond-orientational moments



.. math::

    q_{lm}(i) = \frac{1}{N_b(i)} \sum_{j \in N(i)} Y_{lm}(\hat r_{ij}),

where :math:`N(i)` is the cutoff neighbour set of atom :math:`i` and :math:`Y_{lm}` are
spherical harmonics.

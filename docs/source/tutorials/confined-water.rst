==============
Confined water
==============


The ring and prism methods follow :cite:t:`goswamiConfinedTopology2020`.
The d-SEAMS software paper applies them to sheets and nanotubes
:cite:p:`goswamiDSEAMSDeferredStructural2020`.

d-SEAMS analyses quasi-one-dimensional ice nanotubes as stacked prism
blocks (``Frame.prism_counts``) and quasi-two-dimensional ice monolayers
using primitive rings (``Frame.monolayer_rings``) and an in-plane radial
distribution function (``Frame.rdf_2d``).

Prerequisites
-------------

.. code:: bash

    pip install pydseamslib
    mkdir -p input/traj
    curl -fsSLo input/traj/exampleTraj.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/exampleTraj.lammpstrj

Run confined-water analyses
---------------------------

``rdf_2d`` and ``monolayer_rings`` return values for the selected frame and
write a copy under ``output/topoMonolayer``. ``prism_counts`` returns a pair
of perfect and imperfect prism counts for each basal ring size.

.. code:: python

    import pydseams as ds

    frame = ds.read("input/traj/exampleTraj.lammpstrj", atom_type=2, bonded="cutoff")
    r, g = frame.rdf_2d("output", cutoff=6.0, binwidth=0.5)
    mono = frame.monolayer_rings("output", sheet_area=1.0, max_depth=6)
    prisms = frame.prism_counts(max_depth=4)
    print("rdf_2d bins:", len(r))
    print("monolayer:", mono)
    print("prisms:", prisms)
    assert len(r) == len(g) and len(r) > 0
    assert mono[4]["count"] == 273

``sheet_area`` sets the area used to normalise the monolayer ring
coverage fraction. Pass the lateral area of the sheet you loaded; the
raw ring counts do not depend on ``sheet_area``.

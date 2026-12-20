==============
Confined water
==============


The ring and prism methods follow :cite:t:`goswamiConfinedTopology2020`.
The d-SEAMS software paper applies them to sheets and nanotubes
:cite:p:`goswamiDSEAMSDeferredStructural2020`.
The authors deposited the original nanotube and monolayer trajectories
on Figshare :cite:p:`goswamiNanotubeTrajectory2019,goswamiMonolayerTrajectory2019`.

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

The default counts use the frame's bond graph. To compare with
``seams prisms``, use ``frame.prism_counts(graph="mutual")`` in a source
build with the graph option. A mutual edge exists when both endpoints
include each other among their four nearest neighbours. At the ends of
a nanotube this can change which rings close a prism. The 2.19.0 wheel
uses only the frame's bond graph for ``prism_counts``.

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

Count prisms in the published nanotube
--------------------------------------

Download the archived square nanotube (8 MB). The trajectory contains
hydrogens, so use the hydrogen-bond graph. Each prism has two basal rings
linked by lateral bonds.

.. code:: bash

    curl -fL -o dump-240-square.lammpstrj https://ndownloader.figshare.com/files/20418540
    echo '9a33476aea679b54a8aefca280d06479  dump-240-square.lammpstrj' | md5sum -c

Save this example as ``confined_nanotube.py`` and run it from the directory
containing the verified trajectory.

.. literalinclude:: ../../../examples/python/confined_nanotube.py
   :language: python

.. code:: bash

    python confined_nanotube.py

::

    250 {3: (0, 0), 4: (29, 0), 5: (0, 0), 6: (0, 0)}

The first frame has 29 perfect four-membered prisms. Compare the first
number in each size's pair to identify the dominant basal ring size.

Measure square-ring coverage in the published monolayer
-------------------------------------------------------

Download the monolayer trajectory (408 MB). Select oxygen atoms in the
confined region from 0 to 50 Å along x. Equal bounds leave the y and z
coordinates unrestricted. Use the 50 Å × 50 Å reference area for the
projection onto the xy plane.

.. code:: bash

    curl -fL -o dump-6-320-310.lammpstrj https://ndownloader.figshare.com/files/20418408
    echo '09a4a595052f399ac94d583474e5ae89  dump-6-320-310.lammpstrj' | md5sum -c

Save this example as ``confined_monolayer.py`` and run it from the directory
containing the verified trajectory.

.. literalinclude:: ../../../examples/python/confined_monolayer.py
   :language: python

.. code:: bash

    python confined_monolayer.py

::

    Selected oxygens: 314
    3-rings: 15, xy coverage: 2.13%
    4-rings: 104, xy coverage: 32.66%

Square rings have both the larger count and the greater projected
coverage in this frame. The coverage sums the projected polygon areas
for each ring size and divides by the reference area. The output file
``monolayer/topoMonolayer/coverageAreaXY.dat`` records the same quantities.

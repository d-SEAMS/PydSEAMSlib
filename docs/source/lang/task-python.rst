Count neighbours, rings, and CHILL+ labels
==========================================

Install the Python package with ``python -m pip install pydseamslib``.
The example uses the 128-oxygen ice Ih trajectory in the seams-core
checkout. Its LAMMPS oxygen type is 1.

Save the following script as ``ice-census.py``.

.. literalinclude:: ../../../examples/python/lang_tasks_python.py
   :language: python

Run it from the seams-core checkout, where ``input/traj`` contains the
ice Ih dump.

.. code-block:: bash

   python ice-census.py input/traj/ice1h.lammpstrj

.. code-block:: text

   pairs 512 rings 0 0 0 0 0 0 256 chill 0 128 0 0 0 0 0 0 0

The cutoff graph reports 512 directed neighbour entries, four per
oxygen. It contains 256 primitive six-rings. The CHILL+ histogram
labels all 128 oxygens hexagonal.

Check the arithmetic on cubic ice
---------------------------------

The diamond lattice below has 64 oxygens and a nearest-neighbour
distance of 2.75 angstroms. It needs no trajectory file. Start a Python
interpreter with reproducible products and sums in the 2.19.1 wheel.

.. code-block:: bash

   SEAMS_PRODUCT=repro SEAMS_SUM=repro python

The engine reads those settings once per process. In the interpreter,
build the cell from four face-centred positions and two offsets.
CHILL+ should label every oxygen cubic, with label code zero.

.. doctest::

   >>> from itertools import product
   >>> from math import sqrt
   >>> import pydseams as ds
   >>> a = 4 * 2.75 / sqrt(3)
   >>> fcc = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
   >>> xyz = [
   ...     [a * (i + f + shift) for i, f in zip(cell, site)]
   ...     for cell in product(range(2), repeat=3)
   ...     for site in fcc
   ...     for shift in (0, .25)
   ... ]
   >>> frame = ds.from_arrays(xyz, [2 * a] * 3, cutoff=3.5)
   >>> frame.chill_plus().cubic
   64
   >>> frame.ice_labels.tolist() == [0] * 64
   True

Repeat with ``SEAMS_PRODUCT=dot2 SEAMS_SUM=neumaier python`` in a
separate process. Check both the histogram and the order of the labels.

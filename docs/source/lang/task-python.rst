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

=============
Paper figures
=============


The original d-SEAMS paper :cite:p:`goswamiDSEAMSDeferredStructural2020`
uses datasets hosted on figshare
(project 73545). This guide runs the same Python classification calls
on the bulk cubic ice, sI clathrate, and mixed TIP4P reference
structures.
The v2 manuscript covers incremental rings and cages
:cite:p:`goswamiDSEAMSIncremental`.

Prerequisites
-------------

.. code:: bash

    pip install pydseamslib
    mkdir -p input/traj
    curl -fsSL -o input/fetch.py \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/fetch.py
    curl -fsSLo input/traj/genice_sI.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/genice_sI.lammpstrj
    curl -fsSLo input/traj/exampleTraj.lammpstrj \
      https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.14.3/input/traj/exampleTraj.lammpstrj

Reference summary
-----------------

.. table::

    +-------------------------+----------------------------------------+-------------------------------+-------------------------------------------+
    | figure                  | dump                                   | call                          | result                                    |
    +=========================+========================================+===============================+===========================================+
    | cubic ice, CHILL+       | ``mW_cubic.lammpstrj`` frame 1, type 1 | ``chill_plus()``              | 4096 cubic                                |
    +-------------------------+----------------------------------------+-------------------------------+-------------------------------------------+
    | cubic ice, cages        | ``mW_cubic.lammpstrj`` frame 1, type 1 | ``cages()``                   | ``n_ic`` 4096                             |
    +-------------------------+----------------------------------------+-------------------------------+-------------------------------------------+
    | sI :math:`5^{12}` cages | ``genice_sI.lammpstrj``, type 1        | ``cages_by_signature("512")`` | 2 cages, 40 atoms                         |
    +-------------------------+----------------------------------------+-------------------------------+-------------------------------------------+
    | mixed frame             | ``exampleTraj.lammpstrj``, type 2      | cutoff CHILL+ vs cages        | 9 interfacial clathrate, no complete cage |
    +-------------------------+----------------------------------------+-------------------------------+-------------------------------------------+

Run the reference checks
------------------------

``Frame.chill_plus`` and ``Frame.cages`` run on the cubic mW cell, while
``Frame.cages_by_signature`` counts the sI :math:`5^{12}`
cages and their distinct vertex atoms. ``input/fetch.py`` downloads the
cubic mW cell that seams-core v2.14.3 pins and checks its SHA-256; a
verified local copy is reused:

.. code:: python

    import subprocess
    import sys

    import pydseams as ds

    subprocess.run(
        [sys.executable, "input/fetch.py", "mW_cubic.lammpstrj"],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    ice = ds.read("input/traj/mW_cubic.lammpstrj", frame=1, atom_type=1)
    print("cubic:", ice.chill_plus().cubic, "ddc:", ice.cages().n_ic)
    assert ice.chill_plus().cubic == 4096 and ice.cages().n_ic == 4096

    guest = ds.read("input/traj/genice_sI.lammpstrj", atom_type=1)
    found = guest.cages_by_signature("512")
    print("5^12 cages:", len(found), "atoms:", found.n_atoms)
    assert len(found) == 2
    assert found.n_atoms == 40

    mixed = ds.read("input/traj/exampleTraj.lammpstrj", atom_type=2)
    interfacial = mixed.chill_plus().interClathrate
    cages = mixed.cages()
    print("interfacial clathrate:", interfacial, "waters outside complete ice cages:", cages.n_water)
    assert interfacial == 9 and cages.n_water == 250

CHILL+ labels nine local interfacial clathrate environments in the
mixed frame. All 250 waters are outside the complete ice cages counted
by ``cages()``. The two calls count different structures.
For the nanotube and monolayer analyses, see
`Confined water <confined-water.rst>`_.

Rendered examples
-----------------

The documentation build runs the analysis and renders the structures
below. The first two figures show molecular environments at ice
interfaces. The last two show cages in bulk clathrates.

.. figure:: ../_static/science/interface.png
   :alt: Molecular environments classified at an ice-water interface

   CHILL+ labels local environments across the ice-water interface.

.. figure:: ../_static/science/brine.png
   :alt: Ice and solution in a brine-front simulation

   A snapshot from the brine-front trajectory at 230 K.

.. figure:: ../_static/science/sii.png
   :alt: Water cage in a structure II clathrate

   Structure II clathrate. The cage search finds pentagonal
   dodecahedra and cages with twelve pentagonal and four hexagonal faces.

.. figure:: ../_static/science/sh.png
   :alt: Water cage in a structure H clathrate

   Structure H clathrate. The cage census distinguishes the small,
   medium, and large face signatures.

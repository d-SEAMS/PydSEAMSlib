=========================================
Count ion pairs and connected polar sites
=========================================


Use the d-SEAMS Python interface :cite:p:`goswamiDSEAMSDeferredStructural2020`
to find mutual nearest cation–anion pairs and measure the size of a
connected polar domain. The example has four sites in a periodic cube,
with one site per ion. It runs without a trajectory file.

.. code:: bash

    python -m pip install pydseamslib

Map simulation types to ion kinds
---------------------------------

Type 1 represents a cation head and type 2 represents an anion. The
numbers are simulation type labels. Use the labels from your input
topology when defining a site table. Coordinates and box lengths are
in angstroms.

Save and run the following blocks together as ``ion_structure.py``.

.. code:: python

    import pydseams as ds

    frame = ds.from_arrays(
        [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [7.0, 0.0, 0.0], [8.0, 0.0, 0.0]],
        [10.0, 10.0, 10.0],
        numbers=[1, 2, 1, 2],
    )
    sites = ds.parse_site_spec("1=cationHead,2=anion")

Count mutual nearest pairs
--------------------------

``Frame.pairs()`` represents each ion by the geometric centre of its
sites mapped to the ion kind.
A cation and an anion form a pair when each is the other's nearest
opposite ion under periodic distances. The returned indices refer to
the ion cloud from ``Frame.ion_cloud()``. For multi-atom ions, pass
the molecule IDs from the topology as ``mol_ids`` to ``ds.from_arrays()``
so the mapped sites are grouped by molecule.

.. code:: python

    pairs = frame.pairs(sites)
    print(f"{pairs.count} pairs among {pairs.n_cation} cations and {pairs.n_anion} anions")

::

    2 pairs among 2 cations and 2 anions

Measure a connected polar domain
--------------------------------

The polar selection includes the mapped cation heads and anions.
``Frame.domain()`` joins selected sites when their periodic separation
is within the cutoff. ``largest`` counts the sites in the largest
component and ``percolation`` divides that count by the selected-site
count. This fraction describes the extent of one component. A winding
test is needed to determine whether that component spans the periodic cell.

.. code:: python

    for cutoff in (1.1, 3.1):
        domain = frame.domain(sites, ds.SiteKind.polar, cutoff=cutoff)
        print(f"{cutoff:.1f} Å: {domain.largest} of {domain.n} sites ({domain.percolation:.2f})")

::

    1.1 Å: 2 of 4 sites (0.50)
    3.1 Å: 4 of 4 sites (1.00)

At 1.1 Å the two one-angstrom contacts form separate components.
At 3.1 Å the sites at x = 8 and x = 1 connect across the periodic
boundary. The count of mutual nearest pairs is still two.

For a water–ion question, use the `ion environment example <../howto/features.rst>`_
to measure the first-shell ice classes around each ion.

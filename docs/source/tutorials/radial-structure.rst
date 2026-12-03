====================================
Measure neighbour shells and density
====================================


Use the oxygen sites of a periodic ice Ih cell to read a radial
distribution function, count neighbours in the first shell, and check
that a slab density profile recovers the number of selected sites. The
d-SEAMS software paper uses spatial distributions to analyse bulk and
confined water :cite:p:`goswamiDSEAMSDeferredStructural2020`.

Read the oxygen sites
---------------------

Install the ``pydseamslib`` distribution. Run the Python examples from a
seams-core checkout containing ``input/traj/ice1h.lammpstrj``. This dump
contains one frame with 128 oxygen sites of LAMMPS type 1. Its coordinates
and box lengths are in angstroms.

.. code:: bash

    python -m pip install pydseamslib

Identify the first oxygen shell
-------------------------------

The radial distribution function :math:`g_{OO}(r)` is dimensionless. It compares
the observed number of oxygen neighbours in a spherical shell with the
number expected at the box-average oxygen density. The running
coordination number counts the average number of neighbours within a
sphere. Its radii are bin outer edges, while the radii returned by ``rdf``
are bin centres.

Use a 5 Å radial cutoff, below half the shortest side of this
orthorhombic cell. Read the running count at 3.5 Å to isolate the
first shell in this frame.

.. code:: python

    from math import isclose

    import pydseams as ds

    oxygen = 1
    radial_cutoff = 5.0
    bin_width = 0.1
    shell_edge = 3.5
    frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=oxygen, cutoff=shell_edge)
    assert frame.n_atoms == 128

    radii, radial = frame.rdf(oxygen, oxygen, cutoff=radial_cutoff, binwidth=bin_width)
    running = frame.running_cn(oxygen, oxygen, cutoff=radial_cutoff, binwidth=bin_width)
    assert len(radii) == len(radial) == len(running)
    first_shell_bin = round(shell_edge / (radial_cutoff / len(radii))) - 1
    first_shell = running[first_shell_bin]
    assert isclose(first_shell, frame.cn(oxygen, oxygen, shell_edge, binwidth=bin_width))
    mean_degree = sum(len(row) - 1 for row in frame.neighbor_list) / frame.n_atoms
    print(f"Oxygen neighbours within {shell_edge:.1f} Å: {mean_degree:.2f}")

::

    Oxygen neighbours within 3.5 Å: 4.00

Each neighbour-list row starts with the central site ID, which the
degree calculation excludes. Direct counting gives four neighbours in
the first shell. The RDF integral in d-SEAMS 2.16.0 gives 4.03 because
it uses the full oxygen density for a histogram that excludes the
central oxygen. The finite-cell correction is :math:`(N-1)/N` for :math:`N` sites of
one species. For another system, use the first minimum of its RDF to
locate the shell boundary, then evaluate the coordination number at
that distance.

Recover the oxygen count from the density profile
-------------------------------------------------

The slab profile measures oxygen number density along z in sites per
cubic angstrom. Equal-width slabs have equal volumes in this cell. To
recover the oxygen count, multiply the sum of the slab densities by the
volume of one slab. This checks the units and the type selection.

.. code:: python

    from math import isclose, prod

    import pydseams as ds

    frame = ds.read("input/traj/ice1h.lammpstrj", atom_type=1)
    assert frame.n_atoms == 128
    profile = frame.density(bins=12, axis="z", atom_type=1)
    slab_volume = prod(frame.box[:3]) / len(profile.rho)
    oxygen_count = sum(profile.rho) * slab_volume
    assert isclose(oxygen_count, frame.n_atoms)
    print(f"Oxygens recovered from the profile: {oxygen_count:.0f}")

::

    Oxygens recovered from the profile: 128

Use the density profile to locate layering along the chosen box axis.
For a planar radial distribution in confined water, use the
`in-plane RDF example <confined-water.rst>`_.

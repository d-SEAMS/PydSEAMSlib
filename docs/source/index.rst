
========
pydseams
========

.. raw:: html

   <p class="dseams-hero">
     <img src="_static/dseams/dseams-logo.png" alt="d-SEAMS logo" width="128" height="128" />
   </p>

.. grid:: 1 2 3 3
   :gutter: 2
   :padding: 1 1 0 0
   :class-container: sd-text-center

   .. grid-item-card:: Read
      :link: quickstart
      :link-type: doc
      :class-card: sd-shadow-sm

      Load a LAMMPS dump, XYZ, eOn ``.con``, or (with chemfiles) PDB, GRO, or DCD file as a ``Frame``.

   .. grid-item-card:: Classify
      :link: tutorials/classify-ice
      :link-type: doc
      :class-card: sd-shadow-sm

      CHILL+ labels and HC / DDC cage scores on one frame.

   .. grid-item-card:: Bind
      :link: howto/ase
      :link-type: doc
      :class-card: sd-shadow-sm

      Round-trip ASE ``Atoms``. Optional solvis view of the same cloud.

About
-----

``pydseams`` is the Python package for the d-SEAMS molecular simulation
analysis engine. The compiled extension module is ``pydseams.yoda``,
wrapped by ``Frame``, ``read``, ASE adapters, and optional solvis
visualisation. The same wheel also provides ``import pydseamslib`` and
``import dseams`` (over the C API).

The engine and the ``seams`` CLI live in
`seams-core <https://github.com/d-SEAMS/seams-core>`_. Lua is
``dseams`` in `yodaStruct <https://github.com/d-SEAMS/yodaStruct>`_.
Use the header **Docs** menu to jump to the engine docs, the Lua front
end, and the neighbour backends (vesin cutoff lists, linkcell k-NN).

.. code:: python

    import pydseams as ds

    a = 2.75 * 4 / 3**0.5
    basis = (
        (0, 0, 0),
        (0.5, 0.5, 0),
        (0.5, 0, 0.5),
        (0, 0.5, 0.5),
        (0.25, 0.25, 0.25),
        (0.75, 0.75, 0.25),
        (0.75, 0.25, 0.75),
        (0.25, 0.75, 0.75),
    )
    xyz = [
        [(i + x) * a, (j + y) * a, (k + z) * a]
        for i in range(3)
        for j in range(3)
        for k in range(3)
        for x, y, z in basis
    ]
    frame = ds.from_arrays(xyz, [3 * a, 3 * a, 3 * a])
    print(frame.chill_plus())
    print(frame.cages())

Book and video
--------------

The d-SEAMS book covers the Python front end in
`Python <https://docs.dseams.info/stable/python.html>`_ and the
`Python Frame <https://docs.dseams.info/reference/python-frame.html>`_
reference. A walkthrough video is on
`Odysee <https://odysee.com/dseams-python:be29b99d4059bf4afe45ad0a9ca71e20bf11beaa>`_.

.. raw:: html

   <iframe class="dseams-video"
           src="https://odysee.com/$/embed/dseams-python:be29b99d4059bf4afe45ad0a9ca71e20bf11beaa"
           title="pydseams walkthrough"
           width="100%" style="aspect-ratio: 16 / 9; border: 0;"
           loading="lazy" allowfullscreen></iframe>

Suite stack
-----------

Python helpers sit on the compiled ``yoda`` module. The same
``libyodaLib`` engine backs the ``seams`` CLI and the Lua ``dseams``
module.

.. mermaid::

   flowchart TB
     subgraph engine["seams-core"]
       LIB[libyodaLib]
     end
     subgraph compiled["pydseams.yoda"]
       YODA[yoda]
       ALIAS["_core / cyoda"]
     end
     subgraph helpers["Python helpers"]
       READ[ds.read]
       FRAME[Frame]
       ASE[from_ase / to_ase]
       SOL[to_solvis]
     end
     CLI["seams CLI"]
     LUA["yodaStruct / dseams"]
     LC["linkcell k-NN"]
     VE["vesin cutoff"]
     LC --> LIB
     VE --> LIB
     LIB --> YODA
     YODA --- ALIAS
     LIB --> CLI
     LIB --> LUA
     YODA --> READ
     YODA --> FRAME
     FRAME --> ASE
     FRAME --> SOL

Documentation structure
-----------------------

This documentation follows the `Diataxis <https://diataxis.fr/>`_
framework.

.. toctree::
   :maxdepth: 2
   :caption: Getting Started

   quickstart

.. toctree::
   :maxdepth: 2
   :caption: Tutorials

   tutorials/index
   tutorials/classify-ice
   tutorials/dseams
   tutorials/bulk-ice
   tutorials/ice-and-clathrate
   tutorials/hydrogen-bonds
   tutorials/rings
   tutorials/order-parameters
   tutorials/confined-water
   tutorials/paper-figures

.. toctree::
   :maxdepth: 2
   :caption: How-to

   howto/index
   howto/install
   howto/ase
   howto/solvis
   howto/features
   howto/tools
   howto/faq
   howto/troubleshooting

.. toctree::
   :maxdepth: 2
   :caption: Explanation

   explanation/index
   explanation/yoda-surface
   explanation/frame
   explanation/citation

.. toctree::
   :maxdepth: 2
   :caption: Reference

   reference/index
   reference/python
   api
   reference/dseams
   lang/python
   lang/task-python

.. toctree::
   :maxdepth: 1
   :caption: Development

   history

Related projects
----------------

`seams-core <https://github.com/d-SEAMS/seams-core>`_
    ``libyodaLib`` and the ``seams`` CLI

`yodaStruct <https://github.com/d-SEAMS/yodaStruct>`_
    Lua / Fennel ``require("dseams")``

`linkcell <https://github.com/d-SEAMS/linkcell>`_
    periodic linked-cell k-nearest neighbours

vesin
    optional cutoff cell list (``neighListO``); brute force if not built

`d-SEAMS engine docs <https://docs.dseams.info>`_
    C++ API and theory

`dseams.info <https://dseams.info>`_
    project site

License
-------

MIT. Cite the d-SEAMS paper (DOI
`10.1021/acs.jcim.0c00031 <https://doi.org/10.1021/acs.jcim.0c00031>`_).
See `How to cite <explanation/citation.rst>`_.

Indices and tables
==================

- :ref:`genindex`
- :ref:`modindex`
- :ref:`search`

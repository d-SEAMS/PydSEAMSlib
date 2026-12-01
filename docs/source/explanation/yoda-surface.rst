====================
The Python interface
====================


A ``pydseams.Frame`` holds one configuration and provides the same analysis
methods whether the coordinates come from a file, a NumPy array, or ASE.
Use ``read`` for a file and ``iter_trajectory`` for a sequence. Both return frames
you can pass to routines such as ``Frame.chill_plus`` and ``Frame.voronoi``.

Analyses across frames accept the inputs they need directly.
``hbond_lifetime`` takes a sequence of bond sets, and ``unwrap_positions``
takes coordinates and cells. The package calls the native d-SEAMS engine
for the numerical work.

See the `tutorials <../tutorials/index.rst>`_ for worked examples and the
`Python reference <../reference/python.rst>`_ for arguments and return values.

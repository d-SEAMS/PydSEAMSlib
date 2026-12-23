`iter_trajectory`, and `read` with `atom_name`, take the cell of a tilted box
correctly from every release of readcon-chemfiles. Release 0.27.3 gives the
cell vectors as rows, and the releases before it give them as columns. With
readcon-chemfiles 0.27.3, `pydseamslib` 2.14.2 to 2.20.0 reads a tilted cell
transposed and returns turned positions and other neighbours without an error.
A box with three right angles is not affected. To stay on one of these
versions, install `readcon-chemfiles<0.27.3`.

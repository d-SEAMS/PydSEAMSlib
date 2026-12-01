# Analyse NumPy coordinates

Use `pydseams.Frame.from_arrays` when you have coordinates in memory. The frame offers the analyses available to snapshots read from trajectories.

## Classify an eight-atom cubic ice cell

On the eight-atom diamond cubic unit cell (nearest-neighbour spacing 2.75 Å),
every oxygen is cubic and mean $q_6$ is `0.628539`:

```python
import math
import numpy as np
import pydseams as ds

edge = 2.75 * 4.0 / math.sqrt(3.0)
sites = (
    (0, 0, 0),
    (0.5, 0.5, 0),
    (0.5, 0, 0.5),
    (0, 0.5, 0.5),
    (0.25, 0.25, 0.25),
    (0.75, 0.75, 0.25),
    (0.75, 0.25, 0.75),
    (0.25, 0.75, 0.75),
)
pos = np.array([[x * edge, y * edge, z * edge] for x, y, z in sites])
box = (edge, edge, edge)

frame = ds.Frame.from_arrays(pos, box)
counts = frame.chill_plus()
q6 = np.asarray(frame.steinhardt(6)["ql"])

assert frame.n_atoms == 8
assert counts.cubic == 8
assert abs(float(q6.mean()) - 0.628539) < 1e-5
assert sum(len(row) - 1 for row in frame.neighbor_list) == 32
print("cubic:", counts.cubic, "mean q6:", round(float(q6.mean()), 6))
```

## Rings, cages, and shell symmetry on a supercell

Topological cage and primitive-ring analyses require periodic boxes
wider than twice the neighbour cutoff (`> 7.0` Å). On a 3x3x3 cubic
diamond supercell (216 atoms), every atom belongs to a double-diamond
cage (`n_ic == 216`) and every primitive ring is a six-ring:

```python
import math
import numpy as np
import pydseams as ds

edge = 2.75 * 4.0 / math.sqrt(3.0)
sites = (
    (0, 0, 0),
    (0.5, 0.5, 0),
    (0.5, 0, 0.5),
    (0, 0.5, 0.5),
    (0.25, 0.25, 0.25),
    (0.75, 0.75, 0.25),
    (0.75, 0.25, 0.75),
    (0.25, 0.75, 0.75),
)
pos = np.array(
    [
        [(i + x) * edge, (j + y) * edge, (k + z) * edge]
        for i in range(3)
        for j in range(3)
        for k in range(3)
        for x, y, z in sites
    ]
)
box = (3 * edge, 3 * edge, 3 * edge)

frame = ds.Frame.from_arrays(pos, box)
rings = frame.ring_census(6, graph="cutoff")
cages = frame.cages(seeded=False)
signature = frame.cages_by_signature("512", edge="none")
shell = frame.shell_symmetry()

assert rings == {6: 432}
assert (cages.n_ih, cages.n_ic, cages.n_water) == (0, 216, 0)
assert len(signature) == 0
assert np.all(shell == 1)
print("six-rings:", rings[6], "DDC atoms:", cages.n_ic)
```

## Convert an ASE configuration

Install the ASE extra with `python -m pip install 'pydseamslib[ase]'`.
Pass the `Atoms` object to `pydseams.from_ase` to use the same `Frame`
methods on its coordinates and cell.

```python
from ase import Atoms
import pydseams as ds

atoms = Atoms("O" * len(pos), positions=pos, cell=list(box), pbc=True)
frame = ds.from_ase(atoms)
assert frame.n_atoms == len(atoms)
assert frame.chill_plus(rule="ovito").cubic == 216
```

You can also run the cubic-cell self-check.

```bash
python -m pydseams
```

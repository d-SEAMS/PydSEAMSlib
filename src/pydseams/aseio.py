"""ASE ``Atoms`` in and out of a :class:`~pydseams.frame.Frame`.

Optional extra: ``pip install 'pydseamslib[ase]'``. The compiled engine
does not import ASE; this module is the adapter.
"""

from __future__ import annotations

import math
import numbers as _py_numbers


def _require_ase():
    try:
        import ase
        from ase import Atoms
        from ase.data import chemical_symbols
    except ImportError as exc:
        raise ImportError(
            "ASE interop needs the ase package. "
            "Install it with: pip install 'pydseamslib[ase]'"
        ) from exc
    return ase, Atoms, chemical_symbols


def _bad_bool(item):
    kind = getattr(getattr(item, "dtype", None), "kind", "")
    return isinstance(item, bool) or kind == "b"


def _token(item):
    if _bad_bool(item):
        raise TypeError(
            "select does not accept booleans; use a symbol or atomic number"
        )
    if isinstance(item, str):
        if not item or item.strip() != item:
            raise ValueError(f"invalid chemical symbol {item!r}")
        return item
    if isinstance(item, _py_numbers.Integral):
        value = int(item)
    else:
        try:
            as_float = float(item)
        except (TypeError, ValueError, OverflowError) as exc:
            raise TypeError(
                f"select entry {item!r} is not a symbol or atomic number"
            ) from exc
        if not math.isfinite(as_float) or as_float != math.trunc(as_float):
            raise ValueError(f"atomic number must be a finite integer, got {item!r}")
        value = int(as_float)
    if value < 0:
        raise ValueError(f"atomic number must be >= 0, got {value}")
    return value


def _coerce_select(select):
    if select is None:
        return None
    if isinstance(select, str) or _bad_bool(select):
        return _token(select)
    if isinstance(select, (set, frozenset)):
        if len(select) > 1:
            raise TypeError(
                "set select has no order; pass a list or tuple with the analysed species first"
            )
        select = tuple(select)
    shape = getattr(select, "shape", None)
    if shape is not None and hasattr(select, "tolist"):
        shape = tuple(shape)
        if shape == ():
            return _coerce_select(select.tolist())
        if len(shape) != 1:
            raise TypeError("select array must be 1-dimensional")
        select = tuple(select.tolist())
    if isinstance(select, (list, tuple)):
        return tuple(_token(item) for item in select)
    return _token(select)


def _as_mol_id(value):
    if _bad_bool(value):
        raise ValueError("mol-id must be an integer")
    if isinstance(value, _py_numbers.Integral):
        return int(value)
    try:
        as_float = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"mol-id must be an integer, got {value!r}") from exc
    if not math.isfinite(as_float) or as_float != math.trunc(as_float):
        raise ValueError(f"mol-id must be a finite integer, got {value!r}")
    return int(as_float)


def _positive_finite(name, value):
    if _bad_bool(value):
        raise TypeError(f"{name} must be a real number")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise TypeError(f"{name} must be a real number") from exc
    if not math.isfinite(number) or number <= 0.0:
        raise ValueError(f"{name} must be finite and positive, got {value!r}")
    return number


def _nearest_indices(h_pos, positions, cell):
    import numpy as np
    from ase.geometry import get_distances

    h_arr = np.asarray(h_pos, dtype=float)
    p_arr = np.asarray(positions, dtype=float)
    if not np.isfinite(h_arr).all() or not np.isfinite(p_arr).all():
        raise ValueError("non-finite coordinates in hydrogen assignment")
    nearest = np.empty(len(h_arr), dtype=np.int64)
    step = 2048
    for i0 in range(0, len(h_arr), step):
        hi = h_arr[i0 : i0 + step]
        best_d = np.full(len(hi), np.inf)
        best_j = np.zeros(len(hi), dtype=np.int64)
        for j0 in range(0, len(p_arr), step):
            pj = p_arr[j0 : j0 + step]
            _, dist = get_distances(hi, pj, cell=cell, pbc=True)
            dist = np.atleast_2d(np.asarray(dist, dtype=float))
            if dist.shape != (len(hi), len(pj)) or not np.isfinite(dist).all():
                raise ValueError("non-finite or malformed hydrogen distances")
            local = dist.argmin(axis=1)
            chosen = dist[np.arange(len(hi)), local]
            better = chosen < best_d
            best_d[better] = chosen[better]
            best_j[better] = local[better] + j0
        nearest[i0 : i0 + len(hi)] = best_j
    return nearest


def _assign_array(atoms, name, values, n):
    import numpy as np

    array = np.asarray(values)
    if array.ndim < 1 or int(array.shape[0]) != int(n):
        raise ValueError(f"{name} length does not match n_atoms={n}")
    atoms.arrays[name] = array


def _mask(atoms, select):
    symbols = list(atoms.get_chemical_symbols())
    numbers = []
    for z in atoms.numbers:
        token = _token(z)
        if not isinstance(token, int):
            raise TypeError("ASE atomic numbers must be integers")
        numbers.append(token)
    if len(symbols) != len(atoms) or len(numbers) != len(atoms):
        raise ValueError("ASE symbols and atomic numbers differ in length")
    select = _coerce_select(select)
    if select is None:
        return [True] * len(symbols)
    if isinstance(select, str):
        return [sym == select for sym in symbols]
    if isinstance(select, tuple):
        wanted = set(select)
        return [sym in wanted or z in wanted for sym, z in zip(symbols, numbers)]
    return [z == select for z in numbers]


def _analysed_number(atoms, select, numbers):
    """Analysed Z: first sequence entry if it is present, else numbers[0]."""
    select = _coerce_select(select)
    symbols = list(atoms.get_chemical_symbols())
    z_all = []
    for z in atoms.numbers:
        token = _token(z)
        if not isinstance(token, int):
            raise TypeError("ASE atomic numbers must be integers")
        z_all.append(token)
    kept = {int(z) for z in numbers}
    if isinstance(select, tuple) and select:
        first = select[0]
        if isinstance(first, str):
            for sym, z in zip(symbols, z_all):
                if sym == first and z in kept:
                    return z
            raise ValueError(
                f"analysis species {first!r} is not in the selected atoms; "
                f"symbols={sorted(set(symbols))}"
            )
        if first not in kept:
            raise ValueError(f"analysis species Z={first} is not in the selected atoms")
        return int(first)
    if not numbers:
        raise ValueError("no atoms matched select")
    return int(numbers[0])


def _restricted_cell(atoms):
    """Canonicalize an ASE cell to LAMMPS restricted-triclinic form."""
    import numpy as np

    pbc = np.asarray(atoms.get_pbc(), dtype=bool).reshape(-1)
    if pbc.shape != (3,) or not bool(np.all(pbc)):
        raise ValueError("from_ase requires a cell periodic in all three directions")
    matrix = np.asarray(atoms.get_cell(), dtype=float)
    if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
        raise ValueError("from_ase requires a finite 3x3 cell")
    singular = np.linalg.svd(matrix, compute_uv=False)
    largest, smallest = float(singular[0]), float(singular[-1])
    tol = np.finfo(float).eps * max(1.0, largest)
    if not np.isfinite(largest) or not np.isfinite(smallest) or smallest <= tol:
        raise ValueError("from_ase cannot convert a singular cell")
    # QR of the transposed cell gives the lower-triangular LAMMPS cell.
    # Flip corresponding columns and rows to keep all edge lengths positive.
    orthogonal, upper = np.linalg.qr(matrix.T)
    signs = np.where(np.diag(upper) < 0.0, -1.0, 1.0)
    restricted = upper.T * signs
    rotation = orthogonal.T * signs[:, None]
    if not np.isfinite(restricted).all() or not np.isfinite(rotation).all():
        raise ValueError("from_ase cannot convert a non-finite cell")
    if np.any(np.diag(restricted) <= 0.0):
        raise ValueError("from_ase cannot convert a singular cell")
    positions = np.asarray(atoms.get_positions(), dtype=float)
    if (
        positions.ndim != 2
        or positions.shape != (len(atoms), 3)
        or not np.isfinite(positions).all()
    ):
        raise ValueError("from_ase requires finite positions with shape (N, 3)")
    positions = positions @ rotation.T
    get_disp = getattr(atoms, "get_celldisp", None)
    raw_origin = (
        get_disp() if get_disp is not None else getattr(atoms, "_celldisp", np.zeros(3))
    )
    origin = np.asarray(raw_origin, dtype=float).reshape(3) @ rotation.T
    if not np.isfinite(origin).all():
        raise ValueError("from_ase requires a finite cell origin")
    return restricted, rotation, positions, origin


def _dump_box(cell, origin):
    """Encode restricted cell rows as LAMMPS bound spans and tilts."""
    lx = float(cell[0, 0])
    xy, ly = float(cell[1, 0]), float(cell[1, 1])
    xz, yz, lz = float(cell[2, 0]), float(cell[2, 1]), float(cell[2, 2])
    finite_box = (
        lx,
        ly,
        lz,
        xy,
        xz,
        yz,
        float(origin[0]),
        float(origin[1]),
        float(origin[2]),
    )
    if not all(math.isfinite(v) for v in finite_box):
        raise ValueError("from_ase cannot convert a non-finite cell or origin")
    if min(lx, ly, lz) <= 0.0:
        raise ValueError("from_ase cannot convert a cell with a non-positive edge")
    dust = max(abs(float(cell[0, 1])), abs(float(cell[0, 2])), abs(float(cell[1, 2])))
    if dust > 1e-6 * max(lx, ly, lz, 1.0):
        raise ValueError("from_ase cell is not lower-triangular LAMMPS form")
    xmin = min(0.0, xy, xz, xy + xz)
    xmax = max(0.0, xy, xz, xy + xz)
    ymin = min(0.0, yz)
    ymax = max(0.0, yz)
    box = [lx + xmax - xmin, ly + ymax - ymin, lz, xy, xz, yz]
    box_low = [
        float(origin[0]) + xmin,
        float(origin[1]) + ymin,
        float(origin[2]),
    ]
    return box, box_low


def frame_from_ase(cls, atoms, select="O", cutoff=3.5, bonded="auto"):
    """Construct ``cls`` (a :class:`~pydseams.frame.Frame`) from ASE ``Atoms``.

    Parameters
    ----------
    cls : type
        :class:`~pydseams.frame.Frame` or a subclass.
    atoms : ase.Atoms
        Configuration with a nonsingular cell periodic in all three directions.
    select : str, int or sequence, optional
        Chemical symbol or atomic number kept for analysis. Default
        ``"O"``. ``None`` keeps every atom. A sequence such as
        ``("O", "Na", "Cl")`` keeps every listed species in the cloud
        and analyses the first; the others stay as their atomic
        numbers in ``c_type``, which is what
        :func:`pydseams.features.ion_environment` reads.
    cutoff : float, optional
        Neighbour cutoff in Angstroms. Default ``3.5``.
    bonded : {"auto", "hbond", "cutoff"}, optional
        Graph for rings. ``"auto"`` becomes ``"hbond"`` when the
        ``Atoms`` contain hydrogen and the selected analysis cloud
        excludes hydrogen; otherwise it becomes ``"cutoff"``. Explicit
        ``"hbond"`` also requires a heavy-atom selection.

    Returns
    -------
    Frame
        Selected-species cloud plus an optional hydrogen cloud for
        hydrogen-bond analysis.

    Raises
    ------
    ImportError
        If ASE is not installed.
    TypeError
        If ``atoms`` has no ``get_positions``.
    ValueError
        If the cell is singular, is not fully periodic, or ``select`` matches
        no atom, or if ``bonded="hbond"`` selects hydrogen.

    Notes
    -----
    For a heavy-atom selection, hydrogens stay in a side cloud so the
    analysed species remain the CHILL / ring particles. General cells are
    rotated into LAMMPS restricted form for analysis and restored by
    :func:`frame_to_ase`. An ASE ``mol-id`` array supplies molecule
    ownership. Without it, each hydrogen belongs to the nearest selected atom
    under the minimum-image convention.
    """
    _, _Atoms, _ = _require_ase()
    if not hasattr(atoms, "get_positions"):
        raise TypeError("from_ase expects an ASE Atoms object")
    if bonded not in ("auto", "hbond", "cutoff"):
        raise ValueError(f"bonded must be 'auto', 'hbond', or 'cutoff', got {bonded!r}")
    if cutoff is None:
        from . import config

        cutoff = config.cutoff()
    cutoff = _positive_finite("cutoff", cutoff)
    keep = _mask(atoms, select)
    if not any(keep):
        raise ValueError(
            f"no atoms matched select={select!r}; "
            f"symbols={sorted(set(atoms.get_chemical_symbols()))}"
        )
    cell, rotation, transformed, origin = _restricted_cell(atoms)
    box, box_low = _dump_box(cell, origin)
    selected_indices = [i for i, yes in enumerate(keep) if yes]
    positions = [xyz for xyz, yes in zip(transformed, keep) if yes]
    numbers = [int(z) for z, yes in zip(atoms.numbers, keep) if yes]
    symbols = [s for s, yes in zip(atoms.get_chemical_symbols(), keep) if yes]
    atom_type = _analysed_number(atoms, select, numbers)
    selected_hydrogen = any(symbol == "H" for symbol in symbols)
    if bonded == "hbond" and selected_hydrogen:
        raise ValueError(
            'bonded="hbond" requires a heavy-atom selection that excludes H'
        )
    from .frame import _cloud_from_positions

    source_mol_ids = atoms.get_array("mol-id") if atoms.has("mol-id") else None
    if source_mol_ids is not None and len(source_mol_ids) != len(atoms):
        raise ValueError("mol-id length does not match the atom count")
    if source_mol_ids is None:
        mol_ids = list(range(1, len(selected_indices) + 1))
    else:
        mol_ids = [_as_mol_id(source_mol_ids[i]) for i in selected_indices]
    cloud = _cloud_from_positions(
        positions,
        box,
        numbers,
        box_low=box_low,
        mol_ids=mol_ids,
    )
    h_indices = [
        i
        for i, symbol in enumerate(atoms.get_chemical_symbols())
        if symbol == "H" and not keep[i]
    ]
    h_pos = [transformed[i] for i in h_indices]
    h_cloud = None
    if h_pos:
        if source_mol_ids is None:
            nearest = _nearest_indices(h_pos, positions, cell)
            h_mol_ids = [mol_ids[int(j)] for j in nearest]
        else:
            h_mol_ids = [_as_mol_id(source_mol_ids[i]) for i in h_indices]
        h_cloud = _cloud_from_positions(
            h_pos,
            box,
            [1] * len(h_pos),
            box_low=box_low,
            mol_ids=h_mol_ids,
        )
    if bonded == "auto":
        bonded = "hbond" if h_cloud is not None and not selected_hydrogen else "cutoff"
    return cls(
        atom_type=atom_type,
        cutoff=cutoff,
        bonded=bonded,
        cloud=cloud,
        h_cloud=h_cloud,
        symbols=symbols,
        cell_rotation=rotation,
    )


def frame_to_ase(frame):
    """Build an ASE ``Atoms`` from a :class:`~pydseams.frame.Frame`.

    Parameters
    ----------
    frame : Frame
        Configuration to export.

    Returns
    -------
    ase.Atoms
        Periodic cell in its imported orientation. Symbols come from the ASE
        import when present; LAMMPS-only frames fall back to ``O``.

    Notes
    -----
    After :meth:`~pydseams.frame.Frame.chill_plus` (or
    :meth:`~pydseams.frame.Frame.chill`), ``atoms.arrays['ice_type']``
    holds the per-atom labels. After
    :meth:`~pydseams.frame.Frame.cages`, ``atoms.arrays['hc']`` and
    ``atoms.arrays['ddc']`` hold the cage flags.
    ``atoms.info['dseams_n_atoms']`` is the analysed particle count.
    """
    import numpy as np

    _, Atoms, _ = _require_ase()
    from .frame import _dump_geometry

    n = int(frame.n_atoms)
    if frame._symbols is not None:
        symbols = list(frame._symbols)
        if len(symbols) != n:
            raise ValueError(
                f"frame symbols length {len(symbols)} does not match n_atoms={n}"
            )
    else:
        # LAMMPS type 8 is oxygen in the periodic table; type 1 or 2
        # from a water dump is not. Prefer O for the analysed species.
        fallback = "O"
        symbols = [fallback] * n
    restricted, origin = _dump_geometry(frame.cloud.box, frame.cloud.boxLow)
    rotation = getattr(frame, "_cell_rotation", None)
    if rotation is None:
        rotation = np.eye(3)
    rotation = np.asarray(rotation, dtype=float)
    if rotation.shape != (3, 3) or not np.isfinite(rotation).all():
        raise ValueError("frame cell rotation must be a finite 3x3 matrix")
    det_r = float(np.linalg.det(rotation))
    if not math.isfinite(det_r) or abs(abs(det_r) - 1.0) > 1e-6:
        raise ValueError("frame cell rotation must be orthogonal")
    positions = np.asarray(frame.positions, dtype=float) @ rotation
    cell = np.asarray(restricted, dtype=float) @ rotation
    celldisp = np.asarray(origin, dtype=float).reshape(3) @ rotation
    if positions.shape != (n, 3) or not np.isfinite(positions).all():
        raise ValueError("frame.positions must be finite with shape (n_atoms, 3)")
    if (
        cell.shape != (3, 3)
        or not np.isfinite(cell).all()
        or not np.isfinite(celldisp).all()
    ):
        raise ValueError("frame cell and origin must be finite")
    atoms = Atoms(
        symbols=symbols,
        positions=positions,
        cell=cell,
        pbc=True,
    )
    atoms.set_celldisp(celldisp)
    ice = [pt.iceType.name for pt in frame.cloud.pts]
    if len(ice) != n:
        raise ValueError(f"ice labels length {len(ice)} does not match n_atoms={n}")
    if any(name != "unclassified" for name in ice):
        _assign_array(atoms, "ice_type", ice, n)
    score = getattr(frame, "_cages", None)
    if score is not None:
        _assign_array(atoms, "hc", list(score.hc), n)
        _assign_array(atoms, "ddc", list(score.ddc), n)
    atoms.info["dseams_n_atoms"] = n
    return atoms

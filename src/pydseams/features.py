"""Per-frame and per-molecule ice features for kinetic modelling.

:class:`IceFeaturizer` walks a :class:`~pydseams.frame.Trajectory` and
returns what a Markov-state-model or committor pipeline consumes: one
feature vector per frame (cage counts, the largest connected cage
cluster, cubicity, CHILL+ counts, ring counts) and one integer state per
molecule per frame (water, ice Ic, ice Ih, mixed). The arrays are plain
NumPy, which is what deeptime takes directly; :func:`to_pyemma_featurizer`
registers the same per-frame vector as a custom feature with PyEMMA.
PyEMMA has been in maintenance mode since 2022 and deeptime is its
successor; both adapters are here because both still appear in the
nucleation literature.

Everything is deterministic and label-based, so a feature file from one
machine equals the same file from another to the last integer.
"""

from __future__ import annotations

import numpy as np

from . import _yoda as yoda

STATE_WATER, STATE_IC, STATE_IH, STATE_MIXED = 0, 1, 2, 3
STATE_NAMES = ("water", "ic", "ih", "mixed")

FEATURE_NAMES = (
    "n_ice",
    "n_max",
    "n_clusters",
    "n_ic",
    "n_ih",
    "n_mixed",
    "cubicity",
    "chill_cubic",
    "chill_hexagonal",
    "chill_interfacial",
    "chill_clathrate",
    "chill_interclathrate",
    "chill_water",
    "chill_max",
    "six_rings",
)

ION_LIQUID, ION_FRONT, ION_ICE = 0, 1, 2
ION_STATE_NAMES = ("liquid", "front", "ice")
ION_FEATURE_NAMES = (
    "n_ion_ice",
    "n_ion_front",
    "n_ion_liquid",
    "ion_shell_ice",
)


def ion_environment(frame, states, ion_types, cutoff=None):
    """Ice content of the first water shell of every ion.

    Ions are not part of the hydrogen-bond network; the cage assignment
    runs on the water alone and the ions are read against it. A frame
    built with ``all_atoms=True`` or :meth:`Frame.from_arrays` carries
    every species in its cloud; ``frame.atom_type`` names the water. The
    engine's ``ionEnvironment`` does the work when the compiled module
    exposes it; the NumPy path below gives the same answer on older
    engines.

    Parameters
    ----------
    frame : Frame
        Frame whose cloud holds water and ions.
    states : array of int8
        Per-atom states from :meth:`IceFeaturizer.frame_features`;
        non-water entries are ignored.
    ion_types : iterable of int
        ``c_type`` codes of the ions.
    cutoff : float, optional
        First-shell radius in Angstrom. Default ``frame.cutoff``.

    Returns
    -------
    (indices, shell, fraction, ion_states)
        Cloud indices of the ions, the water count in each first shell,
        the fraction of that shell carrying an ice label, and one of
        ``ION_ICE`` (whole shell ice), ``ION_LIQUID`` (no ice) or
        ``ION_FRONT`` per ion. An ion with an empty shell is liquid.
    """
    cut = float(frame.cutoff if cutoff is None else cutoff)
    if not np.isfinite(cut) or cut < 0.0:
        raise ValueError("cutoff must be finite and non-negative")
    pts = frame.cloud.pts
    types = np.array([p.c_type for p in pts])
    ions = np.nonzero(np.isin(types, list(ion_types)))[0]
    states = np.asarray(states)
    if states.ndim != 1:
        raise ValueError(f"states must be 1-D, got shape {states.shape}")
    if states.shape[0] != len(pts):
        water_n = int(np.count_nonzero(types == frame.atom_type))
        if states.shape[0] != water_n:
            raise ValueError(
                f"states length {states.shape[0]} matches neither cloud {len(pts)} nor {water_n} waters"
            )
        full = np.zeros(len(pts), dtype=np.result_type(states, np.int8))
        full[types == frame.atom_type] = states
        states = full
    if hasattr(yoda, "ionEnvironment"):
        env = yoda.ionEnvironment(
            frame.cloud,
            [bool(s != STATE_WATER) for s in states],
            [int(i) for i in ions],
            int(frame.atom_type),
            cut,
        )
        ion_states = np.array(
            [
                ION_ICE
                if s == yoda.IonState.ice
                else ION_FRONT
                if s == yoda.IonState.front
                else ION_LIQUID
                for s in env.state
            ],
            dtype=np.int8,
        )
        return (
            np.asarray(env.ion, dtype=int),
            np.asarray(env.shell, dtype=int),
            np.asarray(env.iceFraction, dtype=float),
            ion_states,
        )
    pos = np.array([[p.x, p.y, p.z] for p in pts], dtype=float)
    box_full = np.asarray(frame.box, dtype=float)
    if box_full.size >= 6 and np.max(np.abs(box_full[3:6])) > 1e-12:
        raise ValueError(
            "ion_environment NumPy fallback is orthorhombic only; "
            "use yoda.ionEnvironment for a tilted box"
        )
    box = box_full[:3]
    water = np.nonzero(types == frame.atom_type)[0]
    ice_water = states[water] != STATE_WATER
    water_pos = pos[water]
    shell = np.zeros(len(ions), dtype=int)
    fraction = np.zeros(len(ions), dtype=float)
    ion_states = np.full(len(ions), ION_LIQUID, dtype=np.int8)
    for j, i in enumerate(ions):
        d = water_pos - pos[i]
        d -= box * np.round(d / box)
        near = np.sqrt((d**2).sum(axis=1)) < cut
        shell[j] = int(near.sum())
        if shell[j] == 0:
            continue
        fraction[j] = float(ice_water[near].mean())
        if fraction[j] >= 1.0:
            ion_states[j] = ION_ICE
        elif fraction[j] > 0.0:
            ion_states[j] = ION_FRONT
    return ions, shell, fraction, ion_states


def ion_features(frame, states, ion_types, cutoff=None):
    """Per-frame ion summary in the order of :data:`ION_FEATURE_NAMES`."""
    _, shell, fraction, ion_states = ion_environment(frame, states, ion_types, cutoff)
    return np.array(
        [
            int((ion_states == ION_ICE).sum()),
            int((ion_states == ION_FRONT).sum()),
            int((ion_states == ION_LIQUID).sum()),
            float(fraction[shell > 0].mean()) if (shell > 0).any() else 0.0,
        ],
        dtype=float,
    )


def count_frames(filename):
    """Stored frames in a LAMMPS dump (``ITEM: TIMESTEP`` headers)."""
    n = 0
    with open(filename, "rb") as fh:
        for line in fh:
            if line.startswith(b"ITEM: TIMESTEP"):
                n += 1
    return n


def _as_index(value, n):
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, np.integer, float, np.floating)
    ):
        return -1
    if isinstance(value, (float, np.floating)) and (
        not np.isfinite(value) or not float(value).is_integer()
    ):
        return -1
    k = int(value)
    return k if 0 <= k < n else -1


def _components(flags, rows):
    """Largest component and its count. A leading self index is skipped."""
    n = len(flags)
    parent = list(range(n))
    rank = [0] * n

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in range(n):
        if not flags[i] or i >= len(rows) or rows[i] is None:
            continue
        row = rows[i]
        start = 1 if len(row) and _as_index(row[0], n) == i else 0
        for raw in row[start:]:
            j = _as_index(raw, n)
            if j < 0 or not flags[j]:
                continue
            a, b = root(i), root(j)
            if a == b:
                continue
            if rank[a] < rank[b]:
                a, b = b, a
            parent[b] = a
            if rank[a] == rank[b]:
                rank[a] += 1
    sizes = {}
    for i in range(n):
        if flags[i]:
            r = root(i)
            sizes[r] = sizes.get(r, 0) + 1
    if not sizes:
        return 0, 0
    return int(max(sizes.values())), len(sizes)


class IceFeaturizer:
    """Turn a trajectory into per-frame features and per-molecule states.

    Parameters
    ----------
    trajectory : Trajectory
        An open :class:`~pydseams.frame.Trajectory`; frames are visited
        with :meth:`~pydseams.frame.Frame.load_frame`, so the
        incremental updaters stay warm.
    k : int, optional
        Neighbours in the four-nearest graphs. Default ``4``.
    ring_adjacent : bool, optional
        Ring-adjacent completion of the seeded assignment. Default
        ``True``.
    chill : bool, optional
        Also compute CHILL+ on the cutoff graph. Default ``True``.
    ion_types : iterable of int, optional
        ``c_type`` codes of ions present in the cloud. When given, the
        vector gains :data:`ION_FEATURE_NAMES` from
        :func:`ion_features`.
    """

    def __init__(self, trajectory, k=4, ring_adjacent=True, chill=True, ion_types=()):
        self.trajectory = trajectory
        self.k = k
        self.ring_adjacent = ring_adjacent
        self.chill = chill
        self.ion_types = tuple(int(t) for t in ion_types)

    @property
    def feature_names(self):
        names = list(FEATURE_NAMES)
        if self.ion_types:
            names += list(ION_FEATURE_NAMES)
        return names

    def frame_features(self):
        """Feature vector and per-molecule states of the loaded frame.

        Returns
        -------
        (features, states)
            ``features`` is a float array of length ``len(self.feature_names)``;
            ``states`` an ``int8`` array with one of ``STATE_*`` per
            molecule.
        """
        t = self.trajectory
        n = t.n_atoms
        cloud = t.cloud
        score = t.seeded_affiliation(k=self.k, ring_adjacent=self.ring_adjacent)
        union = score.union
        six = int(score.n_six) if score.n_six is not None else 0
        hc = np.asarray(score.hc, dtype=bool)
        ddc = np.asarray(score.ddc, dtype=bool)
        if hc.shape != (n,) or ddc.shape != (n,):
            raise ValueError(f"hc and ddc length must be n_atoms={n}")
        states = np.zeros(n, dtype=np.int8)
        states[ddc & ~hc] = STATE_IC
        states[hc & ~ddc] = STATE_IH
        states[hc & ddc] = STATE_MIXED
        ice = hc | ddc
        n_max, n_clusters = _components(ice.tolist(), union)
        n_ic = int((states == STATE_IC).sum())
        n_ih = int((states == STATE_IH).sum())
        n_mixed = int((states == STATE_MIXED).sum())
        n_ice = int(ice.sum())
        cubicity = (n_ic + n_mixed) / n_ice if n_ice else 0.0

        chill = dict.fromkeys(
            (
                "cubic",
                "hexagonal",
                "interfacial",
                "clathrate",
                "interClathrate",
                "water",
            ),
            0,
        )
        chill_max = 0
        if self.chill:
            counts = t.chill_plus()
            for key in chill:
                chill[key] = int(counts.get(key, 0))
            bonds = t.bonds_by_index
            pts = list(cloud.pts)
            if len(bonds) != len(pts):
                raise ValueError(
                    f"bonds_by_index length {len(bonds)} does not match the cloud"
                )
            bulk = []
            for pt in pts:
                label = getattr(pt, "iceType", None)
                name = getattr(label, "name", label)
                bulk.append(name in ("cubic", "hexagonal", "reCubic", "reHex"))
            chill_max, _ = _components(bulk, bonds)

        features = np.array(
            [
                n_ice,
                n_max,
                n_clusters,
                n_ic,
                n_ih,
                n_mixed,
                cubicity,
                chill["cubic"],
                chill["hexagonal"],
                chill["interfacial"],
                chill["clathrate"],
                chill["interClathrate"],
                chill["water"],
                chill_max,
                six,
            ],
            dtype=float,
        )
        if self.ion_types:
            features = np.concatenate(
                [features, ion_features(t, states, self.ion_types)]
            )
        return features, states

    def transform(self, frames=None):
        """Features and states for a range of frames.

        Parameters
        ----------
        frames : iterable of int or None
            1-based frame numbers; ``None`` walks the stored frames from
            the current one to the last.

        Returns
        -------
        (X, S)
            ``X`` has shape ``(n_frames, len(self.feature_names))``; ``S`` has
            shape ``(n_frames, n_molecules)`` with ``int8`` states.
        """
        t = self.trajectory
        if frames is None:
            current = getattr(t, "frame", None)
            path = getattr(t, "filename", None)
            if (
                isinstance(current, bool)
                or not isinstance(current, (int, np.integer))
                or int(current) < 1
            ):
                raise ValueError("trajectory.frame must be a 1-based index")
            if not path:
                raise ValueError("transform(None) needs trajectory.filename")
            frames = range(int(current), count_frames(path) + 1)
        X = []
        S = []
        for f in frames:
            if f != t.frame:
                t.load_frame(f)
            x, s = self.frame_features()
            X.append(np.asarray(x, dtype=float))
            S.append(np.asarray(s))
        if not X:
            width = len(self.feature_names)
            n_mol = int(getattr(t, "n_atoms", 0))
            return np.zeros((0, width)), np.zeros((0, n_mol), dtype=np.int8)
        return np.vstack(X), np.vstack(S)


def discretize_nmax(n_max, edges):
    """Map a largest-cluster series onto integer states by bin edges.

    Parameters
    ----------
    n_max : array_like
        Largest cage cluster per frame, from the ``n_max`` feature column.
    edges : sequence of float
        Increasing thresholds. State 0 is below the first threshold.
        State ``i`` includes values from ``edges[i - 1]`` up to
        ``edges[i]``, excluding the upper edge. Values at or above the
        final threshold have state ``len(edges)``.

    Returns
    -------
    numpy.ndarray of int
        A discrete trajectory for :class:`deeptime.markov.msm.MaximumLikelihoodMSM`
        or ``pyemma.msm.estimate_markov_model``.
    """
    values = np.asarray(n_max, dtype=float)
    bins = np.asarray(edges, dtype=float).reshape(-1)
    if bins.size == 0 or not np.all(np.isfinite(bins)) or np.any(np.diff(bins) <= 0):
        raise ValueError("edges must be non-empty, finite, and strictly increasing")
    if values.size and not np.all(np.isfinite(values)):
        raise ValueError("n_max must be finite")
    return np.searchsorted(bins, values, side="right").astype(int)


def to_pyemma_featurizer(featurizer, topology):
    """Register the per-frame vector as a PyEMMA custom feature.

    PyEMMA's featurizer wants a function of an ``mdtraj`` trajectory; this
    ignores the coordinates it is given and reads the frames through the
    engine instead, so the feature order is the one of
    :attr:`FEATURE_NAMES`.
    """
    import pyemma

    names = list(featurizer.feature_names)
    dim = len(names)
    feat = pyemma.coordinates.featurizer(topology)
    # PyEMMA calls this once per chunk. The cursor assumes ordered chunks
    # on one thread (n_jobs=1). A backward time origin restarts at frame 1.
    cur = {"next": 1, "t0": None, "n_eng": None}

    def _fn(traj):
        n = int(traj.n_frames)
        if n <= 0:
            return np.zeros((0, dim), dtype=np.float32)
        time = getattr(traj, "time", None)
        t0 = float(time[0]) if time is not None and len(time) else None
        start = (
            1
            if t0 is not None and cur["t0"] is not None and t0 < cur["t0"]
            else cur["next"]
        )
        if cur["n_eng"] is None:
            path = getattr(featurizer.trajectory, "filename", None)
            cur["n_eng"] = count_frames(path) if path else None
        if cur["n_eng"] is not None and start > cur["n_eng"]:
            start = 1
        end = start + n - 1
        if cur["n_eng"] is not None and end > cur["n_eng"]:
            raise ValueError(f"chunk {start}..{end} exceeds {cur['n_eng']} frames")
        X, _ = featurizer.transform(range(start, end + 1))
        if X.shape != (n, dim):
            raise ValueError(f"feature shape {X.shape}, expected ({n}, {dim})")
        cur["next"], cur["t0"] = end + 1, t0
        return np.asarray(X, dtype=np.float32)

    feat.add_custom_func(_fn, dim=dim, description=",".join(names))
    return feat


def to_deeptime(X, lagtime, dim=None):
    """TICA of a per-frame feature array with deeptime.

    Returns the fitted :class:`deeptime.decomposition.TICA` model; call
    ``model.transform(X)`` for the projection.
    """
    from deeptime.decomposition import TICA

    data = np.asarray(X, dtype=float)
    if data.ndim != 2 or data.shape[0] < 2 or not np.isfinite(data).all():
        raise ValueError("X must be finite with shape (n_frames>=2, n_features)")
    if (
        isinstance(lagtime, bool)
        or not isinstance(lagtime, (int, np.integer))
        or not 1 <= int(lagtime) < data.shape[0]
    ):
        raise ValueError("lagtime must be an integer with 1 <= lagtime < n_frames")
    if dim is not None and (
        isinstance(dim, bool)
        or not isinstance(dim, (int, np.integer))
        or not 1 <= int(dim) <= data.shape[1]
    ):
        raise ValueError("dim must be an integer in 1..n_features")
    return (
        TICA(lagtime=int(lagtime), dim=None if dim is None else int(dim))
        .fit(data)
        .fetch_model()
    )

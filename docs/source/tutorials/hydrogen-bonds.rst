================================================
Count hydrogen bonds and measure their lifetimes
================================================


Start with a pair of waters in a periodic box. Count the hydrogen
bond between them, then measure how long bonds persist across three
saved frames of confined water.

.. code:: bash

    python -m pip install 'pydseamslib'

Build and check a two-water frame
---------------------------------

Pass the oxygen positions, box lengths, and hydrogen positions in
angstroms. The molecule IDs attach each hydrogen to its parent water.
Here one O-H bond points from the second water towards the first.

The example considers oxygen pairs within 3.5 Å. A pair forms a
hydrogen bond when the distance from the acceptor oxygen to the
donor's hydrogen is less than 2.42 Å and the angle between the
acceptor-to-donor oxygen vector and the acceptor-to-hydrogen vector
is at most 30°. The angle is measured at the acceptor oxygen.

.. code:: python

    import pydseams as ds


    def water_pairs(frame):
        """Return each unordered hydrogen-bond pair once."""
        return {
            tuple(sorted((row[0], partner)))
            for row in frame.hbonds
            for partner in row[1:]
        }


    frame = ds.from_arrays(
        [[5.0, 5.0, 5.0], [7.8, 5.0, 5.0]],
        [20.0, 20.0, 20.0],
        numbers=[8, 8],
        cutoff=3.5,
        mol_ids=[1, 2],
        hydrogen_positions=[
            [4.0, 5.0, 5.0],
            [5.0, 4.0, 5.0],
            [6.8, 5.0, 5.0],
            [7.8, 6.0, 5.0],
        ],
        hydrogen_mol_ids=[1, 1, 2, 2],
        bonded="hbond",
    )
    pairs = water_pairs(frame)
    assert pairs == {(1, 2)}
    if __name__ == "__main__":
        print(f"{len(pairs)} hydrogen-bonded water pair")

Save the block as ``water_bonds.py`` and run ``python water_bonds.py``.
Expected output:

::

    1 hydrogen-bonded water pair

Each row of ``frame.hbonds`` starts with its centre oxygen's atom ID.
The other entries are bonded oxygen IDs. For frames built from arrays,
these IDs start at 1 and follow selection order. The molecule IDs
passed to ``from_arrays`` assign hydrogens to their parent oxygens.
Both ends list each bond, so taking a set of sorted pairs gives a
single pair for each connection.

Count pairs across a labelled trajectory
----------------------------------------

For a GROMACS XTC or TRR, supply the matching GRO topology. Its atom
order must match the trajectory. Download the example XTC and GRO
from the same release. The XTC contains three frames at 0, 1 and 2 ps
and includes the hydrogen coordinates. The GRO supplies the atom names
and residue assignments. The selection keeps the 40 ``SOL`` waters,
with oxygen ``OW`` and hydrogens ``HW1`` and ``HW2``. It leaves out the
framework (``COF``), the separately labelled ``SOLX`` water, and the ``MW``
virtual sites. Use the names from your own topology for other systems.

.. code:: bash

    python -m pip install 'pydseamslib[readcon]'
    fixture=https://raw.githubusercontent.com/d-SEAMS/seams-core/v2.16.0/input/traj
    curl -fsSLo water.xtc "$fixture/confined_water_40.xtc"
    curl -fsSLo water.gro "$fixture/confined_water_40.gro"

.. code:: python

    def water_frames(trajectory_path, topology_path):
        return ds.iter_trajectory(
            trajectory_path,
            topology=topology_path,
            residue_name="SOL",
            atom_name="OW",
            hydrogen_names=("HW1", "HW2"),
            cutoff=3.5,
            bonded="hbond",
        )


    def count_water_bonds(trajectory_path, topology_path):
        for trajectory_frame in water_frames(trajectory_path, topology_path):
            yield trajectory_frame.frame, len(water_pairs(trajectory_frame))

Save the Python blocks together as ``water_bonds.py``. The
``count_water_bonds`` function yields the frame number and unique pair
count for each saved frame. In a Python prompt, import it with
``from water_bonds import count_water_bonds`` and call
``next(count_water_bonds("water.xtc", "water.gro"))`` for the first frame.
The first result is ``(1, 23)``. Frame numbers start at one, and
the second value counts unique hydrogen-bonded pairs. The second
and third frames contain 24 and 28 pairs, respectively.

Measure how long pairs persist
------------------------------

Save one pair collection per frame, including empty frames. The
intermittent curve measures presence at the two ends of a lag. The
continuous curve requires presence at every saved frame in between.
In this separate example the pair breaks and reforms across three
frames saved every 0.5 ps.

.. code:: python

    lifetime = ds.hbond_lifetime([pairs, set(), pairs], dt=0.5, directed=False)
    assert lifetime.lag_time.tolist() == [0.0, 0.5, 1.0]
    assert lifetime.intermittent.tolist() == [1.0, 0.0, 1.0]
    assert lifetime.continuous.tolist() == [1.0, 0.0, 0.0]

At a lag of 1 ps the bond has reformed, while its continuous survival is
zero. A break and reunion between consecutive saved frames is invisible
to both curves.

To extract integrated and single-exponential relaxation times directly
from the accumulated curves, call ``ds.hbond_lifetime_fit`` with the
same frame edge sequence and optional fit window ``t_start`` and
``t_end``:

.. code:: python

    fit = ds.hbond_lifetime_fit([pairs, pairs, set()], dt=0.5, max_lag=2, directed=False)
    assert fit.tau_c_int > 0.0 and fit.tau_s_int > 0.0

Write both lifetime curves for your trajectory
----------------------------------------------

Append this function to ``water_bonds.py``. It passes one set of unordered
pairs per frame, including empty sets, to the lifetime accumulator.
Keep the same atom order and water selection across frames so each
pair refers to the same two molecules. These curves track unordered
water pairs. If two waters exchange donor and acceptor roles while
staying bonded at each saved frame, the pair still counts as continuous.

.. code:: python

    import csv


    def write_water_lifetimes(
        trajectory_path, topology_path, output_path, *, frame_spacing_ps, max_lag_frames
    ):
        frames = water_frames(trajectory_path, topology_path)
        curve = ds.hbond_lifetime(
            (water_pairs(trajectory_frame) for trajectory_frame in frames),
            dt=frame_spacing_ps,
            max_lag=max_lag_frames,
            directed=False,
        )
        with open(output_path, "w", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(["lag_ps", "intermittent", "continuous", "n_origins"])
            writer.writerows(
                zip(curve.lag_time, curve.intermittent, curve.continuous, curve.n_origins)
            )

Read the example trajectory and check the three lags in ``lifetimes.csv``.
For your own trajectory, set ``frame_spacing_ps`` to the time between
saved frames. Choose ``max_lag_frames`` with enough starting frames
left at the longest lag. This three-frame trajectory demonstrates the
calculation. Estimating a physical lifetime requires a longer trajectory.

.. code:: bash

    python - <<'PYTHON'
    import csv

    from water_bonds import count_water_bonds, write_water_lifetimes

    assert list(count_water_bonds("water.xtc", "water.gro")) == [(1, 23), (2, 24), (3, 28)]
    write_water_lifetimes(
        "water.xtc", "water.gro", "lifetimes.csv",
        frame_spacing_ps=1.0, max_lag_frames=2,
    )
    with open("lifetimes.csv", newline="") as source:
        rows = list(csv.DictReader(source))
    assert [float(row["lag_ps"]) for row in rows] == [0.0, 1.0, 2.0]
    assert [int(row["n_origins"]) for row in rows] == [3, 2, 1]
    assert [round(float(row["intermittent"]), 3) for row in rows] == [1.0, 0.872, 0.913]
    assert [round(float(row["continuous"]), 3) for row in rows] == [1.0, 0.872, 0.739]
    PYTHON

The CSV contains these values rounded to three decimal places.

.. table::

    +----------+--------------+------------+-----------------+
    | Lag (ps) | Intermittent | Continuous | Starting frames |
    +==========+==============+============+=================+
    |        0 |        1.000 |      1.000 |               3 |
    +----------+--------------+------------+-----------------+
    |        1 |        0.872 |      0.872 |               2 |
    +----------+--------------+------------+-----------------+
    |        2 |        0.913 |      0.739 |               1 |
    +----------+--------------+------------+-----------------+

At 2 ps, some pairs disappear from the middle frame and reappear in the
final frame. Both fractions at that lag are relative to the bonds in the
first frame, since it is the only starting frame with two later frames.

Plot the curves
---------------

The CSV is also suitable for plotting. Install Matplotlib to reproduce
the figure, and download ``plot_lifetimes.py`` into the directory containing the CSV.

.. code:: bash

    python -m pip install matplotlib

:download:`Download plot_lifetimes.py <../../../examples/python/plot_lifetimes.py>`.

.. literalinclude:: ../../../examples/python/plot_lifetimes.py
   :language: python

Run ``python plot_lifetimes.py`` and open ``lifetimes.svg``. For the three
example frames the curves overlap at 1 ps and separate at 2 ps.

.. figure:: ../_static/hbond-lifetimes.svg
   :alt: Two lifetime curves separate at 2 ps while the number of starting frames falls from three to one.

   The example water-pair curves, plotted from the rounded CSV values in the table. The lower panel shows how the number of eligible starting frames decreases with lag.

The two fractions should both start at 1 if the trajectory contains
hydrogen bonds. At each lag, ``n_origins`` counts the eligible starting
frames, including starts with no bonds. A curve value of ``nan`` means
that none of those frames contained a starting bond.

Preserve donor and acceptor roles
---------------------------------

The undirected graph counts a pair that remains bonded even if the
two molecules exchange roles. To distinguish these events, use
``Frame.directed_hbonds()``. The two-water configuration from the first
section has its hydrogen on the second oxygen pointing towards the
first, so the ordered pair is donor 2, acceptor 1.

.. code:: python

    assert frame.directed_hbonds() == [[2, 1]]

Pass these ordered pairs to the lifetime accumulator with
``directed=True``. Keep the topology and centre selection unchanged.

.. code:: python

    def directed_water_lifetimes(trajectory_path, topology_path, *, spacing_ps, max_lag):
        return ds.hbond_lifetime(
            (f.directed_hbonds() for f in water_frames(trajectory_path, topology_path)),
            dt=spacing_ps,
            max_lag=max_lag,
            directed=True,
        )

For a mixed-site frame built from arrays or a full LAMMPS configuration,
pass donor and acceptor species separately. For example, use
``frame.directed_hbonds(donor_types=[8], acceptor_types=[7])`` when the
species codes 8 and 7 denote donor oxygen and acceptor nitrogen.
Use the codes from your own configuration. This counts each unique
ordered heavy-atom pair once, even if two hydrogens join that pair.
The method requires coordinates for the hydrogens and their molecule IDs.

For ring sizes on the same H-bond graph, see
`Primitive rings <rings.rst>`_.

References
----------

The d-SEAMS software paper uses hydrogen-bond networks to study confined
ice :cite:p:`goswamiDSEAMSDeferredStructural2020`. :cite:t:`luzarChandler1996`
describe hydrogen-bond correlation functions in liquid water.

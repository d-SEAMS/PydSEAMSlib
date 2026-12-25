# Changelog

All notable changes to this project are documented in this file.

The format is [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Unreleased notes live in [`changelog.d/`](changelog.d/) and are assembled
by [towncrier](https://towncrier.readthedocs.io/).

<!-- towncrier release notes start -->

## [2.20.4] - 2026-12-25

### Changed

- Meson and Nix pin seams-core 2.20.4 (`4e0691d99f901c6e4b286ccb03593c8b38740272`), whose results are those of 2.20.3. The [engine changelog](https://github.com/d-SEAMS/seams-core/blob/v2.20.4/CHANGELOG.md) lists what is new.
- Policy, wheel release tag verification, stats, and documentation workflows call the pinned shared definitions in `stackhands/.github` `v0.1.0` and `meerkat.sphinx_site`, alongside `CONTRIBUTING.md`.


## [2.20.3] - 2026-12-24

### Added

- The manual links to its public dashboard, usage figures and citations and lets readers display one sentence per line.

### Changed

- Meson and Nix pin seams-core 2.20.3
  (`d07375215dd209227e42c5c0391e5cfb76f75b63`), whose results are those of
  2.20.2. The wraps take its patches, so the source distribution builds where
  Cargo writes its libraries below a directory named after the target, as with
  the Rust compiler of conda-forge, and on musl 1.1. The
  [engine changelog](https://github.com/d-SEAMS/seams-core/blob/v2.20.3/CHANGELOG.md)
  lists what is new.
- Python formats the text of `PointDouble`, `Result` and `SteinhardtQl`. The native module needs no `std::format`, whose number formatting the system library has only from macOS 13.3, and builds with a toolchain for an older macOS. `str()` of a `PointDouble` writes its numbers as Python does: `1.0`, not `1`.


## [2.20.2] - 2026-12-23

### Changed

- Meson and Nix pin seams-core 2.20.2
  (`8e4f4eb44f4aa95d9674d612ff4f2f4a04c88957`), whose results are those of
  2.20.1. The [engine changelog](https://github.com/d-SEAMS/seams-core/blob/v2.20.2/CHANGELOG.md)
  lists what is new.
- The changes of 2.20.1 reach PyPI with this release. Version 2.20.1 has a tag
  and no package.

### Fixed

- `iter_trajectory`, and `read` with `atom_name`, take the cell of a tilted box
  correctly from every release of readcon-chemfiles. Release 0.27.3 gives the
  cell vectors as rows, and the releases before it give them as columns. With
  readcon-chemfiles 0.27.3, `pydseamslib` 2.14.2 to 2.20.0 reads a tilted cell
  transposed and returns turned positions and other neighbours without an error.
  A box with three right angles is not affected. To stay on one of these
  versions, install `readcon-chemfiles<0.27.3`.


## [2.20.1] - 2026-12-23

### Changed

- Meson and Nix pin seams-core 2.20.1, which takes linkcell 0.8.8. No result
  changes. The [engine changelog](https://github.com/d-SEAMS/seams-core/blob/v2.20.1/CHANGELOG.md)
  lists what is new.

### Fixed

- `CITATION.cff` names the day of the release.


## [2.20.0] - 2026-12-22

### Changed

- Meson and Nix pin seams-core 2.20.0. Two atoms are neighbours when their nearest images are strictly closer than the cutoff, and a pair within rounding of the cutoff is settled exactly from the stored coordinates. The list no longer depends on the box origin, the atom order or the number of threads. The [engine changelog](https://github.com/d-SEAMS/seams-core/blob/v2.20.0/CHANGELOG.md) lists the corrections to RDF bins, Steinhardt orders, SOAP and ion shells.

### Deprecated

- The Meson option `with_rgsafemath` is deprecated. Every engine has rgsafemath, so `enabled` changes nothing and `disabled` stops the setup.

### Removed

- `DSEAMS_DOC_BUILD`. With this variable set, `import pydseams` replaced the
  engine module by a stand-in that returns no results. The documentation build
  no longer needs it.

### Fixed

- The API page is built from the compiled package and lists every name in
  `pydseams.__all__`. It now has entries for `SiteFamily`, `SiteKind`,
  `SiteTable`, `parse_site_spec` and `citation_bibtex`, and the documentation
  build stops when a public name has none.
- The manual names linkcell as the source of the cutoff list and says which
  pairs that list holds. It had named vesin, which the engine uses only in
  its own tests.


## [2.19.1] - 2026-12-21

### Added

- Use `Frame.prism_counts(graph="mutual")` for the same four-nearest-neighbour graph as `seams prisms`. The default still uses the frame's bond graph.

### Changed

- Meson and Nix pin seams-core 2.19.1 (`01c7e07c32a9717bc91716c5d6d2837598ad66cf`) with rgsafemath 0.9.0, bringing the 2.19.1 interface, order-parameter, ring, prism, and SOAP reductions.
- `Frame.tetrahedral_q` and `Frame.local_structure_index` (on both `Frame` and `_native.Frame`) now run in the `seams-core` engine with `LinkCell` and the engine's `SEAMS_PRODUCT`/`SEAMS_SUM` arithmetic, dropping the separate `linkcell` and `minimage` Python dependencies while keeping the empty `local-order` extra for callers.

### Fixed

- Changing `Frame.cutoff` invalidates the neighbour, hydrogen bond, ring and cage caches. The radius must be positive and finite.


## [2.19.0] - 2026-12-19

### Changed

- Builds require rgsafemath by default and check the selected engine when
  linking an installed libseams. The bundled dependency is pinned to 0.9.0.
  Use the Meson option `-Dwith_rgsafemath=auto` to follow a system engine.
- Meson and Nix use seams-core `bdb4223e9639a2067e8688e9e66d5bb597ae20bd` for
  compensated and reproducible bond correlations.
- Nix supplies rgsafemath 0.9.0 and LinkCell 0.8.7 with their locked Cargo
  dependencies and enables the arithmetic backend in offline builds.


## [2.18.8] - 2026-12-19

### Changed

- Pin `seams-core` `v2.18.8` (`956ab51a837ccff52414569596966d8d3b2acb18`) with `linkcell` `v0.8.7`, expose the `-Dwith_rgsafemath=auto|enabled|disabled` Meson feature option and bump `subprojects/rgsafemath.wrap` to `v0.8.0`, and harden the native C++, ASE, and MDAnalysis adapters while satisfying `ruff 0.17.5`, `clang-format`, and `meson format` checks.


## [2.18.7] - 2026-12-19

### Changed

- Pin `seams-core` v2.18.7 (with `rgsafemath` v0.7.0 and cross-arch double-double ring sums), add top-level `subprojects/rgsafemath.wrap` so sdist and wheel builds bundle `rgsafemath` offline, add a fresh-subprocess CHILL+ parity test for `SEAMS_PRODUCT=ozaki-ii` and `SEAMS_SUM=repro`, and sync `codemeta.json` version via cogapp.


## [2.18.5] - 2026-12-17


### Changed

- Pin `seams-core` v2.18.5 (avoiding `seams_path_nframes` PLT interposition in `bindings/cxx/seams_lang.cpp`).


## [2.18.4] - 2026-12-17


### Changed

- Pin `seams-core` v2.18.4 (with optional `rgsafemath` v0.6.0 backend and `linkcell` v0.8.6) and fix Nix `linkcell` vendor hash and Org API documentation path.

### Fixed

- Update `subprojects/linkcell.wrap` to `v0.8.6` (`6646d701`) and drop the upstreamed `linkcell-omp-test.patch` so bundled sdist and docs builds match `seams-core` v2.18.2.


## [2.18.2] - 2026-12-17


### Changed

- Pin `seams-core` v2.18.2 (optional `rgsafemath` v0.5.3 compensated/Ozaki-II/reproducible backend, `linkcell` v0.8.6), package `pydseams._citations`, and harmonize TurtleTech repository standards.


## [2.16.4] - 2026-12-08

### Changed

- Migrated Sphinx documentation to Org-mode only and synchronized seams-core engine pin to `v2.16.4`.
- Removed the duplicate source-only `src/seams` and `examples/ctypes` ctypes front ends and migrated the ABI, symmetry, empty-frame, trajectory, and tutorial checks to the compiled `pydseams` and `pydseams._native` extensions.


## [2.16.3] - 2026-12-05

### Added

- Expose ordered donor–acceptor pairs from Frame.directed_hbonds using the native periodic hydrogen-bond kernel and document their use with the lifetime accumulator.
- Show the hydrogen-bond lifetime curves and the number of starting frames in the trajectory tutorial, with a downloadable plotting example.

### Changed

- Build against the d-SEAMS 2.16.3 engine, including stable summed ring weights, bounded census counts, and the installed core development interface. Keep the Nix source and Meson wrap on the same revision.


## [2.16.2] - 2026-12-05

### Changed

- Build against d-SEAMS 2.16.2, including the bounded-memory primitive-ring census and the summed smooth ring counts for dense neighbourhoods.


## [2.16.1] - 2026-12-03


### Added

- Add `pydseams.primitive_rings` for primitive-ring identities in a caller-supplied CSR bond graph.
- Explain mutual nearest ion pairing and periodic polar domains with a runnable Python tutorial.

### Changed

- Explain the hydrogen-bond geometry, trajectory inputs, and unordered pair survival in the Python lifetime tutorial.
- Teach the NumPy coordinate workflow from one cubic ice unit cell through ring, cage, and shell analysis of its supercell.
- The Python ice Ih and sII example reads LAMMPS trajectories and counts ice labels and primitive rings through `pydseams`.

### Fixed

- Explain the units of Voronoi outputs and specify the cutoff and local order parameters in the example.
- Make the Python trajectory lifetime example runnable as written and show the expected pair counts and survival values.
- The ice Ih census tutorial and its tests use the installed `pydseams` interface for neighbour lists, primitive rings, and CHILL+ labels.
- Use the released d-SEAMS core for coordination calculations on selected species.


## [2.16.0] - 2026-12-01

### Added

- Compute periodic Voronoi cells from coordinates or a selected frame. The result exposes read-only NumPy arrays for volumes, image-resolved faces and vertices.

### Changed

- Build against seams-core revision `7d869a86`. CHILL+ uses the engine's neighbour rules, and signature cage searches derive their default ring depth from the largest face requested. Periodic Voronoi construction uses LinkCell image-shell queries for unfinished cells.
- Install the `pydseamslib` distribution and import `pydseams` for all Python analyses. `pydseams.Frame` handles file input, arrays, and ASE. The `dseams` and `pydseamslib` import names and the public native-module aliases are removed. Use `pydseams.Frame.from_arrays` in place of `dseams.Frame().set_frame`, and use `pydseams.read` for trajectory input. Hydrogen-bond lifetimes, periodic unwrapping, and Voronoi geometry are available from `pydseams`.
- The hydrogen-bond tutorial shows how to write both lifetime curves to CSV
  from a labelled trajectory.

### Fixed

- Return in-plane radial distributions and monolayer coverage directly from the engine. Each RDF call returns one frame, even when several frames share an output directory.


## [2.15.0] - 2026-11-30

### Added

- Add a runnable introduction to counting hydrogen bonds from water coordinates and labelled trajectories.
- Compute intermittent and continuous hydrogen-bond lifetime curves from a stream of per-frame pairs in Python.
- Unwrap periodic atom positions and molecular centres through the compiled Python bindings.

### Changed

- Build the Python bindings against seams-core 2.15.0.
- Link the Python language frame and array analyses to the engine through nanobind.

### Fixed

- Build the Linkcell exception library in Nix packages and test the installed Python extension.
- Show the rendered ice-interface, brine, and clathrate figures in the Python tutorials.


## [2.14.3] - 2026-11-25

### Changed

- An installed engine (pkg-config `seams-core`, `seams`, and `seams-lang`) is used only at 2.14.3 or newer. An older one is ignored and the build uses the seams-core 2.14.3 subproject.
- Build against seams-core 2.14.3. The linkcell wrap follows that tag at 0bc73576, which already contains the macOS OpenMP fixes, so the wrap applies no linkcell patch.
- With seams-core 2.14.2, the brine pocket census of a frame with no ice counts every liquid water as reservoir. Three isolated waters give no pockets and `reservoir_waters == 3`, not 0.

### Fixed

- The bulk-ice and paper-figures tutorials fetch `mW_cubic.lammpstrj` with the seams-core v2.14.3 `input/fetch.py` in their Python code, so the pages run without a separate shell step. seams-core 2.14.3 keeps that trajectory in its Hugging Face dataset instead of its repository.
- The tutorials and the ice-classification notebook download `fetch.py`, `exampleTraj.lammpstrj`, and `genice_sI.lammpstrj` from the seams-core v2.14.3 tag instead of from `main` or an earlier commit.


## [2.14.2] - 2026-11-24

### Added

- Accept separate hydrogen coordinates and explicit molecule IDs in `from_arrays` for hydrogen-bond analysis.
- Count perfect and imperfect prisms in memory with `Frame.prism_counts()`.
- Developer and release notes are Org mode pages under `docs/orgmode/contributing/developer/`. A release is cut with cocogitto and towncrier.
- Measure per-site tetrahedral order and the local structure index on periodic frames with the `local-order` extra.
- Read selected sites and their hydrogens from labelled XTC, TRR and GRO trajectories with `iter_trajectory` and the `readcon` extra.
- Source builds detect chemfiles and readcon-core the way seams-core does. PDB, GRO, and DCD are read when chemfiles is linked, and eOn `.con` when readcon-core is linked. A build without either library still succeeds and keeps the LAMMPS and XYZ readers. `has_chemfiles()`, `has_readcon()`, and `available_readers()` report which readers the loaded engine has. A wheel that vendors chemfiles installs that library with the other bundled libraries so the installed module can load it.

### Changed

- A release bump runs `python3 -m cogapp -I ci/version -r @ci/version/files.txt` and then `towncrier build --yes --version {{version}}`. The version copies read `pyproject.toml` directly. `ci/version/` holds only `files.txt`.
- Build against seams-core 2.14.2, including the required Linkcell backend and the patched Chemfiles runtime.
- Release wheels and the sdist install enable chemfiles and readcon-core. The wheel tests require `has_chemfiles()` and `has_readcon()` to be true. The vendored chemfiles library is installed under the SONAME or install name reported by patchelf, otool, or objdump. Configure fails when that tool or the library is missing.
- The package description names the analyses and the trajectory readers the bindings expose.

### Fixed

- The Nix flake uses Nixpkgs 26.05 on Intel macOS and fetches the pinned Rust dependencies without building a dependency during evaluation.
- Configure fails when a bundled chemfiles library cannot be named. patchelf (or objdump) on Linux and otool on macOS are required for that build, so a wheel no longer omits `libseams-chemfiles`.
- README.md said the 2.14.1 PyPI wheels do not link chemfiles and that `.pdb`, `.gro`, and `.dcd` reads raise `RuntimeError`. The wheel build config (`pyproject.toml`, `build_wheels.yml`) enables both chemfiles and readcon-core for every release wheel and the sdist install, and a real wheel build confirms `has_chemfiles()` and `has_readcon()` are both `True`. The README now says release wheels link both libraries and read every documented suffix (LAMMPS, `.xyz`, `.con`, `.pdb`, `.gro`, `.dcd`) directly.
- Tetrahedral order and the Local Structure Index also work on Python 3.11. They use Minimage's exact periodic distances when the Linkcell Python package is unavailable.
- The compiled-module page counts public `pydseams.yoda` names from the bindings and from the seams-core options this package builds with.
- The science tutorial builds its C examples with the same compiler and linker flags as the bundled engine.
- The science tutorial no longer writes a stand-in png when Tachyon is missing, so the contact-sheet check fails instead of accepting that picture. The docs workflow installs OVITO and renders `interface.png`, `brine.png`, `sii.png`, and `sh.png`.
- The test extra installs on Python 3.11. It requests the optional linkcell Python package on versions that linkcell supports.
- `dseams.q4q6` documents the two arrays it returns, local q4 and local q6.


## [2.14.1] - 2026-11-19

### Added

- README and the docs landing page link the d-SEAMS book (Python, Python Frame) and the walkthrough video.

### Changed

- The documentation site moves to https://python.dseams.info/; the Lua links point at https://lua.dseams.info/.
- With seams-core 2.14.1, `Frame.rdf_2d` returns zero-valued bins for a frame whose atoms are all coplanar, matching the engine's empty-shell convention.

### Fixed

- A `dseams.userframe` frame with no atoms returns a `(0, 3)` coordinate array, a zero in-plane g(r), and zero prism rows. The coordinate property used to raise a null-pointer error, and the in-plane RDF and prism census crashed inside the engine.
- An all-liquid frame has no brine pockets or reservoir waters.
- The `libseams_lang` mutual and union graph paths discard k-nearest candidates beyond the requested cutoff plus 1.5 instead of using that distance only as a search-cell hint.
- Malformed MOL2 and mmCIF files that chemfiles refuses now report a read error through `dseams` instead of returning a frame with zero atoms.
- Links between docs pages written as Org file links resolve to the built HTML pages instead of missing .rst and .md files.
- The dseams reference matches the live signatures. `dseams.cages` takes `graph="seeded"`. `dseams.signature_cages` takes `graph="cutoff"` and defaults `spec` to `"512"`. `dseams.symmetry` takes `shell_rmsd` (default `0.12`).


## [2.14.0] - 2026-11-17

### Added

- A contributing guide at the repository root, `llms.txt` (also served at the docs site root), and a README section on developing against seams-core and the release order.
- The Python tutorial and how-to pages, examples and ctypes checks move here from seams-core: bulk ice, ice and clathrate, rings, order parameters, confined water, paper figures, ASE integration, solvis, the `dseams` autodoc and language-task pages, `lang_tasks_python.py` and `science_tutorials.py`. `tests/dseams/test_doc_snippets.py` runs their Python blocks against the installed wheel.
- `Frame.guest_occupancy_both(signature, guest_types, radius)` returns the radius and ray-parity occupancy of the same guests in the same signature cages, and `yoda.guestOccupancyInside` binds the engine's inside assignment.
- `import dseams` ships in the `pydseamslib` wheel: the nanobind module over the seams-core 2.14 C API (`chill_plus`, `q4q6`, `neighbours`, `rings`, `dseams.Frame`), `cages`, `signature_cages` and `symmetry` through `libseams_lang`, and `dseams.userframe`. The sources and tests move here from seams-core with their history; `libseams` and `libseams_lang` are inside the wheel.
- `src/seams` is the ctypes package over `libseams`, with the Python examples under `examples/python` and `examples/ctypes`. It is not in the wheel; `meson test` runs it against the subproject build.

### Changed

- The engine is seams-core 2.14.0. `FrameFingerprint.colored` and `KeyLibrary.colored` join the `coloured` names.
- The engine wrap follows seams-core tag `v2.14.0`. That release builds the C API examples and fuzzers only with `with_tests`, adds `seams_rings_chordless`, and requires linkcell `v0.4.2`.
- linkcell is v0.4.2, the release seams-core 2.14.0 pins. Meson takes a dependency both projects wrap from this project's wrap, so the v0.4.0 pin stopped the engine at its `linkcell >= 0.4.1` requirement once the engine moved past 0.4.0.
- The package metadata states the licence as the SPDX expression `MIT` with `LICENSE` as its licence file (core metadata 2.4, PEP 639), replacing the free-text licence and the licence classifier.
- This repository builds and publishes `pydseamslib` 2.14.0; seams-core no longer does. The sdist carries every subproject, the wheels are built from it on Linux (x86_64, aarch64) and macOS (arm64, x86_64), and PyPI trusted publishing runs from `build_wheels.yml` on a `v*` tag of d-SEAMS/PydSEAMSlib.
- `pydseams` CHILL+ counts on cutoff neighbour lists change with the engine: seams-core 2.14.0 fixed the shell count, so `Frame.chill_plus()` on `tests/data/exampleTraj.lammpstrj` (oxygen, type 2) reports 9 interClathrate and 241 water where 2.11 reported 12 and 238.

### Fixed

- On macOS the `core_counts`, `lang_tasks_python`, `minimal_py`, `python_api` and `science_tutorials` examples, and the tests that run them, load `libseams.dylib` and `libseams_lang.dylib` instead of the Linux `.so` names, so the documentation checks pass against the macOS wheels.
- The Nix flake builds seams-core tag `v2.14.0`, the revision `subprojects/seams-core.wrap` pins, with linkcell 0.4.2 and readcon-core 0.16.2 as the engine requires.
- The citation page lists the d-SEAMS paper in a bibliography so its `:cite:` resolves, and the ASE cross-references load from `https://docs.ase-lib.org/`, where the ASE inventory moved.
- The documentation is regenerated from its Org sources: the stray `#skip_lint_start` and `#skip_lint_end` lines are gone from the quickstart, ASE and features pages, the Python surface tables render instead of failing on an over-wide cell, and the hand edits (the CPython 3.11 wheel, `hydration_shell_rings`, `guest_occupancy`, `classify_topology` and the tools page) now live in the Org sources.
- The published API reference documents `dseams` and `pydseams.features` again; the documentation build installs NumPy, which autodoc needs to import them.
- The README now pins the released package in its install examples and describes the import names and readers that the 2.14.0 wheel actually contains.
- The macOS Nix build gives minimage, linkcell and readcon-core a store install name, so importing `pydseams.yoda` loads those libraries from the Nix store.
- The macOS Nix build passes Cargo's rustc probe. The Darwin install-name flag is an argument to rustc, after cargo-auditable.
- In exclude mode, `run_unittest.py` parses each selected module to find pytest-style tests, so a `test_*` function runs even when its module never imports pytest. A meson self-test covers the routing cases.
- `meson test python_dseams_no_checkout` runs in both engine modes and covers every `tests/dseams/test_*.py` module except `test_seams_package.py` and `test_doc_snippets.py`. The checkout-dependent pair stays on the subproject-only `python_dseams` test.
- `meson test` no longer kills `python_dseams` and `python_dseams_no_checkout` with signal 11 or 7 at random. Meson starts the two at once. Each runs `tests/dseams/run_unittest.py`, and that script copied `dseams._core` and the Python sources over the same files in `python-stage`. Rewriting a shared object in place corrupts any process that has it mapped, and `MALLOC_PERTURB_` played no part. The script now writes each file under a temporary name and renames it into place. The new `python_dseams_stage_concurrency` test starts twelve runs at once for ten rounds and checks that a published file gets a new inode.


## [2.11.1] - 2026-10-15

### Fixed

- Build CPython 3.11 wheels with its native API while retaining stable-ABI wheels for Python 3.12 and newer.


## [2.11.0] - 2026-10-09

### Added

- `pydseams.band.band_rows` names the cutoff pairs that enter or leave between frames, with the shortest same-type distance and the primitive-ring census.

### Changed

- CHANGELOG.md follows Keep a Changelog. Unreleased notes are
  changelog.d fragments assembled by towncrier.
- Engine wrap and flake lock follow seams-core 67628524 (v2.10.0 plus ice XXI).
- Engine wrap follows seams-core 91235ec1 (CHILL+ device-safe target loops).
- Engine wrap follows seams-core bdc9b74 (RDF MIC-once and ice XXI fingerprint).
- Engine wrap follows seams-core eb1a4985 (j815 leftover batch).
- Require minimage and linkcell in the bindings and use seams-core 2.11.0 for periodic distances, threaded neighbour lists, and topology keys.
- Wrap seams-core fa1c8a7397d0f9b020da07489e4211fa501f8d6d (IRA residual maps target onto ref).

### Fixed

- Pin the top-level geometry wraps to the engine versions so Meson resolves the same libraries.

- Band distances respect each frame's periodicity and use Euclidean nearest images for skew cells. Band comparisons require consistent atom IDs, types, and order.
- Build the Rust geometry libraries inside the wheel containers.
- `Frame.from_xyz` puts every element into the cutoff graph. Each symbol gets its own `c_type`. A nitrogen pair inside the cutoff stays bonded. `periodic=False` keeps that graph in free space, so a molecule is not wrapped across its bounding span.
- `pydseams.__version__` is 2.10.0, matching the package. `kNearestNeighbourList` binds both the type-I and type-set overloads so the wrap builds against seams-core after ice XXI.


## 2.10.0 (2026-09-06)

- Engine pinned at seams-core v2.10.0: F4 and Zeron q12, water-type CHILL, incomplete cages, TUM offload.


## 2.9.1 (2026-09-02)

- Engine pinned at seams-core v2.9.2: threaded cell-list neighbour lists.

## [2.9.0] - 2026-09-02

### Added

- `Frame.cages_by_signature` and `yoda.findBySignature`: closed polyhedra by ring-size census.
- Engine pinned at seams-core v2.9.0.
- `Frame.cages_by_signature` and `yoda.findBySignature`: closed polyhedra from a ring-size census (`sodalite`, `4:6,6:8`, named `hc` / `ddc` through the TUM finders). Engine wrap follows seams-core `884bed86`.
- `Frame.classify_topology` takes a sequence of libraries built at different hop counts and names each atom by the deepest that knows it; `LibraryMatch.depth` records which one did (`yoda.matchLibraries`).
- `Frame.guest_occupancy`, `yoda.guestOccupancy`, `yoda.periodicCentroid`: guests (methane, THF, ions) placed in enumerated cages.
- `KeyLibrary.coloured` and `FrameFingerprint.coloured` expose the colouring a library was built with.
- `pydseams.adapters.IceStates` (MDAnalysis analysis) and `pydseams.adapters.ice_states` (OVITO modifier function); a Colab notebook under `notebooks/`; PyPI keywords and classifiers.
- `IonEnvironment.members` lists each ion's shell; `Frame.hydration_shell_rings` and `yoda.shellRingCensus` count the rings through it by size. ASE hydrogen-bond adapters preserve an explicit ``mol-id`` array. Without molecule metadata, each hydrogen is assigned to its nearest selected atom under periodic minimum-image distance. Installed-package checks cover donor ownership and exported CHILL+/cage arrays. ASE all-atom imports use cutoff bonding. Hydrogen-bond topology requires a selection that excludes hydrogen; forcing ``bonded="hbond"`` on a mixed selection raises a clear error. `Frame(..., region=(lo, hi))` calls `readLammpsTrjreduced`, which drops atoms outside the box. `readLammpsTrjO` keeps every atom of the type and sets `inSlice`. An axis with `lo == hi` is unconstrained.

## [2.8.1] - 2026-09-02

### Changed

- Engine wrap pinned at seams-core v2.8.0; the 2.8.0 tag carried an empty revision.

## [2.8.0] - 2026-09-02

### Added

- Topology keys: `Frame.fingerprint(hops, max_ring_size, colour_types)`, `Frame.topology_library`, `Frame.classify_topology`; `yoda.topologyFingerprint`, `yoda.localTopologyKey`, `yoda.KeyLibrary`, `yoda.matchLibrary`.
- Ions: `Frame.ion_environment`, engine-backed `pydseams.features.ion_environment` and `yoda.ionEnvironment`; `Frame.cages(ring_adjacent=...)`.
- The CON reader is embedded (readcon-core v0.14.10 through the engine); docs for features, ions and sequence selection; autodoc names the last-vertex completion rule.
- Engine pinned at seams-core v2.8.0.

## [2.7.0] - 2026-09-02

### Added

- `Frame.seeded_affiliation(ring_adjacent=...)` exposes the engine's ring completion.
- `pydseams.features`: `IceFeaturizer` (per-frame feature vector and per-molecule states), `discretize_nmax`, `to_deeptime`, `to_pyemma_featurizer`.
- Ions: `ion_environment`, `ion_features`, `IceFeaturizer(ion_types=...)`; `Frame.from_ase(select=("O", "Na", "Cl"))` keeps listed species in the cloud as their atomic numbers.
- How-to `docs/source/howto/features.rst`. Engine pinned at seams-core v2.7.0; the test environment stays on CPython 3.12 or 3.13.

## [2.6.0] - 2026-08-17

### Changed

- `subprojects/seams-core.wrap` is `v2.6.0`.

## [2.5.1] - 2026-08-16

### Changed

- The PyPI distribution name is `pydseamslib`, the project that already has 0.0.1 / 0.0.2. `import pydseams` is unchanged. `pip install pydseamslib` is the install line.

## [2.5.0] - 2026-08-16

### Changed

- `subprojects/seams-core.wrap` is `v2.5.0`. The Python surface stays the 2.4.1 binds (`Frame.rdf`, `Frame.cn`, `Frame.running_cn`, `Frame.ion_cloud`, `Frame.hbonds_from_donors`). Ice-score `--family`, `seams cn --ions`, `seams pairs`, `seams domains`, and `seams density-z` live on the engine CLI.

## [2.4.1] - 2026-08-16

### Changed

- `subprojects/seams-core.wrap` stays `v2.4.0`. `yoda` binds `neighListPair`, `SiteTable` / `parseSiteSpec` / `ionCloud`, `partialRdfHist` / `coordinationNumber` / `runningCN` / `firstMinimumBin`, `populateHbondsFromDonors`, and `donatedHydrogenBond`. `yoda.Kind` / `yoda.Family` alias `SiteKind` / `SiteFamily`. `yoda.ionCloud` also accepts `(src, cationType, anionType)` or `(src, typeToKind)`. `Frame.cn`, `Frame.running_cn`, `Frame.ion_cloud`, and `Frame.hbonds_from_donors` call those. `Frame.rdf` stays `(r, g)`. `Frame.running_cn` uses `rho_J = nJ / volume` from the bound `PartialRdf`.

## [2.4.0] - 2026-08-16

### Changed

- `subprojects/seams-core.wrap` is `v2.4.0`. The engine adds `site::Table`, `rdf::coordinationNumber`, `populateHbondsFromDonors`, and `neighListPair`. pydseams still uses `neighList`, `populateHbonds`, and `rdf2Danalysis_AA`; those new symbols are not bound. Tilt dumps expose dump H on `cloud.box` (length >= 6). Orthorhombic frames stay three lengths. `pydseams.config` is installed with the wheel.

## [2.3.1] - 2026-08-16

### Changed

- `subprojects/seams-core.wrap` is `v2.3.1`. Remaining cutoff builders (`neighList`, `halfNeighList`, in-plane RDF) use vesin.

## [2.3.0] - 2026-08-16

### Changed

- `subprojects/seams-core.wrap` is `v2.3.0` (linkcell v0.3.0). Cutoff, frame, and *k* follow the engine twelve-factor table (`SEAMS_CONFIG` / `seams.env`, then the environment, then the argument). The docs mark is the hexagonal ice cage inside a `Frame`, as SVG.

## [2.2.5] - 2026-08-15

### Changed

- `subprojects/seams-core.wrap` is `v2.2.5` (linkcell v0.2.4). The Python signature is unchanged.

## [2.2.4] - 2026-08-15

### Changed

- `subprojects/seams-core.wrap` is `v2.2.4` (linked-cell k-nearest). A top-level `linkcell.wrap` is `v0.2.4` so the extension statically links the archive. `kNearestNeighbourList` keeps the same Python signature.

## [2.2.3]

### Changed

- Docs are orgmode plus Shibuya. Autodoc covers `Frame` and `yoda`.

## [2.2.2] - 2026-08-15

### Changed

- The compiled extension is `pydseams.yoda`. `_core` and `cyoda` remain aliases of that module.

## [2.2.1] - 2026-08-15

### Changed

- Flake-based Nix package for `pydseams`.

## [2.2.0] - 2026-08-15

### Changed

- The import is `pydseams`. `pydseamslib` remains a compatibility alias. This matches `dseams` (Lua) and the `seams` engine CLI.

## [2.1.0] - 2026-08-15

### Changed

- Python helpers sit on `_core` the way metatomic sits on its C surface. `ds.read` dispatches by suffix (LAMMPS, XYZ, chemfiles PDB/GRO/DCD, readcon `.con`). `from_chemfiles`, `from_con`, `from_xyz`, and `to_solvis` (`pydseams[solvis]`) are first-class.

## [2.0.1] - 2026-08-15

### Changed

- README documents `pip install` and `frame.to_ase()`.
- `to_ase()` writes `hc` / `ddc` from the last `cages()` result.
- `Frame()` defaults match `read()` (`atom_type` guessed, `bonded="auto"`).
- Sphinx release is 2.0.0. GSoC `pdm.lock` / `package.json` / pybind11 wrap are gone.

## [2.0.0] - 2026-08-15

### Changed

- nanobind rewrite against `seams-core` as a library wrap. Public surface is `Frame` / `read` / `from_ase`. Wheels are CPython 3.12 limited ABI (`abi3`). Primary author: Ruhila S (https://orcid.org/0000-0002-5443-9356). The Lua and Fennel CLI is [yodaStruct](https://github.com/d-SEAMS/yodaStruct).

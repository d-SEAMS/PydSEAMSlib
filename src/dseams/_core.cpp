// Copyright (c) d-SEAMS developers
// Nanobind front. Arrays are the caller's buffers; the C API reads them in place.

#include <array>
#include <memory>
#include <seams.h>
#include <stdexcept>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

namespace nb = nanobind;

namespace {

template <typename T, size_t Rank>
using Array = nb::ndarray<nb::numpy, T, nb::ndim<Rank>, nb::c_contig>;

void check(seams_status code) {
    if (code == SEAMS_OK) {
        return;
    }
    throw std::runtime_error(std::string(seams_status_string(code)) + ": " + seams_last_error());
}

void box_of(const nb::ndarray<nb::numpy, double, nb::ndim<1>, nb::c_contig> &box, double out[9]) {
    for (int i = 0; i < 9; ++i) {
        out[i] = 0.0;
    }
    if (box.shape(0) == 3) {
        out[3] = box(0);
        out[4] = box(1);
        out[5] = box(2);
        return;
    }
    if (box.shape(0) == 9) {
        for (int i = 0; i < 9; ++i) {
            out[i] = box(i);
        }
        return;
    }
    throw std::invalid_argument("box is 3 lengths or 9 LAMMPS cell numbers");
}

struct Frame {
    seams_system *sys = nullptr;
    Frame() {
        sys = seams_system_create();
        if (sys == nullptr) {
            throw std::runtime_error(seams_last_error());
        }
    }
    ~Frame() { seams_system_destroy(sys); }
    Frame(const Frame &) = delete;
    Frame &operator=(const Frame &) = delete;
};

struct HbondLifetimeAccumulator {
    seams_hbond_tcf *handle = nullptr;

    HbondLifetimeAccumulator(size_t max_lag, size_t origin_stride, double dt, bool directed) {
        check(seams_hbond_tcf_create(max_lag, origin_stride, dt, directed, &handle));
    }
    ~HbondLifetimeAccumulator() { seams_hbond_tcf_destroy(handle); }
    HbondLifetimeAccumulator(const HbondLifetimeAccumulator &) = delete;
    HbondLifetimeAccumulator &operator=(const HbondLifetimeAccumulator &) = delete;

    void push(const std::vector<std::array<int, 2>> &edges) {
        std::vector<int> donors;
        std::vector<int> acceptors;
        donors.reserve(edges.size());
        acceptors.reserve(edges.size());
        for (const auto &[donor, acceptor] : edges) {
            donors.push_back(donor);
            acceptors.push_back(acceptor);
        }
        check(seams_hbond_tcf_push(handle, donors.data(), acceptors.data(), edges.size()));
    }

    nb::tuple curve() const {
        size_t count = 0;
        check(seams_hbond_tcf_curve(handle, nullptr, nullptr, nullptr, nullptr, 0, &count));
        std::vector<double> lag_time(count), intermittent(count), continuous(count);
        std::vector<size_t> n_origins(count);
        check(seams_hbond_tcf_curve(handle,
                                    lag_time.data(),
                                    intermittent.data(),
                                    continuous.data(),
                                    n_origins.data(),
                                    count,
                                    &count));
        return nb::make_tuple(lag_time, intermittent, continuous, n_origins);
    }
};

} // namespace

NB_MODULE(_core, m) {
    m.doc() = "d-SEAMS C API.";
    m.attr("ABI") = static_cast<int>(SEAMS_ABI);
    m.attr("PUBLISHED") = static_cast<int>(SEAMS_CHILL_PUBLISHED);
    m.attr("OVITO") = static_cast<int>(SEAMS_CHILL_OVITO);
    m.attr("CUTOFF") = static_cast<int>(SEAMS_GRAPH_CUTOFF);
    m.attr("MUTUAL") = static_cast<int>(SEAMS_GRAPH_MUTUAL);
    m.def("version", []() { return std::string(seams_version_string()); });
    m.def("set_num_threads", [](int n) { check(seams_set_num_threads(n)); });
    m.def("num_threads", []() { return seams_get_num_threads(); });

    nb::class_<HbondLifetimeAccumulator>(m, "HbondLifetimeAccumulator")
        .def(nb::init<size_t, size_t, double, bool>())
        .def("push", &HbondLifetimeAccumulator::push)
        .def("curve", &HbondLifetimeAccumulator::curve);

    m.def(
        "_unwrap_positions",
        [](const Array<const double, 3> &positions,
           const Array<const double, 2> &boxes,
           const Array<double, 3> &output) {
            if (positions.shape(2) != 3 || boxes.shape(1) != 9
                || output.shape(0) != positions.shape(0) || output.shape(1) != positions.shape(1)
                || output.shape(2) != 3) {
                throw std::invalid_argument("invalid trajectory or output shape");
            }
            check(seams_traj_unwrap_positions(positions.data(),
                                              positions.shape(0),
                                              positions.shape(1),
                                              boxes.data(),
                                              boxes.shape(0),
                                              output.data(),
                                              output.size()));
        },
        nb::arg("positions").noconvert(),
        nb::arg("boxes").noconvert(),
        nb::arg("output").noconvert());

    m.def(
        "_unwrap_centres",
        [](const Array<const double, 3> &positions,
           const Array<const double, 2> &boxes,
           const Array<const int, 1> &molecule_ids,
           const Array<const double, 1> &masses,
           const Array<int, 1> &output_ids,
           const Array<double, 3> &output) {
            if (positions.shape(2) != 3 || boxes.shape(1) != 9
                || output.shape(0) != positions.shape(0) || output.shape(1) != output_ids.size()
                || output.shape(2) != 3) {
                throw std::invalid_argument("invalid trajectory or output shape");
            }
            size_t count = 0;
            check(seams_traj_unwrap_centres(positions.data(),
                                            positions.shape(0),
                                            positions.shape(1),
                                            boxes.data(),
                                            boxes.shape(0),
                                            molecule_ids.data(),
                                            molecule_ids.size(),
                                            masses.size() ? masses.data() : nullptr,
                                            masses.size(),
                                            output_ids.data(),
                                            output_ids.size(),
                                            output.data(),
                                            output.size(),
                                            &count));
            if (count != output_ids.size()) {
                throw std::invalid_argument("wrong number of molecules in output");
            }
        },
        nb::arg("positions").noconvert(),
        nb::arg("boxes").noconvert(),
        nb::arg("molecule_ids").noconvert(),
        nb::arg("masses").noconvert(),
        nb::arg("output_ids").noconvert(),
        nb::arg("output").noconvert());

    nb::class_<Frame>(m, "Frame")
        .def(nb::init<>())
        .def("set_frame",
             [](Frame &frame,
                nb::ndarray<nb::numpy, double, nb::ndim<2>, nb::c_contig> pos,
                nb::ndarray<nb::numpy, double, nb::ndim<1>, nb::c_contig> box) {
                 if (pos.shape(1) != 3) {
                     throw std::invalid_argument("positions are N by 3");
                 }
                 double box9[9];
                 box_of(box, box9);
                 check(seams_system_set_frame(frame.sys,
                                              pos.data(),
                                              static_cast<int>(pos.shape(0)),
                                              box9,
                                              nullptr,
                                              nullptr));
             })
        .def(
            "_copy_geometry",
            [](const Frame &frame,
               nb::ndarray<nb::numpy, double, nb::ndim<2>, nb::c_contig> positions,
               nb::ndarray<nb::numpy, double, nb::ndim<1>, nb::c_contig> box) {
                const auto n = static_cast<std::size_t>(seams_system_count(frame.sys));
                if (positions.shape(0) != n || positions.shape(1) != 3 || box.shape(0) != 9) {
                    throw std::invalid_argument(
                        "geometry buffers require N by 3 positions and 9 cell entries");
                }
                check(seams_system_box(frame.sys, box.data(), box.size()));
                check(seams_system_positions(frame.sys, positions.data(), positions.size()));
            },
            nb::arg("positions").noconvert(),
            nb::arg("box").noconvert())
        .def("count", [](const Frame &frame) { return seams_system_count(frame.sys); })
        .def(
            "_voronoi",
            [](Frame &frame, double seed_radius) {
                seams_voronoi *raw = nullptr;
                {
                    nb::gil_scoped_release release;
                    check(seams_voronoi_find(frame.sys, seed_radius, &raw));
                }
                std::unique_ptr<seams_voronoi, decltype(&seams_voronoi_destroy)> result(
                    raw, seams_voronoi_destroy);
                seams_voronoi_view view{};
                check(seams_voronoi_get_view(result.get(), &view));
                nb::capsule owner(result.get(), [](void *ptr) noexcept {
                    seams_voronoi_destroy(static_cast<seams_voronoi *>(ptr));
                });
                result.release();
                return nb::make_tuple(
                    Array<const double, 1>(view.volumes, {view.n_sites}, owner),
                    Array<const double, 1>(view.surface_areas, {view.n_sites}, owner),
                    Array<const size_t, 1>(view.site_offsets, {view.n_sites + 1}, owner),
                    Array<const double, 1>(view.face_areas, {view.n_faces}, owner),
                    Array<const int, 1>(view.neighbours, {view.n_faces}, owner),
                    Array<const int, 2>(view.shifts, {view.n_faces, 3}, owner),
                    Array<const size_t, 1>(view.face_offsets, {view.n_faces + 1}, owner),
                    Array<const double, 2>(view.vertex_offsets, {view.n_vertices, 3}, owner));
            },
            nb::arg("seed_radius"))
        .def(
            "chill_plus",
            [](Frame &frame, double cutoff, int graph, int rule) {
                const int n = seams_system_count(frame.sys);
                int *labels = new int[static_cast<std::size_t>(n)];
                int counts[9];
                try {
                    check(seams_chill_plus(frame.sys, cutoff, 0, graph, rule, labels, counts));
                } catch (...) {
                    delete[] labels;
                    throw;
                }
                nb::capsule owner(labels,
                                  [](void *p) noexcept { delete[] static_cast<int *>(p); });
                int *copy = new int[9];
                for (int i = 0; i < 9; ++i) {
                    copy[i] = counts[i];
                }
                nb::capsule cowner(copy, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, int>(labels, {static_cast<std::size_t>(n)}, owner),
                    nb::ndarray<nb::numpy, int>(copy, {9}, cowner));
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("graph") = 0,
            nb::arg("rule") = 0,
            "CHILL+ labels. rule 0 (PUBLISHED) averages q_lm over the four "
            "closest neighbours. rule 1 (OVITO) averages q_lm over every "
            "neighbour inside the cutoff.")
        .def(
            "q4q6",
            [](Frame &frame, double cutoff) {
                const int n = seams_system_count(frame.sys);
                double *q4 = new double[static_cast<std::size_t>(n)];
                double *q6 = new double[static_cast<std::size_t>(n)];
                try {
                    check(seams_q4q6(frame.sys, cutoff, 0, q4, q6));
                } catch (...) {
                    delete[] q4;
                    delete[] q6;
                    throw;
                }
                nb::capsule o4(q4, [](void *p) noexcept { delete[] static_cast<double *>(p); });
                nb::capsule o6(q6, [](void *p) noexcept { delete[] static_cast<double *>(p); });
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, double>(q4, {static_cast<std::size_t>(n)}, o4),
                    nb::ndarray<nb::numpy, double>(q6, {static_cast<std::size_t>(n)}, o6));
            },
            nb::arg("cutoff") = 3.5)
        .def(
            "neighbours",
            [](Frame &frame, double cutoff, int graph) {
                seams_neighbours *nb = nullptr;
                check(seams_neighbours_build(frame.sys, cutoff, 0, graph, &nb));
                std::size_t n_offsets = 0;
                std::size_t nnz = 0;
                seams_status status
                    = seams_neighbours_copy(nb, nullptr, 0, &n_offsets, nullptr, 0, &nnz);
                if (status != SEAMS_OK) {
                    seams_neighbours_destroy(nb);
                    check(status);
                }
                auto *off = new int[n_offsets];
                auto *col = new int[nnz > 0 ? nnz : 1];
                status = seams_neighbours_copy(nb, off, n_offsets, &n_offsets, col, nnz, &nnz);
                seams_neighbours_destroy(nb);
                if (status != SEAMS_OK) {
                    delete[] off;
                    delete[] col;
                    check(status);
                }
                nb::capsule oo(off, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                nb::capsule oc(col, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                return nb::make_tuple(nb::ndarray<nb::numpy, int>(off, {n_offsets}, oo),
                                      nb::ndarray<nb::numpy, int>(col, {nnz}, oc));
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("graph") = 0)
        .def(
            "rings",
            [](Frame &frame, double cutoff, int max_depth) {
                seams_rings *rings = nullptr;
                check(
                    seams_rings_find(frame.sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, max_depth, &rings));
                const int nr = seams_rings_count(rings);
                int hist[13] = {};
                check(seams_rings_histogram(rings, hist, 13));
                auto *sizes = new int[static_cast<std::size_t>(nr > 0 ? nr : 1)];
                auto *sym = new int[static_cast<std::size_t>(nr > 0 ? nr : 1)];
                if (nr > 0) {
                    check(seams_rings_labels(rings, sizes, sym));
                }
                double fraction = 0.0;
                check(seams_rings_fraction(rings, 6, &fraction));
                seams_rings_destroy(rings);
                auto *counts = new int[13];
                for (int i = 0; i < 13; ++i) {
                    counts[i] = hist[i];
                }
                nb::capsule os(sizes, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                nb::capsule oy(sym, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                nb::capsule oc(counts, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, int>(sizes, {static_cast<std::size_t>(nr)}, os),
                    nb::ndarray<nb::numpy, int>(sym, {static_cast<std::size_t>(nr)}, oy),
                    nb::ndarray<nb::numpy, int>(counts, {13}, oc),
                    fraction);
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("max_depth") = 6);
}

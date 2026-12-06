// Copyright (c) d-SEAMS developers
// Nanobind front. Arrays are the caller's buffers; the C API reads them in place.

#include <array>
#include <cstdint>
#include <memory>
#include <seams.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

extern "C" {
int seams_symmetry_match(const double *points,
                         int n,
                         int *template_id,
                         double *rmsd,
                         double *hausdorff,
                         double *rotation9,
                         double *translation3,
                         int *permutation);
int seams_symmetry_point_group(
    const double *points, int n, double sym_thr, char *symbol, int symbol_len, int *n_operations);
int seams_symmetry_space_group(const double *lattice9,
                               const double *cartesian,
                               int n,
                               double symprec,
                               int *number,
                               char *symbol,
                               int symbol_len);
int seams_symmetry_template(int id, double *points, int cap, int *n_out);
int seams_symmetry_crystal(int which, double *lattice9, double *xyz, int cap, int *n_out);
int seams_symmetry_backend(char *name, int name_len);
int seams_symmetry_classify_tol(
    const double *xyz, int n, const double *lattice9, double shell_rmsd, int *labels);
}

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

template <typename BoxArray>
void box_of(const BoxArray &box, double out[9]) {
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
    m.def("_abi", []() { return seams_abi(); });
    m.def("_version_tuple", []() {
        return nb::make_tuple(seams_version_major(), seams_version_minor(), seams_version_patch());
    });
    m.def("_path_nframes", [](const nb::bytes &path) {
        size_t n = 0;
        check(seams_path_nframes(path.c_str(), &n));
        return n;
    });

    m.def("_symmetry_backend", []() {
        char buf[32] = {};
        if (seams_symmetry_backend(buf, static_cast<int>(sizeof(buf))) != 0) {
            throw std::runtime_error("symmetry backend query failed");
        }
        return std::string(buf);
    });
    m.def("_symmetry_template", [](int ident) {
        int count = 0;
        if (seams_symmetry_template(ident, nullptr, 0, &count) != 0) {
            throw std::runtime_error("unknown template");
        }
        auto *buf = new double[static_cast<std::size_t>(count) * 3];
        if (seams_symmetry_template(ident, buf, count, &count) != 0) {
            delete[] buf;
            throw std::runtime_error("template copy failed");
        }
        nb::capsule owner(buf, [](void *p) noexcept { delete[] static_cast<double *>(p); });
        return nb::ndarray<nb::numpy, double>(buf, {static_cast<std::size_t>(count), 3}, owner);
    });
    m.def("_symmetry_match", [](const Array<const double, 2> &points) {
        if (points.shape(1) != 3) {
            throw std::invalid_argument("points must be n x 3");
        }
        const int n = static_cast<int>(points.shape(0));
        int ident = -1;
        double rmsd = 0.0;
        double haus = 0.0;
        auto *rot = new double[9];
        auto *trans = new double[3];
        auto *perm = new int[static_cast<std::size_t>(n > 0 ? n : 1)];
        const int code
            = seams_symmetry_match(points.data(), n, &ident, &rmsd, &haus, rot, trans, perm);
        if (code != 0) {
            delete[] rot;
            delete[] trans;
            delete[] perm;
            throw std::runtime_error("symmetry match failed");
        }
        nb::capsule orot(rot, [](void *p) noexcept { delete[] static_cast<double *>(p); });
        nb::capsule otrans(trans, [](void *p) noexcept { delete[] static_cast<double *>(p); });
        nb::capsule operm(perm, [](void *p) noexcept { delete[] static_cast<int *>(p); });
        return nb::make_tuple(
            ident,
            rmsd,
            haus,
            nb::ndarray<nb::numpy, double>(rot, {3, 3}, orot),
            nb::ndarray<nb::numpy, double>(trans, {3}, otrans),
            nb::ndarray<nb::numpy, int>(perm, {static_cast<std::size_t>(n)}, operm));
    });
    m.def(
        "_symmetry_point_group",
        [](const Array<const double, 2> &points, double sym_thr) -> nb::object {
            if (points.shape(1) != 3) {
                throw std::invalid_argument("points must be n x 3");
            }
            char symbol[16] = {};
            int nops = 0;
            const int code = seams_symmetry_point_group(points.data(),
                                                        static_cast<int>(points.shape(0)),
                                                        sym_thr,
                                                        symbol,
                                                        static_cast<int>(sizeof(symbol)),
                                                        &nops);
            if (code == 2) {
                return nb::none();
            }
            if (code != 0) {
                throw std::runtime_error("point group failed");
            }
            return nb::make_tuple(std::string(symbol), nops);
        },
        nb::arg("points"),
        nb::arg("sym_thr") = 0.05);
    m.def(
        "_symmetry_space_group",
        [](const Array<const double, 2> &lattice,
           const Array<const double, 2> &cartesian,
           double symprec) -> nb::object {
            if (lattice.shape(0) != 3 || lattice.shape(1) != 3 || cartesian.shape(1) != 3) {
                throw std::invalid_argument("lattice must be 3 x 3 and cartesian n x 3");
            }
            int number = 0;
            char symbol[16] = {};
            const int code = seams_symmetry_space_group(lattice.data(),
                                                        cartesian.data(),
                                                        static_cast<int>(cartesian.shape(0)),
                                                        symprec,
                                                        &number,
                                                        symbol,
                                                        static_cast<int>(sizeof(symbol)));
            if (code == 2) {
                return nb::none();
            }
            if (code != 0) {
                throw std::runtime_error("space group failed");
            }
            return nb::make_tuple(number, std::string(symbol));
        },
        nb::arg("lattice"),
        nb::arg("cartesian"),
        nb::arg("symprec") = 1e-3);
    m.def("_symmetry_crystal", [](int which) {
        auto *lattice = new double[9];
        int count = 0;
        if (seams_symmetry_crystal(which, lattice, nullptr, 0, &count) != 0) {
            delete[] lattice;
            throw std::runtime_error("crystal query failed");
        }
        auto *xyz = new double[static_cast<std::size_t>(count) * 3];
        if (seams_symmetry_crystal(which, lattice, xyz, count, &count) != 0) {
            delete[] lattice;
            delete[] xyz;
            throw std::runtime_error("crystal copy failed");
        }
        nb::capsule olat(lattice, [](void *p) noexcept { delete[] static_cast<double *>(p); });
        nb::capsule oxyz(xyz, [](void *p) noexcept { delete[] static_cast<double *>(p); });
        return nb::make_tuple(
            nb::ndarray<nb::numpy, double>(lattice, {3, 3}, olat),
            nb::ndarray<nb::numpy, double>(xyz, {static_cast<std::size_t>(count), 3}, oxyz));
    });
    m.def(
        "_symmetry_classify",
        [](const Array<const double, 2> &cartesian,
           const Array<const double, 2> &lattice,
           double shell_rmsd) {
            if (lattice.shape(0) != 3 || lattice.shape(1) != 3 || cartesian.shape(1) != 3) {
                throw std::invalid_argument("lattice must be 3 x 3 and cartesian n x 3");
            }
            const int n = static_cast<int>(cartesian.shape(0));
            auto *labels = new int[static_cast<std::size_t>(n > 0 ? n : 1)];
            if (seams_symmetry_classify_tol(
                    cartesian.data(), n, lattice.data(), shell_rmsd, labels)
                != 0) {
                delete[] labels;
                throw std::runtime_error("classify failed");
            }
            nb::capsule owner(labels, [](void *p) noexcept { delete[] static_cast<int *>(p); });
            return nb::ndarray<nb::numpy, int>(labels, {static_cast<std::size_t>(n)}, owner);
        },
        nb::arg("cartesian"),
        nb::arg("lattice"),
        nb::arg("shell_rmsd") = 0.12);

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
            "_set_frame_typed",
            [](Frame &frame,
               const Array<const double, 2> &pos,
               const Array<const double, 1> &box,
               const Array<const int, 1> &types) {
                if (pos.shape(1) != 3) {
                    throw std::invalid_argument("positions are N by 3");
                }
                if (types.shape(0) != pos.shape(0)) {
                    throw std::invalid_argument("types must match positions");
                }
                double box9[9];
                box_of(box, box9);
                check(seams_system_set_frame(frame.sys,
                                             pos.data(),
                                             static_cast<int>(pos.shape(0)),
                                             box9,
                                             types.data(),
                                             nullptr));
            },
            nb::arg("positions"),
            nb::arg("box"),
            nb::arg("types"))
        .def(
            "_read",
            [](Frame &frame, const nb::bytes &path, int frame_index, int type_filter) {
                check(seams_system_read(frame.sys, path.c_str(), frame_index, type_filter));
                return seams_system_count(frame.sys);
            },
            nb::arg("path"),
            nb::arg("frame") = 1,
            nb::arg("type_filter") = -1)
        .def(
            "_chill_plus_type",
            [](Frame &frame, double cutoff, int atom_type, int graph, int rule) {
                const int n = seams_system_count(frame.sys);
                auto *labels = new int[static_cast<std::size_t>(n > 0 ? n : 1)];
                int counts[9];
                try {
                    check(seams_chill_plus(
                        frame.sys, cutoff, atom_type, graph, rule, labels, counts));
                } catch (...) {
                    delete[] labels;
                    throw;
                }
                nb::capsule owner(labels,
                                  [](void *p) noexcept { delete[] static_cast<int *>(p); });
                auto *copy = new int[9];
                for (int i = 0; i < 9; ++i) {
                    copy[i] = counts[i];
                }
                nb::capsule cowner(copy, [](void *p) noexcept { delete[] static_cast<int *>(p); });
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, int>(labels, {static_cast<std::size_t>(n)}, owner),
                    nb::ndarray<nb::numpy, int>(copy, {9}, cowner));
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("atom_type") = 0,
            nb::arg("graph") = 0,
            nb::arg("rule") = 0)
        .def(
            "_q6bar",
            [](Frame &frame, double cutoff, int atom_type, double ice_cut) {
                const int n = seams_system_count(frame.sys);
                auto *values = new double[static_cast<std::size_t>(n > 0 ? n : 1)];
                double mean = 0.0;
                double median = 0.0;
                int n_ice = 0;
                try {
                    check(seams_q6bar(frame.sys,
                                      cutoff,
                                      atom_type,
                                      ice_cut,
                                      values,
                                      static_cast<std::size_t>(n),
                                      &mean,
                                      &median,
                                      &n_ice));
                } catch (...) {
                    delete[] values;
                    throw;
                }
                nb::capsule owner(values,
                                  [](void *p) noexcept { delete[] static_cast<double *>(p); });
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, double>(values, {static_cast<std::size_t>(n)}, owner),
                    mean,
                    median,
                    n_ice);
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("atom_type") = 0,
            nb::arg("ice_cut") = 0.36)
        .def(
            "_knn",
            [](Frame &frame, int k, double cutoff, int atom_type, bool mutual) {
                seams_neighbours *nb = nullptr;
                check(seams_neighbours_knn(frame.sys, k, cutoff, atom_type, mutual ? 1 : 0, &nb));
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
            nb::arg("k") = 4,
            nb::arg("cutoff") = 3.5,
            nb::arg("atom_type") = 0,
            nb::arg("mutual") = true)
        .def(
            "_ring_cycles",
            [](Frame &frame, double cutoff, int atom_type, int graph, int max_depth) {
                seams_rings *rings = nullptr;
                check(seams_rings_find(frame.sys, cutoff, atom_type, graph, max_depth, &rings));
                const int nr = seams_rings_count(rings);
                std::vector<std::vector<int>> cycles;
                cycles.reserve(static_cast<std::size_t>(nr > 0 ? nr : 0));
                try {
                    for (int idx = 0; idx < nr; ++idx) {
                        std::size_t len = 0;
                        check(seams_rings_vertices(rings, idx, nullptr, 0, &len));
                        std::vector<int> verts(len);
                        if (len > 0) {
                            check(seams_rings_vertices(rings, idx, verts.data(), len, &len));
                        }
                        cycles.push_back(std::move(verts));
                    }
                } catch (...) {
                    seams_rings_destroy(rings);
                    throw;
                }
                seams_rings_destroy(rings);
                return cycles;
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("atom_type") = 0,
            nb::arg("graph") = 0,
            nb::arg("max_depth") = 6)
        .def(
            "_signature",
            [](Frame &frame, const std::string &spec, double cutoff, int atom_type, int graph) {
                std::size_t n_cages = 0;
                std::size_t n_atoms = 0;
                check(seams_cages_signature(
                    frame.sys, cutoff, atom_type, graph, spec.c_str(), &n_cages, &n_atoms));
                return nb::make_tuple(n_cages, n_atoms);
            },
            nb::arg("spec") = "512",
            nb::arg("cutoff") = 3.5,
            nb::arg("atom_type") = 0,
            nb::arg("graph") = 0)
        .def(
            "_brine",
            [](Frame &frame,
               const Array<const int, 1> &ice,
               int water_type,
               int ion_type,
               int n_bins,
               int axis) {
                seams_brine *raw = nullptr;
                check(seams_brine_analyse(frame.sys,
                                          ice.data(),
                                          ice.shape(0),
                                          water_type,
                                          ion_type,
                                          n_bins,
                                          axis,
                                          &raw));
                std::unique_ptr<seams_brine, decltype(&seams_brine_destroy)> front(
                    raw, seams_brine_destroy);
                double z_enter = 0.0;
                double z_exit = 0.0;
                double thickness = 0.0;
                int found = 0;
                check(seams_brine_fronts(front.get(), &z_enter, &z_exit, &thickness, &found));
                double c_ice = 0.0;
                double c_liquid = 0.0;
                double k_val = 0.0;
                int defined = 0;
                check(seams_brine_rejection(front.get(), &c_ice, &c_liquid, &k_val, &defined));
                std::size_t bins = 0;
                check(seams_brine_profile(front.get(), nullptr, nullptr, nullptr, 0, &bins));
                auto *z_mid = new double[bins > 0 ? bins : 1];
                auto *mol = new double[bins > 0 ? bins : 1];
                auto *ice_frac = new double[bins > 0 ? bins : 1];
                try {
                    check(seams_brine_profile(front.get(), z_mid, mol, ice_frac, bins, &bins));
                } catch (...) {
                    delete[] z_mid;
                    delete[] mol;
                    delete[] ice_frac;
                    throw;
                }
                int n_pockets = 0;
                int reservoir_waters = 0;
                try {
                    check(seams_brine_pockets(front.get(), &n_pockets, &reservoir_waters));
                } catch (...) {
                    delete[] z_mid;
                    delete[] mol;
                    delete[] ice_frac;
                    throw;
                }
                nb::capsule oz(z_mid, [](void *p) noexcept { delete[] static_cast<double *>(p); });
                nb::capsule om(mol, [](void *p) noexcept { delete[] static_cast<double *>(p); });
                nb::capsule oi(ice_frac,
                               [](void *p) noexcept { delete[] static_cast<double *>(p); });
                nb::dict out;
                out["z_enter"] = z_enter;
                out["z_exit"] = z_exit;
                out["thickness"] = thickness;
                out["found"] = found != 0;
                out["c_ice"] = c_ice;
                out["c_liquid"] = c_liquid;
                out["k"] = k_val;
                out["defined"] = defined != 0;
                out["z_mid"] = nb::ndarray<nb::numpy, double>(z_mid, {bins}, oz);
                out["molality"] = nb::ndarray<nb::numpy, double>(mol, {bins}, om);
                out["ice_fraction"] = nb::ndarray<nb::numpy, double>(ice_frac, {bins}, oi);
                out["n_pockets"] = n_pockets;
                out["reservoir_waters"] = reservoir_waters;
                return out;
            },
            nb::arg("ice"),
            nb::arg("water_type") = 0,
            nb::arg("ion_type") = 0,
            nb::arg("n_bins") = 0,
            nb::arg("axis") = 2)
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

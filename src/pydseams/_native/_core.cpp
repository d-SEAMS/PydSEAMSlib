// Copyright (c) d-SEAMS developers
// Nanobind front. Arrays are the caller's buffers; the C API reads them in place.

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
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

namespace nb = nanobind;

namespace {

template <typename T, size_t Rank>
using Array = nb::ndarray<nb::numpy, T, nb::ndim<Rank>, nb::c_contig>;

const char *or_text(const char *text, const char *fallback) {
    return text != nullptr ? text : fallback;
}

void check(seams_status code) {
    if (code == SEAMS_OK) {
        return;
    }
    throw std::runtime_error(std::string(or_text(seams_status_string(code), "seams error")) + ": "
                             + or_text(seams_last_error(), ""));
}

void check_cutoff(double cutoff) {
    if (!std::isfinite(cutoff) || cutoff < 0.0) {
        throw std::invalid_argument("cutoff must be finite and >= 0");
    }
}

int require_count(int n) {
    if (n < 0) {
        throw std::runtime_error("negative atom count");
    }
    return n;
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
            const char *detail = seams_last_error();
            throw std::runtime_error(detail != nullptr ? detail : "seams_system_create failed");
        }
    }
    ~Frame() {
        if (sys != nullptr) {
            seams_system_destroy(sys);
        }
    }
    Frame(const Frame &) = delete;
    Frame &operator=(const Frame &) = delete;
};

// The time grid of a correlation: every origin_stride-th saved frame starts an
// origin, and saved frames are dt apart.
void check_grid(size_t origin_stride, double dt) {
    if (origin_stride == 0) {
        throw std::invalid_argument("origin_stride must be > 0");
    }
    if (!std::isfinite(dt) || !(dt > 0.0)) {
        throw std::invalid_argument("dt must be finite and > 0");
    }
}

void check_window(double t_start, double t_end) {
    if (!std::isfinite(t_start) || !std::isfinite(t_end)) {
        throw std::invalid_argument("fit window must be finite");
    }
}

struct HbondLifetimeAccumulator {
    seams_hbond_tcf *handle = nullptr;
    std::vector<int> donors_;
    std::vector<int> acceptors_;

    HbondLifetimeAccumulator(size_t max_lag, size_t origin_stride, double dt, bool directed) {
        check_grid(origin_stride, dt);
        seams_hbond_tcf *created = nullptr;
        const seams_status st
            = seams_hbond_tcf_create(max_lag, origin_stride, dt, directed, &created);
        if (st != SEAMS_OK) {
            if (created != nullptr) {
                seams_hbond_tcf_destroy(created);
            }
            check(st);
        }
        handle = created;
    }
    ~HbondLifetimeAccumulator() {
        if (handle != nullptr) {
            seams_hbond_tcf_destroy(handle);
        }
    }
    HbondLifetimeAccumulator(const HbondLifetimeAccumulator &) = delete;
    HbondLifetimeAccumulator &operator=(const HbondLifetimeAccumulator &) = delete;

    void push(const std::vector<std::array<int, 2>> &edges) {
        donors_.clear();
        acceptors_.clear();
        if (donors_.capacity() < edges.size()) {
            donors_.reserve(edges.size());
            acceptors_.reserve(edges.size());
        }
        for (const auto &[donor, acceptor] : edges) {
            donors_.push_back(donor);
            acceptors_.push_back(acceptor);
        }
        check(seams_hbond_tcf_push(handle, donors_.data(), acceptors_.data(), edges.size()));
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

    nb::tuple fit(double t_start = 0.0, double t_end = 0.0) const {
        check_window(t_start, t_end);
        double tau_c_int = 0.0;
        double tau_c_exp = 0.0;
        double tau_s_int = 0.0;
        double tau_s_exp = 0.0;
        check(seams_hbond_tcf_fit(
            handle, t_start, t_end, &tau_c_int, &tau_c_exp, &tau_s_int, &tau_s_exp));
        return nb::make_tuple(tau_c_int, tau_c_exp, tau_s_int, tau_s_exp);
    }
};

struct MsdAccumulator {
    std::unique_ptr<seams_msd, decltype(&seams_msd_destroy)> handle{nullptr, seams_msd_destroy};

    MsdAccumulator(size_t n_particles,
                   size_t max_lag,
                   size_t origin_stride,
                   double dt,
                   const std::array<double, 3> &axis) {
        check_grid(origin_stride, dt);
        seams_msd *created = nullptr;
        check(seams_msd_create(n_particles, max_lag, origin_stride, dt, axis.data(), &created));
        handle.reset(created);
    }

    // An empty cell stands for coordinates that are unwrapped already.
    void push(const Array<const double, 2> &positions, const Array<const double, 1> &cell) {
        if (positions.shape(1) != 3) {
            throw std::invalid_argument("positions are N by 3");
        }
        const size_t n_cell = cell.shape(0);
        if (n_cell != 0 && n_cell != 9) {
            throw std::invalid_argument("a cell has nine LAMMPS cell numbers");
        }
        seams_status st;
        {
            nb::gil_scoped_release release;
            st = seams_msd_push(handle.get(),
                                positions.data(),
                                positions.shape(0),
                                n_cell == 0 ? nullptr : cell.data(),
                                n_cell);
        }
        check(st);
    }

    nb::tuple curve() const {
        size_t count = 0;
        check(
            seams_msd_curve(handle.get(), nullptr, nullptr, nullptr, nullptr, nullptr, 0, &count));
        std::vector<double> lag_time(count), total(count), axial(count), lateral(count);
        std::vector<size_t> n_origins(count);
        check(seams_msd_curve(handle.get(),
                              lag_time.data(),
                              total.data(),
                              axial.data(),
                              lateral.data(),
                              n_origins.data(),
                              count,
                              &count));
        return nb::make_tuple(lag_time, total, axial, lateral, n_origins);
    }

    nb::tuple fit(double t_start, double t_end) const {
        check_window(t_start, t_end);
        double d_total = 0.0;
        double d_axial = 0.0;
        double d_lateral = 0.0;
        double alpha = 0.0;
        check(seams_msd_fit(handle.get(), t_start, t_end, &d_total, &d_axial, &d_lateral, &alpha));
        return nb::make_tuple(d_total, d_axial, d_lateral, alpha);
    }
};

struct ReorientationAccumulator {
    std::unique_ptr<seams_reorient, decltype(&seams_reorient_destroy)> handle{
        nullptr, seams_reorient_destroy};

    ReorientationAccumulator(size_t n_vectors, size_t max_lag, size_t origin_stride, double dt) {
        check_grid(origin_stride, dt);
        seams_reorient *created = nullptr;
        check(seams_reorient_create(n_vectors, max_lag, origin_stride, dt, &created));
        handle.reset(created);
    }

    void push(const Array<const double, 2> &vectors) {
        if (vectors.shape(1) != 3) {
            throw std::invalid_argument("vectors are N by 3");
        }
        seams_status st;
        {
            nb::gil_scoped_release release;
            st = seams_reorient_push(handle.get(), vectors.data(), vectors.shape(0));
        }
        check(st);
    }

    nb::tuple curve() const {
        size_t count = 0;
        check(seams_reorient_curve(handle.get(), nullptr, nullptr, nullptr, nullptr, 0, &count));
        std::vector<double> lag_time(count), c1(count), c2(count);
        std::vector<size_t> n_origins(count);
        check(seams_reorient_curve(
            handle.get(), lag_time.data(), c1.data(), c2.data(), n_origins.data(), count, &count));
        return nb::make_tuple(lag_time, c1, c2, n_origins);
    }

    nb::tuple fit(double t_start, double t_end) const {
        check_window(t_start, t_end);
        double tau1_int = 0.0;
        double tau1_exp = 0.0;
        double tau2_int = 0.0;
        double tau2_exp = 0.0;
        check(seams_reorient_fit(
            handle.get(), t_start, t_end, &tau1_int, &tau1_exp, &tau2_int, &tau2_exp));
        return nb::make_tuple(tau1_int, tau1_exp, tau2_int, tau2_exp);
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
    m.def("version", []() {
        const char *text = seams_version_string();
        return std::string(text != nullptr ? text : "");
    });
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

    nb::class_<HbondLifetimeAccumulator>(m, "HbondLifetimeAccumulator")
        .def(nb::init<size_t, size_t, double, bool>())
        .def("push", &HbondLifetimeAccumulator::push)
        .def("curve", &HbondLifetimeAccumulator::curve)
        .def("fit",
             &HbondLifetimeAccumulator::fit,
             nb::arg("t_start") = 0.0,
             nb::arg("t_end") = 0.0);

    nb::class_<MsdAccumulator>(m, "MsdAccumulator")
        .def(nb::init<size_t, size_t, size_t, double, const std::array<double, 3> &>(),
             nb::arg("n_particles"),
             nb::arg("max_lag"),
             nb::arg("origin_stride"),
             nb::arg("dt"),
             nb::arg("axis"))
        .def("push",
             &MsdAccumulator::push,
             nb::arg("positions").noconvert(),
             nb::arg("cell").noconvert())
        .def("curve", &MsdAccumulator::curve)
        .def("fit", &MsdAccumulator::fit, nb::arg("t_start"), nb::arg("t_end"));

    nb::class_<ReorientationAccumulator>(m, "ReorientationAccumulator")
        .def(nb::init<size_t, size_t, size_t, double>(),
             nb::arg("n_vectors"),
             nb::arg("max_lag"),
             nb::arg("origin_stride"),
             nb::arg("dt"))
        .def("push", &ReorientationAccumulator::push, nb::arg("vectors").noconvert())
        .def("curve", &ReorientationAccumulator::curve)
        .def("fit", &ReorientationAccumulator::fit, nb::arg("t_start"), nb::arg("t_end"));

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
            const double *pos_ptr = positions.data();
            const size_t n_frames = positions.shape(0);
            const size_t n_atoms = positions.shape(1);
            const double *box_ptr = boxes.data();
            const size_t n_boxes = boxes.shape(0);
            double *out_ptr = output.data();
            const size_t out_size = output.size();
            seams_status st;
            {
                nb::gil_scoped_release release;
                st = seams_traj_unwrap_positions(
                    pos_ptr, n_frames, n_atoms, box_ptr, n_boxes, out_ptr, out_size);
            }
            check(st);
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
            if (molecule_ids.shape(0) != positions.shape(1)) {
                throw std::invalid_argument("molecule_ids length must equal the atom count");
            }
            if (masses.shape(0) != 0 && masses.shape(0) != positions.shape(1)) {
                throw std::invalid_argument("masses must be empty or one per atom");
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
                 if (pos.shape(0) > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
                     throw std::invalid_argument("too many atoms");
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
                const int n_atoms = require_count(seams_system_count(frame.sys));
                const auto n = static_cast<std::size_t>(n_atoms);
                if (positions.shape(0) != n || positions.shape(1) != 3 || box.shape(0) != 9) {
                    throw std::invalid_argument(
                        "geometry buffers require N by 3 positions and 9 cell entries");
                }
                check(seams_system_box(frame.sys, box.data(), box.size()));
                check(seams_system_positions(frame.sys, positions.data(), positions.size()));
            },
            nb::arg("positions").noconvert(),
            nb::arg("box").noconvert())
        .def(
            "_copy_identity",
            [](const Frame &frame,
               const Array<int, 1> &atom_ids,
               const Array<int, 1> &mol_ids,
               const Array<int, 1> &types) {
                check(seams_system_ids(frame.sys, atom_ids.data(), atom_ids.size()));
                check(seams_mols(frame.sys, mol_ids.data(), mol_ids.size()));
                check(seams_system_types(frame.sys, types.data(), types.size()));
            },
            nb::arg("atom_ids").noconvert(),
            nb::arg("mol_ids").noconvert(),
            nb::arg("types").noconvert())
        .def("count", [](const Frame &frame) { return seams_system_count(frame.sys); })
        .def(
            "_voronoi",
            [](Frame &frame, double seed_radius) {
                if (!std::isfinite(seed_radius) || seed_radius < 0.0) {
                    throw std::invalid_argument("seed_radius must be finite and >= 0");
                }
                seams_voronoi *raw = nullptr;
                seams_status st;
                {
                    nb::gil_scoped_release release;
                    st = seams_voronoi_find(frame.sys, seed_radius, &raw);
                }
                std::unique_ptr<seams_voronoi, decltype(&seams_voronoi_destroy)> result(
                    raw, seams_voronoi_destroy);
                check(st);
                if (result.get() == nullptr) {
                    throw std::runtime_error("voronoi handle is null");
                }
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
                check_cutoff(cutoff);
                const int n = require_count(seams_system_count(frame.sys));
                int *labels = new int[static_cast<std::size_t>(n > 0 ? n : 1)]();
                int counts[9] = {};
                seams_status st;
                {
                    nb::gil_scoped_release release;
                    st = seams_chill_plus(frame.sys, cutoff, 0, graph, rule, labels, counts);
                }
                try {
                    check(st);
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
                check_cutoff(cutoff);
                const int n = require_count(seams_system_count(frame.sys));
                const std::size_t n_alloc = static_cast<std::size_t>(n > 0 ? n : 1);
                double *q4 = new double[n_alloc]();
                double *q6 = nullptr;
                try {
                    q6 = new double[n_alloc]();
                } catch (...) {
                    delete[] q4;
                    throw;
                }
                seams_status st;
                {
                    nb::gil_scoped_release release;
                    st = seams_q4q6(frame.sys, cutoff, 0, q4, q6);
                }
                try {
                    check(st);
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
                check_cutoff(cutoff);
                seams_neighbours *built = nullptr;
                seams_status build_st;
                {
                    nb::gil_scoped_release release;
                    build_st = seams_neighbours_build(frame.sys, cutoff, 0, graph, &built);
                }
                if (build_st != SEAMS_OK) {
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    check(build_st);
                }
                std::size_t n_offsets = 0;
                std::size_t nnz = 0;
                seams_status status
                    = seams_neighbours_copy(built, nullptr, 0, &n_offsets, nullptr, 0, &nnz);
                if (status != SEAMS_OK) {
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    check(status);
                }
                const std::size_t off_cap = n_offsets;
                const std::size_t col_cap = nnz;
                int *off = nullptr;
                int *col = nullptr;
                try {
                    off = new int[off_cap > 0 ? off_cap : 1]();
                    col = new int[col_cap > 0 ? col_cap : 1]();
                } catch (...) {
                    delete[] off;
                    delete[] col;
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    throw;
                }
                status
                    = seams_neighbours_copy(built, off, off_cap, &n_offsets, col, col_cap, &nnz);
                if (built != nullptr) {
                    seams_neighbours_destroy(built);
                    built = nullptr;
                }
                if (n_offsets > off_cap || nnz > col_cap) {
                    delete[] off;
                    delete[] col;
                    throw std::runtime_error("neighbour copy overran its buffer");
                }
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
                if (pos.shape(0) > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
                    throw std::invalid_argument("too many atoms");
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
                check_cutoff(cutoff);
                const int n = require_count(seams_system_count(frame.sys));
                auto *labels = new int[static_cast<std::size_t>(n > 0 ? n : 1)]();
                int counts[9] = {};
                seams_status st;
                {
                    nb::gil_scoped_release release;
                    st = seams_chill_plus(
                        frame.sys, cutoff, atom_type, graph, rule, labels, counts);
                }
                try {
                    check(st);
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
                check_cutoff(cutoff);
                if (!std::isfinite(ice_cut)) {
                    throw std::invalid_argument("ice_cut must be finite");
                }
                const int n = require_count(seams_system_count(frame.sys));
                auto *values = new double[static_cast<std::size_t>(n > 0 ? n : 1)]();
                double mean = 0.0;
                double median = 0.0;
                int n_ice = 0;
                seams_status st;
                {
                    nb::gil_scoped_release release;
                    st = seams_q6bar(frame.sys,
                                     cutoff,
                                     atom_type,
                                     ice_cut,
                                     values,
                                     static_cast<std::size_t>(n),
                                     &mean,
                                     &median,
                                     &n_ice);
                }
                try {
                    check(st);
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
                check_cutoff(cutoff);
                if (k < 1) {
                    throw std::invalid_argument("k must be >= 1");
                }
                seams_neighbours *built = nullptr;
                seams_status knn_st;
                {
                    nb::gil_scoped_release release;
                    knn_st = seams_neighbours_knn(
                        frame.sys, k, cutoff, atom_type, mutual ? 1 : 0, &built);
                }
                if (knn_st != SEAMS_OK) {
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    check(knn_st);
                }
                std::size_t n_offsets = 0;
                std::size_t nnz = 0;
                seams_status status
                    = seams_neighbours_copy(built, nullptr, 0, &n_offsets, nullptr, 0, &nnz);
                if (status != SEAMS_OK) {
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    check(status);
                }
                const std::size_t off_cap = n_offsets;
                const std::size_t col_cap = nnz;
                int *off = nullptr;
                int *col = nullptr;
                try {
                    off = new int[off_cap > 0 ? off_cap : 1]();
                    col = new int[col_cap > 0 ? col_cap : 1]();
                } catch (...) {
                    delete[] off;
                    delete[] col;
                    if (built != nullptr) {
                        seams_neighbours_destroy(built);
                    }
                    throw;
                }
                status
                    = seams_neighbours_copy(built, off, off_cap, &n_offsets, col, col_cap, &nnz);
                if (built != nullptr) {
                    seams_neighbours_destroy(built);
                    built = nullptr;
                }
                if (n_offsets > off_cap || nnz > col_cap) {
                    delete[] off;
                    delete[] col;
                    throw std::runtime_error("neighbour copy overran its buffer");
                }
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
                check_cutoff(cutoff);
                if (max_depth < 0) {
                    throw std::invalid_argument("max_depth must be >= 0");
                }
                seams_rings *rings = nullptr;
                seams_status ring_st;
                {
                    nb::gil_scoped_release release;
                    ring_st
                        = seams_rings_find(frame.sys, cutoff, atom_type, graph, max_depth, &rings);
                }
                if (ring_st != SEAMS_OK) {
                    if (rings != nullptr) {
                        seams_rings_destroy(rings);
                    }
                    check(ring_st);
                }
                const int nr = seams_rings_count(rings);
                if (nr < 0) {
                    seams_rings_destroy(rings);
                    throw std::runtime_error("negative ring count");
                }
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
                check_cutoff(cutoff);
                std::size_t n_cages = 0;
                std::size_t n_atoms = 0;
                seams_status sig_st;
                {
                    nb::gil_scoped_release release;
                    sig_st = seams_cages_signature(
                        frame.sys, cutoff, atom_type, graph, spec.c_str(), &n_cages, &n_atoms);
                }
                check(sig_st);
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
                if (n_bins < 0) {
                    throw std::invalid_argument("n_bins must be >= 0");
                }
                if (axis < 0 || axis > 2) {
                    throw std::invalid_argument("axis must be 0, 1, or 2");
                }
                seams_brine *raw = nullptr;
                const int *ice_ptr = ice.data();
                const size_t ice_n = ice.shape(0);
                seams_status brine_st;
                {
                    nb::gil_scoped_release release;
                    brine_st = seams_brine_analyse(
                        frame.sys, ice_ptr, ice_n, water_type, ion_type, n_bins, axis, &raw);
                }
                std::unique_ptr<seams_brine, decltype(&seams_brine_destroy)> front(
                    raw, seams_brine_destroy);
                check(brine_st);
                if (front.get() == nullptr) {
                    throw std::runtime_error("brine handle is null");
                }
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
                check_cutoff(cutoff);
                if (max_depth < 0) {
                    throw std::invalid_argument("max_depth must be >= 0");
                }
                seams_rings *rings = nullptr;
                seams_status find_st;
                {
                    nb::gil_scoped_release release;
                    find_st = seams_rings_find(
                        frame.sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, max_depth, &rings);
                }
                struct RingsExit {
                    seams_rings *p;
                    ~RingsExit() {
                        if (p != nullptr) {
                            seams_rings_destroy(p);
                        }
                    }
                } rings_exit{rings};
                check(find_st);
                if (rings == nullptr) {
                    throw std::runtime_error("rings handle is null");
                }
                const int nr = seams_rings_count(rings);
                if (nr < 0) {
                    throw std::runtime_error("negative ring count");
                }
                int hist[13] = {};
                check(seams_rings_histogram(rings, hist, 13));
                const std::size_t n_alloc = static_cast<std::size_t>(nr > 0 ? nr : 1);
                std::unique_ptr<int[]> sizes(new int[n_alloc]());
                std::unique_ptr<int[]> sym(new int[n_alloc]());
                if (nr > 0) {
                    check(seams_rings_labels(rings, sizes.get(), sym.get()));
                }
                double fraction = 0.0;
                check(seams_rings_fraction(rings, 6, &fraction));
                seams_rings_destroy(rings);
                rings_exit.p = nullptr;
                std::unique_ptr<int[]> counts(new int[13]());
                for (int i = 0; i < 13; ++i) {
                    counts[i] = hist[i];
                }
                nb::capsule os(sizes.get(),
                               [](void *p) noexcept { delete[] static_cast<int *>(p); });
                int *sizes_ptr = sizes.release();
                nb::capsule oy(sym.get(),
                               [](void *p) noexcept { delete[] static_cast<int *>(p); });
                int *sym_ptr = sym.release();
                nb::capsule oc(counts.get(),
                               [](void *p) noexcept { delete[] static_cast<int *>(p); });
                int *counts_ptr = counts.release();
                return nb::make_tuple(
                    nb::ndarray<nb::numpy, int>(sizes_ptr, {static_cast<std::size_t>(nr)}, os),
                    nb::ndarray<nb::numpy, int>(sym_ptr, {static_cast<std::size_t>(nr)}, oy),
                    nb::ndarray<nb::numpy, int>(counts_ptr, {13}, oc),
                    fraction);
            },
            nb::arg("cutoff") = 3.5,
            nb::arg("max_depth") = 6);
}

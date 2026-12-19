// Copyright (c) d-SEAMS developers

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <seams_lang.h>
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

template <typename T>
Array<T, 1> output_column(size_t size) {
    std::unique_ptr<T[]> values(new T[std::max(size, size_t{1})]());
    nb::capsule owner(values.get(), [](void *ptr) noexcept { delete[] static_cast<T *>(ptr); });
    return Array<T, 1>(values.release(), {size}, owner);
}

void fail() {
    const char *message = seams_last_error();
    throw std::runtime_error(message && *message ? message : "d-SEAMS call failed");
}

void check(int status) {
    if (status != 0) {
        fail();
    }
}

class LanguageFrame {
public:
    explicit LanguageFrame(seams_frame *frame) : frame_(frame) {
        if (!frame_) {
            fail();
        }
    }

    ~LanguageFrame() { close(); }
    LanguageFrame(const LanguageFrame &) = delete;
    LanguageFrame &operator=(const LanguageFrame &) = delete;

    void close() {
        if (frame_) {
            seams_frame_free(frame_);
            frame_ = nullptr;
        }
    }

    seams_frame *get() const {
        if (!frame_) {
            throw std::runtime_error("d-SEAMS frame is closed");
        }
        return frame_;
    }

    size_t count() const {
        const int n = seams_frame_nop(get());
        if (n < 0) {
            fail();
            return 0;
        }
        return static_cast<size_t>(n);
    }

private:
    seams_frame *frame_;
};

int checked_depth(int depth) {
    if (depth < 0 || depth == std::numeric_limits<int>::max()) {
        throw std::invalid_argument("ring depth is out of range");
    }
    return depth + 1;
}

void require_finite(double value, const char *label) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(std::string(label) + " must be finite");
    }
}

void require_cutoff(double cutoff) {
    require_finite(cutoff, "cutoff");
    if (cutoff < 0.0) {
        throw std::invalid_argument("cutoff must be non-negative");
    }
}

LanguageFrame *adopt_frame(seams_frame *raw) {
    if (!raw) {
        fail();
        return nullptr;
    }
    try {
        return new LanguageFrame(raw);
    } catch (...) {
        seams_frame_free(raw);
        throw;
    }
}

} // namespace

NB_MODULE(_lang, m) {
    m.doc() = "Compiled bindings to the d-SEAMS language frame API.";

    nb::class_<LanguageFrame>(m, "Frame")
        .def_static(
            "read",
            [](const nb::bytes &path, int frame, int atom_type) {
                return adopt_frame(seams_frame_read(path.c_str(), frame, atom_type));
            },
            nb::rv_policy::take_ownership)
        .def_static(
            "from_arrays",
            [](const Array<const double, 2> &xyz, const Array<const double, 1> &box) {
                if (xyz.shape(1) != 3 || box.shape(0) != 9
                    || xyz.shape(0) >= static_cast<size_t>(std::numeric_limits<int>::max())) {
                    throw std::invalid_argument(
                        "expected N by 3 coordinates and nine cell entries");
                }
                const auto n = xyz.shape(0);
                const double *xyz_data = xyz.data();
                const double *box_data = box.data();
                if ((n > 0 && !xyz_data) || !box_data) {
                    throw std::invalid_argument("coordinate or cell array is missing data");
                }
                for (size_t atom = 0; atom < n; ++atom) {
                    for (size_t axis = 0; axis < 3; ++axis) {
                        if (!std::isfinite(xyz_data[atom * 3 + axis])) {
                            throw std::invalid_argument("coordinates must be finite");
                        }
                    }
                }
                for (size_t entry = 0; entry < 9; ++entry) {
                    if (!std::isfinite(box_data[entry])) {
                        throw std::invalid_argument("cell entries must be finite");
                    }
                }
                std::vector<int> types(n, 1), ids(n);
                std::iota(ids.begin(), ids.end(), 1);
                int type_fallback = 1;
                int id_fallback = 0;
                return adopt_frame(seams_frame_from_arrays(xyz_data,
                                                           static_cast<int>(n),
                                                           box_data,
                                                           n > 0 ? types.data() : &type_fallback,
                                                           n > 0 ? ids.data() : &id_fallback));
            },
            nb::rv_policy::take_ownership)
        .def("close", &LanguageFrame::close)
        .def("count", &LanguageFrame::count)
        .def(
            "copy_positions",
            [](const LanguageFrame &frame, const Array<double, 2> &output) {
                const size_t n = frame.count();
                if (output.shape(0) != n || output.shape(1) != 3) {
                    throw std::invalid_argument("expected an N by 3 output array");
                }
                if (n == 0) {
                    return;
                }
                const double *values = seams_frame_positions(frame.get());
                if (!values) {
                    throw std::runtime_error("d-SEAMS returned no positions");
                }
                std::copy_n(values, n * 3, output.data());
            },
            nb::arg("output").noconvert())
        .def("box",
             [](const LanguageFrame &frame) {
                 std::array<double, 9> box{};
                 seams_frame_box(frame.get(), box.data());
                 return box;
             })
        .def(
            "chill_plus",
            [](const LanguageFrame &frame,
               double cutoff,
               const std::string &graph,
               const std::string &rule) {
                require_cutoff(cutoff);
                std::vector<int> labels(frame.count());
                std::array<int, 9> counts{};
                check(seams_frame_chill_plus_rule(frame.get(),
                                                  cutoff,
                                                  0,
                                                  graph.c_str(),
                                                  rule.c_str(),
                                                  labels.data(),
                                                  counts.data()));
                return nb::make_tuple(labels, counts);
            },
            nb::arg("cutoff"),
            nb::arg("graph"),
            nb::arg("rule") = "")
        .def("cages",
             [](const LanguageFrame &frame,
                double cutoff,
                const std::string &graph,
                int k,
                bool complete) {
                 require_cutoff(cutoff);
                 if (k < 0) {
                     throw std::invalid_argument("cage ring size must be non-negative");
                 }
                 std::vector<int> sites(frame.count());
                 std::array<int, 4> counts{};
                 check(seams_frame_cages(frame.get(),
                                         cutoff,
                                         0,
                                         k,
                                         graph.c_str(),
                                         complete,
                                         sites.data(),
                                         &counts[0],
                                         &counts[1],
                                         &counts[2],
                                         &counts[3]));
                 return nb::make_tuple(sites, counts);
             })
        .def("signature",
             [](const LanguageFrame &frame,
                double cutoff,
                const std::string &graph,
                const std::string &spec,
                const std::string &edge,
                bool with_vertices) {
                 require_cutoff(cutoff);
                 int n_cages = 0;
                 int n_atoms = 0;
                 check(seams_frame_signature_edge(frame.get(),
                                                  cutoff,
                                                  0,
                                                  graph.c_str(),
                                                  spec.c_str(),
                                                  edge.c_str(),
                                                  &n_cages,
                                                  &n_atoms));
                 if (n_cages < 0 || n_atoms < 0) {
                     throw std::runtime_error("d-SEAMS returned a negative signature count");
                 }
                 std::vector<std::vector<int>> vertices;
                 if (with_vertices) {
                     vertices.resize(static_cast<size_t>(n_cages));
                     for (int i = 0; i < n_cages; ++i) {
                         int count = 0;
                         check(seams_frame_signature_vertices_edge(frame.get(),
                                                                   cutoff,
                                                                   0,
                                                                   graph.c_str(),
                                                                   spec.c_str(),
                                                                   edge.c_str(),
                                                                   i,
                                                                   nullptr,
                                                                   0,
                                                                   &count));
                         if (count < 0) {
                             throw std::runtime_error("d-SEAMS returned a negative vertex count");
                         }
                         auto &cage = vertices[static_cast<size_t>(i)];
                         cage.resize(static_cast<size_t>(count));
                         int written = count;
                         check(
                             seams_frame_signature_vertices_edge(frame.get(),
                                                                 cutoff,
                                                                 0,
                                                                 graph.c_str(),
                                                                 spec.c_str(),
                                                                 edge.c_str(),
                                                                 i,
                                                                 count > 0 ? cage.data() : nullptr,
                                                                 count,
                                                                 &written));
                         if (written < 0 || written > count) {
                             throw std::runtime_error(
                                 "d-SEAMS returned a vertex count outside the buffer");
                         }
                         if (written != count) {
                             cage.resize(static_cast<size_t>(written));
                         }
                     }
                 }
                 return nb::make_tuple(n_cages, n_atoms, vertices);
             })
        .def("symmetry",
             [](const LanguageFrame &frame, double shell_rmsd) {
                 require_finite(shell_rmsd, "shell rmsd");
                 if (shell_rmsd < 0.0) {
                     throw std::invalid_argument("shell rmsd must be non-negative");
                 }
                 std::vector<int> labels(frame.count());
                 check(seams_frame_symmetry(frame.get(), shell_rmsd, labels.data()));
                 return labels;
             })
        .def("steinhardt",
             [](const LanguageFrame &frame, double cutoff, int order_l) {
                 require_cutoff(cutoff);
                 if (order_l < 0) {
                     throw std::invalid_argument("Steinhardt order must be non-negative");
                 }
                 std::vector<double> ql(frame.count()), qlbar(frame.count());
                 check(seams_frame_steinhardt(
                     frame.get(), cutoff, 0, order_l, ql.data(), qlbar.data()));
                 return nb::make_tuple(ql, qlbar);
             })
        .def(
            "q4_q6",
            [](const LanguageFrame &frame, double cutoff, bool average, bool include_chill) {
                require_cutoff(cutoff);
                const auto size = frame.count();
                auto q4 = output_column<double>(size);
                auto q6 = output_column<double>(size);
                auto q4bar = average ? output_column<double>(size) : Array<double, 1>();
                auto q6bar = average ? output_column<double>(size) : Array<double, 1>();
                auto *bar4 = average ? q4bar.data() : nullptr;
                auto *bar6 = average ? q6bar.data() : nullptr;
                nb::dict result;
                if (include_chill) {
                    auto labels = output_column<int>(size);
                    std::array<int, 9> counts{};
                    check(seams_frame_q4_q6_chill(frame.get(),
                                                  cutoff,
                                                  0,
                                                  q4.data(),
                                                  q6.data(),
                                                  bar4,
                                                  bar6,
                                                  labels.data(),
                                                  counts.data()));
                    result["labels"] = nb::cast(labels);
                    result["counts"] = nb::cast(counts);
                } else {
                    check(seams_frame_q4_q6(
                        frame.get(), cutoff, 0, q4.data(), q6.data(), bar4, bar6));
                }
                result["q4"] = nb::cast(q4);
                result["q6"] = nb::cast(q6);
                if (average) {
                    result["q4bar"] = nb::cast(q4bar);
                    result["q6bar"] = nb::cast(q6bar);
                }
                return result;
            },
            nb::arg("cutoff"),
            nb::arg("average") = true,
            nb::arg("include_chill") = false)
        .def("rings",
             [](const LanguageFrame &frame, double cutoff, const std::string &graph, int depth) {
                 require_cutoff(cutoff);
                 const int capacity = checked_depth(depth);
                 std::vector<int> counts(static_cast<size_t>(capacity));
                 check(seams_frame_rings(
                     frame.get(), cutoff, 0, graph.c_str(), depth, counts.data(), capacity));
                 return counts;
             })
        .def(
            "rdf_2d",
            [](const LanguageFrame &frame, double cutoff, double width, const nb::bytes &output) {
                require_cutoff(cutoff);
                require_finite(width, "bin width");
                if (!(width > 0.0)) {
                    throw std::invalid_argument("rdf bin width is out of range");
                }
                const int count = seams_frame_rdf2d_nbin(cutoff, width);
                if (count < 0) {
                    fail();
                }
                std::vector<double> radius(static_cast<size_t>(count));
                std::vector<double> values(radius.size());
                if (frame.count()) {
                    check(seams_frame_rdf2d(
                        frame.get(), cutoff, width, output.c_str(), radius.data(), values.data()));
                } else {
                    for (size_t i = 0; i < radius.size(); ++i) {
                        radius[i] = width * (static_cast<double>(i) + 0.5);
                    }
                }
                return nb::make_tuple(radius, values);
            })
        .def(
            "monolayer",
            [](const LanguageFrame &frame,
               double cutoff,
               int depth,
               double area,
               const nb::bytes &output) {
                require_cutoff(cutoff);
                require_finite(area, "area");
                if (!(area > 0.0)) {
                    throw std::invalid_argument("monolayer area must be positive");
                }
                const int capacity = checked_depth(depth);
                std::vector<int> counts(static_cast<size_t>(capacity));
                check(seams_frame_monolayer(
                    frame.get(), cutoff, 0, depth, area, output.c_str(), counts.data(), capacity));
                return counts;
            })
        .def("prisms",
             [](const LanguageFrame &frame, double cutoff, int depth, const nb::bytes &output) {
                 require_cutoff(cutoff);
                 if (depth < 0) {
                     throw std::invalid_argument("prism depth is out of range");
                 }
                 std::vector<std::array<int, 3>> result;
                 int count = depth >= 3 ? depth - 2 : 0;
                 if (frame.count()) {
                     const int capacity = count;
                     std::vector<seams_prism_row> rows(static_cast<size_t>(capacity));
                     check(seams_frame_prisms(frame.get(),
                                              cutoff,
                                              0,
                                              depth,
                                              output.c_str(),
                                              capacity > 0 ? rows.data() : nullptr,
                                              &count));
                     if (count < 0 || count > capacity) {
                         throw std::runtime_error(
                             "d-SEAMS returned a prism count outside the buffer");
                     }
                     result.reserve(static_cast<size_t>(count));
                     for (int i = 0; i < count; ++i) {
                         const auto &row = rows[static_cast<size_t>(i)];
                         result.push_back({row.size, row.perfect, row.imperfect});
                     }
                 } else {
                     for (int i = 0; i < count; ++i) {
                         result.push_back({i + 3, 0, 0});
                     }
                 }
                 return result;
             });
}

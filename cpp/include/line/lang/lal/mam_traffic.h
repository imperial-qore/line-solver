/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_TRAFFIC_H
#define LINE_LANG_LAL_MAM_TRAFFIC_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): independent marked arrival proposals of a finite
 * composition and their explicit fitting (solver_mam/lal_traffic.py,
 * `offered_traffic` and `fit_traffic`).
 *
 * These MMAPs describe offered traffic before any queue blocking. They are not
 * substitutes for the joint queue/phase dynamics of a blocked composition.
 */

#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "line/api/mam/m3pp2m_interleave.h"
#include "line/api/mam/map_moment.h"
#include "line/api/mam/mmap_compress.h"
#include "line/api/mam/mmap_lambda.h"
#include "line/api/mam/mmap_stats.h"
#include "line/lang/lal/mam_common.h"
#include "line/util/expm.h"

namespace line {
namespace lal {

namespace detail {

inline mam::Mmap<double> to_mmap(const MarkedMatrices& m) {
    mam::Mmap<double> out;
    out.D0 = m.at(0);
    out.D1 = m.at(1);
    for (std::size_t k = 2; k < m.size(); ++k) out.Dc.push_back(m[k]);
    return out;
}

inline MarkedMatrices from_mmap(const mam::Mmap<double>& m) {
    MarkedMatrices out{m.D0, m.D1};
    for (const Matrix<double>& d : m.Dc) out.push_back(d);
    return out;
}

/**
 * Python's `mmap_compress(D0, D_list, method=...)`: the M3A methods of
 * mmap_compress.h plus Python's own 'exponential' (a marked Poisson process
 * keeping the aggregate rate and the class probabilities), then
 * mmap_normalize as for every method.
 */
inline mam::Mmap<double> compress_mmap(const mam::Mmap<double>& in, const std::string& method) {
    using mam::MmapCompressMethod;
    if (method == "exponential") {
        const double lambda = mam::map_lambda(in.map());
        const std::vector<double> p = mam::mmap_pc(in);
        mam::Mmap<double> out;
        out.D0 = Matrix<double>(1, 1, -lambda);
        out.D1 = Matrix<double>(1, 1, lambda);
        for (std::size_t c = 0; c < in.classes(); ++c) out.Dc.push_back(Matrix<double>(1, 1, p[c] * lambda));
        return mam::mmap_normalize(out);
    }
    static const std::map<std::string, MmapCompressMethod> names = {
        {"default", MmapCompressMethod::MixtureOrder1},
        {"mixture", MmapCompressMethod::MixtureOrder1},
        {"mixture.order1", MmapCompressMethod::MixtureOrder1},
        {"mixture.order2", MmapCompressMethod::MixtureOrder2},
        {"mamap2", MmapCompressMethod::Mamap2},
        {"mamap2.fb", MmapCompressMethod::Mamap2Fb},
        {"m3pp.approx_cov", MmapCompressMethod::M3ppApproxCov},
        {"m3pp.approx_ag", MmapCompressMethod::M3ppApproxAg},
        {"m3pp.exact_delta", MmapCompressMethod::M3ppExactDelta},
        {"m3pp.approx_delta", MmapCompressMethod::M3ppApproxDelta}};
    auto it = names.find(method);
    if (it == names.end()) throw InputError("Unknown compression method: " + method);
    return mam::mmap_compress(in, it->second);
}

inline bool feasible(const MarkedMatrices& m, double tol) {
    return mam::mmap_isfeasible_tol(to_mmap(m), tol);
}

inline Matrix<double> block_diag(const std::vector<Matrix<double>>& blocks) {
    std::size_t n = 0;
    for (const Matrix<double>& b : blocks) n += b.rows();
    Matrix<double> out(n, n, 0.0);
    std::size_t off = 0;
    for (const Matrix<double>& b : blocks) {
        for (std::size_t i = 0; i < b.rows(); ++i)
            for (std::size_t j = 0; j < b.cols(); ++j) out(off + i, off + j) = b(i, j);
        off += b.rows();
    }
    return out;
}

}  // namespace detail

/**
 * Exact superposed offered MMAP and mark provenance, or nullopt
 * (`offered_traffic`).
 *
 * Each non-level agent must be a standalone active phase process whose marks
 * synchronize solely with an input of the level agent. A min-sync, a passive
 * source transition or another dependency invalidates this decomposition.
 */
inline std::optional<Traffic> offered_traffic(const Model& snapshot, const std::string& level_name,
                                              bool materialize = true) {
    if (!snapshot.min_syncs.empty()) return std::nullopt;
    std::vector<std::string> names;
    for (const AgentRecord& a : snapshot.agents)
        if (a.name != level_name) names.push_back(a.name);
    if (names.empty()) return std::nullopt;
    std::map<Endpoint, std::vector<Endpoint>> sync;
    std::vector<Endpoint> sync_order;
    for (const Sync& s : snapshot.syncs) {
        if (!sync.count(s.active)) sync_order.push_back(s.active);
        sync[s.active] = s.passive;
    }
    Traffic t;
    for (const std::string& name : names) {
        const AgentRecord& agent = snapshot.agent(name);
        for (std::size_t i = 0; i < agent.states.size(); ++i)
            if (agent.states[i] != "phase_" + std::to_string(i)) return std::nullopt;
        std::vector<std::string> actions;
        for (const Transition& tr : agent.transitions) {
            if (tr.role != Role::Active) return std::nullopt;
            if (tr.action != "_phase" && std::find(actions.begin(), actions.end(), tr.action) == actions.end())
                actions.push_back(tr.action);
        }
        if (actions.empty() || sync.count(Endpoint(name, "_phase"))) return std::nullopt;
        for (const std::string& action : actions) {
            auto it = sync.find(Endpoint(name, action));
            if (it == sync.end() || it->second.size() != 1 || it->second[0].first != level_name) return std::nullopt;
        }
        const std::size_t n = agent.states.size();
        Matrix<double> d0(n, n, 0.0);
        std::vector<Matrix<double>> marks(actions.size(), Matrix<double>(n, n, 0.0));
        for (const Transition& tr : agent.transitions) {
            const std::size_t i = agent.state_index(tr.source), j = agent.state_index(tr.target);
            if (tr.action == "_phase") {
                if (i != j) d0(i, j) += tr.value;
            } else {
                const std::size_t k = static_cast<std::size_t>(
                    std::find(actions.begin(), actions.end(), tr.action) - actions.begin());
                marks[k](i, j) += tr.value;
            }
        }
        Matrix<double> d1(n, n, 0.0);
        for (const Matrix<double>& m : marks) d1 = detail::add(d1, m);
        for (std::size_t i = 0; i < n; ++i) {
            double r = 0.0;
            for (std::size_t j = 0; j < n; ++j) r += d0(i, j);
            for (const Matrix<double>& m : marks)
                for (std::size_t j = 0; j < n; ++j) r += m(i, j);
            d0(i, i) = -r;
        }
        MarkedMatrices stream{d0, d1};
        stream.insert(stream.end(), marks.begin(), marks.end());
        t.streams.push_back(stream);
        for (const std::string& action : actions) {
            t.marks.push_back(name + "." + action);
            t.targets.push_back(sync[Endpoint(name, action)][0].second);
        }
    }
    for (const Endpoint& active : sync_order) {
        const std::vector<Endpoint>& partners = sync[active];
        if (active.first == level_name || std::find(names.begin(), names.end(), active.first) == names.end() ||
            active.second == "_phase")
            return std::nullopt;
        if (partners.size() != 1 || partners[0].first != level_name) return std::nullopt;
    }
    for (const MarkedMatrices& s : t.streams)
        if (!detail::feasible(s, 1e-6)) return std::nullopt;
    if (materialize) {
        mam::Mmap<double> combined = detail::to_mmap(t.streams[0]);
        for (std::size_t k = 1; k < t.streams.size(); ++k)
            combined = mam::mmap_super(combined, detail::to_mmap(t.streams[k]));
        const MarkedMatrices c = detail::from_mmap(combined);
        if (!detail::feasible(c, 1e-6)) return std::nullopt;
        t.matrices = c;
    }
    t.kind = "offered";
    t.method = "mmap_super";
    t.exact = true;
    t.sources = names;
    t.blocking = std::string("Excluded: accepted traffic depends on queue state.");
    return t;
}

/**
 * Replaceable numerical kernels of `fit_traffic`, so a test can intercept them
 * as the Python tests monkeypatch `mmap_ops.mmap_compress` and
 * `m3a.m3pp2m_fitc_theoretical`. An empty member keeps the library kernel.
 * `compress(original, compress_method)` and
 * `m3pp_fit(source, "exact_delta", t, tinf)` take and return [D0, D1, marks...].
 */
struct TrafficFitBackend {
    std::function<MarkedMatrices(const MarkedMatrices&, const std::string&)> compress;
    std::function<MarkedMatrices(const MarkedMatrices&, const std::string&, double, double)> m3pp_fit;
};

/** Output of `fit_traffic`. */
struct TrafficFit {
    MarkedMatrices fitted;
    std::vector<double> before_rate;
    std::vector<double> after_rate;
    Matrix<double> before_cov;
    Matrix<double> after_cov;
    double rate_error = 0.0;
    double covariance_error = 0.0;
};

namespace detail {

/** Largest absolute entry over every matrix of a marked process (0 when empty). */
inline double marked_max_abs(const MarkedMatrices& m) {
    double s = 0.0;
    for (const Matrix<double>& x : m) s = std::max(s, max_abs(x));
    return s;
}

/**
 * Marked count rates and count covariance over a window (`_count_statistics`),
 * through one block exponential of the generator scaled by the window, so the
 * statistics are free of the process time scale.
 */
inline std::pair<std::vector<double>, Matrix<double>> count_statistics(const MarkedMatrices& stream, double duration) {
    const Matrix<double> q = add(stream[0], stream[1]);
    const std::size_t n = q.rows();
    const std::size_t marks = stream.size() - 2;
    const std::vector<double> pi = stationary(q);
    auto row_times = [&](const std::vector<double>& v, const Matrix<double>& a) {
        std::vector<double> out(a.cols(), 0.0);
        for (std::size_t i = 0; i < a.rows(); ++i)
            for (std::size_t j = 0; j < a.cols(); ++j) out[j] += v[i] * a(i, j);
        return out;
    };
    auto total = [](const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x;
        return s;
    };
    std::vector<double> rates(marks, 0.0);
    for (std::size_t k = 0; k < marks; ++k) rates[k] = total(row_times(pi, stream[k + 2]));
    Matrix<double> generator(3 * n, 3 * n, 0.0);
    bool finite = true;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            generator(i, j) = q(i, j) * duration;
            finite = finite && std::isfinite(generator(i, j));
        }
        generator(i, n + i) = 1.0;
        generator(n + i, 2 * n + i) = 1.0;
    }
    if (!finite) throw mam_refusal("Numerical", "Traffic count window exceeds numerical limits.");
    const Matrix<double> e = line::expm(generator);
    Matrix<double> integral(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) integral(i, j) = e(i, 2 * n + j);
    std::vector<Matrix<double>> scaled_marks;
    for (std::size_t k = 0; k < marks; ++k) scaled_marks.push_back(scaled(stream[k + 2], duration));
    std::vector<double> means(marks, 0.0);
    for (std::size_t k = 0; k < marks; ++k) means[k] = rates[k] * duration;
    Matrix<double> covariance(marks, marks, 0.0);
    for (std::size_t i = 0; i < marks; ++i)
        for (std::size_t j = 0; j < marks; ++j) {
            const double lr = total(row_times(row_times(row_times(pi, scaled_marks[i]), integral), scaled_marks[j]));
            const double rl = total(row_times(row_times(row_times(pi, scaled_marks[j]), integral), scaled_marks[i]));
            covariance(i, j) = lr + rl - means[i] * means[j] + (i == j ? means[i] : 0.0);
        }
    return {rates, covariance};
}

}  // namespace detail

/**
 * Fit offered marked streams and enforce a finite-time counting budget
 * (`fit_traffic`). Every check is RELATIVE to the magnitude of its reference
 * quantity, per mark and per covariance entry, with floors at the smallest
 * normal double (`std::numeric_limits<double>::min()`) only to keep an all-zero
 * reference from dividing by zero: a floor of 1 would make the tolerance
 * absolute for low-rate streams. Streams whose largest rate lies outside
 * [1e-8, 1e8] are fitted on a normalised time scale and scaled back.
 */
inline TrafficFit fit_traffic(const Traffic& traffic, const std::optional<MarkedMatrices>& original,
                              const std::string& method, const std::string& compress_method, double fit_time,
                              double fit_tolerance, const TrafficFitBackend& backend = TrafficFitBackend()) {
    auto refuse = [](const std::string& message) { return detail::mam_refusal("Model", message); };
    if (!std::isfinite(fit_time) || fit_time <= 0) throw InputError("lal_fit_time must be finite and positive");
    if (!std::isfinite(fit_tolerance) || fit_tolerance < 0)
        throw InputError("lal_fit_tolerance must be finite and nonnegative");
    if (method == "compress" && !original)
        throw refuse("Compression requires the original superposed MMAP within its storage limit.");
    const double tiny = detail::tiny();
    for (const MarkedMatrices& stream : traffic.streams) {
        if (detail::strong_count_positive(detail::add(stream[0], stream[1])) != 1)
            throw refuse("Traffic fitting requires irreducible offered phase processes.");
        bool any = false;
        for (std::size_t k = 0; k < stream[1].size(); ++k)
            if (stream[1][k] > 0) any = true;
        if (!any) throw refuse("Traffic fitting does not support an entirely zero-rate source.");
    }
    double largest_rate = 0.0;
    for (const MarkedMatrices& stream : traffic.streams) largest_rate = std::max(largest_rate, detail::marked_max_abs(stream));
    const double factor = (largest_rate < 1e-8 || largest_rate > 1e8) ? largest_rate : 1.0;
    if (!std::isfinite(factor) || factor <= 0 || !std::isfinite(fit_time * factor) || fit_time * factor == 0)
        throw refuse("Traffic fitting time scale exceeds numerical limits.");
    auto divided = [](const MarkedMatrices& m, double f) {
        MarkedMatrices out;
        for (const Matrix<double>& x : m) out.push_back(detail::scaled(x, 1.0 / f));
        return out;
    };
    auto multiplied = [](const MarkedMatrices& m, double f) {
        MarkedMatrices out;
        for (const Matrix<double>& x : m) out.push_back(detail::scaled(x, f));
        return out;
    };
    std::vector<MarkedMatrices> fitting_streams;
    for (const MarkedMatrices& stream : traffic.streams) fitting_streams.push_back(divided(stream, factor));
    const double fitting_time = fit_time * factor;
    MarkedMatrices fitted;
    if (method == "compress") {
        const MarkedMatrices scaled_original = divided(*original, factor);
        if (backend.compress)
            fitted = backend.compress(scaled_original, compress_method);
        else
            fitted = detail::from_mmap(detail::compress_mmap(detail::to_mmap(scaled_original), compress_method));
    } else if (method == "interpos") {
        if (traffic.streams.size() < 2) throw refuse("Interposition requires at least two independent marked sources.");
        // A one- or two-phase M3PP is already in the required family; avoid an
        // unnecessary, potentially ill-conditioned moment fit.
        auto fit_source = [&](const MarkedMatrices& source) -> MarkedMatrices {
            bool diagonal = true;
            for (std::size_t k = 2; k < source.size(); ++k) {
                const double scale = std::max(tiny, detail::max_abs(source[k]));
                for (std::size_t i = 0; i < source[k].rows(); ++i)
                    for (std::size_t j = 0; j < source[k].cols(); ++j)
                        if (i != j && std::fabs(source[k](i, j)) > 1e-12 * scale) diagonal = false;
            }
            if (source[0].rows() <= 2 && diagonal) return source;
            const double source_scale = detail::marked_max_abs(source);
            const double local_factor = (source_scale < 1e-8 || source_scale > 1e8) ? source_scale : 1.0;
            const double local_time = fitting_time * local_factor;
            if (!std::isfinite(local_time) || local_time <= 0)
                throw refuse("An interposition source has an unsupported time scale.");
            const MarkedMatrices normalized = divided(source, local_factor);
            const MarkedMatrices fitted_source =
                backend.m3pp_fit ? backend.m3pp_fit(normalized, std::string("exact_delta"), local_time, 1e6)
                                 : detail::from_mmap(mam::m3pp2m_fitc_theoretical(detail::to_mmap(normalized),
                                                                                 std::string("exact_delta"), local_time, 1e6));
            return multiplied(fitted_source, local_factor);
        };
        std::vector<MarkedMatrices> fitted_sources;
        for (const MarkedMatrices& s : fitting_streams) fitted_sources.push_back(fit_source(s));
        for (const MarkedMatrices& s : fitted_sources)
            if (s[0].rows() != 1 && s[0].rows() != 2)
                throw refuse("Interposition requires one- or two-phase fitted source processes.");
        // Interleaving differences successive upward rates. Order the inputs to
        // make those differences nonnegative where possible, then restore the
        // declared mark order in the result.
        std::vector<std::size_t> order, poisson;
        for (std::size_t i = 0; i < fitted_sources.size(); ++i)
            (fitted_sources[i][0].rows() == 2 ? order : poisson).push_back(i);
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return fitted_sources[a][0](0, 1) > fitted_sources[b][0](0, 1);
        });
        // A Poisson flow needs no additional interleaving level: it fires at
        // every phase, so it adds no unreachable levels.
        MarkedMatrices combined;
        if (!order.empty()) {
            std::vector<mam::Mmap<double>> parts;
            for (std::size_t i : order) parts.push_back(detail::to_mmap(fitted_sources[i]));
            combined = detail::from_mmap(mam::m3pp2m_interleave(parts));
        } else {
            combined = {Matrix<double>(1, 1, 0.0), Matrix<double>(1, 1, 0.0)};
        }
        std::map<std::size_t, std::vector<Matrix<double>>> slices;
        std::size_t offset = 2;
        for (std::size_t i : order) {
            const std::size_t count = fitted_sources[i].size() - 2;
            slices[i] = std::vector<Matrix<double>>(combined.begin() + static_cast<long>(offset),
                                                    combined.begin() + static_cast<long>(offset + count));
            offset += count;
        }
        const std::size_t n = combined[0].rows();
        double added_rate = 0.0;
        for (std::size_t i : poisson) {
            for (std::size_t k = 2; k < fitted_sources[i].size(); ++k) {
                const double rate = fitted_sources[i][k](0, 0);
                slices[i].push_back(detail::scaled(eye<double>(n), rate));
                added_rate += rate;
            }
        }
        fitted = {detail::add(combined[0], detail::scaled(eye<double>(n), -added_rate)),
                  detail::add(combined[1], detail::scaled(eye<double>(n), added_rate))};
        for (std::size_t i = 0; i < fitted_sources.size(); ++i)
            for (const Matrix<double>& b : slices[i]) fitted.push_back(b);
    } else {
        throw InputError("Unknown LAL traffic fitting method");
    }
    fitted = multiplied(fitted, factor);
    const double fitted_scale = std::max(tiny, detail::marked_max_abs(fitted));
    bool finite = true;
    for (const Matrix<double>& x : fitted) finite = finite && detail::all_finite(x);
    if (fitted.size() != traffic.marks.size() + 2 || !finite || !detail::feasible(fitted, 1e-10 * fitted_scale))
        throw refuse("The fitted marked process is infeasible or lost mark matrices.");
    const std::size_t n = fitted[0].rows();
    bool negative = false;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j && fitted[0](i, j) < 0) negative = true;
            if (i == j && fitted[0](i, j) > 0) negative = true;
        }
    for (std::size_t k = 1; k < fitted.size(); ++k)
        for (std::size_t e = 0; e < fitted[k].size(); ++e)
            if (fitted[k][e] < 0) negative = true;
    if (negative) throw refuse("The fitted marked process contains negative transition rates.");
    for (std::size_t i = 0; i < n; ++i) {
        double row = 0.0, row_scale = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            row += fitted[0](i, j) + fitted[1](i, j);
            row_scale += std::fabs(fitted[0](i, j)) + std::fabs(fitted[1](i, j));
        }
        if (std::fabs(row) > 1e-10 * std::max(row_scale, tiny))
            throw refuse("The fitted marked process has invalid generator row sums.");
    }
    for (std::size_t e = 0; e < fitted[1].size(); ++e) {
        double mark_sum = 0.0;
        for (std::size_t k = 2; k < fitted.size(); ++k) mark_sum += fitted[k][e];
        const double scale = std::max(std::max(std::fabs(fitted[1][e]), std::fabs(mark_sum)), tiny);
        if (std::fabs(fitted[1][e] - mark_sum) > 1e-10 * scale)
            throw refuse("The fitted aggregate event matrix does not match its marks.");
    }
    if (detail::strong_count_positive(detail::add(fitted[0], fitted[1])) != 1)
        throw refuse("The fitted offered phase process is reducible.");
    TrafficFit out;
    std::vector<Matrix<double>> covs;
    for (const MarkedMatrices& stream : traffic.streams) {
        const auto stats = detail::count_statistics(stream, fit_time);
        out.before_rate.insert(out.before_rate.end(), stats.first.begin(), stats.first.end());
        covs.push_back(stats.second);
    }
    out.before_cov = detail::block_diag(covs);
    const auto after = detail::count_statistics(fitted, fit_time);
    out.after_rate = after.first;
    out.after_cov = after.second;
    bool ok = detail::all_finite(out.before_cov) && detail::all_finite(out.after_cov);
    for (double r : out.before_rate) ok = ok && std::isfinite(r);
    for (double r : out.after_rate) ok = ok && std::isfinite(r);
    if (!ok) throw refuse("Traffic fit counting statistics are not finite.");
    for (const Matrix<double>* cov : {&out.before_cov, &out.after_cov}) {
        const double scale = std::max(tiny, detail::max_abs(*cov));
        const std::size_t m = cov->rows();
        bool bad = false;
        Matrix<double> sym(m, m, 0.0);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j) {
                if (std::fabs((*cov)(i, j) - (*cov)(j, i)) > 1e-8 * scale) bad = true;
                sym(i, j) = ((*cov)(i, j) + (*cov)(j, i)) / 2.0;
            }
        if (!bad && m > 0) {
            const std::vector<double> ev = detail::eigvalsh(sym);
            if (ev.front() < -1e-8 * scale) bad = true;
        }
        if (bad) throw refuse("Traffic fit count covariance is numerically invalid.");
    }
    if (out.after_rate.size() != out.before_rate.size() || out.after_cov.rows() != out.before_cov.rows())
        throw refuse("The fitted marked process is infeasible or lost mark matrices.");
    // Check every mark, rather than allowing a large class to mask the loss of
    // a low-rate one. Cross-covariances are scaled by the geometric mean of the
    // two reference variances, which is meaningful when the original
    // cross-covariance is zero.
    double max_rate = 0.0;
    for (double r : out.before_rate) max_rate = std::max(max_rate, std::fabs(r));
    const double rate_floor = std::max(tiny, max_rate * 1e-12);
    out.rate_error = 0.0;
    for (std::size_t k = 0; k < out.before_rate.size(); ++k) {
        const double scale = std::fabs(out.before_rate[k]) > 0 ? std::fabs(out.before_rate[k]) : rate_floor;
        out.rate_error = std::max(out.rate_error, std::fabs(out.after_rate[k] - out.before_rate[k]) / scale);
    }
    const std::size_t m = out.before_cov.rows();
    const double covariance_floor = std::max(tiny, detail::max_abs(out.before_cov) * 1e-12);
    std::vector<double> sd(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) sd[i] = std::sqrt(std::max(out.before_cov(i, i), 0.0));
    out.covariance_error = 0.0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) {
            const double s = sd[i] * sd[j];
            const double scale = s > 0 ? s : covariance_floor;
            out.covariance_error =
                std::max(out.covariance_error, std::fabs(out.after_cov(i, j) - out.before_cov(i, j)) / scale);
        }
    if (std::max(out.rate_error, out.covariance_error) > fit_tolerance)
        throw refuse("Traffic fit error exceeds lal_fit_tolerance: rate=" + detail::fmt_g(out.rate_error) +
                     ", count covariance=" + detail::fmt_g(out.covariance_error) + ".");
    out.fitted = fitted;
    return out;
}

}  // namespace lal
}  // namespace line

#endif

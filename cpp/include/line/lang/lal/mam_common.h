/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_COMMON_H
#define LINE_LANG_LAL_MAM_COMMON_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): shared types and numerical helpers of the
 * SolverMAM LAL paths (python/line_solver/solvers/solver_mam/lal_*.py).
 *
 * Python returns one dataclass per lowering (LALQBDResult,
 * LALInfiniteQBDResult, ...). Here a single `MamResult` derived from
 * `lal::Result` carries the union of their fields; a field a lowering does not
 * produce stays empty (`std::nullopt`, an empty vector or a null json), which
 * is what Python's `getattr(result, name, default)` reads as absent.
 *
 * Nothing here calls LAPACK. The two places where Python reaches for a
 * spectral routine are replaced by routines that need none: the spectral
 * radius of a NONNEGATIVE matrix (the rate matrix R and the routing matrices)
 * is obtained from Gelfand's formula by log-scaled repeated squaring, and the
 * symmetric eigenvalue test of the count covariances (numpy `eigvalsh`) uses a
 * cyclic Jacobi iteration.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"
#include "line/api/mam/mmap_lambda.h"
#include "line/api/mc/ctmc_solve.h"
#include "line/lang/lal/builder.h"
#include "line/lang/lal/core.h"
#include "line/lang/lal/ctmc.h"
#include "line/util/error.h"
#include "line/util/linalg.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace lal {

/** A marked process as Python's list `[D0, D1, D1_1, ..., D1_K]`. */
typedef std::vector<Matrix<double>> MarkedMatrices;

/**
 * The traffic dictionary of a MAM result (`result.traffic`).
 *
 * The offered-traffic recognizer fills `kind`, `method`, `exact`, `sources`,
 * `marks`, `targets`, `streams`, `matrices` and `blocking`; the fitted
 * (reduced) analysis fills `compression`, `feasible`, `original_matrices`,
 * `original_streams`, `fitted_matrices`, the fit settings, the counting
 * statistics, their errors and `unavailable`. The network lowerings
 * (dec.source, marked.thinning) put their own keys, such as `station_fits`,
 * `feedback_poisson_rates` and `poissonised_visit_excess`, in `extra`.
 */
struct Traffic {
    std::string kind;
    std::string method;
    std::optional<std::string> compression;
    bool exact = true;
    std::optional<bool> feasible;
    std::vector<std::string> sources;
    std::vector<std::string> marks;
    std::vector<std::string> targets;
    std::vector<MarkedMatrices> streams;
    std::optional<MarkedMatrices> matrices;
    std::optional<std::string> blocking;
    std::optional<MarkedMatrices> original_matrices;
    std::vector<MarkedMatrices> original_streams;
    std::optional<MarkedMatrices> fitted_matrices;
    std::optional<double> fit_time;
    std::optional<double> fit_tolerance;
    std::vector<double> original_rates;
    std::vector<double> fitted_rates;
    std::optional<Matrix<double>> original_count_covariance;
    std::optional<Matrix<double>> fitted_count_covariance;
    std::optional<double> rate_error;
    std::optional<double> count_covariance_error;
    std::optional<std::string> unavailable;
    std::optional<std::string> fallback_reason;
    nlohmann::json extra = nlohmann::json::object();
};

/** One row of `getQueueTable()`: `Agent, QLen, Busy, Util, ArvR, Tput, RespT`. */
struct QueueRow {
    std::string agent;
    double qlen = 0.0;
    double busy = 0.0;
    double util = 0.0;
    double arvr = 0.0;
    double tput = 0.0;
    double respt = 0.0;
};

struct QueueTable {
    std::vector<QueueRow> rows;
    TableAttrs attrs;
    std::size_t size() const { return rows.size(); }
    const QueueRow& row(const std::string& agent) const {
        for (const QueueRow& r : rows)
            if (r.agent == agent) return r;
        throw value_error("No queue row " + agent);
    }
};

/** The union of Python's LAL MAM result dataclasses. */
struct MamResult : Result {
    std::string level_agent;
    double residual = 0.0;
    std::optional<std::string> residual_kind;
    /** One row per displayed level (finite and infinite QBD) or per level (reachable QBD). */
    std::vector<std::vector<double>> level_probabilities;
    /** Phase tuples as agent-state names, in the column order of `level_probabilities`. */
    std::vector<std::vector<std::string>> phase_states;
    std::optional<Traffic> traffic;
    std::optional<QueueTable> queue_measures;
    std::map<std::string, double> queue_means;  ///< empty: Python has no `queue_means`
    std::optional<double> mean_level;
    std::optional<Matrix<double>> rate_matrix;
    std::optional<double> rate_matrix_residual;
    std::optional<double> spectral_radius;
    std::optional<double> drift;
    std::optional<double> tail_probability;
    std::optional<std::size_t> reachable_states;
    std::vector<double> closed_class_weights;
    std::optional<std::string> approximation;
    std::vector<std::string> source_marks;
    std::vector<MarkedMatrices> source_matrices;
    std::vector<std::string> phase_dependent_routing;
    std::vector<std::string> correlated_service_reset;
    std::vector<std::string> unavailable_clock_phases;
    std::vector<std::string> unavailable_busy_probabilities;  ///< multiserver queues: Busy is NaN
    std::optional<double> native_time_scale;  ///< dec.source: factor dividing the lowered network's rates
    nlohmann::json native_time_scales;  ///< marked.thinning: station -> scale (null without input); null: absent
    nlohmann::json poissonised_visit_excess = nlohmann::json::object();
    nlohmann::json native_internal_fitting;  ///< null: absent
    nlohmann::json extra = nlohmann::json::object();
    bool has_converged = false;  ///< whether the lowering reports `converged` at all
    /**
     * The action table under the lowered agents' own route-specific labels,
     * kept when an embedded network was lowered (python `raw_action_table`):
     * `getQueueTable` needs the per-route rows that the presented table sums.
     */
    std::optional<ActionTable> raw_action_table;
};

namespace detail {

inline UnsupportedError mam_refusal(const char* kind, const std::string& msg) {
    return UnsupportedError(ErrorKind(kind), msg);
}

/** Python's `f'{x:g}'`. */
inline std::string fmt_g(double x) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", x);
    return buf;
}

inline double tiny() { return std::numeric_limits<double>::min(); }

/** Whether a directed graph (adjacency lists) has exactly one closed class (`unique_closed_class`). */
inline bool unique_closed_class(const std::vector<std::vector<std::size_t>>& adj) {
    int count = 0;
    const std::vector<int> comp = strong_components(adj, count);
    if (count == 1) return true;
    std::vector<bool> opened(static_cast<std::size_t>(count), false);
    for (std::size_t i = 0; i < adj.size(); ++i)
        for (std::size_t j : adj[i])
            if (comp[i] != comp[j]) opened[static_cast<std::size_t>(comp[i])] = true;
    std::size_t closed = 0;
    for (bool o : opened)
        if (!o) ++closed;
    return closed == 1;
}

/** Number of strongly connected components over the positive off-diagonal entries. */
inline int strong_count_positive(const Matrix<double>& q) {
    std::vector<std::vector<std::size_t>> adj(q.rows());
    for (std::size_t i = 0; i < q.rows(); ++i)
        for (std::size_t j = 0; j < q.cols(); ++j)
            if (i != j && q(i, j) > 0) adj[i].push_back(j);
    int count = 0;
    strong_components(adj, count);
    return count;
}

inline double norm_inf(const Matrix<double>& a);

/**
 * Spectral radius of a nonnegative square matrix (Gelfand's formula,
 * rho = lim ||A^k||^(1/k), by repeated squaring with the scale kept in log
 * form). For a nonnegative matrix the infinity norm of A^(2^s) is the largest
 * row sum, which is never cancelled, so 60 squarings give the radius to
 * double precision for any matrix that is not defective at its dominant
 * eigenvalue, and to a relative error of order k/2^s otherwise.
 */
inline double spectral_radius_nonneg(const Matrix<double>& A) {
    const std::size_t n = A.rows();
    if (n == 0) return 0.0;
    // B = A^(2^s) / exp(L): normalise, record the removed log scale, square.
    Matrix<double> B = A;
    double L = 0.0;
    double power = 1.0;  // 2^s
    double estimate = -1.0;
    for (int s = 0; s < 64; ++s) {
        const double norm = norm_inf(B);
        if (norm == 0.0) return 0.0;
        const double next = std::exp((std::log(norm) + L) / power);
        if (s > 8 && std::fabs(next - estimate) <= 1e-15 * std::max(1.0, next)) return next;
        estimate = next;
        for (std::size_t k = 0; k < B.size(); ++k) B[k] /= norm;
        L = 2.0 * (L + std::log(norm));
        B = matmul(B, B);
        power *= 2.0;
    }
    return estimate;
}

/** Eigenvalues of a symmetric matrix by the cyclic Jacobi method (numpy `eigvalsh`). */
inline std::vector<double> eigvalsh(Matrix<double> a) {
    const std::size_t n = a.rows();
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0, total = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                total += a(i, j) * a(i, j);
                if (i != j) off += a(i, j) * a(i, j);
            }
        if (off <= 1e-30 * std::max(total, std::numeric_limits<double>::min())) break;
        for (std::size_t p = 0; p + 1 < n; ++p)
            for (std::size_t q = p + 1; q < n; ++q) {
                if (a(p, q) == 0.0) continue;
                const double theta = (a(q, q) - a(p, p)) / (2.0 * a(p, q));
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (std::size_t k = 0; k < n; ++k) {
                    const double akp = a(k, p), akq = a(k, q);
                    a(k, p) = c * akp - s * akq;
                    a(k, q) = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double apk = a(p, k), aqk = a(q, k);
                    a(p, k) = c * apk - s * aqk;
                    a(q, k) = s * apk + c * aqk;
                }
            }
    }
    std::vector<double> ev(n);
    for (std::size_t i = 0; i < n; ++i) ev[i] = a(i, i);
    std::sort(ev.begin(), ev.end());
    return ev;
}

/** X = B A^{-1}, i.e. `np.linalg.solve(A.T, B.T).T`. Throws NumericError on a singular A. */
inline Matrix<double> solve_right(const Matrix<double>& A, const Matrix<double>& B) {
    Matrix<double> lu = A.transpose();
    const std::vector<std::size_t> piv = lu_factor(lu);
    Matrix<double> X(B.rows(), B.cols(), 0.0);
    std::vector<double> b(A.rows());
    for (std::size_t i = 0; i < B.rows(); ++i) {
        for (std::size_t j = 0; j < B.cols(); ++j) b[j] = B(i, j);
        lu_solve(lu, piv, b);
        for (std::size_t j = 0; j < B.cols(); ++j) X(i, j) = b[j];
    }
    return X;
}

inline Matrix<double> add(const Matrix<double>& a, const Matrix<double>& b) {
    Matrix<double> c = a;
    for (std::size_t k = 0; k < c.size(); ++k) c[k] += b[k];
    return c;
}

inline Matrix<double> scaled(const Matrix<double>& a, double s) {
    Matrix<double> c = a;
    for (std::size_t k = 0; k < c.size(); ++k) c[k] *= s;
    return c;
}

inline double sum(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x;
    return s;
}

// max_abs and all_finite come from builder.h (detail).

inline double norm_inf(const Matrix<double>& a) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        double r = 0.0;
        for (std::size_t j = 0; j < a.cols(); ++j) r += std::fabs(a(i, j));
        m = std::max(m, r);
    }
    return m;
}

inline std::vector<double> row_sums(const Matrix<double>& a) {
    std::vector<double> r(a.rows(), 0.0);
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) r[i] += a(i, j);
    return r;
}

/**
 * Stationary vector of a uniquely stationary generator with scale-free
 * balance rows (`stationary_generator` of lal_qbd.py): the generator is
 * divided by its largest magnitude, each balance row by its own largest
 * magnitude, and the last row replaced by normalisation, so the solve does
 * not depend on the time scale. Singular or invalid solutions are refused
 * with `LINE:unsupported:Numerical`.
 */
inline std::vector<double> stationary(const Matrix<double>& q) {
    const std::size_t n = q.rows();
    if (n == 1) return std::vector<double>(1, 1.0);
    double scale = 0.0;
    bool finite = true;
    for (std::size_t k = 0; k < q.size(); ++k) {
        finite = finite && std::isfinite(q[k]);
        scale = std::max(scale, std::fabs(q[k]));
    }
    if (!finite || scale == 0)
        throw mam_refusal("Numerical", "QBD phase generator has no unique stationary solution.");
    const Matrix<double> m = scaled(q, 1.0 / scale);
    Matrix<double> eq(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) eq(i, j) = m(j, i);
    for (std::size_t i = 0; i < n; ++i) {
        double r = 0.0;
        for (std::size_t j = 0; j < n; ++j) r = std::max(r, std::fabs(eq(i, j)));
        if (r > 0)
            for (std::size_t j = 0; j < n; ++j) eq(i, j) /= r;
    }
    for (std::size_t j = 0; j < n; ++j) eq(n - 1, j) = 1.0;
    std::vector<double> p(n, 0.0);
    p[n - 1] = 1.0;
    try {
        const std::vector<std::size_t> piv = lu_factor(eq);
        lu_solve(eq, piv, p);
    } catch (const NumericError&) {
        throw mam_refusal("Numerical", "QBD phase balance equations are singular.");
    }
    bool ok = true;
    double low = 0.0;
    for (double x : p) {
        ok = ok && std::isfinite(x);
        low = std::min(low, x);
    }
    double residual = 0.0;
    if (ok)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t i = 0; i < n; ++i) s += p[i] * m(i, j);
            residual += std::fabs(s);
        }
    if (!ok || low < -1e-10 || residual > 1e-8)
        throw mam_refusal("Numerical", "QBD phase balance equations produced invalid probabilities.");
    double total = 0.0;
    for (double& x : p) {
        x = std::max(x, 0.0);
        total += x;
    }
    for (double& x : p) x /= total;
    return p;
}

/** A queue state name `n_k` or `n_ge_k` as (k, tail). */
inline std::pair<long, bool> queue_level(const std::string& state) {
    const bool tail = state.compare(0, 5, "n_ge_") == 0;
    return {std::stol(tail ? state.substr(5) : state.substr(2)), tail};
}

/** Model snapshot with every unbounded queue made bounded, so the event kernel accepts it. */
inline Model bounded_template(const Model& snapshot) {
    Model t = snapshot;
    for (AgentRecord& a : t.agents) a.unbounded_queue = false;
    return t;
}

/** Labels of the event kernel of a snapshot, unbounded queues read as their finite template. */
inline std::vector<std::string> kernel_labels(const Model& snapshot) {
    const Model t = bounded_template(snapshot);
    EventKernel k(t);
    return k.labels;
}

}  // namespace detail

}  // namespace lal
}  // namespace line

#endif

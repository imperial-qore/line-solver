/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_INFINITE_QBD_H
#define LINE_LANG_LAL_MAM_INFINITE_QBD_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): matrix-geometric analysis of one structured
 * unbounded queue (solver_mam/lal_infinite_qbd.py).
 *
 * The final template state of the unbounded queue is a finite sentinel; the
 * level before it is homogeneous because all servers are busy from there on.
 * The rate matrix comes from the existing `mam::qbd_R_logred`. Its spectral
 * radius is computed without an eigensolver (Gelfand's formula on the
 * nonnegative R), where Python calls `numpy.linalg.eigvals`.
 */

#include <cmath>
#include <optional>
#include <string>
#include <vector>

#include "line/api/mam/qbd_r.h"
#include "line/lang/lal/mam_qbd.h"

namespace line {
namespace lal {

/** Infinite QBD solution of a composition (`lal_infinite_qbd.solve_composition`). */
inline MamResult infinite_qbd(const Composition& model, double max_phases = 64, double max_states = 50000,
                              const std::optional<std::string>& level_name = std::nullopt, long max_iter = 100,
                              double tol = 1e-4) {
    const Model snapshot = model.model();
    std::vector<std::size_t> unbounded;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (snapshot.agents[a].unbounded_queue) unbounded.push_back(a);
    if (unbounded.size() != 1 || (level_name && *level_name != snapshot.agents[unbounded[0]].name))
        throw detail::mam_refusal("Model", "Infinite QBD requires exactly one selected unbounded queue.");
    const std::size_t pos = unbounded[0];
    const AgentRecord& queue = snapshot.agents[pos];
    std::vector<std::size_t> phase_agents, dims;
    double md = 1.0;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (a != pos) {
            phase_agents.push_back(a);
            dims.push_back(snapshot.agents[a].states.size());
            md *= static_cast<double>(snapshot.agents[a].states.size());
        }
    // The template is the boundary levels 0..threshold plus the finite
    // sentinel, and the homogeneous blocks are read off its last boundary
    // level, so it needs at least two states (`Records::queue` builds
    // servers + 2 >= 3 for an unbounded queue). Python indexes `down[-1]` of an
    // empty array here; refuse by name instead of reading past the blocks.
    if (queue.states.size() < 2)
        throw detail::mam_refusal("Model",
                                  "Infinite QBD requires an unbounded queue template with at least two levels.");
    const long threshold = static_cast<long>(queue.states.size()) - 2;
    auto positive_int = [](double x) { return x > 0 && (std::isinf(x) || x == std::floor(x)); };
    if (!positive_int(max_phases) || !positive_int(max_states))
        throw InputError("lal_max_phases and lal_max_states must be positive integers");
    if (max_iter <= 0 || !std::isfinite(tol) || tol <= 0) throw InputError("max_iter and tol must be positive");
    if (md > max_phases || (threshold + 2) * md > max_states)
        throw detail::mam_refusal("StateSpace", "Infinite QBD exceeds the phase or boundary-state limit.");
    if (8.0 * (threshold + 2) * md * md * 5 > 256.0 * 1024 * 1024)
        throw detail::mam_refusal("StateSpace", "Infinite QBD block storage exceeds 256 MiB.");
    const std::vector<std::vector<std::size_t>> phases = detail::phase_product(snapshot, phase_agents);
    const std::size_t m = phases.size();
    const Model tmpl = detail::bounded_template(snapshot);
    EventKernel kernel(tmpl);
    const std::vector<std::string>& labels = kernel.labels;
    const std::size_t count = static_cast<std::size_t>(threshold + 1);
    if (8.0 * (5.0 * (count + 1) * m * m + static_cast<double>(labels.size()) * count * m) > 256.0 * 1024 * 1024)
        throw detail::mam_refusal("StateSpace", "Infinite QBD block and reward storage exceeds 256 MiB.");
    std::vector<Matrix<double>> diag(count, Matrix<double>(m, m, 0.0)), up = diag, down = diag;
    std::vector<Matrix<double>> rewards(labels.size(), Matrix<double>(count, m, 0.0));
    std::vector<std::vector<std::size_t>> adj((count + 1) * m);
    std::size_t event_count = 0;
    for (std::size_t n = 0; n <= count; ++n) {
        for (std::size_t i = 0; i < m; ++i) {
            std::vector<std::size_t> state(snapshot.agents.size());
            for (std::size_t k = 0; k < phase_agents.size(); ++k) state[phase_agents[k]] = phases[i][k];
            state[pos] = n;
            for (const Move& mv : kernel.outgoing(state)) {
                if (++event_count > 5000000)
                    throw detail::mam_refusal("StateSpace", "Infinite QBD exceeds the event-branch limit.");
                if (mv.rate <= 0) continue;
                const std::size_t dest = mv.target[pos];
                const long delta = static_cast<long>(dest) - static_cast<long>(n);
                if (std::labs(delta) > 1)
                    throw detail::mam_refusal("Model", "Infinite QBD requires level jumps of at most one.");
                std::vector<std::size_t> tp;
                for (std::size_t a : phase_agents) tp.push_back(mv.target[a]);
                const std::size_t j = detail::flat_index(tp, dims);
                if (dest != n || j != i) adj[n * m + i].push_back(dest * m + j);
                if (n == count) continue;
                rewards[mv.label](n, i) += mv.rate;
                if (delta == 0) {
                    if (i != j) diag[n](i, j) += mv.rate;
                } else if (delta == 1) {
                    up[n](i, j) += mv.rate;
                } else {
                    down[n](i, j) += mv.rate;
                }
            }
        }
        if (n < count) {
            const std::vector<double> rd = detail::row_sums(diag[n]), ru = detail::row_sums(up[n]),
                                      rn = detail::row_sums(down[n]);
            for (std::size_t i = 0; i < m; ++i) diag[n](i, i) = -(rd[i] + ru[i] + rn[i]);
        }
    }
    if (!detail::unique_closed_class(adj))
        throw detail::mam_refusal("Model", "Infinite QBD requires a unique closed boundary/phase class.");
    const Matrix<double> B = down.back(), L = diag.back(), F = up.back();
    const Matrix<double> phase_generator = detail::add(detail::add(B, L), F);
    {
        std::vector<std::vector<std::size_t>> padj(m);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j)
                if (i != j && phase_generator(i, j) > 0) padj[i].push_back(j);
        if (!detail::unique_closed_class(padj))
            throw detail::mam_refusal("Model", "Infinite QBD requires a unique closed homogeneous phase class.");
    }
    const std::vector<double> theta = detail::stationary(phase_generator);
    double drift = 0.0, ldiag = detail::tiny();
    {
        const std::vector<double> fb = detail::row_sums(detail::add(F, detail::scaled(B, -1.0)));
        for (std::size_t i = 0; i < m; ++i) {
            drift += theta[i] * fb[i];
            ldiag = std::max(ldiag, -L(i, i));
        }
    }
    const double rate_scale = std::max({ldiag, detail::norm_inf(F), detail::norm_inf(B)});
    if (drift >= -1e-12 * rate_scale)
        throw detail::mam_refusal("Stability",
                                  "Infinite QBD is unstable or critically loaded (drift " + detail::fmt_g(drift) + ").");
    Matrix<double> R, Z;
    double R_residual = 0.0, rho = 0.0;
    const double scale = std::max({detail::tiny(), detail::norm_inf(F), detail::norm_inf(L), detail::norm_inf(B)});
    std::vector<std::vector<double>> boundary(count, std::vector<double>(m, 0.0));
    auto zsum = [&](const std::vector<double>& v) { return detail::sum(vecmul(v, Z)); };
    try {
        R = mam::qbd_R_logred(B, L, F, static_cast<unsigned>(max_iter), std::min(tol, 1e-12));
        R_residual = detail::norm_inf(detail::add(detail::add(F, matmul(R, L)), matmul(matmul(R, R), B)));
        bool finite = true;
        double rmin = 0.0;
        Matrix<double> Rp = R;
        for (std::size_t k = 0; k < R.size(); ++k) {
            finite = finite && std::isfinite(R[k]);
            rmin = std::min(rmin, R[k]);
            Rp[k] = std::max(R[k], 0.0);
        }
        rho = finite ? detail::spectral_radius_nonneg(Rp) : std::numeric_limits<double>::quiet_NaN();
        if (!finite || rmin < -1e-10 || !(rho < 1) || R_residual > 1e-8 * scale)
            throw detail::mam_refusal("Numerical", "Infinite QBD rate matrix failed stability or residual checks.");
        R = Rp;
        Z = inverse(detail::add(eye<double>(m), detail::scaled(R, -1.0)));
        std::vector<Matrix<double>> schur = diag;
        schur.back() = detail::add(schur.back(), matmul(R, B));
        std::vector<Matrix<double>> ratios(static_cast<std::size_t>(threshold));
        for (long n = threshold - 1; n >= 0; --n) {
            ratios[n] = detail::solve_right(schur[n + 1], detail::scaled(up[n], -1.0));
            schur[n] = detail::add(schur[n], matmul(ratios[n], down[n + 1]));
        }
        boundary[0] = detail::stationary(schur[0]);
        for (long n = 0; n < threshold; ++n) boundary[n + 1] = vecmul(boundary[n], ratios[n]);
        double mass = zsum(boundary.back());
        for (std::size_t n = 0; n + 1 < count; ++n) mass += detail::sum(boundary[n]);
        for (auto& row : boundary)
            for (double& p : row) p /= mass;
    } catch (const NumericError&) {
        throw detail::mam_refusal("Numerical", "Infinite QBD matrix solution is singular.");
    }
    bool valid = true;
    for (const auto& row : boundary)
        for (double p : row)
            if (!std::isfinite(p) || p < -1e-10) valid = false;
    if (!valid) throw detail::mam_refusal("Numerical", "Infinite QBD produced invalid probabilities.");
    for (auto& row : boundary)
        for (double& p : row) p = std::max(p, 0.0);
    {
        double mass = zsum(boundary.back());
        for (std::size_t n = 0; n + 1 < count; ++n) mass += detail::sum(boundary[n]);
        for (auto& row : boundary)
            for (double& p : row) p /= mass;
    }
    double residual = 0.0;
    for (std::size_t n = 0; n < count; ++n) {
        std::vector<double> row = vecmul(boundary[n], diag[n]);
        if (n) {
            const std::vector<double> u = vecmul(boundary[n - 1], up[n - 1]);
            for (std::size_t i = 0; i < m; ++i) row[i] += u[i];
        }
        const std::vector<double> d = n + 1 < count ? vecmul(boundary[n + 1], down[n + 1])
                                                    : vecmul(vecmul(boundary[n], R), B);
        for (std::size_t i = 0; i < m; ++i) row[i] += d[i];
        for (double x : row) residual += std::fabs(x);
    }
    if (residual > 1e-8 * scale)
        throw detail::mam_refusal("Numerical", "Infinite QBD boundary residual is too large.");
    const std::vector<double> lastZ = vecmul(boundary.back(), Z);
    std::vector<double> phase_marginal = lastZ;
    for (std::size_t n = 0; n + 1 < count; ++n)
        for (std::size_t i = 0; i < m; ++i) phase_marginal[i] += boundary[n][i];
    std::vector<double> event_rates(labels.size(), 0.0);
    for (std::size_t l = 0; l < labels.size(); ++l) {
        double x = 0.0;
        for (std::size_t n = 0; n + 1 < count; ++n)
            for (std::size_t i = 0; i < m; ++i) x += boundary[n][i] * rewards[l](n, i);
        for (std::size_t i = 0; i < m; ++i) x += lastZ[i] * rewards[l](count - 1, i);
        event_rates[l] = x;
    }
    std::vector<std::vector<double>> vectors = boundary;
    const double by_states = std::isinf(max_states) ? kMamNoLimit
                                                    : std::floor(max_states / static_cast<double>(m)) - 1.0;
    const double limit = std::min(1000.0, std::max(static_cast<double>(threshold + 1), by_states));
    while (static_cast<double>(vectors.size()) < limit) {
        const std::vector<double> next_row = vecmul(vectors.back(), R);
        if (zsum(next_row) < 1e-10) break;
        vectors.push_back(next_row);
    }
    const double tail = zsum(vecmul(vectors.back(), R));
    MamResult res;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a) {
        const AgentRecord& agent = snapshot.agents[a];
        if (a == pos) {
            for (std::size_t n = 0; n < vectors.size(); ++n)
                res.state_table.rows.push_back(StateRow{agent.name, "n_" + std::to_string(n), detail::sum(vectors[n])});
            res.state_table.rows.push_back(StateRow{agent.name, "n_ge_" + std::to_string(vectors.size()), tail});
        } else {
            const std::size_t p = static_cast<std::size_t>(
                std::find(phase_agents.begin(), phase_agents.end(), a) - phase_agents.begin());
            for (std::size_t s = 0; s < agent.states.size(); ++s) {
                double x = 0.0;
                for (std::size_t i = 0; i < m; ++i)
                    if (phases[i][p] == s) x += phase_marginal[i];
                res.state_table.rows.push_back(StateRow{agent.name, agent.states[s], x});
            }
        }
    }
    for (std::size_t l = 0; l < labels.size(); ++l) res.action_table.rows.push_back(ActionRow{labels[l], event_rates[l]});
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs}) {
        at->method = "infiniteqbd";
        at->exact = !truncated;
        at->truncated = truncated;
        at->extra["level_tail"] = tail;
    }
    res.method = "infiniteqbd";
    res.exact = !truncated;
    res.truncated = truncated;
    res.level_probabilities = vectors;
    for (const auto& ph : phases) res.phase_states.push_back(detail::phase_names_of(snapshot, phase_agents, ph));
    res.level_agent = queue.name;
    res.residual = residual;
    res.rate_matrix = R;
    res.rate_matrix_residual = R_residual;
    res.spectral_radius = rho;
    res.drift = drift;
    res.tail_probability = tail;
    double mean = 0.0;
    for (std::size_t n = 0; n + 1 < count; ++n) mean += static_cast<double>(n) * detail::sum(boundary[n]);
    mean += static_cast<double>(threshold) * zsum(boundary.back());
    mean += zsum(vecmul(vecmul(boundary.back(), R), Z));
    res.mean_level = mean;
    if (8.0 * m * m * (labels.size() + 2.0) <= 32.0 * 1024 * 1024) res.traffic = offered_traffic(snapshot, queue.name);
    return res;
}

}  // namespace lal
}  // namespace line

#endif

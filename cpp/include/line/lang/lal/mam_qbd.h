/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_QBD_H
#define LINE_LANG_LAL_MAM_QBD_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): exact finite, level-dependent QBD analysis of a
 * composition (solver_mam/lal_qbd.py).
 *
 * The level agent has states n_0,...,n_K. All other agents form the phase.
 * Events are taken directly from the LAL kernel, including observable
 * self-events.
 */

#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lal/mam_common.h"
#include "line/lang/lal/mam_traffic.h"

namespace line {
namespace lal {

/** Limit value Python spells `10**100`: no limit. */
static const double kMamNoLimit = std::numeric_limits<double>::infinity();

/** The level agent of a finite QBD, or nullopt and the refusal reason (`structure`). */
inline std::pair<std::optional<std::string>, std::string> qbd_structure(
    const Model& snapshot, double max_phases, double max_states,
    const std::optional<std::string>& level_name = std::nullopt) {
    std::vector<const AgentRecord*> candidates;
    for (const AgentRecord& a : snapshot.agents) {
        if (a.states.size() < 2) continue;
        bool match;
        if (level_name) {
            match = a.name == *level_name;
        } else {
            match = true;
            for (std::size_t i = 0; i < a.states.size(); ++i)
                if (a.states[i] != "n_" + std::to_string(i)) match = false;
        }
        if (match) candidates.push_back(&a);
    }
    if (candidates.size() != 1)
        return {std::nullopt,
                "Finite QBD requires one level agent with states n_0,...,n_K (K >= 1); "
                "set lal_level_agent when several agents qualify."};
    auto positive_int = [](double x) { return x > 0 && (std::isinf(x) || x == std::floor(x)); };
    if (!positive_int(max_phases) || !positive_int(max_states))
        return {std::nullopt, "lal_max_phases and lal_max_states must be positive integers."};
    const AgentRecord& level = *candidates[0];
    double phases = 1.0;
    for (const AgentRecord& a : snapshot.agents)
        if (a.name != level.name) phases *= static_cast<double>(a.states.size());
    const double states = phases * static_cast<double>(level.states.size());
    if (phases > max_phases || states > max_states) {
        auto num = [](double x) {
            return std::isinf(x) ? std::string("1" + std::string(100, '0')) : std::to_string(static_cast<long long>(x));
        };
        return {std::nullopt, "Finite QBD needs " + num(phases) + " phases and " + num(states) +
                                  " states; limits are " + num(max_phases) + " and " + num(max_states) + "."};
    }
    return {level.name, ""};
}

namespace detail {

/** Cartesian product of the phase agents' local state indices, last agent fastest. */
inline std::vector<std::vector<std::size_t>> phase_product(const Model& snapshot,
                                                           const std::vector<std::size_t>& phase_agents) {
    std::vector<std::vector<std::size_t>> out{{}};
    for (std::size_t a : phase_agents) {
        std::vector<std::vector<std::size_t>> next;
        for (const auto& prefix : out)
            for (std::size_t s = 0; s < snapshot.agents[a].states.size(); ++s) {
                std::vector<std::size_t> p = prefix;
                p.push_back(s);
                next.push_back(p);
            }
        out.swap(next);
    }
    return out;
}

inline std::size_t flat_index(const std::vector<std::size_t>& idx, const std::vector<std::size_t>& dims) {
    std::size_t k = 0;
    for (std::size_t i = 0; i < idx.size(); ++i) k = k * dims[i] + idx[i];
    return k;
}

inline std::vector<std::string> phase_names_of(const Model& snapshot, const std::vector<std::size_t>& agents,
                                               const std::vector<std::size_t>& phase) {
    std::vector<std::string> out;
    for (std::size_t k = 0; k < agents.size(); ++k) out.push_back(snapshot.agents[agents[k]].states[phase[k]]);
    return out;
}

}  // namespace detail

/** Finite QBD solution of a composition (`lal_qbd.solve_composition`). */
inline MamResult finite_qbd(const Composition& model, double max_phases = 64, double max_states = 50000,
                            const std::optional<std::string>& level_name = std::nullopt) {
    const Model snapshot = model.model();
    const auto st = qbd_structure(snapshot, max_phases, max_states, level_name);
    if (!st.first) throw detail::mam_refusal("Model", st.second);
    const std::size_t level_pos = snapshot.index_of(*st.first);
    const AgentRecord& level_agent = snapshot.agents[level_pos];
    std::vector<std::size_t> phase_agents, dims;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (a != level_pos) {
            phase_agents.push_back(a);
            dims.push_back(snapshot.agents[a].states.size());
        }
    const std::vector<std::vector<std::size_t>> phases = detail::phase_product(snapshot, phase_agents);
    const std::size_t m = phases.size(), levels = level_agent.states.size();
    EventKernel kernel(snapshot);
    const std::vector<std::string>& labels = kernel.labels;
    const double estimated = 8.0 * (5.0 * levels * m * m + static_cast<double>(labels.size()) * levels * m);
    if (estimated > 256.0 * 1024 * 1024)
        throw detail::mam_refusal("StateSpace", "Finite QBD block storage exceeds 256 MiB.");
    std::vector<Matrix<double>> diag(levels, Matrix<double>(m, m, 0.0)), up = diag, down = diag;
    std::vector<Matrix<double>> rewards(labels.size(), Matrix<double>(levels, m, 0.0));
    std::size_t event_count = 0;
    for (std::size_t n = 0; n < levels; ++n) {
        for (std::size_t i = 0; i < m; ++i) {
            std::vector<std::size_t> state(snapshot.agents.size());
            for (std::size_t k = 0; k < phase_agents.size(); ++k) state[phase_agents[k]] = phases[i][k];
            state[level_pos] = n;
            for (const Move& mv : kernel.outgoing(state)) {
                if (++event_count > 5000000)
                    throw detail::mam_refusal("StateSpace", "Finite QBD exceeds the event-branch limit.");
                if (mv.rate <= 0) continue;
                const long delta = static_cast<long>(mv.target[level_pos]) - static_cast<long>(n);
                if (std::labs(delta) > 1)
                    throw detail::mam_refusal("Model",
                                              "Finite QBD requires every event to change the level by at most one.");
                std::vector<std::size_t> tp;
                for (std::size_t a : phase_agents) tp.push_back(mv.target[a]);
                const std::size_t j = detail::flat_index(tp, dims);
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
        const std::vector<double> rd = detail::row_sums(diag[n]), ru = detail::row_sums(up[n]),
                                  rn = detail::row_sums(down[n]);
        for (std::size_t i = 0; i < m; ++i) diag[n](i, i) = -(rd[i] + ru[i] + rn[i]);
    }
    std::vector<std::vector<std::size_t>> adj(levels * m);
    for (std::size_t n = 0; n < levels; ++n) {
        const std::pair<const Matrix<double>*, long> blocks[3] = {
            {&diag[n], static_cast<long>(n)}, {&up[n], static_cast<long>(n) + 1}, {&down[n], static_cast<long>(n) - 1}};
        for (const auto& b : blocks) {
            if (b.second < 0 || b.second >= static_cast<long>(levels)) continue;
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < m; ++j)
                    if ((*b.first)(i, j) > 0) adj[n * m + i].push_back(static_cast<std::size_t>(b.second) * m + j);
        }
    }
    if (!detail::unique_closed_class(adj))
        throw detail::mam_refusal("Model",
                                  "Finite QBD requires a unique closed class; use SolverCTMC for reducible models "
                                  "with multiple closed classes.");
    std::vector<Matrix<double>> schur = diag;
    std::vector<Matrix<double>> ratios(levels > 0 ? levels - 1 : 0);
    std::vector<std::vector<double>> prob(levels, std::vector<double>(m, 0.0));
    try {
        for (long n = static_cast<long>(levels) - 2; n >= 0; --n) {
            ratios[n] = detail::solve_right(schur[n + 1], detail::scaled(up[n], -1.0));
            schur[n] = detail::add(schur[n], matmul(ratios[n], down[n + 1]));
        }
        prob[0] = detail::stationary(schur[0]);
        for (std::size_t n = 0; n + 1 < levels; ++n) prob[n + 1] = vecmul(prob[n], ratios[n]);
    } catch (const NumericError&) {
        throw detail::mam_refusal("Numerical", "Finite QBD block elimination failed due to a singular block.");
    }
    double total = 0.0, minimum = std::numeric_limits<double>::infinity();
    bool finite = true;
    for (const auto& row : prob)
        for (double p : row) {
            finite = finite && std::isfinite(p);
            total += p;
            minimum = std::min(minimum, p);
        }
    if (!finite || minimum < -1e-10 || total <= 0)
        throw detail::mam_refusal("Numerical", "Finite QBD produced invalid stationary probabilities.");
    total = 0.0;
    for (auto& row : prob)
        for (double& p : row) {
            p = std::max(p, 0.0);
            total += p;
        }
    for (auto& row : prob)
        for (double& p : row) p /= total;
    double residual = 0.0, scale = detail::tiny();
    for (std::size_t n = 0; n < levels; ++n) {
        std::vector<double> r = vecmul(prob[n], diag[n]);
        if (n) {
            const std::vector<double> u = vecmul(prob[n - 1], up[n - 1]);
            for (std::size_t i = 0; i < m; ++i) r[i] += u[i];
        }
        if (n + 1 < levels) {
            const std::vector<double> d = vecmul(prob[n + 1], down[n + 1]);
            for (std::size_t i = 0; i < m; ++i) r[i] += d[i];
        }
        for (double x : r) residual += std::fabs(x);
        for (std::size_t i = 0; i < m; ++i) scale = std::max(scale, -diag[n](i, i));
    }
    if (residual > 1e-8 * scale)
        throw detail::mam_refusal("Numerical", "Finite QBD residual " + detail::fmt_g(residual) + " is too large.");
    MamResult res;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a) {
        const AgentRecord& agent = snapshot.agents[a];
        for (std::size_t s = 0; s < agent.states.size(); ++s) {
            double p = 0.0;
            if (a == level_pos) {
                p = detail::sum(prob[s]);
            } else {
                const std::size_t pos = static_cast<std::size_t>(
                    std::find(phase_agents.begin(), phase_agents.end(), a) - phase_agents.begin());
                for (std::size_t n = 0; n < levels; ++n)
                    for (std::size_t i = 0; i < m; ++i)
                        if (phases[i][pos] == s) p += prob[n][i];
            }
            res.state_table.rows.push_back(StateRow{agent.name, agent.states[s], p});
        }
    }
    for (std::size_t l = 0; l < labels.size(); ++l) {
        double x = 0.0;
        for (std::size_t n = 0; n < levels; ++n)
            for (std::size_t i = 0; i < m; ++i) x += prob[n][i] * rewards[l](n, i);
        res.action_table.rows.push_back(ActionRow{labels[l], x});
    }
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs}) {
        at->method = "finiteqbd";
        at->exact = !truncated;
        at->truncated = truncated;
    }
    if (8.0 * m * m * (labels.size() + 2.0) <= 32.0 * 1024 * 1024)
        res.traffic = offered_traffic(snapshot, level_agent.name);
    res.method = "finiteqbd";
    res.exact = !truncated;
    res.truncated = truncated;
    res.level_probabilities = prob;
    for (const auto& ph : phases) res.phase_states.push_back(detail::phase_names_of(snapshot, phase_agents, ph));
    res.level_agent = level_agent.name;
    res.residual = residual;
    return res;
}

}  // namespace lal
}  // namespace line

#endif

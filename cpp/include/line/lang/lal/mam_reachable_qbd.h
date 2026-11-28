/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_REACHABLE_QBD_H
#define LINE_LANG_LAL_MAM_REACHABLE_QBD_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): QBD analysis restricted to the states reachable
 * from the initial support (solver_mam/lal_reachable_qbd.py).
 *
 * Each closed class is solved by block elimination over its contiguous
 * levels and weighted by the probability of absorption into it.
 *
 * Divergences from Python, both forced by the absence of a sparse solver in
 * the C++ tree: the absorption probabilities come from a dense LU of the
 * transient generator, so the transient block itself is held to the same
 * 256 MiB budget Python applies to the weight matrix; and the closed classes
 * are taken in ascending order of their smallest reachable-state index, where
 * scipy numbers them in its own component order (`closed_class_weights` is
 * reported in that class order).
 */

#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include "line/lang/lal/mam_qbd.h"

namespace line {
namespace lal {

/** Reachable QBD solution of a composition (`lal_reachable_qbd.solve_composition`). */
inline MamResult reachable_qbd(const Composition& model, double max_phases = 64, double max_states = 50000,
                               const std::optional<std::string>& level_name = std::nullopt) {
    const Model snapshot = model.model();
    const auto st = qbd_structure(snapshot, kMamNoLimit, kMamNoLimit, level_name);
    if (!st.first) throw detail::mam_refusal("Model", st.second);
    auto positive_int = [](double x) { return x > 0 && (std::isinf(x) || x == std::floor(x)); };
    if (!positive_int(max_phases) || !positive_int(max_states))
        throw InputError("lal_max_phases and lal_max_states must be positive integers");
    const std::size_t position = snapshot.index_of(*st.first);
    const AgentRecord& level = snapshot.agents[position];
    EventKernel kernel(snapshot);
    const std::vector<std::string>& labels = kernel.labels;
    const std::size_t na = snapshot.agents.size();
    std::vector<std::vector<std::pair<std::size_t, double>>> choices;
    double support = 1.0;
    for (const AgentRecord& agent : snapshot.agents) {
        std::vector<std::pair<std::size_t, double>> c;
        if (!agent.initial_distribution) {
            c.push_back({agent.state_index(agent.initial), 1.0});
        } else {
            for (std::size_t s = 0; s < agent.states.size(); ++s)
                if ((*agent.initial_distribution)[s] > 0) c.push_back({s, (*agent.initial_distribution)[s]});
        }
        support *= static_cast<double>(c.size());
        choices.push_back(c);
    }
    if (support > max_states)
        throw detail::mam_refusal("StateSpace", "Initial support exceeds the reachable QBD state limit.");
    std::vector<std::vector<std::size_t>> states{{}};
    std::vector<double> initial_probabilities{1.0};
    for (const auto& c : choices) {
        std::vector<std::vector<std::size_t>> ns;
        std::vector<double> np_;
        for (std::size_t k = 0; k < states.size(); ++k)
            for (const auto& item : c) {
                std::vector<std::size_t> s = states[k];
                s.push_back(item.first);
                ns.push_back(s);
                np_.push_back(initial_probabilities[k] * item.second);
            }
        states.swap(ns);
        initial_probabilities.swap(np_);
    }
    std::map<std::vector<std::size_t>, std::size_t> lookup;
    for (std::size_t i = 0; i < states.size(); ++i) lookup[states[i]] = i;
    struct Edge {
        std::size_t i, j;
        double rate;
    };
    std::vector<Edge> edges;
    std::vector<std::vector<std::tuple<std::size_t, std::size_t, double>>> event_rows;
    std::size_t event_count = 0;
    for (std::size_t i = 0; i < states.size(); ++i) {
        std::vector<std::tuple<std::size_t, std::size_t, double>> row;
        const std::vector<std::size_t> state = states[i];
        for (const Move& mv : kernel.outgoing(state)) {
            if (++event_count > 5000000)
                throw detail::mam_refusal("StateSpace", "Reachable QBD exceeds the event-branch limit.");
            if (mv.rate <= 0) continue;
            if (std::labs(static_cast<long>(mv.target[position]) - static_cast<long>(state[position])) > 1)
                throw detail::mam_refusal("Model", "Reachable QBD requires level jumps of at most one.");
            auto it = lookup.find(mv.target);
            std::size_t j;
            if (it == lookup.end()) {
                if (static_cast<double>(states.size()) >= max_states)
                    throw detail::mam_refusal("StateSpace", "Reachable QBD exceeds the state limit.");
                j = states.size();
                lookup[mv.target] = j;
                states.push_back(mv.target);
            } else {
                j = it->second;
            }
            row.emplace_back(j, mv.label, mv.rate);
            if (i != j) edges.push_back(Edge{i, j, mv.rate});
        }
        event_rows.push_back(row);
    }
    const std::size_t ns = states.size();
    auto phase_of = [&](const std::vector<std::size_t>& s) {
        std::vector<std::size_t> p;
        for (std::size_t a = 0; a < na; ++a)
            if (a != position) p.push_back(s[a]);
        return p;
    };
    std::vector<std::vector<std::size_t>> phase_states;
    std::map<std::vector<std::size_t>, std::size_t> phase_index;
    for (const auto& s : states) {
        const std::vector<std::size_t> p = phase_of(s);
        if (!phase_index.count(p)) {
            phase_index[p] = phase_states.size();
            phase_states.push_back(p);
        }
    }
    if (static_cast<double>(phase_states.size()) > max_phases)
        throw detail::mam_refusal("StateSpace", "Reachable QBD exceeds the phase limit.");
    std::vector<std::vector<std::size_t>> adj(ns);
    for (const Edge& e : edges) adj[e.i].push_back(e.j);
    int count = 0;
    std::vector<int> component = detail::strong_components(adj, count);
    // Renumber components by their smallest member so the class order is reproducible.
    {
        std::vector<int> first(static_cast<std::size_t>(count), -1), order;
        for (std::size_t i = 0; i < ns; ++i)
            if (first[component[i]] < 0) {
                first[component[i]] = static_cast<int>(order.size());
                order.push_back(component[i]);
            }
        for (int& c : component) c = first[c];
    }
    std::vector<bool> open_class(static_cast<std::size_t>(count), false);
    for (const Edge& e : edges)
        if (component[e.i] != component[e.j]) open_class[component[e.i]] = true;
    std::vector<int> closed;
    for (int c = 0; c < count; ++c)
        if (!open_class[c]) closed.push_back(c);
    std::vector<bool> recurrent(ns, false);
    for (std::size_t i = 0; i < ns; ++i) recurrent[i] = !open_class[component[i]];
    std::vector<std::size_t> transient;
    for (std::size_t i = 0; i < ns; ++i)
        if (!recurrent[i]) transient.push_back(i);
    std::vector<double> initial_vector(ns, 0.0);
    for (std::size_t i = 0; i < initial_probabilities.size(); ++i) initial_vector[i] = initial_probabilities[i];
    std::vector<double> weights(closed.size(), 0.0);
    for (std::size_t k = 0; k < closed.size(); ++k)
        for (std::size_t i = 0; i < ns; ++i)
            if (component[i] == closed[k]) weights[k] += initial_vector[i];
    if (!transient.empty()) {
        const double nt = static_cast<double>(transient.size());
        if (nt * closed.size() * 8 > 256.0 * 1024 * 1024 || nt * nt * 8 > 256.0 * 1024 * 1024)
            throw detail::mam_refusal("StateSpace", "QBD absorption weights exceed the 256 MiB limit.");
        std::vector<long> tpos(ns, -1);
        for (std::size_t t = 0; t < transient.size(); ++t) tpos[transient[t]] = static_cast<long>(t);
        std::vector<double> exits(ns, 0.0);
        for (const Edge& e : edges) exits[e.i] += e.rate;
        Matrix<double> neg_q(transient.size(), transient.size(), 0.0);  // -trans_q
        for (std::size_t t = 0; t < transient.size(); ++t) neg_q(t, t) = exits[transient[t]];
        for (const Edge& e : edges)
            if (tpos[e.i] >= 0 && tpos[e.j] >= 0) neg_q(tpos[e.i], tpos[e.j]) -= e.rate;
        std::vector<std::size_t> piv;
        Matrix<double> lu = neg_q;
        try {
            piv = lu_factor(lu);
        } catch (const NumericError&) {
            throw detail::mam_refusal("Numerical", "QBD absorption probabilities are numerically invalid.");
        }
        for (std::size_t k = 0; k < closed.size(); ++k) {
            std::vector<double> rates(transient.size(), 0.0);
            for (const Edge& e : edges)
                if (tpos[e.i] >= 0 && component[e.j] == closed[k]) rates[tpos[e.i]] += e.rate;
            lu_solve(lu, piv, rates);
            for (double p : rates)
                if (!std::isfinite(p) || p < -1e-9 || p > 1 + 1e-9)
                    throw detail::mam_refusal("Numerical", "QBD absorption probabilities are numerically invalid.");
            for (std::size_t t = 0; t < transient.size(); ++t) weights[k] += initial_vector[transient[t]] * rates[t];
        }
    }
    {
        bool ok = !weights.empty();
        double total = 0.0;
        for (double w : weights) {
            ok = ok && std::isfinite(w) && w >= -1e-10;
            total += w;
        }
        if (!ok || std::fabs(total - 1.0) > 1e-8)
            throw detail::mam_refusal("Numerical", "QBD closed-class weights are numerically invalid.");
        total = 0.0;
        for (double& w : weights) {
            w = std::max(w, 0.0);
            total += w;
        }
        for (double& w : weights) w /= total;
    }
    const std::size_t nl = level.states.size();
    std::vector<double> joint(ns, 0.0);
    double residual = 0.0;
    for (std::size_t k = 0; k < closed.size(); ++k) {
        const int c = closed[k];
        const double weight = weights[k];
        std::vector<std::vector<std::size_t>> groups(nl);
        for (std::size_t i = 0; i < ns; ++i)
            if (component[i] == c) groups[states[i][position]].push_back(i);
        long low = -1, high = -1;
        for (std::size_t n = 0; n < nl; ++n)
            if (!groups[n].empty()) {
                if (low < 0) low = static_cast<long>(n);
                high = static_cast<long>(n);
            }
        for (long n = low; n <= high; ++n)
            if (groups[n].empty()) throw detail::mam_refusal("Model", "A closed QBD class has noncontiguous levels.");
        std::vector<std::size_t> local(ns, 0);
        for (const auto& g : groups)
            for (std::size_t j = 0; j < g.size(); ++j) local[g[j]] = j;
        double estimate = static_cast<double>(labels.size()) * ns;
        for (const auto& g : groups) estimate += 4.0 * g.size() * g.size();
        if (8.0 * estimate > 256.0 * 1024 * 1024)
            throw detail::mam_refusal("StateSpace", "Reachable QBD blocks exceed 256 MiB.");
        std::vector<Matrix<double>> diag(nl), up(nl), down(nl);
        for (std::size_t n = 0; n < nl; ++n) {
            diag[n] = Matrix<double>(groups[n].size(), groups[n].size(), 0.0);
            if (n + 1 < nl) up[n] = Matrix<double>(groups[n].size(), groups[n + 1].size(), 0.0);
            if (n) down[n] = Matrix<double>(groups[n].size(), groups[n - 1].size(), 0.0);
        }
        for (std::size_t i = 0; i < ns; ++i) {
            if (component[i] != c) continue;
            const std::size_t n = states[i][position], x = local[i];
            for (const auto& ev : event_rows[i]) {
                const std::size_t j = std::get<0>(ev);
                const double rate = std::get<2>(ev);
                if (i == j) continue;
                if (component[j] != c) throw detail::mam_refusal("Numerical", "Invalid closed QBD class.");
                const std::size_t tl = states[j][position], y = local[j];
                if (tl == n) diag[n](x, y) += rate;
                else if (tl == n + 1) up[n](x, y) += rate;
                else down[n](x, y) += rate;
            }
        }
        for (long n = low; n <= high; ++n) {
            std::vector<double> ex = detail::row_sums(diag[n]);
            if (n < high) {
                const std::vector<double> u = detail::row_sums(up[n]);
                for (std::size_t i = 0; i < ex.size(); ++i) ex[i] += u[i];
            }
            if (n > low) {
                const std::vector<double> d = detail::row_sums(down[n]);
                for (std::size_t i = 0; i < ex.size(); ++i) ex[i] += d[i];
            }
            for (std::size_t i = 0; i < ex.size(); ++i) diag[n](i, i) = -ex[i];
        }
        std::vector<Matrix<double>> schur = diag, ratios(nl);
        std::vector<std::vector<double>> prob(nl);
        for (std::size_t n = 0; n < nl; ++n) prob[n].assign(groups[n].size(), 0.0);
        try {
            for (long n = high - 1; n >= low; --n) {
                ratios[n] = detail::solve_right(schur[n + 1], detail::scaled(up[n], -1.0));
                schur[n] = detail::add(schur[n], matmul(ratios[n], down[n + 1]));
            }
            prob[low] = detail::stationary(schur[low]);
            for (long n = low; n < high; ++n) prob[n + 1] = vecmul(prob[n], ratios[n]);
        } catch (const NumericError&) {
            throw detail::mam_refusal("Numerical", "Reachable QBD block elimination is singular.");
        }
        double total = 0.0;
        bool negative = false;
        for (const auto& p : prob)
            for (double x : p) {
                total += x;
                if (x < -1e-10) negative = true;
            }
        if (!std::isfinite(total) || total <= 0 || negative)
            throw detail::mam_refusal("Numerical", "Reachable QBD produced invalid probabilities.");
        total = 0.0;
        for (auto& p : prob)
            for (double& x : p) {
                x = std::max(x, 0.0);
                total += x;
            }
        for (auto& p : prob)
            for (double& x : p) x /= total;
        double class_residual = 0.0, scale = detail::tiny();
        for (long n = low; n <= high; ++n) {
            std::vector<double> row = vecmul(prob[n], diag[n]);
            if (n > low) {
                const std::vector<double> u = vecmul(prob[n - 1], up[n - 1]);
                for (std::size_t i = 0; i < row.size(); ++i) row[i] += u[i];
            }
            if (n < high) {
                const std::vector<double> d = vecmul(prob[n + 1], down[n + 1]);
                for (std::size_t i = 0; i < row.size(); ++i) row[i] += d[i];
            }
            for (double x : row) class_residual += std::fabs(x);
            double mx = -std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < diag[n].rows(); ++i) mx = std::max(mx, -diag[n](i, i));
            scale = std::max(scale, mx);
        }
        if (class_residual > 1e-8 * scale)
            throw detail::mam_refusal("Numerical", "Reachable QBD residual is too large.");
        residual += weight * class_residual;
        for (std::size_t n = 0; n < nl; ++n)
            for (std::size_t j = 0; j < groups[n].size(); ++j) joint[groups[n][j]] = weight * prob[n][j];
    }
    MamResult res;
    res.level_probabilities.assign(nl, std::vector<double>(phase_states.size(), 0.0));
    for (std::size_t i = 0; i < ns; ++i) res.level_probabilities[states[i][position]][phase_index[phase_of(states[i])]] = joint[i];
    std::vector<std::vector<double>> rewards(labels.size(), std::vector<double>(ns, 0.0));
    for (std::size_t i = 0; i < ns; ++i)
        for (const auto& ev : event_rows[i]) rewards[std::get<1>(ev)][i] += std::get<2>(ev);
    for (std::size_t a = 0; a < na; ++a) {
        const AgentRecord& agent = snapshot.agents[a];
        for (std::size_t s = 0; s < agent.states.size(); ++s) {
            double x = 0.0;
            for (std::size_t i = 0; i < ns; ++i)
                if (states[i][a] == s) x += joint[i];
            res.state_table.rows.push_back(StateRow{agent.name, agent.states[s], x});
        }
    }
    for (std::size_t l = 0; l < labels.size(); ++l) {
        double x = 0.0;
        for (std::size_t i = 0; i < ns; ++i) x += joint[i] * rewards[l][i];
        res.action_table.rows.push_back(ActionRow{labels[l], x});
    }
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs}) {
        at->method = "reachableqbd";
        at->exact = !truncated;
        at->truncated = truncated;
    }
    std::vector<std::size_t> phase_agents;
    for (std::size_t a = 0; a < na; ++a)
        if (a != position) phase_agents.push_back(a);
    for (const auto& p : phase_states) res.phase_states.push_back(detail::phase_names_of(snapshot, phase_agents, p));
    res.method = "reachableqbd";
    res.exact = !truncated;
    res.truncated = truncated;
    res.level_agent = level.name;
    res.residual = residual;
    res.reachable_states = ns;
    res.closed_class_weights = weights;
    double cartesian = 1.0;
    for (std::size_t a : phase_agents) cartesian *= static_cast<double>(snapshot.agents[a].states.size());
    if (8.0 * cartesian * cartesian * (labels.size() + 2.0) <= 32.0 * 1024 * 1024)
        res.traffic = offered_traffic(snapshot, level.name);
    return res;
}

}  // namespace lal
}  // namespace line

#endif

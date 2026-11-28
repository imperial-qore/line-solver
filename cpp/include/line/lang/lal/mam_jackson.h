/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_JACKSON_H
#define LINE_LANG_LAL_MAM_JACKSON_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): lossless lowering of open exponential LAL
 * networks to scalar M/M/c factors (solver_mam/lal_jackson.py).
 *
 * The routing spectral radius is taken by Gelfand's formula on the
 * nonnegative routing matrix (`detail::spectral_radius_nonneg`), where Python
 * takes the largest eigenvalue modulus; the two agree for a nonnegative matrix.
 */

#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "line/lang/lal/mam_common.h"

namespace line {
namespace lal {

/** The recognised Jackson structure (`lal_jackson.recognize`). */
struct JacksonMatch {
    std::vector<std::size_t> queues;   ///< agent indices of the unbounded queues
    std::vector<std::size_t> sources;  ///< agent indices of the one-phase Poisson sources
    std::map<Endpoint, std::string> sync;  ///< active endpoint -> target queue
};

/** Conservatively recognise independent Poisson inputs and open M/M/c routing. */
inline std::pair<std::optional<JacksonMatch>, std::string> recognize_jackson(const Model& snapshot) {
    if (!snapshot.min_syncs.empty())
        return {std::nullopt, "Jackson lowering does not support minimum synchronizations."};
    JacksonMatch m;
    std::set<std::string> names;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (snapshot.agents[a].queue_info) {
            m.queues.push_back(a);
            names.insert(snapshot.agents[a].name);
        }
    bool bad = m.queues.empty();
    for (std::size_t q : m.queues) {
        const QueueInfo& info = *snapshot.agents[q].queue_info;
        if (info.capacity || !info.service_inputs.empty()) bad = true;
    }
    if (bad) return {std::nullopt, "Jackson lowering requires unbounded exponential queue declarations."};
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (!names.count(snapshot.agents[a].name)) m.sources.push_back(a);
    for (std::size_t a : m.sources) {
        const AgentRecord& agent = snapshot.agents[a];
        bool ok = agent.states.size() == 1;
        for (const Transition& t : agent.transitions)
            if (t.role != Role::Active || t.source != t.target) ok = false;
        if (!ok) return {std::nullopt, "Jackson lowering requires independent one-phase Poisson source agents."};
    }
    auto contains = [](const std::vector<std::string>& v, const std::string& x) {
        return std::find(v.begin(), v.end(), x) != v.end();
    };
    auto has_route = [](const QueueInfo& info, const std::string& action) {
        for (const auto& r : info.routes)
            if (r.first == action) return true;
        return false;
    };
    for (const Sync& s : snapshot.syncs) {
        if (s.passive.size() != 1 || !names.count(s.passive[0].first))
            return {std::nullopt, "Jackson routing requires one unbounded queue input per synchronized event."};
        const std::string& target = s.passive[0].first;
        const std::string& action = s.passive[0].second;
        if (!contains(snapshot.agent(target).queue_info->arrivals, action))
            return {std::nullopt, "Jackson routing can only target declared queue arrivals."};
        if (names.count(s.active.first) && !has_route(*snapshot.agent(s.active.first).queue_info, s.active.second))
            return {std::nullopt, "Jackson routing can only synchronize declared queue departures."};
        m.sync[s.active] = target;
    }
    return {m, ""};
}

namespace detail {

/** Labels `agent.action` of every active transition, unique, in declaration order. */
inline std::vector<std::string> active_labels(const Model& snapshot) {
    std::vector<std::string> out;
    std::set<std::string> seen;
    for (const AgentRecord& agent : snapshot.agents)
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Active) {
                const std::string label = agent.name + "." + t.action;
                if (seen.insert(label).second) out.push_back(label);
            }
    return out;
}

/** `action_rates[label]` with Python's KeyError as an internal error. */
inline double rate_of(const std::map<std::string, double>& rates, const std::string& label) {
    auto it = rates.find(label);
    if (it == rates.end()) throw InternalError("LAL MAM lowering produced no throughput for " + label);
    return it->second;
}

inline nlohmann::json matrix_json(const Matrix<double>& m) {
    nlohmann::json out = nlohmann::json::array();
    for (std::size_t i = 0; i < m.rows(); ++i) {
        nlohmann::json row = nlohmann::json::array();
        for (std::size_t j = 0; j < m.cols(); ++j) row.push_back(m(i, j));
        out.push_back(row);
    }
    return out;
}

/** Solve `A x = b` by dense LU; NumericError on a singular `A`. */
inline std::vector<double> lu_solve_vec(Matrix<double> A, std::vector<double> b) {
    std::vector<std::size_t> piv = lu_factor(A);
    lu_solve(A, piv, b);
    return b;
}

}  // namespace detail

/** Product-form solution of a recognised Jackson network (`lal_jackson.solve_composition`). */
inline MamResult jackson(const Composition& model, double max_states = 50000) {
    const Model snapshot = model.model();
    validate_model(snapshot, true);
    const auto rec = recognize_jackson(snapshot);
    if (!rec.first) throw detail::mam_refusal("Model", rec.second);
    if (!(max_states > 0) || max_states != std::floor(max_states))
        throw InputError("lal_max_states must be a positive integer");
    const JacksonMatch& match = *rec.first;
    const std::size_t n = match.queues.size();
    std::map<std::string, std::size_t> index;
    for (std::size_t i = 0; i < n; ++i) index[snapshot.agents[match.queues[i]].name] = i;
    if (n > 512) throw detail::mam_refusal("StateSpace", "Jackson traffic system exceeds 512 queues.");
    std::vector<double> external(n, 0.0);
    std::vector<std::pair<Endpoint, double>> source_rates;  // insertion-ordered dict
    auto add_rate = [&](const Endpoint& e, double r) {
        for (auto& kv : source_rates)
            if (kv.first == e) {
                kv.second += r;
                return;
            }
        source_rates.push_back({e, r});
    };
    for (std::size_t a : match.sources)
        for (const Transition& t : snapshot.agents[a].transitions) add_rate(Endpoint(snapshot.agents[a].name, t.action), t.value);
    for (const auto& kv : source_rates) {
        auto it = match.sync.find(kv.first);
        if (it != match.sync.end()) external[index[it->second]] += kv.second;
    }
    Matrix<double> routing(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const AgentRecord& q = snapshot.agents[match.queues[i]];
        for (const auto& route : q.queue_info->routes) {
            auto it = match.sync.find(Endpoint(q.name, route.first));
            if (it != match.sync.end()) routing(i, index[it->second]) += route.second;
        }
    }
    if (detail::spectral_radius_nonneg(routing) >= 1 - 1e-12)
        throw detail::mam_refusal("Stability", "Jackson routing must be open, with every job eventually departing.");
    Matrix<double> system(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) system(i, j) = (i == j ? 1.0 : 0.0) - routing(j, i);
    std::vector<double> rates;
    try {
        rates = detail::lu_solve_vec(system, external);
    } catch (const NumericError&) {
        throw detail::mam_refusal("Numerical", "Jackson traffic equations are singular.");
    }
    double residual = 0.0, rmax = -std::numeric_limits<double>::infinity(), rmin = std::numeric_limits<double>::infinity();
    bool finite = true;
    for (std::size_t i = 0; i < n; ++i) {
        double r = rates[i] - external[i];
        for (std::size_t j = 0; j < n; ++j) r -= routing(j, i) * rates[j];
        residual = std::max(residual, std::fabs(r));
        finite = finite && std::isfinite(rates[i]);
        rmax = std::max(rmax, rates[i]);
        rmin = std::min(rmin, rates[i]);
    }
    if (!finite || rmin < -1e-10 || residual > 1e-8 * std::max(1.0, rmax))
        throw detail::mam_refusal("Numerical", "Jackson traffic equations produced invalid rates.");
    for (double& r : rates) r = std::max(r, 0.0);
    MamResult res;
    std::map<std::string, std::pair<std::vector<double>, double>> distributions;
    for (std::size_t i = 0; i < n; ++i) {
        const AgentRecord& q = snapshot.agents[match.queues[i]];
        const double rate = rates[i], mu = *q.queue_info->service_rate;
        const long servers = q.queue_info->servers;
        const double rho = rate / (servers * mu);
        if (rho >= 1 - 1e-12)
            throw detail::mam_refusal("Stability", "Jackson queue " + q.name + " is unstable or critically loaded (utilization " +
                                                       detail::fmt_g(rho) + ").");
        if (max_states < servers + 1)
            throw detail::mam_refusal("StateSpace", "Jackson display limit must exceed the number of servers.");
        std::vector<double> probabilities;
        double tail = 0.0, mean = 0.0;
        if (rate == 0) {
            probabilities = {1.0};
        } else {
            const double a = rate / mu;
            std::vector<double> log_weights(static_cast<std::size_t>(servers) + 1);
            for (long k = 0; k <= servers; ++k) log_weights[k] = k * std::log(a) - std::lgamma(k + 1.0);
            std::vector<double> terms(log_weights.begin(), log_weights.end() - 1);
            terms.push_back(log_weights.back() - std::log1p(-rho));
            double mx = -std::numeric_limits<double>::infinity();
            for (double t : terms) mx = std::max(mx, t);
            double acc = 0.0;
            for (double t : terms) acc += std::exp(t - mx);
            const double log_norm = mx + std::log(acc);
            const double p_c = std::exp(log_weights.back() - log_norm);
            const double erlang_c = p_c / (1 - rho);
            mean = a + erlang_c * rho / (1 - rho);
            const long display_limit = static_cast<long>(std::min(max_states, std::max(1000.0, servers + 1.0)));
            for (long k = 0; k < display_limit; ++k) {
                const double probability = k <= servers ? std::exp(log_weights[k] - log_norm)
                                                        : p_c * std::pow(rho, static_cast<double>(k - servers));
                probabilities.push_back(probability);
                if (k >= servers && probabilities.back() * rho / (1 - rho) < 1e-10) break;
            }
            tail = probabilities.back() * rho / (1 - rho);
        }
        distributions[q.name] = {probabilities, tail};
        res.queue_means[q.name] = mean;
    }
    for (const AgentRecord& agent : snapshot.agents) {
        if (index.count(agent.name)) {
            const auto& d = distributions[agent.name];
            for (std::size_t k = 0; k < d.first.size(); ++k)
                res.state_table.rows.push_back(StateRow{agent.name, "n_" + std::to_string(k), d.first[k]});
            res.state_table.rows.push_back(StateRow{agent.name, "n_ge_" + std::to_string(d.first.size()), d.second});
        } else {
            res.state_table.rows.push_back(StateRow{agent.name, agent.states[0], 1.0});
        }
    }
    std::map<std::string, double> action_rates;
    for (const auto& kv : source_rates) action_rates[endpoint_label(kv.first)] = kv.second;
    for (std::size_t i = 0; i < n; ++i) {
        const AgentRecord& q = snapshot.agents[match.queues[i]];
        for (const auto& route : q.queue_info->routes) action_rates[q.name + "." + route.first] = rates[i] * route.second;
    }
    for (const std::string& label : detail::active_labels(snapshot))
        res.action_table.rows.push_back(ActionRow{label, detail::rate_of(action_rates, label)});
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs}) {
        at->method = "jackson";
        at->exact = !truncated;
        at->truncated = truncated;
    }
    res.method = "jackson";
    res.exact = !truncated;
    res.truncated = truncated;
    res.residual = residual;
    res.residual_kind = "traffic_balance";
    res.extra["routing"] = detail::matrix_json(routing);
    res.extra["external_rates"] = external;
    res.extra["queue_rates"] = rates;
    return res;
}

}  // namespace lal
}  // namespace line

#endif

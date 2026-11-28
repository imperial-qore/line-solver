/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_PARALLEL_QBD_H
#define LINE_LANG_LAL_MAM_PARALLEL_QBD_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): exact marginal QBDs for independent stations
 * with shared marked sources (python/line_solver/solvers/solver_mam/
 * lal_parallel_qbd.py, method `parallelqbd`).
 *
 * Each queue is solved as its own infinite QBD over the background agents,
 * the queue and its PH service clock; the shared background marginals and
 * rates must agree across those QBDs. The joint queue-state distribution is
 * not available.
 */

#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "line/lang/lal/solver_mam.h"

namespace line {
namespace lal {

inline MamResult parallel_qbd(const Composition& model, double max_phases, double max_states, long max_iter,
                              double tol) {
    const Model snapshot = model.model();
    validate_model(snapshot, true);
    const auto match = recognize_parallel(snapshot);
    if (!match.first) throw detail::mam_refusal("Model", match.second);
    const MapMatch& m = *match.first;
    if (m.queues.size() > 100) throw detail::mam_refusal("StateSpace", "Parallel QBD exceeds 100 queues.");
    std::map<std::string, Agent> builders;
    for (const Agent& a : model.agents()) builders.emplace(a.name(), a);
    std::map<std::string, std::vector<StateRow>> state_frames;
    std::map<std::string, double> action_values;
    QueueTable queue_table;
    double residual = 0.0;
    for (std::size_t qi : m.queues) {
        const AgentRecord& queue = snapshot.agents[qi];
        std::set<std::string> names;
        for (std::size_t s : m.sources) names.insert(snapshot.agents[s].name);
        names.insert(queue.name);
        auto clock = m.clocks.find(queue.name);
        if (clock != m.clocks.end()) names.insert(snapshot.agents[clock->second.agent].name);
        std::vector<Agent> members;
        for (const AgentRecord& a : snapshot.agents)
            if (names.count(a.name)) members.push_back(builders.at(a.name));
        Composition local(members);
        for (const Sync& s : snapshot.syncs) {
            std::vector<ActionRef> partners;
            for (const Endpoint& e : s.passive)
                if (names.count(e.first)) partners.push_back(builders.at(e.first).action(e.second));
            if (names.count(s.active.first) && !partners.empty())
                local.synchronize(builders.at(s.active.first).action(s.active.second), partners);
        }
        for (const MinSync& s : snapshot.min_syncs) {
            bool inside = true;
            for (const Endpoint& e : s.active) inside = inside && names.count(e.first) > 0;
            if (!inside) continue;
            std::vector<ActionRef> actives, partners;
            for (const Endpoint& e : s.active) actives.push_back(builders.at(e.first).action(e.second));
            for (const Endpoint& e : s.passive)
                if (names.count(e.first)) partners.push_back(builders.at(e.first).action(e.second));
            local.synchronize_min(actives, partners);
        }
        MAMOptions o;
        o.method = "infiniteqbd";
        o.lal_traffic_method = "exact";
        o.lal_max_phases = max_phases;
        o.lal_max_states = max_states;
        o.max_iter = max_iter;
        o.tol = tol;
        SolverMAM solver(local, o);
        const MamResult& result = solver.getMAMResult();
        residual = std::max(residual, result.residual);
        // groupby('Agent', sort=False): groups in order of first appearance
        std::vector<std::string> order;
        std::map<std::string, std::vector<StateRow>> groups;
        for (const StateRow& row : result.state_table.rows) {
            if (!groups.count(row.agent)) order.push_back(row.agent);
            groups[row.agent].push_back(row);
        }
        for (const std::string& name : order) {
            const std::vector<StateRow>& group = groups.at(name);
            auto it = state_frames.find(name);
            if (it == state_frames.end()) {
                state_frames.emplace(name, group);
                continue;
            }
            bool close = it->second.size() == group.size();
            for (std::size_t k = 0; close && k < group.size(); ++k)
                close = std::fabs(it->second[k].probability - group[k].probability) <=
                        1e-10 + 1e-8 * std::fabs(group[k].probability);
            if (!close) throw detail::mam_refusal("Numerical", "Shared source marginals disagree across QBDs.");
        }
        for (const ActionRow& row : result.action_table.rows) {
            auto it = action_values.find(row.action);
            if (it != action_values.end() &&
                !(std::fabs(it->second - row.throughput) <= 1e-10 + 1e-8 * std::fabs(row.throughput)))
                throw detail::mam_refusal("Numerical", "Shared source rates disagree across QBDs.");
            action_values[row.action] = row.throughput;
        }
        const QueueTable q = solver.getQueueTable();
        queue_table.rows.insert(queue_table.rows.end(), q.rows.begin(), q.rows.end());
    }
    MamResult out;
    for (const AgentRecord& a : snapshot.agents) {
        const std::vector<StateRow>& rows = state_frames.at(a.name);
        out.state_table.rows.insert(out.state_table.rows.end(), rows.begin(), rows.end());
    }
    for (const std::string& label : detail::kernel_labels(snapshot)) {
        auto it = action_values.find(label);
        if (it == action_values.end()) throw value_error("No parallel QBD throughput for action " + label);
        out.action_table.rows.push_back(ActionRow{label, it->second});
    }
    const bool truncated = model.source_truncated;
    for (TableAttrs* attrs : {&out.state_table.attrs, &out.action_table.attrs, &queue_table.attrs}) {
        attrs->method = "parallelqbd";
        attrs->exact = !truncated;
        attrs->truncated = truncated;
        attrs->extra["joint_queue_distribution"] = "unavailable";
    }
    out.queue_measures = queue_table;
    out.residual = residual;
    out.truncated = truncated;
    out.exact = !truncated;
    out.method = "parallelqbd";
    out.extra["unavailable"] = {"joint queue-state distribution"};
    out.extra["number_of_qbds"] = m.queues.size();
    return out;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_MAM_PARALLEL_QBD_H

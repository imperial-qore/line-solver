/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_MAP_NETWORK_H
#define LINE_LANG_LAL_MAM_MAP_NETWORK_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): lowering of a restricted open MAP/PH network to
 * the native MAM `dec.source` decomposition (solver_mam/lal_map_network.py),
 * plus the structural recogniser the parallel QBD shares
 * (solver_mam/lal_parallel_qbd.py `recognize`).
 *
 * The native decomposition is the C++ `mam::mam_dispatch` with method
 * `dec.source`, the port of the MATLAB reference analyzer, where Python runs
 * its own native SolverMAM.
 */

#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/distributions.h"
#include "line/lang/lal/mam_jackson.h"
#include "line/lang/lal/mam_traffic.h"
#include "line/lang/qn/network_builder.h"
#include "line/solvers/mam/mam_dispatch.h"

namespace line {
namespace lal {

/** One routed completion mark of a PH service clock. */
struct ClockRoute {
    std::string input;
    std::vector<Endpoint> partners;
    std::optional<std::string> target;
    double probability = 0.0;
};

/** A PH service clock driving a queue (the `clocks[q]` dictionary). */
struct ServiceClock {
    std::size_t agent = 0;  ///< agent index of the clock
    std::vector<std::pair<std::string, ClockRoute>> routes;  ///< mark -> route, in service-input order
    Matrix<double> T;
    std::vector<double> alpha;
    double mean = 0.0;
    std::vector<double> busy_phases;
    bool phase_dependent_routing = false;
    bool correlated_reset = false;
};

/** The recognised MAP network (`lal_map_network.recognize` tuple). */
struct MapMatch {
    std::vector<std::size_t> queues;
    std::vector<std::size_t> sources;
    std::map<std::string, std::vector<std::string>> marks;
    std::map<Endpoint, std::string> sync;
    std::optional<std::string> target;
    std::map<std::string, ServiceClock> clocks;  ///< keyed by queue name
};

namespace detail {

inline bool contains_str(const std::vector<std::string>& v, const std::string& x) {
    return std::find(v.begin(), v.end(), x) != v.end();
}

inline bool phase_named(const AgentRecord& a) {
    for (std::size_t i = 0; i < a.states.size(); ++i)
        if (a.states[i] != "phase_" + std::to_string(i)) return false;
    return true;
}

inline bool all_active(const AgentRecord& a) {
    for (const Transition& t : a.transitions)
        if (t.role != Role::Active) return false;
    return true;
}

inline const std::string* find_route(const QueueInfo& info, const std::string& action, double* probability = nullptr) {
    for (const auto& r : info.routes)
        if (r.first == action) {
            if (probability) *probability = r.second;
            return &r.first;
        }
    return nullptr;
}

}  // namespace detail

/** Recognise a restricted open MAP/PH network (`lal_map_network.recognize`). */
inline std::pair<std::optional<MapMatch>, std::string> recognize_map(const Model& snapshot, bool allow_split = false) {
    typedef std::pair<std::optional<MapMatch>, std::string> Out;
    if (!snapshot.min_syncs.empty()) return Out{std::nullopt, "MAP network lowering does not support minimum synchronizations."};
    MapMatch m;
    std::set<std::string> queue_names;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
        if (snapshot.agents[a].queue_info) {
            m.queues.push_back(a);
            queue_names.insert(snapshot.agents[a].name);
        }
    bool bad = m.queues.size() < 2;
    for (std::size_t q : m.queues)
        if (snapshot.agents[q].queue_info->capacity) bad = true;
    if (bad) return Out{std::nullopt, "MAP network lowering requires at least two unbounded queues."};
    for (std::size_t q : m.queues)
        if (!snapshot.agents[q].queue_info->service_inputs.empty() && snapshot.agents[q].queue_info->servers != 1)
            return Out{std::nullopt, "MAP network PH-service lowering requires a single server per PH station."};
    if (m.queues.size() > 100) return Out{std::nullopt, "MAP network lowering supports at most 100 queues."};
    std::map<Endpoint, std::pair<Endpoint, std::vector<Endpoint>>> passive_bindings;
    for (const Sync& s : snapshot.syncs)
        for (const Endpoint& e : s.passive) passive_bindings[e] = {s.active, s.passive};
    std::set<std::string> clock_names;
    for (std::size_t qi : m.queues) {
        const AgentRecord& q = snapshot.agents[qi];
        const QueueInfo& info = *q.queue_info;
        const std::vector<std::string>& inputs = info.service_inputs;
        if (inputs.empty()) continue;
        std::vector<std::pair<std::string, std::pair<Endpoint, std::vector<Endpoint>>>> bindings;
        for (const std::string& action : inputs) {
            auto it = passive_bindings.find(Endpoint(q.name, action));
            if (it == passive_bindings.end()) return Out{std::nullopt, "PH service completions must synchronize with their queue."};
            bindings.push_back({action, it->second});
        }
        std::set<std::string> names;
        for (const auto& b : bindings) names.insert(b.second.first.first);
        if (names.size() != 1) return Out{std::nullopt, "Each PH queue needs one service clock agent."};
        const std::string name = *names.begin();
        if (queue_names.count(name) || clock_names.count(name) || !snapshot.has_agent(name))
            return Out{std::nullopt, "Each PH queue needs its own service clock agent."};
        const AgentRecord& clock = snapshot.agent(name);
        if (!detail::phase_named(clock) || !detail::all_active(clock))
            return Out{std::nullopt, "PH service clocks must be matrix-valued phase agents."};
        std::set<std::string> marks, actions;
        for (const Transition& t : clock.transitions)
            if (t.action != "_phase") marks.insert(t.action);
        for (const auto& b : bindings) actions.insert(b.second.first.second);
        if (marks != actions || actions.size() != bindings.size())
            return Out{std::nullopt, "Every PH completion mark must have one queue service input."};
        ServiceClock c;
        c.agent = snapshot.index_of(name);
        for (const auto& b : bindings) {
            const std::string& input_name = b.first;
            const Endpoint& active = b.second.first;
            const std::vector<Endpoint>& partners = b.second.second;
            std::vector<Endpoint> arrivals;
            for (const Endpoint& e : partners)
                if (e != Endpoint(q.name, input_name)) arrivals.push_back(e);
            bool ok = arrivals.size() <= 1;
            for (const Endpoint& e : arrivals)
                if (!queue_names.count(e.first) || !detail::contains_str(snapshot.agent(e.first).queue_info->arrivals, e.second))
                    ok = false;
            if (!ok) return Out{std::nullopt, "A PH completion may route to at most one queue."};
            ClockRoute r;
            r.input = input_name;
            r.partners = partners;
            if (!arrivals.empty()) r.target = arrivals[0].first;
            bool replaced = false;
            for (auto& kv : c.routes)
                if (kv.first == active.second) {
                    kv.second = r;
                    replaced = true;
                }
            if (!replaced) c.routes.push_back({active.second, r});
        }
        bool has_phase = false;
        for (const Transition& t : clock.transitions)
            if (t.action == "_phase" && t.value > 0) has_phase = true;
        if (has_phase) {
            bool ok = static_cast<bool>(info.service_phase);
            if (ok) {
                auto it = passive_bindings.find(Endpoint(q.name, *info.service_phase));
                ok = it != passive_bindings.end() && it->second.first == Endpoint(name, "_phase") &&
                     it->second.second == std::vector<Endpoint>{Endpoint(q.name, *info.service_phase)};
            }
            if (!ok) return Out{std::nullopt, "PH service phase transitions must be enabled only while its queue is busy."};
        }
        const std::size_t n = clock.states.size();
        if (n > 256) return Out{std::nullopt, "PH service clock exceeds the 256-phase inspection limit."};
        Matrix<double> T(n, n, 0.0), D1(n, n, 0.0);
        std::map<std::string, Matrix<double>> marked;
        for (const auto& kv : c.routes) marked[kv.first] = Matrix<double>(n, n, 0.0);
        for (const Transition& t : clock.transitions) {
            const std::size_t i = clock.state_index(t.source), j = clock.state_index(t.target);
            if (t.action == "_phase") {
                if (i != j) T(i, j) += t.value;
            } else {
                marked[t.action](i, j) += t.value;
            }
        }
        for (const auto& kv : c.routes) D1 = detail::add(D1, marked[kv.first]);
        const std::vector<double> exits = detail::row_sums(D1);
        const std::vector<double> trow = detail::row_sums(T);
        for (std::size_t i = 0; i < n; ++i) T(i, i) = -(trow[i] + exits[i]);
        bool any_exit = false;
        for (double e : exits)
            if (e > 0) any_exit = true;
        if (!any_exit) return Out{std::nullopt, "PH service must eventually complete."};
        std::vector<double> visits;
        try {
            const Matrix<double> negT = detail::scaled(T, -1.0);
            Matrix<double> lu = negT;
            const std::vector<std::size_t> piv = lu_factor(lu);
            Matrix<double> embedded(n, n, 0.0);
            for (std::size_t col = 0; col < n; ++col) {
                std::vector<double> b(n);
                for (std::size_t i = 0; i < n; ++i) b[i] = D1(i, col);
                lu_solve(lu, piv, b);
                for (std::size_t i = 0; i < n; ++i) embedded(i, col) = b[i];
            }
            double emin = std::numeric_limits<double>::infinity();
            bool stochastic = detail::all_finite(embedded);
            for (std::size_t k = 0; k < embedded.size(); ++k) emin = std::min(emin, embedded[k]);
            const std::vector<double> esum = detail::row_sums(embedded);
            for (double s : esum)
                if (!(std::fabs(s - 1.0) <= 1e-10)) stochastic = false;
            if (!stochastic || emin < -1e-10)
                return Out{std::nullopt, "Service completion phase transitions must form a stochastic matrix."};
            for (std::size_t i = 0; i < n; ++i) {
                double rs = 0.0;
                for (std::size_t j = 0; j < n; ++j) {
                    embedded(i, j) = std::max(embedded(i, j), 0.0);
                    rs += embedded(i, j);
                }
                for (std::size_t j = 0; j < n; ++j) embedded(i, j) /= rs;
            }
            std::vector<std::vector<std::size_t>> adj(n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    if (i != j && embedded(i, j) > 0) adj[i].push_back(j);
            if (!detail::unique_closed_class(adj))
                return Out{std::nullopt, "The service completion phase chain must have one closed class."};
            Matrix<double> gen = embedded;
            for (std::size_t i = 0; i < n; ++i) gen(i, i) -= 1.0;
            c.alpha = detail::stationary(gen);
            double amin = std::numeric_limits<double>::infinity(), asum = 0.0;
            for (double v : c.alpha) {
                amin = std::min(amin, v);
                asum += v;
            }
            if (!std::isfinite(asum) || !std::isfinite(amin) || amin < -1e-10 || !(asum > 0))
                return Out{std::nullopt, "Service completion phase probabilities are invalid."};
            asum = 0.0;
            for (double& v : c.alpha) {
                v = std::max(v, 0.0);
                asum += v;
            }
            for (double& v : c.alpha) v /= asum;
            visits = detail::lu_solve_vec(negT.transpose(), c.alpha);
        } catch (const NumericError&) {
            return Out{std::nullopt, "PH service subgenerator must be transient."};
        }
        double mean = 0.0, vmin = std::numeric_limits<double>::infinity();
        for (double v : visits) {
            mean += v;
            vmin = std::min(vmin, v);
        }
        if (!std::isfinite(mean) || mean <= 0 || vmin < -1e-10)
            return Out{std::nullopt, "PH service subgenerator must be transient."};
        bool phase_dependent = false;
        const double marking_scale = std::max(detail::max_abs(D1), detail::tiny());
        for (auto& kv : c.routes) {
            const Matrix<double>& matrix = marked[kv.first];
            const std::vector<double> rs = detail::row_sums(matrix);
            double probability = 0.0;
            for (std::size_t i = 0; i < n; ++i) probability += visits[i] * rs[i];
            if (probability < -1e-10 || probability > 1 + 1e-10)
                return Out{std::nullopt, "PH completion routing probabilities are invalid."};
            kv.second.probability = std::max(0.0, std::min(1.0, probability));
            if (detail::max_abs(detail::add(matrix, detail::scaled(D1, -probability))) > 1e-10 * marking_scale)
                phase_dependent = true;
        }
        Matrix<double> outer(n, n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) outer(i, j) = exits[i] * c.alpha[j];
        c.T = T;
        c.mean = mean;
        c.busy_phases = visits;
        for (double& v : c.busy_phases) v /= mean;
        c.phase_dependent_routing = phase_dependent;
        c.correlated_reset = detail::max_abs(detail::add(D1, detail::scaled(outer, -1.0))) > 1e-10 * marking_scale;
        m.clocks[q.name] = c;
        clock_names.insert(name);
    }
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a) {
        const std::string& name = snapshot.agents[a].name;
        if (!queue_names.count(name) && !clock_names.count(name)) m.sources.push_back(a);
    }
    if (m.sources.empty()) return Out{std::nullopt, "MAP network lowering requires independent MAP or MMAP sources."};
    for (std::size_t a : m.sources) {
        const AgentRecord& source = snapshot.agents[a];
        if (!detail::phase_named(source) || !detail::all_active(source))
            return Out{std::nullopt, "MAP network lowering requires MAP or MMAP source agents."};
        std::vector<std::string> ms;
        for (const Transition& t : source.transitions)
            if (t.action != "_phase" && !detail::contains_str(ms, t.action)) ms.push_back(t.action);
        m.marks[source.name] = ms;
        if (ms.empty()) return Out{std::nullopt, "Every MAP network source must have a mark."};
    }
    for (const Sync& s : snapshot.syncs) {
        const Endpoint& active = s.active;
        const std::vector<Endpoint>& partners = s.passive;
        if (clock_names.count(active.first)) {
            std::string qname;
            for (const auto& kv : m.clocks)
                if (snapshot.agents[kv.second.agent].name == active.first) qname = kv.first;
            const ServiceClock& clock_entry = m.clocks.at(qname);
            const QueueInfo& qinfo = *snapshot.agent(qname).queue_info;
            const ClockRoute* route = nullptr;
            for (const auto& kv : clock_entry.routes)
                if (kv.first == active.second) route = &kv.second;
            if (route) {
                if (partners != route->partners) return Out{std::nullopt, "Unsupported PH completion synchronization."};
                if (route->target) m.sync[active] = *route->target;
            } else if (active.second == "_phase") {
                if (!qinfo.service_phase || partners != std::vector<Endpoint>{Endpoint(qname, *qinfo.service_phase)})
                    return Out{std::nullopt, "Unsupported PH progress synchronization."};
            } else {
                return Out{std::nullopt, "Unsupported PH clock action."};
            }
            continue;
        }
        if (partners.size() != 1 || !queue_names.count(partners[0].first))
            return Out{std::nullopt, "MAP network routing requires one queue input per synchronized event."};
        const std::string& target = partners[0].first;
        if (!detail::contains_str(snapshot.agent(target).queue_info->arrivals, partners[0].second))
            return Out{std::nullopt, "MAP network routing can only target queue arrivals."};
        if (m.marks.count(active.first)) {
            if (!detail::contains_str(m.marks[active.first], active.second))
                return Out{std::nullopt, "The MAP phase action must not be synchronized."};
        } else if (queue_names.count(active.first)) {
            if (!detail::find_route(*snapshot.agent(active.first).queue_info, active.second))
                return Out{std::nullopt, "MAP network routing must use declared queue departures."};
        } else {
            return Out{std::nullopt, "Unsupported MAP network synchronization."};
        }
        m.sync[active] = target;
    }
    std::set<std::string> targets;
    for (std::size_t a : m.sources)
        for (const std::string& mark : m.marks[snapshot.agents[a].name]) {
            auto it = m.sync.find(Endpoint(snapshot.agents[a].name, mark));
            if (it == m.sync.end()) return Out{std::nullopt, "Every MAP source mark must feed a queue."};
            targets.insert(it->second);
        }
    if (targets.size() != 1 && !allow_split)
        return Out{std::nullopt, "All source marks must feed the same queue to preserve their shared phases."};
    if (targets.size() == 1) m.target = *targets.begin();
    return Out{m, ""};
}

/** Recognise independent stations with shared marked sources (`lal_parallel_qbd.recognize`). */
inline std::pair<std::optional<MapMatch>, std::string> recognize_parallel(const Model& snapshot) {
    typedef std::pair<std::optional<MapMatch>, std::string> Out;
    auto mm = recognize_map(snapshot, true);
    if (!mm.first) {
        // Outside the MAP-network form the parallel lowering takes exponential
        // (possibly multiserver) queues only, so it names its own constraint.
        MapMatch m;
        std::set<std::string> queue_names;
        for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
            if (snapshot.agents[a].queue_info) {
                m.queues.push_back(a);
                queue_names.insert(snapshot.agents[a].name);
            }
        bool bad = m.queues.size() < 2;
        for (std::size_t q : m.queues)
            if (snapshot.agents[q].queue_info->capacity) bad = true;
        if (bad) return Out{std::nullopt, "Parallel QBD requires at least two unbounded queues."};
        std::vector<std::string> clocked;
        for (std::size_t q : m.queues)
            if (!snapshot.agents[q].queue_info->service_inputs.empty()) clocked.push_back(snapshot.agents[q].name);
        std::sort(clocked.begin(), clocked.end());
        if (!clocked.empty()) {
            std::string joined;
            for (std::size_t k = 0; k < clocked.size(); ++k) joined += (k ? ", " : "") + clocked[k];
            return Out{std::nullopt,
                       "Parallel QBD supports a queue driven by a PH service clock only in the MAP-network form, which "
                       "requires unbounded queues, single-server PH clocks and no minimum synchronizations; PH-clocked queue(s): " +
                           joined + ". MAP-network form refused: " + mm.second};
        }
        for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
            if (!queue_names.count(snapshot.agents[a].name)) m.sources.push_back(a);
        bool src_bad = m.sources.empty();
        for (std::size_t a : m.sources)
            if (snapshot.agents[a].unbounded_queue) src_bad = true;
        if (src_bad) return Out{std::nullopt, "Parallel QBD requires finite autonomous background agents."};
        auto arrival_ok = [&](const Endpoint& e) {
            return !queue_names.count(e.first) || detail::contains_str(snapshot.agent(e.first).queue_info->arrivals, e.second);
        };
        for (const Sync& s : snapshot.syncs) {
            if (queue_names.count(s.active.first)) return Out{std::nullopt, "Parallel QBD requires no synchronized queue departures."};
            for (const Endpoint& e : s.passive)
                if (!arrival_ok(e)) return Out{std::nullopt, "Parallel QBD can only synchronize queue arrivals."};
        }
        for (const MinSync& s : snapshot.min_syncs) {
            for (const Endpoint& e : s.active)
                if (queue_names.count(e.first)) return Out{std::nullopt, "Parallel QBD requires autonomous active background agents."};
            for (const Endpoint& e : s.passive)
                if (!arrival_ok(e)) return Out{std::nullopt, "Parallel QBD can only synchronize queue arrivals."};
        }
        return Out{m, ""};
    }
    const MapMatch& m = *mm.first;
    for (std::size_t qi : m.queues) {
        const AgentRecord& q = snapshot.agents[qi];
        auto it = m.clocks.find(q.name);
        if (it != m.clocks.end()) {
            for (const auto& kv : it->second.routes)
                if (kv.second.target) return Out{std::nullopt, "Parallel QBD requires no routing between queues."};
        } else {
            for (const auto& r : q.queue_info->routes)
                if (m.sync.count(Endpoint(q.name, r.first))) return Out{std::nullopt, "Parallel QBD requires no routing between queues."};
        }
    }
    return mm;
}

namespace detail {

/** Routing matrix of a recognised MAP network, with PH completions at their mean probabilities. */
inline Matrix<double> map_routing(const Model& snapshot, const MapMatch& m, const std::map<std::string, std::size_t>& qidx) {
    const std::size_t n = m.queues.size();
    Matrix<double> routing(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const AgentRecord& q = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(q.name);
        if (it != m.clocks.end()) {
            for (const auto& kv : it->second.routes)
                if (kv.second.target) routing(i, qidx.at(*kv.second.target)) += kv.second.probability;
        } else {
            for (const auto& r : q.queue_info->routes) {
                auto s = m.sync.find(Endpoint(q.name, r.first));
                if (s != m.sync.end()) routing(i, qidx.at(s->second)) += r.second;
            }
        }
    }
    return routing;
}

/** Source phase matrices `[D0, D1, D1_mark...]` plus the `_phase` reward of a MAP/MMAP agent. */
inline MarkedMatrices source_stream(const AgentRecord& source, const std::vector<std::string>& marks,
                                    std::vector<double>& phase_reward) {
    const std::size_t n = source.states.size();
    Matrix<double> d0(n, n, 0.0);
    std::vector<Matrix<double>> marked(marks.size(), Matrix<double>(n, n, 0.0));
    phase_reward.assign(n, 0.0);
    for (const Transition& t : source.transitions) {
        const std::size_t i = source.state_index(t.source), j = source.state_index(t.target);
        if (t.action == "_phase") {
            phase_reward[i] += t.value;
            if (i != j) d0(i, j) += t.value;
        } else {
            const std::size_t k = static_cast<std::size_t>(std::find(marks.begin(), marks.end(), t.action) - marks.begin());
            marked[k](i, j) += t.value;
        }
    }
    Matrix<double> d1(n, n, 0.0);
    for (const auto& mk : marked) d1 = add(d1, mk);
    const std::vector<double> r0 = row_sums(d0), r1 = row_sums(d1);
    for (std::size_t i = 0; i < n; ++i) d0(i, i) = -(r0[i] + r1[i]);
    MarkedMatrices out{d0, d1};
    out.insert(out.end(), marked.begin(), marked.end());
    return out;
}

/**
 * Native `dec.source` mean queue length at every queue of an open network with
 * one MAP source (`SolverMAM(network, method='dec.source', space_max=...)`).
 */
inline std::pair<std::vector<double>, std::vector<double>> native_dec_source(
    const Matrix<double>& d0, const Matrix<double>& d1,
    const std::vector<std::pair<std::optional<std::pair<std::vector<double>, Matrix<double>>>, double>>& services,
    const std::vector<long>& servers, const Matrix<double>& routing, std::size_t entry, const std::string& name,
    const std::string& qprefix, double tol, long max_iter, double max_phases) {
    typedef lang::Distrib<double> Dist;
    qn::Network<double> network(name);
    const std::size_t n = services.size();
    const std::size_t src = network.add_source(n == 1 && qprefix == "Queue" ? "Source" : "LALSource");
    std::vector<std::size_t> nodes;
    for (std::size_t i = 0; i < n; ++i)
        nodes.push_back(network.add_queue(n == 1 && qprefix == "Queue" ? "Queue" : qprefix + std::to_string(i), lang::SchedStrategy::FCFS));
    const std::size_t sink = network.add_sink(n == 1 && qprefix == "Queue" ? "Sink" : "LALSink");
    const std::size_t job = network.add_open_class(n == 1 && qprefix == "Queue" ? "Class" : "LALClass");
    network.set_arrival(src, job, Dist::map_dist(d0, d1, lang::ProcessType::MAP));
    for (std::size_t i = 0; i < n; ++i) {
        network.set_number_of_servers(nodes[i], static_cast<double>(servers[i]));
        if (services[i].first)
            network.set_service(nodes[i], job, Dist::phase_type(services[i].first->first, services[i].first->second, false));
        else
            network.set_service(nodes[i], job, Dist::exp_rate(services[i].second));
    }
    qn::RoutingMatrix<double> route;
    route.set(job, job, src, nodes[entry], 1.0);
    for (std::size_t i = 0; i < n; ++i) {
        double out = 0.0;
        for (std::size_t j = 0; j < n; ++j) out += routing(i, j);
        const double exit_probability = 1.0 - out;
        for (std::size_t j = 0; j < n; ++j)
            if (routing(i, j) != 0) route.set(job, job, nodes[i], nodes[j], routing(i, j));
        if (exit_probability > 1e-14) route.set(job, job, nodes[i], sink, exit_probability);
    }
    network.link(route);
    const qn::NetworkStruct<double> sn = network.get_struct();
    mam::MamOptions opt;
    opt.method = "dec.source";
    opt.tol = tol;
    opt.iter_max = static_cast<int>(max_iter);
    opt.space_max = static_cast<std::size_t>(std::min(max_phases, 1e18));
    const mam::MamSolution<double> sol = mam::mam_dispatch(sn, opt);
    std::vector<double> q, x;
    for (std::size_t i = 0; i < n; ++i) {
        q.push_back(sol.sol.Q(sn.nodes[nodes[i] - 1].station - 1, 0));
        x.push_back(sol.sol.Tp(sn.nodes[nodes[i] - 1].station - 1, 0));
    }
    return {q, x};
}

}  // namespace detail

/// Per-queue service law handed to the native `dec.source` solve: a PH
/// (alpha, T) or, when empty, an exponential with the given rate.
typedef std::vector<std::pair<std::optional<std::pair<std::vector<double>, Matrix<double>>>, double>> NativeServices;

/**
 * The native `dec.source` solve behind `map_network` and `marked_thinning`
 * (Python's `SolverMAM(network, method='dec.source').getAvgTable()`), with the
 * arguments of `detail::native_dec_source`, returning per-queue (QLen, Tput).
 * Replaceable so a test can intercept it; an empty function keeps the native
 * solver.
 */
typedef std::function<std::pair<std::vector<double>, std::vector<double>>(
    const Matrix<double>&, const Matrix<double>&, const NativeServices&, const std::vector<long>&, const Matrix<double>&,
    std::size_t, const std::string&, const std::string&, double, long, double)>
    NativeDecSourceBackend;

namespace detail {

/** `backend` when set, else the native `dec.source` solve. */
inline std::pair<std::vector<double>, std::vector<double>> run_native_dec_source(
    const NativeDecSourceBackend& backend, const Matrix<double>& d0, const Matrix<double>& d1, const NativeServices& services,
    const std::vector<long>& servers, const Matrix<double>& routing, std::size_t entry, const std::string& name,
    const std::string& qprefix, double tol, long max_iter, double max_phases) {
    if (backend) return backend(d0, d1, services, servers, routing, entry, name, qprefix, tol, max_iter, max_phases);
    return native_dec_source(d0, d1, services, servers, routing, entry, name, qprefix, tol, max_iter, max_phases);
}

/** Per-queue state rows and action rates shared by dec.source and marked.thinning. */
inline void clock_rows_and_rates(const Model& snapshot, const MapMatch& m, const std::vector<double>& traffic,
                                 const std::map<std::string, std::size_t>& qidx,
                                 const std::map<std::string, std::vector<double>>& source_distributions,
                                 std::map<std::string, double>& action_rates, StateTable& states) {
    std::map<std::string, std::string> clock_queue;
    for (const auto& kv : m.clocks) clock_queue[snapshot.agents[kv.second.agent].name] = kv.first;
    for (const AgentRecord& agent : snapshot.agents) {
        auto sd = source_distributions.find(agent.name);
        if (sd != source_distributions.end()) {
            for (std::size_t i = 0; i < agent.states.size(); ++i)
                states.rows.push_back(StateRow{agent.name, agent.states[i], sd->second[i]});
        } else if (!clock_queue.count(agent.name)) {
            states.rows.push_back(StateRow{agent.name, "unavailable", std::numeric_limits<double>::quiet_NaN()});
        } else {
            const std::string& qname = clock_queue[agent.name];
            const ServiceClock& clock = m.clocks.at(qname);
            const double utilization = traffic[qidx.at(qname)] * clock.mean;  // PH stations have one server
            const bool unavailable = clock.correlated_reset || clock.phase_dependent_routing;
            for (std::size_t i = 0; i < agent.states.size(); ++i)
                states.rows.push_back(StateRow{agent.name, agent.states[i],
                                               unavailable ? std::numeric_limits<double>::quiet_NaN()
                                                           : (1 - utilization) * clock.alpha[i] + utilization * clock.busy_phases[i]});
        }
    }
    for (std::size_t i = 0; i < m.queues.size(); ++i) {
        const AgentRecord& queue = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(queue.name);
        if (it != m.clocks.end()) {
            const ServiceClock& clock = it->second;
            const AgentRecord& cagent = snapshot.agents[clock.agent];
            for (const auto& kv : clock.routes) action_rates[cagent.name + "." + kv.first] = traffic[i] * kv.second.probability;
            std::vector<double> reward(cagent.states.size(), 0.0);
            for (const Transition& t : cagent.transitions)
                if (t.action == "_phase") reward[cagent.state_index(t.source)] += t.value;
            double x = 0.0;
            for (std::size_t j = 0; j < reward.size(); ++j) x += clock.busy_phases[j] * reward[j];
            action_rates[cagent.name + "._phase"] = traffic[i] * clock.mean * x;
        } else {
            for (const auto& r : queue.queue_info->routes) action_rates[queue.name + "." + r.first] = traffic[i] * r.second;
        }
    }
}

/** The clock fidelity fields shared by dec.source and marked.thinning. */
inline void clock_fidelity(const Model& snapshot, const MapMatch& m, MamResult& res) {
    for (std::size_t qi : m.queues) {
        const std::string& qname = snapshot.agents[qi].name;
        auto it = m.clocks.find(qname);
        if (it == m.clocks.end()) continue;
        if (it->second.phase_dependent_routing) res.phase_dependent_routing.push_back(qname);
        if (it->second.correlated_reset) res.correlated_service_reset.push_back(qname);
        if (it->second.correlated_reset || it->second.phase_dependent_routing)
            res.unavailable_clock_phases.push_back(snapshot.agents[it->second.agent].name);
    }
    if (!res.phase_dependent_routing.empty())
        *res.approximation += " Service-phase-dependent routing is replaced by its mean probabilities.";
    if (!res.correlated_service_reset.empty())
        *res.approximation += " Correlated service resets are replaced by independent PH services.";
}

inline nlohmann::json matrices_json(const MarkedMatrices& ms) {
    nlohmann::json out = nlohmann::json::array();
    for (const Matrix<double>& x : ms) out.push_back(matrix_json(x));
    return out;
}

}  // namespace detail

/** Native MAM decomposition of a recognised MAP network (`lal_map_network.solve_composition`). */
inline MamResult map_network(const Composition& model, double tol = 1e-4, long max_iter = 100, double max_phases = 64,
                             const std::string& traffic_method = "auto", const std::string& compress_method = "exponential",
                             double fit_time = 1.0, double fit_tolerance = .05,
                             const NativeDecSourceBackend& native_backend = NativeDecSourceBackend()) {
    const Model snapshot = model.model();
    validate_model(snapshot, true);
    const auto rec = recognize_map(snapshot);
    if (!rec.first) throw detail::mam_refusal("Model", rec.second);
    const MapMatch& m = *rec.first;
    double phase_order = 1.0, local_bytes = 0.0;
    std::size_t mark_count = 0;
    for (std::size_t a : m.sources) {
        const AgentRecord& s = snapshot.agents[a];
        const double n = static_cast<double>(s.states.size());
        phase_order *= n;
        mark_count += m.marks.at(s.name).size();
        local_bytes += n * n * (m.marks.at(s.name).size() + 2.0) * 8;
    }
    if (m.queues.size() > 100 || mark_count > 64 || local_bytes > 32.0 * 1024 * 1024)
        throw detail::mam_refusal("StateSpace", "MAP network exceeds its queue, mark or source-storage limit.");
    std::vector<MarkedMatrices> streams;
    std::map<std::string, std::vector<double>> source_distributions;
    std::map<std::string, double> action_rates;
    std::vector<std::string> source_marks;
    double offered = 0.0;
    for (std::size_t a : m.sources) {
        const AgentRecord& source = snapshot.agents[a];
        const std::vector<std::string>& marks = m.marks.at(source.name);
        std::vector<double> phase_reward;
        MarkedMatrices stream = detail::source_stream(source, marks, phase_reward);
        if (detail::strong_count_positive(detail::add(stream[0], stream[1])) != 1)
            throw detail::mam_refusal("Model", "MAP network source phase processes must be irreducible.");
        const std::vector<double> pi = detail::stationary(detail::add(stream[0], stream[1]));
        source_distributions[source.name] = pi;
        double pr = 0.0;
        for (std::size_t i = 0; i < pi.size(); ++i) pr += pi[i] * phase_reward[i];
        action_rates[source.name + "._phase"] = pr;
        for (std::size_t k = 0; k < marks.size(); ++k) {
            const std::vector<double> rs = detail::row_sums(stream[k + 2]);
            double rate = 0.0;
            for (std::size_t i = 0; i < pi.size(); ++i) rate += pi[i] * rs[i];
            action_rates[source.name + "." + marks[k]] = rate;
            offered += rate;
            source_marks.push_back(source.name + "." + marks[k]);
        }
        streams.push_back(stream);
    }
    if (offered <= 0)
        throw detail::mam_refusal("Model", "MAP network decomposition requires a positive offered arrival rate.");
    std::optional<Traffic> fitted_diagnostics;
    std::string selected = traffic_method;
    if (selected == "auto")
        selected = phase_order <= std::min(64.0, max_phases) ? "exact" : (streams.size() > 1 ? "interpos" : "compress");
    const bool materialize = phase_order * phase_order * (mark_count + 2.0) * 8 <= 32.0 * 1024 * 1024;
    if (selected == "exact" && phase_order > std::min(64.0, max_phases))
        throw detail::mam_refusal("StateSpace", "MAP network exceeds the exact source phase limit.");
    std::optional<MarkedMatrices> aggregate;
    if (materialize) {
        mam::Mmap<double> combined = detail::to_mmap(streams[0]);
        for (std::size_t k = 1; k < streams.size(); ++k) combined = mam::mmap_super(combined, detail::to_mmap(streams[k]));
        aggregate = detail::from_mmap(combined);
    }
    if (selected != "exact") {
        Traffic description;
        description.streams = streams;
        description.marks = source_marks;
        const TrafficFit fit = fit_traffic(description, aggregate, selected, compress_method, fit_time, fit_tolerance);
        Traffic d;
        d.kind = "offered";
        d.method = selected;
        d.exact = false;
        d.feasible = true;
        d.marks = source_marks;
        d.original_streams = streams;
        d.original_matrices = aggregate;
        d.fitted_matrices = fit.fitted;
        d.fit_time = fit_time;
        d.fit_tolerance = fit_tolerance;
        d.original_rates = fit.before_rate;
        d.fitted_rates = fit.after_rate;
        d.original_count_covariance = fit.before_cov;
        d.fitted_count_covariance = fit.after_cov;
        d.rate_error = fit.rate_error;
        d.count_covariance_error = fit.covariance_error;
        if (traffic_method == "auto")
            d.fallback_reason = "Exact source superposition has " + std::to_string(static_cast<long long>(phase_order)) + " phases.";
        fitted_diagnostics = d;
        aggregate = fit.fitted;
    }
    if (!aggregate || static_cast<double>((*aggregate)[0].rows()) > max_phases)
        throw detail::mam_refusal("StateSpace", "MAP network traffic exceeds the configured phase limit.");
    for (const auto& kv : m.clocks)
        if (static_cast<double>((*aggregate)[0].rows() * snapshot.agents[kv.second.agent].states.size()) > max_phases)
            throw detail::mam_refusal("StateSpace", "MAP/PH station exceeds the configured phase limit.");
    const Matrix<double>& d0 = (*aggregate)[0];
    const Matrix<double>& d1 = (*aggregate)[1];
    const std::size_t nq = m.queues.size();
    std::map<std::string, std::size_t> qidx;
    for (std::size_t i = 0; i < nq; ++i) qidx[snapshot.agents[m.queues[i]].name] = i;
    const Matrix<double> routing = detail::map_routing(snapshot, m, qidx);
    if (detail::spectral_radius_nonneg(routing) >= 1 - 1e-12)
        throw detail::mam_refusal("Stability", "MAP network routing must be open.");
    std::vector<double> external(nq, 0.0);
    external[qidx.at(*m.target)] = offered;
    Matrix<double> system(nq, nq, 0.0);
    for (std::size_t i = 0; i < nq; ++i)
        for (std::size_t j = 0; j < nq; ++j) system(i, j) = (i == j ? 1.0 : 0.0) - routing(j, i);
    std::vector<double> traffic;
    try {
        traffic = detail::lu_solve_vec(system, external);
    } catch (const NumericError&) {
        throw detail::mam_refusal("Numerical", "MAP network traffic equations are singular.");
    }
    for (double t : traffic)
        if (!std::isfinite(t) || t < -1e-10)
            throw detail::mam_refusal("Numerical", "MAP network traffic equations produced invalid rates.");
    for (double& t : traffic) t = std::max(t, 0.0);
    for (std::size_t i = 0; i < nq; ++i)
        if (traffic[i] <= 0 && m.clocks.count(snapshot.agents[m.queues[i]].name))
            throw detail::mam_refusal("Initial", "A PH station with no arrivals can retain an initial-dependent idle phase.");
    std::vector<double> service_means(nq);
    for (std::size_t i = 0; i < nq; ++i) {
        const AgentRecord& q = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(q.name);
        service_means[i] = it != m.clocks.end() ? it->second.mean : 1.0 / *q.queue_info->service_rate;
    }
    std::vector<long> servers(nq);
    for (std::size_t i = 0; i < nq; ++i) servers[i] = snapshot.agents[m.queues[i]].queue_info->servers;
    for (std::size_t i = 0; i < nq; ++i)
        if (traffic[i] * service_means[i] >= static_cast<double>(servers[i]) * (1 - 1e-12))
            throw detail::mam_refusal("Stability", "A MAP network queue is unstable or critically loaded.");
    const bool fitted = fitted_diagnostics && offered > 0;
    std::vector<double> fitted_traffic;
    if (fitted) {
        double fitted_total = 0.0;
        for (double r : fitted_diagnostics->fitted_rates) fitted_total += r;
        for (std::size_t i = 0; i < nq; ++i) fitted_traffic.push_back(traffic[i] * (fitted_total / offered));
        for (std::size_t i = 0; i < nq; ++i)
            if (fitted_traffic[i] * service_means[i] >= static_cast<double>(servers[i]) * (1 - 1e-12))
                throw detail::mam_refusal("Stability", "Traffic fitting makes a MAP network queue unstable.");
    }
    // The lowered network runs on a time scale of order one; its throughputs
    // are multiplied back below and its queue lengths are scale-free.
    double native_scale = std::max(detail::max_abs(d0), detail::max_abs(d1));
    for (std::size_t i = 0; i < nq; ++i) {
        const AgentRecord& q = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(q.name);
        native_scale = std::max(native_scale, it != m.clocks.end() ? detail::max_abs(it->second.T) : *q.queue_info->service_rate);
    }
    if (!std::isfinite(native_scale) || native_scale <= 0)
        throw detail::mam_refusal("Numerical", "MAP network has an invalid time scale.");
    std::vector<std::pair<std::optional<std::pair<std::vector<double>, Matrix<double>>>, double>> services;
    for (std::size_t i = 0; i < nq; ++i) {
        const AgentRecord& q = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(q.name);
        if (it != m.clocks.end())
            services.push_back({std::make_pair(it->second.alpha, detail::scaled(it->second.T, 1.0 / native_scale)), 0.0});
        else
            services.push_back({std::nullopt, *q.queue_info->service_rate / native_scale});
    }
    const auto native = detail::run_native_dec_source(native_backend, detail::scaled(d0, 1.0 / native_scale),
                                                      detail::scaled(d1, 1.0 / native_scale), services, servers, routing,
                                                      qidx.at(*m.target), "LAL_MAP_Network", "LALQueue", tol, max_iter,
                                                      max_phases);
    MamResult res;
    QueueTable qt;
    for (std::size_t i = 0; i < nq; ++i) {
        const double qlen = native.first[i];
        if (!std::isfinite(qlen) || qlen < 0)
            throw detail::mam_refusal("Numerical", "Native MAM decomposition returned an invalid queue length.");
        const double native_throughput = native.second[i] * native_scale;
        const double expected_throughput = fitted ? fitted_traffic[i] : traffic[i];
        const double throughput_scale = std::max(std::fabs(expected_throughput), detail::tiny());
        if (!std::isfinite(native_throughput) || std::fabs(native_throughput - expected_throughput) > 1e-6 * throughput_scale)
            throw detail::mam_refusal("Numerical", "Native MAM decomposition did not preserve the station traffic rate.");
        // The flow rates and mean busy fraction follow exactly from conservation
        // and exponential service, independently of the queue approximation.
        const double utilization = traffic[i] * service_means[i] / static_cast<double>(servers[i]);
        const double busy = servers[i] == 1 ? utilization : std::numeric_limits<double>::quiet_NaN();
        const double response = traffic[i] > 0 ? qlen / traffic[i] : std::numeric_limits<double>::quiet_NaN();
        qt.rows.push_back(QueueRow{snapshot.agents[m.queues[i]].name, qlen, busy, utilization, traffic[i], traffic[i], response});
    }
    detail::clock_rows_and_rates(snapshot, m, traffic, qidx, source_distributions, action_rates, res.state_table);
    for (const std::string& label : detail::active_labels(snapshot))
        res.action_table.rows.push_back(ActionRow{label, detail::rate_of(action_rates, label)});
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs, &qt.attrs}) {
        at->method = "dec.source";
        at->exact = false;
        at->truncated = truncated;
    }
    double residual = 0.0;
    for (std::size_t i = 0; i < nq; ++i) {
        double r = traffic[i] - external[i];
        for (std::size_t j = 0; j < nq; ++j) r -= routing(j, i) * traffic[j];
        residual = std::max(residual, std::fabs(r));
    }
    res.method = "dec.source";
    res.exact = false;
    res.truncated = truncated;
    res.residual = residual;
    res.queue_measures = qt;
    if (fitted_diagnostics) {
        res.traffic = fitted_diagnostics;
        res.fallback_reason = fitted_diagnostics->fallback_reason;
    } else {
        Traffic t;
        t.kind = "offered";
        t.method = "mmap_super";
        t.exact = true;
        t.marks = source_marks;
        t.original_streams = streams;
        t.matrices = aggregate;
        res.traffic = t;
    }
    res.extra["native_method"] = "dec.source";
    res.native_time_scale = native_scale;
    res.residual_kind = "traffic_balance";
    res.approximation = std::string("Native MAM network decomposition; queue-state distributions unavailable.");
    detail::clock_fidelity(snapshot, m, res);
    for (std::size_t i = 0; i < nq; ++i)
        if (servers[i] > 1) res.unavailable_busy_probabilities.push_back(snapshot.agents[m.queues[i]].name);
    res.has_converged = false;  // Python reports converged = None: the native analyzer exposes no certificate
    res.native_internal_fitting = "not exposed by native dec.source";
    res.extra["tolerance"] = tol;
    res.extra["max_iterations"] = max_iter;
    res.source_matrices = {MarkedMatrices{d0, d1}};
    res.source_marks = source_marks;
    res.extra["routing"] = detail::matrix_json(routing);
    res.extra["queue_rates"] = traffic;
    return res;
}

}  // namespace lal
}  // namespace line

#endif

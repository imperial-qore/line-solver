/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_LOWERING_H
#define LINE_LANG_LAL_MAM_LOWERING_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): lowering of embedded LINE networks to the agents
 * SolverMAM's LAL methods read. Port of python/line_solver/lal/mam_lowering.py.
 *
 * SolverMAM's composition methods (finite and infinite QBDs, Jackson,
 * parallel QBDs, the source decomposition and marked thinning) recognize a
 * level agent whose states count the jobs of a queue, and source agents whose
 * states are the phases of a MAP or MMAP. An embedded Network is lowered to
 * exactly those agents when its structure allows it, so that the
 * matrix-analytic methods solve the network itself rather than its truncated
 * enumeration:
 *
 *  - every station is a Queue visited by ONE open class, with exponential
 *    service on c servers, or phase-type service on one server (a separate
 *    service clock whose completions are the departures), FCFS, LCFS, SIRO or
 *    PS scheduling, and an infinite or finite capacity;
 *  - a finite capacity under LINE's DROP rule loses the arriving job, which is
 *    a self-event of the full queue; under a blocking rule the arrival is
 *    blocked;
 *  - routing is `sn.rtnodes` between Queue nodes and to a Sink, with no class
 *    switching; a Source contributes its Exp, MAP or marked-MAP arrival
 *    process, each class going to a single queue;
 *  - hand agents may inject arrivals of a queue's class; a hand observer of a
 *    node event is not lowered.
 *
 * The lowered transitions keep route-specific names (`Q.to_Q2`, `Q.out`), so
 * the solvers' raw rows stay distinct per route, which `getQueueTable` needs;
 * `labels` maps them to LINE's node-event labels (`Q.DEP[Jobs]`, the service
 * clock's phase moves as `Q.PHASE[Jobs]`, a Source's emissions as
 * `Src.DEP[cls]`) for the presented action table. A network outside this
 * structure is refused by name, and SolverCTMC remains the method for it.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lal/builder.h"
#include "line/lang/lal/ctmc.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"

namespace line {
namespace lal {

/** A composition lowered for SolverMAM, with the map of lowered action labels to node-event labels. */
struct LoweredComposition {
    Composition composition;
    bool lowered = false;
    std::map<std::string, std::string> labels;  ///< python `_lal_labels`
};

namespace detail {

[[noreturn]] inline void refuse_lowering(const std::string& message) {
    throw UnsupportedError(ErrorKind("Model"), "SolverMAM cannot lower the embedded network: " + message);
}

/** The lowering itself; a friend of Composition (it writes the lowered synchronisations). */
struct Lowering {
    typedef std::pair<double, std::optional<std::size_t>> Route;  ///< (probability, destination queue node)

    static LoweredComposition lower(const Composition& composition) {
        if (composition.embedded_.empty()) return LoweredComposition{composition, false, {}};
        if (!composition.ext_syncs_.empty())
            refuse_lowering("a hand agent observes or gates a node event; only injected arrivals are lowered.");
        if (composition.embedded_.size() != 1) refuse_lowering("it embeds more than one LINE model.");
        EmbeddedNetwork* part = dynamic_cast<EmbeddedNetwork*>(composition.embedded_.front().get());
        if (!part) refuse_lowering("a EmbeddedEnvironment has no queue structure for the matrix-analytic methods.");
        std::vector<Agent> agents;
        std::vector<Sync> syncs;
        std::map<std::string, std::string> relabel;
        lower_network(*part, composition, agents, syncs, relabel);
        std::vector<Agent> all = composition.agents_;
        all.insert(all.end(), agents.begin(), agents.end());
        LoweredComposition out{Composition(all), true, relabel};
        Composition& lowered = out.composition;
        for (const Sync& s : composition.syncs_) {
            bool injection = false;
            for (const auto& p : s.node_passive)
                if (p.first == part->name()) injection = true;
            for (const Endpoint& p : s.passive)
                if (p.first == part->name()) injection = true;
            if (!injection) lowered.syncs_.push_back(s);
        }
        lowered.syncs_.insert(lowered.syncs_.end(), syncs.begin(), syncs.end());
        lowered.min_syncs_ = composition.min_syncs_;
        lowered.hidden_ = composition.hidden_;
        lowered.rewards_ = composition.rewards_;
        lowered.source_truncated = composition.source_truncated;
        return out;
    }

  private:
    static std::string upper(std::string s) {
        for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        return s;
    }

    /**
     * The services python takes as phase-type, `isinstance(dist, PH) or
     * hasattr(dist, 'getInitProb')`: the PH family with its alpha, and the
     * (non-marked) MAPs, whose getInitProb is map_pie. A marked law has no
     * getInitProb in python, so it reaches the "has a ... service" refusal.
     */
    static bool is_ph_service(lang::ProcessType t) {
        return t == lang::ProcessType::ERLANG || t == lang::ProcessType::HYPEREXP || t == lang::ProcessType::PH ||
               t == lang::ProcessType::APH || t == lang::ProcessType::COXIAN || t == lang::ProcessType::COX2 ||
               t == lang::ProcessType::MAP || t == lang::ProcessType::MMPP2;
    }

    /** `dist.getInitProb()`: alpha of a PH-family law, map_pie of a MAP. */
    static std::vector<double> init_prob_of(const lang::Distrib<double>& d) {
        if (d.type == lang::ProcessType::MAP || d.type == lang::ProcessType::MMPP2)
            return mam::map_pie(mam::Map<double>{d.D0, d.D1});
        return embed_detail::init_prob(d);
    }

    static double exp_rate(const lang::Distrib<double>& d) {
        if (d.has_map() && d.D0.rows() == 1) return -d.D0(0, 0);
        return 1.0 / d.mean;
    }

    static void lower_network(EmbeddedNetwork& part, const Composition& composition, std::vector<Agent>& agents,
                              std::vector<Sync>& syncs, std::map<std::string, std::string>& relabel) {
        const qn::NetworkStruct<double>& sn = part.model_struct();
        const std::size_t K = sn.nclasses, N = sn.nodes.size();
        std::vector<std::string> names, cnames;
        for (const qn::NodeDef& nd : sn.nodes) names.push_back(nd.name);
        for (const qn::JobClass& c : sn.classes) cnames.push_back(c.name);
        for (double nj : sn.njobs())
            if (std::isfinite(nj)) refuse_lowering("it has a closed class.");
        const Matrix<double>& rt = sn.rtnodes;
        if (rt.rows() < N * K || rt.cols() < N * K) refuse_lowering("it has no node-level routing matrix.");
        auto R = [&](std::size_t i, std::size_t r, std::size_t j, std::size_t s) { return rt(i * K + r, j * K + s); };
        std::vector<std::size_t> queues, sources;  // 0-based node indices, in node order
        for (std::size_t i = 0; i < N; ++i) {
            const lang::NodeType t = sn.nodes[i].nodetype;
            if (t == lang::NodeType::Queue || t == lang::NodeType::Delay)
                queues.push_back(i);
            else if (t == lang::NodeType::Source)
                sources.push_back(i);
            else if (t != lang::NodeType::Sink)
                refuse_lowering("node " + names[i] + " is a " + lang::node_type_to_text(t) +
                                "; only Source, Queue and Sink are lowered.");
        }
        if (queues.empty()) refuse_lowering("it has no Queue node.");
        auto is_queue = [&](std::size_t j) { return std::find(queues.begin(), queues.end(), j) != queues.end(); };
        // the class of each queue, from the routing that reaches it
        std::map<std::size_t, std::set<std::size_t>> visits;
        std::vector<std::size_t> visit_order;
        for (std::size_t q : queues) {
            visits[q];
            visit_order.push_back(q);
        }
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t r = 0; r < K; ++r)
                for (std::size_t j : queues)
                    for (std::size_t s = 0; s < K; ++s)
                        if (R(i, r, j, s) > 0) {
                            if (r != s) refuse_lowering("it switches class.");
                            visits[j].insert(s);
                        }
        // injected arrivals: (hand active endpoint, node key), per queue in first-seen order
        std::map<std::size_t, std::vector<Endpoint>> injected;
        std::vector<std::size_t> injected_order;
        for (const Sync& s : composition.syncs_)
            for (const auto& ep : s.node_passive) {
                if (ep.first != part.name()) continue;
                const NodeEvent& key = ep.second;
                if (key.event != lang::EventType::ARV)
                    refuse_lowering(key.label() + " is injected, but only arrivals are.");
                // refused in mam_lowering.py's order, BEFORE the class count of a
                // queue is read: an unknown node or class indexed past `names`
                // and `cnames`, and a non-queue reached the class-count refusal
                const std::vector<std::string>::const_iterator nit = std::find(names.begin(), names.end(), key.node);
                if (nit == names.end())
                    refuse_lowering(key.label() + " is injected, but " + part.name() + " has no node " + key.node +
                                    ".");
                const std::size_t q = static_cast<std::size_t>(nit - names.begin());
                if (!is_queue(q)) refuse_lowering(key.node + " is injected, but only queues are lowered.");
                if (!key.index)
                    refuse_lowering(key.label() + " is injected without a class; name the class of the arrival.");
                const std::vector<std::string>::const_iterator cit = std::find(cnames.begin(), cnames.end(), *key.index);
                if (cit == cnames.end())
                    refuse_lowering(key.label() + " is injected, but " + part.name() + " has no class " + *key.index +
                                    ".");
                const std::size_t c = static_cast<std::size_t>(cit - cnames.begin());
                if (!visits.count(q)) visit_order.push_back(q);
                visits[q].insert(c);
                if (!injected.count(q)) injected_order.push_back(q);
                injected[q].push_back(s.active);
            }
        for (std::size_t q : visit_order)
            if (visits[q].size() != 1)
                refuse_lowering("queue " + names[q] + " is visited by " + std::to_string(visits[q].size()) +
                                " classes; each queue must serve one class.");
        std::map<std::size_t, std::size_t> qclass;
        for (std::size_t q : visit_order) qclass[q] = *visits[q].begin();

        std::map<std::size_t, std::vector<std::string>> arrivals;
        for (std::size_t q : queues) arrivals[q];
        std::map<std::size_t, std::vector<std::pair<std::string, Route>>> routes_of;
        for (std::size_t q : queues) {
            const std::size_t r = qclass[q];
            std::vector<std::pair<std::string, Route>> out;
            for (std::size_t j = 0; j < N; ++j) {
                const double p = R(q, r, j, r);
                if (!(p > 0)) continue;
                if (is_queue(j)) {
                    out.push_back(std::make_pair("to_" + names[j], Route(p, j)));
                    arrivals[j].push_back("from_" + names[q]);
                } else if (sn.nodes[j].nodetype == lang::NodeType::Sink) {
                    bool merged = false;
                    for (auto& o : out)
                        if (o.first == "out") {
                            o.second.first += p;
                            merged = true;
                        }
                    if (!merged) out.push_back(std::make_pair("out", Route(p, std::nullopt)));
                } else {
                    refuse_lowering("queue " + names[q] + " routes to " + names[j] + ".");
                }
            }
            if (out.empty()) out.push_back(std::make_pair("out", Route(1.0, std::nullopt)));
            routes_of[q] = out;
        }
        for (std::size_t q : injected_order) {
            for (std::size_t k = 0; k < injected[q].size(); ++k) arrivals[q].push_back("in" + std::to_string(k));
        }
        // True when the Source releases class r (a live arrival law or a mark).
        auto emits = [&](std::size_t s, std::size_t r) {
            const qn::Station<double>& st = sn.stations[sn.nodes[s].station - 1];
            if (!st.marked_classes.empty())
                return std::find(st.marked_classes.begin(), st.marked_classes.end(), r + 1) != st.marked_classes.end();
            const std::size_t ist = sn.nodes[s].station;
            return ist - 1 < sn.service.size() && r < sn.service[ist - 1].size() &&
                   sn.service[ist - 1][r].type != lang::ProcessType::DISABLED;
        };
        for (std::size_t s : sources)
            for (std::size_t r = 0; r < K; ++r) {
                std::vector<std::size_t> dests;
                for (std::size_t j : queues)
                    if (R(s, r, j, r) > 0) dests.push_back(j);
                if (dests.empty() || !emits(s, r)) continue;
                if (dests.size() != 1 || std::fabs(R(s, r, dests[0], r) - 1.0) > 1e-12)
                    refuse_lowering("source " + names[s] + " splits class " + cnames[r] + " over several queues.");
                arrivals[dests[0]].push_back("src_" + names[s] + "_" + cnames[r]);
            }

        // the declared initial state, for the initial queue lengths
        qn::NetState<double> init;
        const bool has_init = ctmc::analyzer_detail::default_init_state(sn, init);

        for (std::size_t q : queues) {
            const std::size_t r = qclass[q];
            const std::size_t ist = sn.nodes[q].station;
            const qn::Station<double>& st = sn.stations[ist - 1];
            const std::string& qname = names[q];
            const std::string& cname = cnames[r];
            const std::string sched = upper(lang::sched_to_text(st.sched));
            if (sched != "FCFS" && sched != "LCFS" && sched != "SIRO" && sched != "PS")
                refuse_lowering("queue " + qname + " uses " + sched + " scheduling.");
            if (!std::isfinite(st.nservers)) refuse_lowering("queue " + qname + " has infinitely many servers.");
            const long servers = static_cast<long>(st.nservers);
            const std::optional<long> capacity =
                std::isfinite(st.cap) ? std::optional<long>(static_cast<long>(st.cap)) : std::nullopt;
            const lang::Distrib<double>& dist = sn.service[ist - 1][r];
            long initial = 0;
            const std::size_t isf = sn.stateful_index(q + 1);
            if (has_init && isf != 0 && isf <= init.local.size()) {
                const qn::Marginal<double> m = embed_detail::station_marginal(sn, ist, init.local[isf - 1]);
                initial = static_cast<long>(std::llround(m.ni));
            }
            NamedWeights route_probs;
            for (const auto& o : routes_of[q]) route_probs.push_back(std::make_pair(o.first, o.second.first));
            auto in_routes = [&](const std::string& a) {
                for (const auto& rp : route_probs)
                    if (rp.first == a) return true;
                return false;
            };
            const std::string dep = qname + ".DEP[" + cname + "]";
            const lang::ProcessType kind = declared_law(dist).type;
            Agent agent = Agent(qname, std::vector<std::string>{"n_0"}, "n_0");
            if (kind == lang::ProcessType::EXP) {
                QueueOptions o;
                o.capacity = capacity;
                o.service_rate = exp_rate(dist);
                o.servers = servers;
                o.arrivals = arrivals[q];
                o.departures = route_probs;
                o.initial = initial;
                agent = Records::queue(qname, o);
            } else if (is_ph_service(kind)) {
                if (servers != 1)
                    refuse_lowering("queue " + qname + " has phase-type service on " + std::to_string(servers) +
                                    " servers.");
                const std::vector<double> alpha = init_prob_of(dist);
                const Matrix<double>& T = dist.D0;
                const Agent clock = Records::ph_service(qname + "_service", alpha, T, route_probs);
                std::vector<std::string> inputs;
                for (const auto& rp : route_probs) inputs.push_back("svc_" + rp.first);
                bool phase = false;
                for (const Transition& t : clock.transitions()) phase = phase || t.action == "_phase";
                QueueOptions o;
                o.capacity = capacity;
                o.arrivals = arrivals[q];
                o.initial = initial;
                o.service_inputs = inputs;
                if (phase) o.service_phase = std::string("svc_phase");
                agent = Records::queue(qname, o);
                for (const Transition& t : clock.transitions())
                    relabel[clock.name() + "." + t.action] =
                        in_routes(t.action) ? dep : qname + ".PHASE[" + cname + "]";
                agents.push_back(clock);
                for (const auto& rp : route_probs) {
                    const std::optional<std::size_t> dest = route_dest(routes_of[q], rp.first);
                    Sync s;
                    s.active = Endpoint(clock.name(), rp.first);
                    s.passive.push_back(Endpoint(qname, "svc_" + rp.first));
                    if (dest) s.passive.push_back(Endpoint(names[*dest], "from_" + qname));
                    syncs.push_back(s);
                }
                if (phase) {
                    Sync s;
                    s.active = Endpoint(clock.name(), "_phase");
                    s.passive.push_back(Endpoint(qname, "svc_phase"));
                    syncs.push_back(s);
                }
            } else {
                refuse_lowering("queue " + qname + " has a " + law_name(dist) + " service.");
            }
            int drop = 0;
            for (int d : st.droprule)
                if (d != 0) {
                    drop = d;
                    break;
                }
            if (capacity && (drop == 0 || drop == static_cast<int>(lang::DropStrategy::DROP))) {
                // LINE loses a job that finds the queue full: a self-event of n_K
                const std::string full = "n_" + std::to_string(*capacity);
                std::vector<Transition> extra;
                for (const std::string& a : arrivals[q]) {
                    Transition t;
                    t.source = full;
                    t.action = a;
                    t.role = Role::Passive;
                    t.value = 1.0;
                    t.target = full;
                    extra.push_back(t);
                }
                Records::extend_queue(agent, extra);
            }
            for (const Transition& t : agent.transitions())
                if (t.role == Role::Active && in_routes(t.action)) relabel[qname + "." + t.action] = dep;
            agents.push_back(agent);
            if (kind == lang::ProcessType::EXP)
                for (const auto& o : routes_of[q])
                    if (o.second.second) {
                        Sync s;
                        s.active = Endpoint(qname, o.first);
                        s.passive.push_back(Endpoint(names[*o.second.second], "from_" + qname));
                        syncs.push_back(s);
                    }
            const auto inj = injected.find(q);
            if (inj != injected.end())
                for (std::size_t k = 0; k < inj->second.size(); ++k) {
                    Sync s;
                    s.active = inj->second[k];
                    s.passive.push_back(Endpoint(qname, "in" + std::to_string(k)));
                    syncs.push_back(s);
                }
        }

        for (std::size_t s : sources) {
            const std::string& sname = names[s];
            const std::size_t ist = sn.nodes[s].station;
            const qn::Station<double>& st = sn.stations[ist - 1];
            std::map<std::size_t, std::size_t> routed;
            std::vector<std::size_t> routed_order;
            for (std::size_t r = 0; r < K; ++r)
                for (std::size_t j : queues)
                    if (R(s, r, j, r) > 0) {
                        routed[r] = j;
                        routed_order.push_back(r);
                        break;
                    }
            if (!st.marked_classes.empty()) {
                const std::size_t carrier = st.marked_classes.front() - 1;
                const lang::Distrib<double>& proc = sn.service[ist - 1][carrier];
                std::vector<std::string> labels;
                for (std::size_t k = 0; k < st.marked_classes.size(); ++k) labels.push_back("m" + std::to_string(k));
                mam::Mmap<double> m{proc.D0, proc.D1, proc.Dmark};
                const Agent agent = Records::from_marked_map(sname, m, labels);
                for (const Transition& t : agent.transitions()) {
                    const auto it = std::find(labels.begin(), labels.end(), t.action);
                    relabel[sname + "." + t.action] =
                        it != labels.end()
                            ? sname + ".DEP[" + cnames[st.marked_classes[static_cast<std::size_t>(it - labels.begin())] - 1] + "]"
                            : sname + ".PHASE";
                }
                agents.push_back(agent);
                for (std::size_t k = 0; k < st.marked_classes.size(); ++k) {
                    const std::size_t r = st.marked_classes[k] - 1;
                    if (!routed.count(r)) continue;
                    Sync sy;
                    sy.active = Endpoint(sname, labels[k]);
                    sy.passive.push_back(Endpoint(names[routed[r]], "src_" + sname + "_" + cnames[r]));
                    syncs.push_back(sy);
                }
                continue;
            }
            for (std::size_t r : routed_order) {
                const std::size_t q = routed[r];
                if (ist - 1 >= sn.service.size() || r >= sn.service[ist - 1].size()) continue;
                const lang::Distrib<double>& dist = sn.service[ist - 1][r];
                const lang::ProcessType kind = declared_law(dist).type;
                if (kind == lang::ProcessType::DISABLED) continue;
                const std::string aname = sname + "_" + cnames[r];
                Agent agent = Agent(aname, std::vector<std::string>{"phase_0"}, "phase_0");
                if (kind == lang::ProcessType::EXP) {
                    const double rate = exp_rate(dist);
                    agent = Records::mmap(aname, Matrix<double>{{-rate}}, {{"arrival", Matrix<double>{{rate}}}});
                } else if (kind == lang::ProcessType::MMAP || kind == lang::ProcessType::MPH ||
                           kind == lang::ProcessType::BMAP) {
                    refuse_lowering("source " + sname + " declares a marked process per class; use set_marked_arrival.");
                } else if (dist.has_map()) {
                    agent = Records::mmap(aname, dist.D0, {{"arrival", dist.D1}});
                } else {
                    refuse_lowering("source " + sname + " has a " + law_name(dist) + " arrival process.");
                }
                for (const Transition& t : agent.transitions())
                    relabel[aname + "." + t.action] = t.action == "arrival" ? sname + ".DEP[" + cnames[r] + "]"
                                                                            : sname + ".PHASE[" + cnames[r] + "]";
                agents.push_back(agent);
                Sync sy;
                sy.active = Endpoint(aname, "arrival");
                sy.passive.push_back(Endpoint(names[q], "src_" + sname + "_" + cnames[r]));
                syncs.push_back(sy);
            }
        }
    }

    static std::optional<std::size_t> route_dest(const std::vector<std::pair<std::string, Route>>& routes,
                                                 const std::string& action) {
        for (const auto& o : routes)
            if (o.first == action) return o.second.second;
        return std::nullopt;
    }
};

}  // namespace detail

/**
 * A Composition of plain agents equivalent to `composition`, or itself
 * (`lower`). `lowered` is set and `labels` filled when anything was lowered.
 */
inline LoweredComposition lower(const Composition& composition) { return detail::Lowering::lower(composition); }

/**
 * Rename lowered action rows to their node-event labels, summing rows that
 * share one (`relabel_action_table`). The attributes are kept.
 */
inline ActionTable relabel_action_table(const ActionTable& table, const std::map<std::string, std::string>& mapping) {
    if (mapping.empty()) return table;
    ActionTable out;
    std::vector<std::string> order;
    std::map<std::string, double> values;
    for (const ActionRow& row : table.rows) {
        const auto it = mapping.find(row.action);
        const std::string key = it != mapping.end() ? it->second : row.action;
        if (!values.count(key)) {
            order.push_back(key);
            values[key] = row.throughput;
        } else {
            values[key] += row.throughput;
        }
    }
    for (const std::string& k : order) out.rows.push_back(ActionRow{k, values[k]});
    out.attrs = table.attrs;
    return out;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_MAM_LOWERING_H

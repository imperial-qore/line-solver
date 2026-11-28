/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_CTMC_H
#define LINE_LANG_LAL_CTMC_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the result tables every LAL solver returns, the
 * exact finite CTMC analysis (`lal/ctmc.py`, `solve_composition`) and the MDD
 * aggregation (`lal/mdd.py`, `solve_mdd`).
 *
 * The CTMC path is explicit enumeration, not a product form. The reachable
 * state space is split into closed classes whose weights are the absorption
 * probabilities from the declared initial distribution, so a reducible chain
 * is solved from its initial state rather than refused.
 *
 * Python's pandas tables with `attrs` become `StateTable` / `ActionTable`
 * (rows plus `TableAttrs`); Python diagnostic dicts become nlohmann::json.
 */

#include <algorithm>
#include <functional>
#include <map>
#include <set>
#include <optional>
#include <string>
#include <vector>

#include "json.hpp"
#include "line/api/mc/ctmc_solve.h"
#include "line/api/mdd/mdd.h"
#include "line/api/mdd/mdd_mcd.h"
#include "line/api/mdd/mdd_reachset.h"
#include "line/api/mdd/mdd_types.h"
#include "line/lang/lal/core.h"
#include "line/lang/lal/tables.h"
#include "line/util/lu.h"

namespace line {
namespace lal {

/** The `attrs` of a LAL result table. */
struct TableAttrs {
    std::string method;
    std::optional<bool> exact;
    bool truncated = false;
    std::optional<std::string> fallback_reason;
    nlohmann::json extra = nlohmann::json::object();  ///< remaining Python attrs
};

/** One row of a state table: `Agent, State, Probability`. */
struct StateRow {
    std::string agent;
    std::string state;
    double probability = 0.0;
};

/** One row of an action table: `Action, Throughput`. */
struct ActionRow {
    std::string action;
    double throughput = 0.0;
};

struct StateTable {
    std::vector<StateRow> rows;
    TableAttrs attrs;
    std::size_t size() const { return rows.size(); }
    /** Probability of one agent state; throws when absent. */
    double probability(const std::string& agent, const std::string& state) const {
        for (const StateRow& r : rows)
            if (r.agent == agent && r.state == state) return r.probability;
        throw value_error("No state row " + agent + "." + state);
    }
};

struct ActionTable {
    std::vector<ActionRow> rows;
    TableAttrs attrs;
    std::size_t size() const { return rows.size(); }
    /** Throughput of one action label; throws when absent. */
    double throughput(const std::string& action) const {
        for (const ActionRow& r : rows)
            if (r.action == action) return r.throughput;
        throw value_error("No action row " + action);
    }
};

/**
 * The result container shared by the LAL solver paths (`LALCTMCResult`,
 * the AG decomposition results, SSA). Fields a path does not produce stay at
 * their defaults.
 */
struct Result {
    std::string method = "ctmc";
    bool exact = false;
    bool truncated = false;
    std::optional<std::string> fallback_reason;
    bool converged = true;
    int iterations = 0;
    StateTable state_table;
    ActionTable action_table;
    std::vector<std::vector<std::size_t>> states;  ///< joint states (CTMC)
    std::vector<double> probabilities;              ///< joint probabilities (CTMC)
    std::optional<Compiled> compiled;
    nlohmann::json diagnostics = nlohmann::json::object();
    /** Stationary expectations of the rewards declared with `Composition::setReward`, in order. */
    std::vector<std::pair<std::string, double>> rewards;
};

/** Default dense-storage budget of the CTMC path: 256 MiB. */
static const std::size_t kDefaultMaxDenseBytes = 256u * 1024u * 1024u;

namespace detail {

/** Strongly connected components (iterative Tarjan) of a directed graph given by adjacency lists. */
inline std::vector<int> strong_components(const std::vector<std::vector<std::size_t>>& adj, int& count) {
    const std::size_t n = adj.size();
    std::vector<int> index(n, -1), low(n, 0), comp(n, -1);
    std::vector<char> on(n, 0);
    std::vector<std::size_t> stack;
    int next = 0;
    count = 0;
    for (std::size_t s = 0; s < n; ++s) {
        if (index[s] != -1) continue;
        std::vector<std::pair<std::size_t, std::size_t>> call{{s, 0}};
        index[s] = low[s] = next++;
        stack.push_back(s);
        on[s] = 1;
        while (!call.empty()) {
            const std::size_t v = call.back().first;
            std::size_t& it = call.back().second;
            if (it < adj[v].size()) {
                const std::size_t w = adj[v][it++];
                if (index[w] == -1) {
                    index[w] = low[w] = next++;
                    stack.push_back(w);
                    on[w] = 1;
                    call.push_back({w, 0});
                } else if (on[w]) {
                    low[v] = std::min(low[v], index[w]);
                }
            } else {
                if (low[v] == index[v]) {
                    while (true) {
                        const std::size_t w = stack.back();
                        stack.pop_back();
                        on[w] = 0;
                        comp[w] = count;
                        if (w == v) break;
                    }
                    ++count;
                }
                call.pop_back();
                if (!call.empty()) {
                    const std::size_t u = call.back().first;
                    low[u] = std::min(low[u], low[v]);
                }
            }
        }
    }
    return comp;
}

inline Matrix<double> submatrix(const Matrix<double>& q, const std::vector<std::size_t>& r,
                                const std::vector<std::size_t>& c) {
    Matrix<double> out(r.size(), c.size(), 0.0);
    for (std::size_t i = 0; i < r.size(); ++i)
        for (std::size_t j = 0; j < c.size(); ++j) out(i, j) = q(r[i], c[j]);
    return out;
}

}  // namespace detail

/**
 * Marginal state probabilities of every agent (`agent_state_rows`): one row
 * per local state of a hand agent; an embedded LINE model contributes one
 * agent per stateful node, whose state is the node's row of LINE's state
 * space, plus the stage agent of an embedded Environment.
 */
inline StateTable agent_state_rows(const Model& snapshot, const std::vector<std::vector<std::size_t>>& states,
                                   const std::vector<double>& probs) {
    StateTable t;
    for (std::size_t a = 0; a < snapshot.agents.size(); ++a) {
        const AgentRecord& agent = snapshot.agents[a];
        if (!agent.embedded) {
            std::vector<double> m(agent.states.size(), 0.0);
            for (std::size_t i = 0; i < states.size(); ++i) m[states[i][a]] += probs[i];
            for (std::size_t s = 0; s < agent.states.size(); ++s) t.rows.push_back({agent.name, agent.states[s], m[s]});
            continue;
        }
        EmbeddedPart& emb = *agent.embedded;
        const std::string prefix = emb.prefix().empty() ? std::string() : emb.prefix() + ".";
        if (emb.has_stages()) {
            std::map<std::size_t, double> marg;
            for (std::size_t i = 0; i < states.size(); ++i) marg[emb.stage_of(states[i][a])] += probs[i];
            const std::vector<std::string> names = emb.stage_names();
            for (const auto& kv : marg)
                t.rows.push_back({prefix + "Env", kv.first < names.size() ? names[kv.first] : std::to_string(kv.first),
                                  kv.second});
        }
        for (const auto& node : emb.node_states()) {
            std::vector<std::string> order;
            std::map<std::string, double> marg;
            for (std::size_t i = 0; i < states.size(); ++i) {
                const std::string label = emb.node_state_label(states[i][a], node.second);
                if (!marg.count(label)) order.push_back(label);
                marg[label] += probs[i];
            }
            for (const std::string& label : order) t.rows.push_back({prefix + node.first, label, marg[label]});
        }
    }
    return t;
}

/** Agent-state marginals of a joint probability vector, in the Python row order. */
inline StateTable marginal_table(const Model& snapshot, const Compiled& compiled, const std::vector<double>& probs) {
    return agent_state_rows(snapshot, compiled.states, probs);
}

/** Stationary expectation of every declared reward (`reward_values`). */
inline std::vector<std::pair<std::string, double>> reward_values(const Model& snapshot,
                                                                 const std::vector<std::vector<std::size_t>>& states,
                                                                 const std::vector<double>& probs) {
    std::vector<std::pair<std::string, double>> out;
    for (const auto& r : snapshot.rewards) {
        double v = 0.0;
        for (std::size_t i = 0; i < states.size(); ++i)
            if (probs[i] != 0) v += probs[i] * r.second(StateView(snapshot, states[i]));
        out.push_back(std::make_pair(r.first, v));
    }
    return out;
}

/** Labelled event throughputs `probs @ rowsum(event)`, hidden labels left out. */
inline ActionTable action_table(const Compiled& compiled, const std::vector<double>& probs,
                                const Model* snapshot = nullptr) {
    ActionTable t;
    for (std::size_t k = 0; k < compiled.labels.size(); ++k) {
        if (snapshot && is_hidden(*snapshot, compiled.labels[k])) continue;
        double x = 0.0;
        const Matrix<double>& E = compiled.events[k];
        for (std::size_t i = 0; i < E.rows(); ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < E.cols(); ++j) s += E(i, j);
            x += probs[i] * s;
        }
        t.rows.push_back({compiled.labels[k], x});
    }
    return t;
}

/**
 * Solve a finite composition, respecting its initial state if reducible
 * (`solve_composition`). `max_states = 0` leaves only the dense-storage bound.
 * A resource limit becomes `LINE:unsupported:StateSpace`.
 */
inline Result solve_composition(const Model& snapshot, std::size_t max_states = 0,
                                std::size_t max_dense_bytes = kDefaultMaxDenseBytes) {
    Compiled compiled;
    try {
        CompileOptions o;
        o.reachable_only = true;
        o.max_states = max_states;
        o.max_dense_bytes = max_dense_bytes;
        compiled = compile_model(snapshot, o);
    } catch (const StateSpaceLimitError& exc) {
        throw UnsupportedError(ErrorKind("StateSpace"), std::string("LAL CTMC: ") + exc.what() + ".");
    }
    const Matrix<double>& q = compiled.generator;
    const std::size_t N = compiled.states.size();
    std::set<std::size_t> seen;
    for (std::size_t i = 0; i < N; ++i)
        if (compiled.initial_distribution[i] > 0) seen.insert(i);
    std::vector<std::size_t> pending(seen.begin(), seen.end());
    for (std::size_t p = 0; p < pending.size(); ++p) {
        const std::size_t i = pending[p];
        for (std::size_t j = 0; j < N; ++j)
            if (q(i, j) > 0 && !seen.count(j)) {
                seen.insert(j);
                pending.push_back(j);
            }
    }
    const std::vector<std::size_t> reachable(seen.begin(), seen.end());
    const std::size_t R = reachable.size();
    Matrix<double> qr = detail::submatrix(q, reachable, reachable);
    std::vector<std::vector<std::size_t>> adj(R);
    for (std::size_t i = 0; i < R; ++i)
        for (std::size_t j = 0; j < R; ++j)
            if (i != j && qr(i, j) != 0) adj[i].push_back(j);
    int count = 0;
    const std::vector<int> labels = detail::strong_components(adj, count);
    // Python numbers SCCs in scipy's order; the closed classes are kept in
    // ascending order of their smallest member, which is what fixes the
    // (order-independent) result.
    std::vector<std::vector<std::size_t>> members(static_cast<std::size_t>(count));
    for (std::size_t i = 0; i < R; ++i) members[static_cast<std::size_t>(labels[i])].push_back(i);
    std::vector<std::vector<std::size_t>> closed;
    for (const auto& m : members) {
        bool out = false;
        for (std::size_t i : m)
            for (std::size_t j : adj[i])
                if (labels[j] != labels[i] && qr(i, j) > 0) out = true;
        if (!out) closed.push_back(m);
    }
    std::sort(closed.begin(), closed.end());
    std::vector<char> recurrent(R, 0);
    for (const auto& m : closed)
        for (std::size_t i : m) recurrent[i] = 1;
    std::vector<std::size_t> transient;
    for (std::size_t i = 0; i < R; ++i)
        if (!recurrent[i]) transient.push_back(i);
    std::vector<double> w0(R);
    for (std::size_t i = 0; i < R; ++i) w0[i] = compiled.initial_distribution[reachable[i]];
    Matrix<double> lu;
    std::vector<std::size_t> piv;
    if (!transient.empty()) {
        lu = detail::submatrix(qr, transient, transient);
        for (std::size_t k = 0; k < lu.size(); ++k) lu[k] = -lu[k];
        piv = lu_factor(lu);
    }
    std::vector<double> probs(N, 0.0);
    for (const auto& m : closed) {
        double weight = 0.0;
        for (std::size_t i : m) weight += w0[i];
        if (!transient.empty()) {
            std::vector<double> flow(transient.size(), 0.0);
            for (std::size_t t = 0; t < transient.size(); ++t)
                for (std::size_t i : m) flow[t] += qr(transient[t], i);
            lu_solve(lu, piv, flow);
            for (std::size_t t = 0; t < transient.size(); ++t) weight += w0[transient[t]] * flow[t];
        }
        std::vector<std::size_t> rec;
        for (std::size_t i : m) rec.push_back(reachable[i]);
        const std::vector<double> pc = mc::ctmc_solve(detail::submatrix(q, rec, rec));
        for (std::size_t k = 0; k < rec.size(); ++k) probs[rec[k]] = weight * pc[k];
    }
    Result r;
    r.method = "ctmc";
    r.states = compiled.states;
    r.probabilities = probs;
    r.state_table = agent_state_rows(snapshot, compiled.states, probs);
    r.action_table = action_table(compiled, probs, &snapshot);
    r.rewards = reward_values(snapshot, compiled.states, probs);
    // a discrete-time part: throughputs are per-step frequencies
    if (has_discrete(snapshot)) r.action_table.attrs.extra["time"] = "discrete";
    r.state_table.attrs.method = "ctmc";
    r.action_table.attrs.method = "ctmc";
    r.compiled = std::move(compiled);
    return r;
}

/** The output of `solve_mdd`: the marginal table and the MCD aggregation. */
struct MddSolution {
    StateTable table;
    mdd::MddMcdResult<double> mcd;
};

/**
 * MDD aggregation for finite active/passive compositions (`solve_mdd`). Exact
 * explicit-frontier reachability, an irreducibility check over the stored
 * edges, then the Miner-Ciardo-Donatelli level aggregation.
 */
inline MddSolution solve_mdd(const Model& snapshot, std::size_t max_states = 100000) {
    validate_model(snapshot);
    if (!snapshot.min_syncs.empty())
        throw UnsupportedError(ErrorKind("Synchronization"), "MDD has no descriptor for minimum-rate synchronization.");
    const std::vector<AgentRecord>& agents = snapshot.agents;
    const std::size_t K = agents.size();
    std::vector<int> init(K);
    for (std::size_t i = 0; i < K; ++i) {
        const AgentRecord& a = agents[i];
        if (a.initial_distribution) {
            std::size_t nz = 0, first = 0;
            for (std::size_t s = 0; s < a.initial_distribution->size(); ++s)
                if ((*a.initial_distribution)[s] != 0) {
                    if (nz == 0) first = s;
                    ++nz;
                }
            if (nz != 1) throw UnsupportedError(ErrorKind("Initial"), "LAL MDD requires deterministic initial states.");
            init[i] = static_cast<int>(first);
        } else {
            init[i] = static_cast<int>(a.state_index(a.initial));
        }
    }
    std::map<Endpoint, std::vector<Endpoint>> sync;
    for (const Sync& s : snapshot.syncs) sync[s.active] = s.passive;
    struct DenseEvent {
        std::vector<std::size_t> lev;
        std::vector<Matrix<double>> W;
        std::string label;
    };
    std::vector<DenseEvent> events;
    for (std::size_t i = 0; i < K; ++i) {
        const AgentRecord& agent = agents[i];
        std::vector<std::string> actions;
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Active && std::find(actions.begin(), actions.end(), t.action) == actions.end())
                actions.push_back(t.action);
        for (const std::string& action : actions) {
            const std::size_t n = agent.states.size();
            Matrix<double> active(n, n, 0.0);
            for (const Transition& t : agent.transitions)
                if (t.role == Role::Active && t.action == action)
                    active(agent.state_index(t.source), agent.state_index(t.target)) += t.value;
            DenseEvent ev;
            ev.lev.push_back(i);
            ev.W.push_back(active);
            ev.label = agent.name + "." + action;
            auto it = sync.find(Endpoint(agent.name, action));
            if (it != sync.end()) {
                for (const Endpoint& p : it->second) {
                    const std::size_t j = snapshot.index_of(p.first);
                    const AgentRecord& other = agents[j];
                    const std::size_t m = other.states.size();
                    Matrix<double> block(m, m, 0.0);
                    for (const Transition& t : other.transitions)
                        if (t.role == Role::Passive && t.action == p.second)
                            block(other.state_index(t.source), other.state_index(t.target)) += t.value;
                    for (std::size_t r = 0; r < m; ++r) {
                        double s = 0.0;
                        for (std::size_t c = 0; c < m; ++c) s += block(r, c);
                        for (std::size_t c = 0; c < m; ++c) block(r, c) = s > 0 ? block(r, c) / s : 0.0;
                    }
                    ev.lev.push_back(j);
                    ev.W.push_back(block);
                }
            }
            events.push_back(std::move(ev));
        }
    }
    if (events.empty()) throw UnsupportedError(ErrorKind("Structure"), "LAL MDD requires at least one active event.");

    std::size_t expanded = 0;
    auto successors = [&](const std::vector<int>& state, bool check) -> std::vector<std::vector<int>> {
        if (check) {
            ++expanded;
            if (expanded > max_states)
                throw UnsupportedError(ErrorKind("StateSpace"),
                                       "LAL MDD reachability exceeds " + std::to_string(max_states) + " states.");
        }
        std::set<std::vector<int>> result;
        for (const DenseEvent& ev : events) {
            std::vector<std::vector<int>> local;
            bool empty = false;
            for (std::size_t t = 0; t < ev.lev.size(); ++t) {
                std::vector<int> nz;
                const Matrix<double>& b = ev.W[t];
                const std::size_t row = static_cast<std::size_t>(state[ev.lev[t]]);
                for (std::size_t c = 0; c < b.cols(); ++c)
                    if (b(row, c) > 0) nz.push_back(static_cast<int>(c));
                if (nz.empty()) empty = true;
                local.push_back(nz);
            }
            if (empty) continue;
            std::vector<std::size_t> idx(local.size(), 0);
            while (true) {
                std::vector<int> target = state;
                for (std::size_t t = 0; t < local.size(); ++t) target[ev.lev[t]] = local[t][idx[t]];
                result.insert(target);
                std::size_t d = local.size();
                bool done = false;
                while (true) {
                    if (d == 0) {
                        done = true;
                        break;
                    }
                    --d;
                    if (++idx[d] < local[d].size()) break;
                    idx[d] = 0;
                }
                if (done) break;
            }
        }
        return std::vector<std::vector<int>>(result.begin(), result.end());
    };
    std::vector<int> domain(K);
    for (std::size_t i = 0; i < K; ++i) domain[i] = static_cast<int>(agents[i].states.size());
    const mdd::MDD diagram =
        mdd::mdd_reachset(domain, init, [&](const std::vector<int>& s) { return successors(s, true); });
    const std::vector<std::vector<int>> states = diagram.enumerate();
    std::map<std::vector<int>, std::size_t> lookup;
    for (std::size_t i = 0; i < states.size(); ++i) lookup[states[i]] = i;
    std::vector<std::vector<std::size_t>> adj(states.size());
    std::size_t edges = 0;
    for (std::size_t i = 0; i < states.size(); ++i)
        for (const std::vector<int>& target : successors(states[i], false)) {
            adj[i].push_back(lookup.at(target));
            if (++edges > 1000000)
                throw UnsupportedError(ErrorKind("StateSpace"), "LAL MDD irreducibility check exceeds 1000000 edges.");
        }
    int ncomp = 0;
    detail::strong_components(adj, ncomp);
    if (ncomp != 1)
        throw UnsupportedError(ErrorKind("ReducibleCTMC"), "LAL MDD currently requires an irreducible reachable chain.");
    mdd::MddDescriptor<double> desc;
    desc.K = K;
    desc.domain = domain;
    desc.init = init;
    for (const DenseEvent& ev : events) {
        mdd::MddEvent<double> e;
        e.a = ev.lev.front();
        e.b = ev.lev.back();
        e.lev = ev.lev;
        for (const Matrix<double>& w : ev.W) {
            mdd::MddLocalMatrix<double>::Builder b(w.rows());
            for (std::size_t r = 0; r < w.rows(); ++r)
                for (std::size_t c = 0; c < w.cols(); ++c) b.add(r, c, w(r, c));
            e.W.push_back(b.build());
        }
        desc.events.push_back(std::move(e));
    }
    MddSolution out;
    out.mcd = mdd::mdd_mcd(diagram.to_struct(), desc);
    for (std::size_t i = 0; i < K; ++i) {
        const std::size_t k = K - 1 - i;
        std::vector<double> marginal(agents[i].states.size(), 0.0);
        for (std::size_t r = 0; r < out.mcd.Mrows[k].size(); ++r)
            marginal[static_cast<std::size_t>(out.mcd.Mrows[k][r].second)] += out.mcd.pik[k][r];
        for (std::size_t j = 0; j < agents[i].states.size(); ++j)
            out.table.rows.push_back({agents[i].name, agents[i].states[j], marginal[j]});
    }
    return out;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_CTMC_H

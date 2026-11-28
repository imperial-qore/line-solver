/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_SSA_H
#define LINE_LANG_LAL_SSA_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): on-demand Gillespie simulation of a finite
 * composition (`lal/ssa.py`). Both the serial direct method and the next
 * reaction method walk the event kernel without building the joint state
 * space.
 *
 * The random stream is std::mt19937_64 seeded with `seed`; the Python path
 * draws from numpy's PCG64, so the two agree in distribution, not sample path.
 */

#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "line/lang/lal/ctmc.h"

namespace line {
namespace lal {

/** The SSA result (`LALSSAResult`). */
struct SSAResult {
    StateTable state_table;
    ActionTable action_table;
    long events = 0;      ///< measured events (after warm-up)
    double duration = 0;  ///< measured time; +inf when absorbed
    bool absorbed = false;
    std::string method = "ssa";
    /** Estimates of the rewards declared with `Composition::setReward`, in order. */
    std::vector<std::pair<std::string, double>> rewards;
};

namespace detail {

class SsaRng {
  public:
    explicit SsaRng(unsigned long long seed) : gen_(seed) {}
    double uniform() { return std::generate_canonical<double, 53>(gen_); }
    /** Exponential with the given mean (numpy's `exponential(scale)`). */
    double exponential(double scale) { return -std::log1p(-uniform()) * scale; }
    std::size_t choice(const std::vector<double>& p) {
        const double u = uniform();
        double c = 0.0;
        for (std::size_t i = 0; i < p.size(); ++i) {
            c += p[i];
            if (u < c) return i;
        }
        for (std::size_t i = p.size(); i-- > 0;)
            if (p[i] > 0) return i;
        return p.size() - 1;
    }

  private:
    std::mt19937_64 gen_;
};

using LocalDelta = std::vector<std::pair<std::size_t, std::size_t>>;

struct Step {
    std::vector<std::size_t> previous;
    std::vector<std::size_t> target;
    std::size_t label;
    double duration;
};

/**
 * Agents whose state each event reads (`_dependencies`): the agent named by
 * the label's prefix, plus every partner of the synchronisation keyed by its
 * active endpoint `agent.action`.
 */
inline std::vector<std::set<std::string>> ssa_dependencies(const Model& snapshot, const EventKernel& kernel) {
    std::vector<std::set<std::string>> deps(kernel.labels.size());
    for (std::size_t k = 0; k < kernel.labels.size(); ++k)
        deps[k].insert(kernel.labels[k].substr(0, kernel.labels[k].find('.')));
    for (const Sync& s : snapshot.syncs) {
        const std::size_t k = kernel.label_index(endpoint_label(s.active));
        for (const Endpoint& p : s.passive) deps[k].insert(p.first);
    }
    for (const MinSync& s : snapshot.min_syncs) {
        const std::size_t k = kernel.label_index(endpoint_label(s.active.front()));
        for (const Endpoint& e : s.active) deps[k].insert(e.first);
        for (const Endpoint& e : s.passive) deps[k].insert(e.first);
    }
    return deps;
}

/** Consecutive zero-time firings after which an immediate cycle is reported. */
static const long kImmediateCycleLimit = 1000000;

/**
 * Serial simulation of compositions with immediate, functional or embedded
 * actions (`_simulate_extended`). Immediate events fire in zero time with
 * maximal progress and priorities, as in `compile_model`; their firings are
 * counted in the throughputs but take no time. Embedded LINE models contribute
 * their own events.
 */
inline SSAResult simulate_extended(const Model& snapshot, long events, unsigned long long seed, double warmupfrac,
                                   const std::string& method) {
    if (has_discrete(snapshot))
        throw UnsupportedError(ErrorKind("Model"),
                               "SolverSSA simulates continuous time; a discrete-time composition (MarkovChain) has no "
                               "holding times to sample.");
    if (method != "ssa")
        throw UnsupportedError(ErrorKind("Method"),
                               "the next-reaction method (nrm) supports timed hand-declared agents only; use the "
                               "serial method for immediate, functional or embedded actions.");
    const Events kernel(snapshot);
    SsaRng rng(seed);
    const std::vector<AgentRecord>& agents = snapshot.agents;
    const std::size_t K = agents.size();
    std::vector<std::size_t> state(K);
    for (std::size_t i = 0; i < K; ++i)
        state[i] = agents[i].embedded ? agents[i].embedded->initial()
                   : agents[i].initial_distribution ? rng.choice(*agents[i].initial_distribution)
                                                    : agents[i].state_index(agents[i].initial);
    std::vector<std::pair<std::size_t, EmbeddedPart*>> vanishing_parts;
    for (std::size_t i = 0; i < K; ++i)
        if (agents[i].embedded && agents[i].embedded->has_vanishing())
            vanishing_parts.push_back({i, agents[i].embedded.get()});
    const long warmup = static_cast<long>(static_cast<double>(events) * warmupfrac);
    std::map<std::vector<std::size_t>, double> occupied;
    std::vector<long> counts(kernel.labels.size(), 0);
    double elapsed = 0.0;
    long measured = 0, zero_run = 0;
    bool absorbed = false;
    for (long step = 0; step < events; ++step) {
        std::vector<Event> evs;
        for (Event& e : kernel.outgoing(state))
            if (e.rate > 0) evs.push_back(std::move(e));
        if (evs.empty()) {
            absorbed = true;
            break;
        }
        bool immediate = false;
        for (const Event& e : evs) immediate = immediate || e.immediate;
        bool vanishing = immediate;
        for (const auto& vp : vanishing_parts) vanishing = vanishing || vp.second->is_vanishing(state[vp.first]);
        if (vanishing) evs = selected(evs);
        double total = 0.0;
        for (const Event& e : evs) total += e.rate;
        if (!std::isfinite(total)) throw value_error("Total enabled event rate must be finite");
        const double duration = immediate ? 0.0 : rng.exponential(1.0 / total);
        zero_run = immediate ? zero_run + 1 : 0;
        if (zero_run > kImmediateCycleLimit)
            throw UnsupportedError(ErrorKind("Model"),
                                   "the immediate actions form a cycle that never returns to a tangible state.");
        const double draw = rng.uniform() * total;
        double cumulative = 0.0;
        const Event* chosen = &evs.back();
        for (const Event& e : evs) {
            cumulative += e.rate;
            if (draw < cumulative) {
                chosen = &e;
                break;
            }
        }
        if (step >= warmup) {
            occupied[state] += duration;
            elapsed += duration;
            for (std::size_t l : chosen->labels) counts[l] += 1;
            ++measured;
        }
        state = chosen->target;
    }
    const double inf = std::numeric_limits<double>::infinity();
    if (absorbed) {
        occupied.clear();
        occupied[state] = 1.0;
        std::fill(counts.begin(), counts.end(), 0);
        elapsed = inf;
    }
    if (!absorbed && elapsed <= 0) throw value_error("SSA produced no positive measurement time");
    std::vector<std::vector<std::size_t>> states;
    std::vector<double> weights;
    for (const auto& kv : occupied) {
        states.push_back(kv.first);
        weights.push_back(absorbed ? kv.second : kv.second / elapsed);
    }
    SSAResult r;
    r.state_table = agent_state_rows(snapshot, states, weights);
    for (std::size_t k = 0; k < kernel.labels.size(); ++k)
        if (!is_hidden(snapshot, kernel.labels[k]))
            r.action_table.rows.push_back(
                {kernel.labels[k], absorbed ? 0.0 : static_cast<double>(counts[k]) / elapsed});
    r.events = measured;
    r.duration = elapsed;
    r.absorbed = absorbed;
    r.method = method;
    r.rewards = reward_values(snapshot, states, weights);
    return r;
}

}  // namespace detail

/**
 * Simulate event races without constructing the joint state space
 * (`simulate`). `method` is "ssa" (serial direct method) or "nrm".
 */
inline SSAResult simulate(const Model& snapshot, long events, unsigned long long seed, double warmupfrac = 0.0,
                          const std::string& method = "ssa") {
    if (events <= 0) throw value_error("SSA event budget must be a positive integer");
    if (!std::isfinite(warmupfrac) || !(warmupfrac >= 0 && warmupfrac < 1))
        throw value_error("warmupfrac must be in [0, 1)");
    if (!model_features(snapshot).empty() || has_discrete(snapshot))
        return detail::simulate_extended(snapshot, events, seed, warmupfrac, method);
    if (method != "ssa" && method != "nrm") throw value_error("Unknown LAL SSA method");
    const EventKernel kernel(snapshot);
    const std::size_t L = kernel.labels.size();
    detail::SsaRng rng(seed);
    const std::vector<AgentRecord>& agents = snapshot.agents;
    const std::size_t K = agents.size();
    std::vector<std::size_t> state(K);
    for (std::size_t i = 0; i < K; ++i)
        state[i] = agents[i].initial_distribution ? rng.choice(*agents[i].initial_distribution)
                                                  : agents[i].state_index(agents[i].initial);
    const long warmup = static_cast<long>(static_cast<double>(events) * warmupfrac);
    std::map<std::vector<std::size_t>, double> occupied;
    std::vector<long> counts(L, 0);
    double elapsed = 0.0;
    long measured = 0;
    long steps = 0;
    auto record = [&](const detail::Step& s) {
        if (steps >= warmup) {
            occupied[s.previous] += s.duration;
            elapsed += s.duration;
            counts[s.label] += 1;
            ++measured;
        }
        ++steps;
        state = s.target;
    };
    const double inf = std::numeric_limits<double>::infinity();
    if (method == "ssa") {
        std::vector<std::size_t> current = state;
        for (long e = 0; e < events; ++e) {
            std::vector<Move> moves;
            for (Move& m : kernel.outgoing(current))
                if (m.rate > 0) moves.push_back(std::move(m));
            double total = 0.0;
            for (const Move& m : moves) total += m.rate;
            if (!std::isfinite(total)) throw value_error("Total enabled event rate must be finite");
            if (total == 0) break;
            const double duration = rng.exponential(1.0 / total);
            const double choice = rng.uniform() * total;
            double cumulative = 0.0;
            const Move* pick = &moves.back();
            for (const Move& m : moves) {
                cumulative += m.rate;
                if (choice < cumulative) {
                    pick = &m;
                    break;
                }
            }
            record(detail::Step{current, pick->target, pick->label, duration});
            current = pick->target;
        }
    } else {
        // Next-reaction clocks with dependency-based updates. Each move is
        // cached as the local updates it makes, never as a joint target: an
        // event is refreshed only when an agent it reads changes, so a cached
        // joint target would restore stale states of other agents.
        const std::vector<std::set<std::string>> deps = detail::ssa_dependencies(snapshot, kernel);
        std::vector<long> versions(L, 0);
        std::vector<double> rates(L, 0.0), scheduled(L, inf);
        using Entry = std::tuple<double, long, std::size_t>;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;
        std::vector<std::vector<std::pair<detail::LocalDelta, double>>> groups(L);
        double time = 0.0;
        auto alternatives = [&](const std::vector<std::size_t>& current, const std::vector<bool>* selected) {
            for (std::size_t k = 0; k < L; ++k)
                if (!selected || (*selected)[k]) groups[k].clear();
            for (const Move& m : kernel.outgoing(current, selected)) {
                if (!(m.rate > 0)) continue;
                detail::LocalDelta delta;
                for (std::size_t i = 0; i < K; ++i)
                    if (current[i] != m.target[i]) delta.push_back({i, m.target[i]});
                groups[m.label].push_back({delta, m.rate});
            }
        };
        auto update = [&](std::size_t k, double new_rate, bool fired) {
            const double old_rate = rates[k], old_time = scheduled[k];
            if (!std::isfinite(new_rate)) throw value_error("Total enabled event rate must be finite");
            double new_time;
            if (new_rate == 0)
                new_time = inf;
            else if (fired || old_rate == 0)
                new_time = time + rng.exponential(1.0 / new_rate);
            else
                new_time = time + (old_rate / new_rate) * std::max(0.0, old_time - time);
            rates[k] = new_rate;
            scheduled[k] = new_time;
            versions[k] += 1;
            if (std::isfinite(new_time)) heap.push(Entry(new_time, versions[k], k));
        };
        auto total_of = [&](std::size_t k) {
            double s = 0.0;
            for (const auto& g : groups[k]) s += g.second;
            return s;
        };
        std::vector<std::size_t> current = state;
        alternatives(current, nullptr);
        for (std::size_t k = 0; k < L; ++k) update(k, total_of(k), false);
        for (long e = 0; e < events; ++e) {
            while (!heap.empty() && std::get<1>(heap.top()) != versions[std::get<2>(heap.top())]) heap.pop();
            if (heap.empty()) break;
            const Entry top = heap.top();
            heap.pop();
            const std::size_t label = std::get<2>(top);
            const double duration = std::get<0>(top) - time;
            time = std::get<0>(top);
            const auto& options = groups[label];
            const double draw = rng.uniform() * rates[label];
            double cumulative = 0.0;
            detail::LocalDelta delta = options.back().first;
            for (const auto& o : options) {
                cumulative += o.second;
                if (draw < cumulative) {
                    delta = o.first;
                    break;
                }
            }
            const std::vector<std::size_t> previous = current;
            for (const auto& d : delta) current[d.first] = d.second;
            record(detail::Step{previous, current, label, duration});
            std::set<std::string> changed;
            for (std::size_t i = 0; i < K; ++i)
                if (previous[i] != current[i]) changed.insert(agents[i].name);
            std::vector<bool> affected(L, false);
            for (std::size_t k = 0; k < L; ++k) {
                if (k == label) {
                    affected[k] = true;
                    continue;
                }
                for (const std::string& n : deps[k])
                    if (changed.count(n)) {
                        affected[k] = true;
                        break;
                    }
            }
            alternatives(current, &affected);
            for (std::size_t k = 0; k < L; ++k)
                if (affected[k]) update(k, total_of(k), k == label);
            if (heap.size() > std::max<std::size_t>(100, 4 * L)) {
                std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> fresh;
                for (std::size_t k = 0; k < L; ++k)
                    if (std::isfinite(scheduled[k])) fresh.push(Entry(scheduled[k], versions[k], k));
                heap.swap(fresh);
            }
        }
    }
    bool absorbed = false;
    if (steps < events) {
        // The limiting occupation is the reached absorbing state; every
        // preceding event has zero long-run throughput.
        occupied.clear();
        occupied[state] = 1.0;
        std::fill(counts.begin(), counts.end(), 0);
        elapsed = inf;
        absorbed = true;
    }
    if (!absorbed && elapsed <= 0) throw value_error("SSA produced no positive measurement time");
    SSAResult r;
    for (std::size_t i = 0; i < K; ++i)
        for (std::size_t s = 0; s < agents[i].states.size(); ++s) {
            double p = 0.0;
            for (const auto& kv : occupied)
                if (kv.first[i] == s) p += absorbed ? kv.second : kv.second / elapsed;
            r.state_table.rows.push_back({agents[i].name, agents[i].states[s], p});
        }
    for (std::size_t k = 0; k < L; ++k)
        if (!is_hidden(snapshot, kernel.labels[k]))
            r.action_table.rows.push_back(
                {kernel.labels[k], absorbed ? 0.0 : static_cast<double>(counts[k]) / elapsed});
    r.events = measured;
    r.duration = elapsed;
    r.absorbed = absorbed;
    r.method = method;
    std::vector<std::vector<std::size_t>> visited;
    std::vector<double> weights;
    for (const auto& kv : occupied) {
        visited.push_back(kv.first);
        weights.push_back(absorbed ? kv.second : kv.second / elapsed);
    }
    r.rewards = reward_values(snapshot, visited, weights);
    return r;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_SSA_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_AG_H
#define LINE_LANG_LAL_AG_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the agent-based (AG) decompositions of a finite
 * composition, ported from the native Python `solver_ag/lal_rcat.py`,
 * `lal_certificate.py`, `lal_meanfield.py` and `lal_grouped.py`.
 *
 *  - `rcat_solve` (`inap` / `inaprc`): the finite-agent RCAT reversed-rate
 *    fixed point. An approximation unless certified.
 *  - `certify` / `certify_result`: a bounded exact-arithmetic RCAT
 *    certificate. Every computation is in `Rational` on the exact binary value
 *    of each double (Python `Fraction.from_float`); candidate rates come from
 *    `limit_denominator`, implemented as Python's `Fraction.limit_denominator`.
 *  - `meanfield_solve`: independent local marginals with the expected-minimum
 *    rule for minimum-rate synchronisation.
 *  - `grouped_solve`: exact within user groups, mean-field across them.
 *  - `compare_with_ctmc`: the numerical comparison against the exact CTMC.
 *
 * Python's pandas `attrs` keys beyond the named `TableAttrs` fields
 * (converged, rcat_residual, product_form_certified, groups,
 * fixed_point_residual) are carried in `TableAttrs::extra` under the same
 * names; `diagnostics` holds exactly Python's diagnostics dict.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"
#include "line/api/mc/ctmc_solve.h"
#include "line/lang/lal/core.h"
#include "line/lang/lal/ctmc.h"
#include "line/num/number.h"

namespace line {
namespace lal {

/** One group's joint distribution (`diagnostics['group_distributions']`). */
struct GroupDistribution {
    std::vector<std::string> agents;               ///< agent names, in group order
    std::vector<std::vector<std::size_t>> states;  ///< local state indices per agent
    std::vector<double> probabilities;
};

/**
 * The result of an AG decomposition (`LALRCATResult`, `LALMeanFieldResult`,
 * `LALGroupedResult`). The CTMC path returns the same type with only the
 * `Result` fields set.
 */
struct AGResult : Result {
    std::vector<double> reversed_rates;  ///< RCAT effective rates, one per synchronisation
    double rcat_residual = 0.0;
    double residual = 0.0;               ///< mean-field / grouped fixed-point residual
    std::optional<std::vector<GroupDistribution>> group_distributions;

    AGResult() = default;
    explicit AGResult(const Result& r) : Result(r) {}
};

namespace detail {

inline const double kInf = std::numeric_limits<double>::infinity();

/** Exact rational value of a binary double (Python `Fraction.from_float`). */
inline Rational exact_rational(double x) {
    if (!std::isfinite(x)) throw value_error("Cannot convert a non-finite float to a rational");
    if (x == 0.0) return Rational(0);
    int e = 0;
    const double m = std::frexp(x, &e);
    const long long mant = static_cast<long long>(std::ldexp(m, 53));
    const int exp2 = e - 53;
    BigInt num(mant);
    if (exp2 >= 0) return Rational(BigInt(num << exp2));
    return Rational(num, BigInt(BigInt(1) << (-exp2)));
}

inline double to_double(const Rational& r) { return r.convert_to<double>(); }

inline BigInt floor_div(const BigInt& n, const BigInt& d) {
    BigInt q = n / d;
    if ((n % d != 0) && ((n < 0) != (d < 0))) q -= 1;
    return q;
}

/** Python `Fraction.limit_denominator`. */
inline Rational limit_denominator(const Rational& x, const BigInt& max_denominator) {
    if (max_denominator < 1) throw value_error("max_denominator should be at least 1");
    const BigInt num = boost::multiprecision::numerator(x);
    const BigInt den = boost::multiprecision::denominator(x);
    if (den <= max_denominator) return x;
    BigInt p0 = 0, q0 = 1, p1 = 1, q1 = 0;
    BigInt n = num, d = den;
    while (true) {
        const BigInt a = floor_div(n, d);
        const BigInt q2 = q0 + a * q1;
        if (q2 > max_denominator) break;
        const BigInt np1 = p0 + a * p1;
        p0 = p1;
        q0 = q1;
        p1 = np1;
        q1 = q2;
        const BigInt nd = n - a * d;
        n = d;
        d = nd;
    }
    const BigInt k = floor_div(max_denominator - q0, q1);
    const Rational bound1(BigInt(p0 + k * p1), BigInt(q0 + k * q1));
    const Rational bound2(p1, q1);
    const Rational e2 = abs(Rational(bound2 - x));
    const Rational e1 = abs(Rational(bound1 - x));
    return e2 <= e1 ? bound2 : bound1;
}

inline std::size_t bit_length(const BigInt& v) {
    if (v == 0) return 0;
    const BigInt a = v < 0 ? BigInt(-v) : v;
    return static_cast<std::size_t>(boost::multiprecision::msb(a)) + 1;
}

/** One strongly connected class over the nonzero off-diagonal entries. */
inline bool irreducible(const Matrix<double>& m) {
    const std::size_t n = m.rows();
    std::vector<std::vector<std::size_t>> adj(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            if (i != j && m(i, j) != 0) adj[i].push_back(j);
    int count = 0;
    strong_components(adj, count);
    return count == 1;
}

/** Stationary vector of the generator with off-diagonal rates `off`; refuses a reducible chain. */
inline std::vector<double> local_stationary(Matrix<double> off, const std::string& refusal) {
    const std::size_t n = off.rows();
    for (std::size_t i = 0; i < n; ++i) off(i, i) = 0.0;
    if (!irreducible(off)) throw UnsupportedError(ErrorKind("ReducibleCTMC"), refusal);
    for (std::size_t i = 0; i < n; ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < n; ++j) s += off(i, j);
        off(i, i) = -s;
    }
    return mc::ctmc_solve(off);
}

inline std::vector<std::string> active_actions(const AgentRecord& agent) {
    std::vector<std::string> out;
    for (const Transition& t : agent.transitions)
        if (t.role == Role::Active && std::find(out.begin(), out.end(), t.action) == out.end())
            out.push_back(t.action);
    return out;
}

inline Matrix<double> block_of(const AgentRecord& agent, const std::string& action, Role role) {
    const std::size_t n = agent.states.size();
    Matrix<double> b(n, n, 0.0);
    for (const Transition& t : agent.transitions)
        if (t.role == role && t.action == action) b(agent.state_index(t.source), agent.state_index(t.target)) += t.value;
    return b;
}

inline nlohmann::json endpoint_json(const Endpoint& e) { return nlohmann::json::array({e.first, e.second}); }

inline std::string join_label(const nlohmann::json& e) {
    return e[0].get<std::string>() + "." + e[1].get<std::string>();
}

inline nlohmann::json vec_json(const std::vector<double>& v) {
    nlohmann::json a = nlohmann::json::array();
    for (double x : v) a.push_back(x);
    return a;
}

inline double l1_diff(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += std::abs(a[i] - b[i]);
    return s;
}

inline std::vector<double> rowvec_mul(const std::vector<double>& p, const Matrix<double>& m) {
    std::vector<double> out(m.cols(), 0.0);
    for (std::size_t i = 0; i < m.rows(); ++i)
        for (std::size_t j = 0; j < m.cols(); ++j) out[j] += p[i] * m(i, j);
    return out;
}

/** Row-normalise a block; returns the row totals. */
inline std::vector<double> normalise_rows(Matrix<double>& b) {
    std::vector<double> totals(b.rows(), 0.0);
    for (std::size_t i = 0; i < b.rows(); ++i) {
        for (std::size_t j = 0; j < b.cols(); ++j) totals[i] += b(i, j);
        for (std::size_t j = 0; j < b.cols(); ++j) b(i, j) = totals[i] > 0 ? b(i, j) / totals[i] : 0.0;
    }
    return totals;
}

inline nlohmann::json group_json(const std::vector<GroupDistribution>& groups) {
    nlohmann::json out = nlohmann::json::array();
    for (const GroupDistribution& g : groups)
        out.push_back({{"agents", g.agents}, {"states", g.states}, {"probabilities", g.probabilities}});
    return out;
}

inline void check_iteration(double tol, long max_iter, const std::string& what) {
    if (!std::isfinite(tol) || tol <= 0 || max_iter <= 0)
        throw value_error(what + " tolerance and maximum iterations must be positive");
}

}  // namespace detail

/** The lowering of a minimum-rate synchronisation (`_lower_minimum`). */
struct Lowering {
    std::optional<Model> model;  ///< nullopt when lowering is impossible
    std::string reason;          ///< why, when `model` is nullopt
    nlohmann::json transformations = nlohmann::json::array();
};

/** Lower a provably dominated minimum without changing its event law (`_lower_minimum`). */
inline Lowering lower_minimum(const Model& snapshot) {
    Lowering out;
    Model lowered = snapshot;
    for (const MinSync& ms : snapshot.min_syncs) {
        std::vector<std::vector<Rational>> rates;
        for (const Endpoint& ep : ms.active) {
            const AgentRecord& agent = snapshot.agents[snapshot.index_of(ep.first)];
            std::vector<Rational> totals;
            for (const std::string& state : agent.states) {
                Rational s(0);
                for (const Transition& t : agent.transitions)
                    if (t.role == Role::Active && t.action == ep.second && t.source == state)
                        s += detail::exact_rational(t.value);
                totals.push_back(s);
            }
            for (const Rational& v : totals)
                if (v <= 0) {
                    out.reason = "AG minimum-rate lowering requires each supplier to be enabled in every state.";
                    return out;
                }
            rates.push_back(totals);
        }
        std::optional<std::size_t> bottleneck;
        for (std::size_t i = 0; i < rates.size() && !bottleneck; ++i) {
            const Rational mx = *std::max_element(rates[i].begin(), rates[i].end());
            bool ok = true;
            for (std::size_t j = 0; j < rates.size(); ++j)
                if (j != i && !(mx <= *std::min_element(rates[j].begin(), rates[j].end()))) ok = false;
            if (ok) bottleneck = i;
        }
        if (!bottleneck) {
            out.reason =
                "AG minimum-rate lowering requires one supplier to be the bottleneck in every combination of local states.";
            return out;
        }
        const Endpoint trigger = ms.active[*bottleneck];
        std::vector<Endpoint> others;
        for (std::size_t i = 0; i < ms.active.size(); ++i)
            if (i != *bottleneck) others.push_back(ms.active[i]);
        for (const Endpoint& ep : others) {
            AgentRecord& agent = lowered.agents[lowered.index_of(ep.first)];
            std::vector<Transition> kept;
            for (const Transition& t : agent.transitions) {
                const bool member = t.action == ep.second && t.role == Role::Active;
                if (member && t.value == 0) continue;
                Transition c = t;
                if (member) c.role = Role::Passive;
                kept.push_back(c);
            }
            agent.transitions = kept;
        }
        Sync s;
        s.active = trigger;
        s.passive = others;
        s.passive.insert(s.passive.end(), ms.passive.begin(), ms.passive.end());
        lowered.syncs.push_back(s);
        nlohmann::json others_json = nlohmann::json::array();
        for (const Endpoint& e : others) others_json.push_back(detail::endpoint_json(e));
        out.transformations.push_back({{"type", "dominated_minimum"},
                                       {"active", detail::endpoint_json(trigger)},
                                       {"event_label", detail::endpoint_json(ms.active.front())},
                                       {"other_suppliers", others_json}});
    }
    lowered.min_syncs.clear();
    out.model = lowered;
    return out;
}

/** A support answer: `(ok, reason)`. */
struct Support {
    bool ok = true;
    std::optional<std::string> reason;
};

/** Decomposition constraints checked without a global state space (`structural_support`). */
inline Support structural_support(const Model& original, const std::string& method = "inaprc") {
    validate_model(original);
    const Lowering low = lower_minimum(original);
    if (!low.model) return {false, low.reason};
    const Model& snapshot = *low.model;
    for (const Sync& s : snapshot.syncs)
        for (const Endpoint& p : s.passive) {
            const AgentRecord& agent = snapshot.agents[snapshot.index_of(p.first)];
            std::set<std::string> enabled;
            for (const Transition& t : agent.transitions)
                if (t.role == Role::Passive && t.action == p.second && t.value > 0) enabled.insert(t.source);
            for (const std::string& st : agent.states)
                if (!enabled.count(st))
                    return {false, "SolverAG LAL " + method + " requires " + p.first + "." + p.second +
                                       " to be enabled in every state; use the finite CTMC path for blocking interactions."};
        }
    for (const AgentRecord& agent : snapshot.agents) {
        const std::size_t n = agent.states.size();
        Matrix<double> g(n, n, 0.0);
        for (const Transition& t : agent.transitions)
            if (t.value > 0 && t.source != t.target) g(agent.state_index(t.source), agent.state_index(t.target)) = 1;
        if (!detail::irreducible(g))
            return {false, "SolverAG LAL " + method + " requires an irreducible isolated agent; " + agent.name +
                               " is structurally reducible."};
    }
    return {true, std::nullopt};
}

/** The certificate's conservative structural prerequisites (`certificate_support`). */
inline Support certificate_support(const Model& original) {
    const Lowering low = lower_minimum(original);
    if (!low.model) return {false, low.reason};
    const Model& snapshot = *low.model;
    bool large = snapshot.syncs.size() > 12;
    for (const AgentRecord& a : snapshot.agents)
        if (a.states.size() > 12) large = true;
    if (large) return {false, std::string("Certificate supports at most 12 actions and 12 states per finite agent.")};
    std::set<Endpoint> synced;
    for (const Sync& s : snapshot.syncs) synced.insert(s.active);
    for (const AgentRecord& agent : snapshot.agents) {
        const std::size_t n = agent.states.size();
        Matrix<double> g(n, n, 0.0);
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Active && !synced.count(Endpoint(agent.name, t.action)) && t.source != t.target &&
                t.value > 0)
                g(agent.state_index(t.source), agent.state_index(t.target)) = 1;
        if (!detail::irreducible(g)) {
            double prod = 1.0;
            for (const AgentRecord& a : snapshot.agents) prod *= static_cast<double>(a.states.size());
            if (prod > 10000)
                return {false, std::string("Autonomous transitions are not irreducible and full reachability "
                                           "exceeds the 10000-state certificate limit.")};
        }
    }
    return {true, std::nullopt};
}

/** Whether one initial state reaches the whole Cartesian space (`full_reachability`). */
inline Support full_reachability(const Model& snapshot, std::size_t limit = 10000) {
    std::size_t count = 1;
    bool over = false;
    for (const AgentRecord& a : snapshot.agents) {
        count *= a.states.size();
        if (count > limit) over = true;
    }
    if (over)
        return {false, "Full Cartesian reachability exceeds the " + std::to_string(limit) + "-state certificate limit."};
    EventKernel kernel(snapshot);
    std::vector<std::size_t> initial;
    for (const AgentRecord& a : snapshot.agents) initial.push_back(a.state_index(a.initial));
    std::set<std::vector<std::size_t>> seen{initial};
    std::vector<std::vector<std::size_t>> frontier{initial};
    for (std::size_t f = 0; f < frontier.size(); ++f) {
        const std::vector<Move> moves = kernel.outgoing(frontier[f]);
        for (const Move& m : moves)
            if (m.rate > 0 && !seen.count(m.target)) {
                seen.insert(m.target);
                frontier.push_back(m.target);
            }
    }
    if (seen.size() != count)
        return {false, "Only " + std::to_string(seen.size()) + " of " + std::to_string(count) +
                           " Cartesian states are reachable; global irreducibility was not established."};
    return {true, std::nullopt};
}

namespace detail {

typedef std::vector<std::vector<Rational>> RMatrix;

/** Exact stationary vector of a rational generator, or nullopt (`_stationary`). */
inline std::optional<std::vector<Rational>> exact_stationary(const RMatrix& q) {
    const std::size_t n = q.size();
    RMatrix m;
    for (std::size_t i = 0; i + 1 < n; ++i) {
        std::vector<Rational> row;
        for (std::size_t j = 0; j < n; ++j) row.push_back(q[j][i]);
        row.push_back(Rational(0));
        m.push_back(row);
    }
    m.push_back(std::vector<Rational>(n + 1, Rational(1)));
    for (std::size_t col = 0; col < n; ++col) {
        std::optional<std::size_t> pivot;
        for (std::size_t i = col; i < n; ++i)
            if (m[i][col] != 0) {
                pivot = i;
                break;
            }
        if (!pivot) return std::nullopt;
        std::swap(m[col], m[*pivot]);
        const Rational scale = m[col][col];
        for (Rational& v : m[col]) v /= scale;
        for (std::size_t row = 0; row < n; ++row) {
            if (row == col) continue;
            const Rational s = m[row][col];
            if (s != 0)
                for (std::size_t j = 0; j <= n; ++j) m[row][j] -= s * m[col][j];
        }
        for (const auto& row : m)
            for (const Rational& v : row)
                if (bit_length(BigInt(boost::multiprecision::numerator(v))) > 4096 ||
                    bit_length(BigInt(boost::multiprecision::denominator(v))) > 4096)
                    return std::nullopt;
    }
    std::vector<Rational> result;
    for (const auto& row : m) result.push_back(row[n]);
    for (const Rational& v : result)
        if (!(v > 0)) return std::nullopt;
    return result;
}

}  // namespace detail

/** A successful RCAT certificate. */
struct Certificate {
    std::vector<Rational> rates;
    std::vector<std::vector<Rational>> marginals;
    std::string irreducibility;  ///< "autonomous" or "full_reachability"
};

/** Try a bounded exact certificate; failure is not a counterexample (`certify`). */
inline std::pair<std::optional<Certificate>, std::string> certify(const Model& snapshot,
                                                                 const std::vector<double>& estimated_rates,
                                                                 double tol) {
    typedef std::pair<std::optional<Certificate>, std::string> Out;
    const std::vector<AgentRecord>& agents = snapshot.agents;
    bool large = !snapshot.min_syncs.empty() || snapshot.syncs.size() > 12;
    for (const AgentRecord& a : agents)
        if (a.states.size() > 12) large = true;
    if (large) return Out(std::nullopt, "Certificate supports at most 12 actions and 12 states per finite agent.");
    std::set<Endpoint> active_synced;
    for (const Sync& s : snapshot.syncs) active_synced.insert(s.active);
    std::vector<detail::RMatrix> local;
    bool autonomous = true;
    for (const AgentRecord& agent : agents) {
        const std::size_t n = agent.states.size();
        detail::RMatrix l(n, std::vector<Rational>(n, Rational(0)));
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Active && !active_synced.count(Endpoint(agent.name, t.action)))
                l[agent.state_index(t.source)][agent.state_index(t.target)] += detail::exact_rational(t.value);
        Matrix<double> g(n, n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) g(i, j) = (i != j && l[i][j] > 0) ? 1.0 : 0.0;
        if (!detail::irreducible(g)) autonomous = false;
        local.push_back(l);
    }
    struct RAction {
        std::size_t ai;
        detail::RMatrix active;
        std::vector<std::pair<std::size_t, detail::RMatrix>> partners;
    };
    std::vector<RAction> actions;
    for (const Sync& s : snapshot.syncs) {
        RAction act;
        act.ai = snapshot.index_of(s.active.first);
        auto build = [&](std::size_t k, const std::string& label, Role role) -> detail::RMatrix {
            const AgentRecord& a = agents[k];
            const std::size_t n = a.states.size();
            detail::RMatrix b(n, std::vector<Rational>(n, Rational(0)));
            for (const Transition& t : a.transitions)
                if (t.role == role && t.action == label)
                    b[a.state_index(t.source)][a.state_index(t.target)] += detail::exact_rational(t.value);
            return b;
        };
        act.active = build(act.ai, s.active.second, Role::Active);
        for (const Endpoint& p : s.passive) {
            const std::size_t k = snapshot.index_of(p.first);
            detail::RMatrix b = build(k, p.second, Role::Passive);
            for (auto& row : b) {
                Rational total(0);
                for (const Rational& v : row) total += v;
                if (total <= 0) return Out(std::nullopt, "A passive action is disabled.");
                for (Rational& v : row) v /= total;
            }
            act.partners.push_back({k, b});
        }
        actions.push_back(std::move(act));
    }
    std::vector<std::vector<Rational>> candidates;
    for (double value : estimated_rates) {
        if (!std::isfinite(value) || value <= 0) return Out(std::nullopt, "A positive finite reversed rate is required.");
        std::vector<Rational> values;
        const Rational exact = detail::exact_rational(value);
        for (long den : {1L, 10L, 100L, 1000L, 10000L, 100000L, 1000000L}) {
            const Rational x = detail::limit_denominator(exact, BigInt(den));
            if (x > 0 && std::abs(detail::to_double(x) - value) <= std::max(10 * tol, 1e-12) &&
                std::find(values.begin(), values.end(), x) == values.end())
                values.push_back(x);
        }
        if (values.empty()) return Out(std::nullopt, "No bounded rational rate candidate matches the fixed point.");
        candidates.push_back(values);
    }
    // itertools.product order: the last factor varies fastest.
    std::vector<std::size_t> idx(candidates.size(), 0);
    bool exhausted = false;
    for (std::size_t attempt = 0; !exhausted; ++attempt) {
        if (attempt >= 128) return Out(std::nullopt, "Rational-rate candidate search exceeds its limit.");
        std::vector<Rational> rates;
        for (std::size_t c = 0; c < candidates.size(); ++c) rates.push_back(candidates[c][idx[c]]);
        // advance for the next attempt
        {
            std::size_t d = idx.size();
            exhausted = true;
            while (d > 0) {
                --d;
                if (++idx[d] < candidates[d].size()) {
                    exhausted = false;
                    break;
                }
                idx[d] = 0;
            }
        }
        std::vector<std::vector<Rational>> marginals;
        for (std::size_t k = 0; k < agents.size(); ++k) {
            const std::size_t n = agents[k].states.size();
            detail::RMatrix off = local[k];
            for (std::size_t r = 0; r < actions.size(); ++r) {
                if (actions[r].ai == k)
                    for (std::size_t i = 0; i < n; ++i)
                        for (std::size_t j = 0; j < n; ++j) off[i][j] += actions[r].active[i][j];
                for (const auto& pp : actions[r].partners)
                    if (pp.first == k)
                        for (std::size_t i = 0; i < n; ++i)
                            for (std::size_t j = 0; j < n; ++j) off[i][j] += rates[r] * pp.second[i][j];
            }
            for (std::size_t i = 0; i < n; ++i) {
                off[i][i] = 0;
                Rational s(0);
                for (std::size_t j = 0; j < n; ++j) s += off[i][j];
                off[i][i] = -s;
            }
            const std::optional<std::vector<Rational>> pi = detail::exact_stationary(off);
            if (!pi) break;
            marginals.push_back(*pi);
        }
        if (marginals.size() != agents.size()) continue;
        bool balanced = true;
        for (std::size_t r = 0; r < actions.size() && balanced; ++r) {
            const detail::RMatrix& act = actions[r].active;
            const std::vector<Rational>& m = marginals[actions[r].ai];
            for (std::size_t j = 0; j < act.size() && balanced; ++j) {
                Rational s(0);
                for (std::size_t i = 0; i < act.size(); ++i) s += m[i] * act[i][j];
                if (s != rates[r] * m[j]) balanced = false;
            }
        }
        if (!balanced) continue;
        // Multi-way product balance has cross terms for passive marginals.
        // Requiring all but at most one passive kernel to preserve its local
        // marginal makes every such cross term vanish exactly.
        bool valid = true;
        for (const RAction& act : actions) {
            int noninvariant = 0;
            for (const auto& pp : act.partners) {
                const std::vector<Rational>& m = marginals[pp.first];
                const detail::RMatrix& P = pp.second;
                bool moved = false;
                for (std::size_t j = 0; j < P.size() && !moved; ++j) {
                    Rational s(0);
                    for (std::size_t i = 0; i < P.size(); ++i) s += m[i] * P[i][j];
                    if (s != m[j]) moved = true;
                }
                if (moved) ++noninvariant;
            }
            if (noninvariant > 1) {
                valid = false;
                break;
            }
        }
        if (!valid) continue;
        if (!autonomous) {
            const Support connected = full_reachability(snapshot);
            if (!connected.ok) return Out(std::nullopt, *connected.reason);
        }
        // Positive product-form stationary mass and full reachability from
        // one state imply that the finite global chain is irreducible.
        Certificate c;
        c.rates = rates;
        c.marginals = marginals;
        c.irreducibility = autonomous ? "autonomous" : "full_reachability";
        return Out(c, std::string());
    }
    return Out(std::nullopt, "No candidate satisfies the exact reversed-rate and multi-party balance conditions.");
}

/**
 * Finite-agent RCAT fixed point (`lal_rcat.solve_composition`), method `inap`
 * or `inaprc`. Passive actions must be enabled in every local state.
 */
inline AGResult rcat_solve(const Model& original, double tol = 1e-4, long max_iter = 100,
                           const std::string& method = "inaprc") {
    validate_model(original);
    if (method != "inap" && method != "inaprc") throw value_error("finite LAL RCAT method must be inap or inaprc");
    const Support support = structural_support(original, method);
    if (!support.ok) throw UnsupportedError(ErrorKind("Synchronization"), *support.reason);
    const Lowering low = lower_minimum(original);
    const Model& snapshot = *low.model;
    std::map<std::string, std::string> renames;
    for (const auto& t : low.transformations) renames[detail::join_label(t["active"])] = detail::join_label(t["event_label"]);
    auto rename = [&](const std::string& l) {
        auto it = renames.find(l);
        return it == renames.end() ? l : it->second;
    };
    detail::check_iteration(tol, max_iter, "RCAT");
    const std::vector<AgentRecord>& agents = snapshot.agents;
    const std::size_t K = agents.size();
    std::set<Endpoint> active_synced;
    for (const Sync& s : snapshot.syncs) active_synced.insert(s.active);
    std::vector<Matrix<double>> local;
    for (const AgentRecord& agent : agents) {
        const std::size_t n = agent.states.size();
        Matrix<double> l(n, n, 0.0);
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Active && !active_synced.count(Endpoint(agent.name, t.action)))
                l(agent.state_index(t.source), agent.state_index(t.target)) += t.value;
        local.push_back(l);
    }
    struct Act {
        std::size_t ai;
        std::vector<std::pair<std::size_t, Matrix<double>>> partners;
        Matrix<double> active;
        std::string label;
    };
    std::vector<Act> actions;
    for (const Sync& s : snapshot.syncs) {
        Act a;
        a.ai = snapshot.index_of(s.active.first);
        a.active = detail::block_of(agents[a.ai], s.active.second, Role::Active);
        for (const Endpoint& p : s.passive) {
            const std::size_t pi = snapshot.index_of(p.first);
            Matrix<double> m = detail::block_of(agents[pi], p.second, Role::Passive);
            const std::vector<double> totals = detail::normalise_rows(m);
            for (double t : totals)
                if (t <= 0)
                    throw UnsupportedError(ErrorKind("Blocking"), p.first + "." + p.second + " must be enabled in every state.");
            a.partners.push_back({pi, m});
        }
        a.label = rename(endpoint_label(s.active));
        actions.push_back(std::move(a));
    }
    auto stationary = [&](const std::vector<double>& rates) {
        std::vector<std::vector<double>> results;
        for (std::size_t k = 0; k < K; ++k) {
            Matrix<double> off = local[k];
            for (std::size_t r = 0; r < actions.size(); ++r) {
                const Act& a = actions[r];
                if (a.ai == k)
                    for (std::size_t i = 0; i < off.size(); ++i) off[i] += a.active[i];
                for (const auto& pp : a.partners)
                    if (pp.first == k)
                        for (std::size_t i = 0; i < off.size(); ++i) off[i] += rates[r] * pp.second[i];
            }
            results.push_back(detail::local_stationary(
                off, "SolverAG LAL " + method + " requires an irreducible isolated agent; " + agents[k].name +
                         " is reducible."));
        }
        return results;
    };
    std::vector<double> rates(actions.size(), 1.0);
    bool converged = actions.empty();
    long iterations = 0;
    double diff = 0.0;
    std::vector<std::vector<double>> marginals = stationary(rates);
    if (!actions.empty()) {
        for (iterations = 1; iterations <= max_iter; ++iterations) {
            std::vector<double> new_rates;
            for (const Act& a : actions) {
                const std::vector<double>& m = marginals[a.ai];
                const std::vector<double> incoming = detail::rowvec_mul(m, a.active);
                double new_rate = 0.0;
                if (method == "inaprc") {
                    for (double x : incoming) new_rate += x;
                } else {
                    double sum = 0.0;
                    std::size_t cnt = 0;
                    for (std::size_t j = 0; j < incoming.size(); ++j) {
                        double col = 0.0;
                        for (std::size_t i = 0; i < a.active.rows(); ++i) col += a.active(i, j);
                        if (col > 0 && m[j] > 0 && incoming[j] > 0) {
                            sum += incoming[j] / m[j];
                            ++cnt;
                        }
                    }
                    new_rate = cnt ? sum / static_cast<double>(cnt) : 0.0;
                }
                new_rates.push_back(new_rate);
            }
            const std::vector<std::vector<double>> next = stationary(new_rates);
            double dr = 0.0, dm = 0.0;
            for (std::size_t r = 0; r < rates.size(); ++r) dr = std::max(dr, std::abs(new_rates[r] - rates[r]));
            for (std::size_t k = 0; k < K; ++k) dm = std::max(dm, detail::l1_diff(next[k], marginals[k]));
            diff = std::max(dr, dm);
            rates = new_rates;
            marginals = next;
            if (diff <= tol) {
                converged = true;
                break;
            }
        }
        if (iterations > max_iter) iterations = max_iter;
    }
    double residual = 0.0;
    for (std::size_t r = 0; r < actions.size(); ++r) {
        const std::vector<double>& m = marginals[actions[r].ai];
        const std::vector<double> in = detail::rowvec_mul(m, actions[r].active);
        double s = 0.0;
        for (std::size_t j = 0; j < in.size(); ++j) s += std::abs(in[j] - rates[r] * m[j]);
        residual = std::max(residual, s);
    }
    nlohmann::json action_diag = nlohmann::json::array();
    bool pairwise = true;
    for (std::size_t r = 0; r < actions.size(); ++r) {
        const Act& a = actions[r];
        if (a.partners.size() != 1) pairwise = false;
        const std::vector<double>& m = marginals[a.ai];
        const std::vector<double> in = detail::rowvec_mul(m, a.active);
        std::vector<double> rev(in.size());
        bool finite = true;
        for (std::size_t j = 0; j < in.size(); ++j) {
            rev[j] = m[j] > 0 ? in[j] / m[j] : std::numeric_limits<double>::quiet_NaN();
            if (!std::isfinite(rev[j])) finite = false;
        }
        double rres = detail::kInf;
        if (finite) {
            rres = 0.0;
            for (double x : rev) rres = std::max(rres, std::abs(x - rates[r]));
        }
        nlohmann::json passive_agents = nlohmann::json::array();
        for (const auto& pp : a.partners) passive_agents.push_back(agents[pp.first].name);
        action_diag.push_back({{"action", a.label},
                               {"active_agent", agents[a.ai].name},
                               {"passive_agent", a.partners.size() == 1 ? nlohmann::json(agents[a.partners[0].first].name)
                                                                        : nlohmann::json(nullptr)},
                               {"passive_agents", passive_agents},
                               {"effective_rate", rates[r]},
                               {"reversed_rates_by_state", detail::vec_json(rev)},
                               {"reversed_rate_residual", rres}});
    }
    nlohmann::json autonomous = nlohmann::json::object();
    for (std::size_t k = 0; k < K; ++k) autonomous[agents[k].name] = detail::irreducible(local[k]);
    AGResult res;
    res.method = method;
    res.exact = false;
    res.converged = converged;
    res.iterations = static_cast<int>(iterations);
    res.reversed_rates = rates;
    res.rcat_residual = residual;
    // Both structural flags hold whenever this point is reached: structural_support
    // refused the model above otherwise, so they record that gate.
    res.diagnostics = {{"structural_conditions",
                        {{"pairwise", pairwise}, {"passive_always_enabled", true}, {"isolated_agents_irreducible", true}}},
                       {"transformations", low.transformations},
                       {"autonomous_irreducible", autonomous},
                       {"actions", action_diag},
                       {"fixed_point_change", diff},
                       {"product_form_certified", false},
                       {"certificate_reason",
                        "Numerical residuals alone do not establish all product-form conditions or global uniqueness."}};
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t j = 0; j < agents[k].states.size(); ++j)
            res.state_table.rows.push_back({agents[k].name, agents[k].states[j], marginals[k][j]});
    std::map<std::string, double> by_label;
    for (std::size_t k = 0; k < K; ++k)
        for (const std::string& label : detail::active_actions(agents[k])) {
            double rate = 0.0;
            for (const Transition& t : agents[k].transitions)
                if (t.role == Role::Active && t.action == label)
                    rate += marginals[k][agents[k].state_index(t.source)] * t.value;
            by_label[rename(agents[k].name + "." + label)] = rate;
        }
    EventKernel original_kernel(original);
    for (const std::string& label : original_kernel.labels) res.action_table.rows.push_back({label, by_label.at(label)});
    res.state_table.attrs.method = method;
    res.state_table.attrs.exact = false;
    res.state_table.attrs.extra = {{"converged", converged}, {"rcat_residual", residual}, {"product_form_certified", false}};
    res.action_table.attrs = res.state_table.attrs;
    return res;
}

/** Replace an approximate solution with an exactly verified RCAT solution (`certify_result`). */
inline std::pair<bool, std::string> certify_result(const Model& original, AGResult& result, double tol) {
    if (!result.converged) return {false, "The reversed-rate fixed point did not converge."};
    const Lowering low = lower_minimum(original);
    if (!low.model) return {false, low.reason};
    const Model& snapshot = *low.model;
    const auto proof = certify(snapshot, result.reversed_rates, tol);
    if (!proof.first) return {false, proof.second};
    const Certificate& cert = *proof.first;
    const std::vector<AgentRecord>& agents = snapshot.agents;
    result.reversed_rates.clear();
    for (const Rational& r : cert.rates) result.reversed_rates.push_back(detail::to_double(r));
    std::size_t row = 0;
    for (const auto& marginal : cert.marginals)
        for (const Rational& v : marginal) result.state_table.rows[row++].probability = detail::to_double(v);
    std::map<std::string, std::string> renames;
    for (const auto& t : result.diagnostics.value("transformations", nlohmann::json::array()))
        renames[detail::join_label(t["active"])] = detail::join_label(t["event_label"]);
    std::map<std::string, double> throughputs;
    for (std::size_t k = 0; k < agents.size(); ++k)
        for (const std::string& label : detail::active_actions(agents[k])) {
            Rational v(0);
            for (const Transition& t : agents[k].transitions)
                if (t.role == Role::Active && t.action == label)
                    v += cert.marginals[k][agents[k].state_index(t.source)] * detail::exact_rational(t.value);
            const std::string key = agents[k].name + "." + label;
            auto it = renames.find(key);
            throughputs[it == renames.end() ? key : it->second] = detail::to_double(v);
        }
    for (ActionRow& r : result.action_table.rows) r.throughput = throughputs.at(r.action);
    result.rcat_residual = 0.0;
    result.exact = true;
    result.method = "rcat";
    nlohmann::json rate_strings = nlohmann::json::array();
    for (const Rational& r : cert.rates) rate_strings.push_back(r.str());
    result.diagnostics["product_form_certified"] = true;
    result.diagnostics["certificate_reason"] = nullptr;
    result.diagnostics["certificate_type"] = "exact rational local balance";
    result.diagnostics["irreducibility_proof"] = cert.irreducibility;
    result.diagnostics["certificate_rates"] = rate_strings;
    nlohmann::json& acts = result.diagnostics["actions"];
    for (std::size_t r = 0; r < acts.size() && r < cert.rates.size(); ++r) {
        const double rate = detail::to_double(cert.rates[r]);
        acts[r]["effective_rate"] = rate;
        nlohmann::json filled = nlohmann::json::array();
        for (std::size_t j = 0; j < acts[r]["reversed_rates_by_state"].size(); ++j) filled.push_back(rate);
        acts[r]["reversed_rates_by_state"] = filled;
        acts[r]["reversed_rate_residual"] = 0.0;
    }
    for (TableAttrs* a : {&result.state_table.attrs, &result.action_table.attrs}) {
        a->method = "rcat";
        a->exact = true;
        a->extra["product_form_certified"] = true;
        a->extra["rcat_residual"] = 0.0;
    }
    return {true, std::string()};
}

namespace detail {

/** A distribution of per-state rates: (rates, probabilities). */
typedef std::pair<std::vector<double>, std::vector<double>> RateLaw;

/** Expectation of a minimum from products of discrete survival laws (`expected_min`). */
inline double expected_min(const std::vector<RateLaw>& distributions, std::optional<double> cutoff = std::nullopt) {
    if (cutoff && *cutoff <= 0) return 0.0;
    if (distributions.empty()) return cutoff ? *cutoff : 0.0;
    std::set<double> values;
    for (const RateLaw& d : distributions)
        for (double x : d.first)
            if (x > 0) values.insert(x);
    if (cutoff) {
        std::set<double> kept;
        for (double v : values)
            if (v < *cutoff) kept.insert(v);
        kept.insert(*cutoff);
        values = kept;
    }
    double last = 0.0, total = 0.0;
    for (double point : values) {
        double prob = 1.0;
        for (const RateLaw& d : distributions) {
            double s = 0.0;
            for (std::size_t i = 0; i < d.first.size(); ++i)
                if (d.first[i] >= point) s += d.second[i];
            prob *= s;
        }
        total += (point - last) * prob;
        last = point;
    }
    return total;
}

}  // namespace detail

/** Finite LAL mean-field approximation (`lal_meanfield.solve_composition`). */
inline AGResult meanfield_solve(const Model& snapshot, double tol = 1e-4, long max_iter = 100, double damping = .5) {
    validate_model(snapshot);
    detail::check_iteration(tol, max_iter, "Mean-field");
    const std::vector<AgentRecord>& agents = snapshot.agents;
    const std::size_t K = agents.size();
    EventKernel kernel(snapshot);
    const std::vector<std::string>& labels = kernel.labels;
    std::map<Endpoint, std::vector<Endpoint>> ordinary;
    for (const Sync& s : snapshot.syncs) ordinary[s.active] = s.passive;
    std::set<Endpoint> min_members;
    for (const MinSync& m : snapshot.min_syncs)
        for (const Endpoint& e : m.active) min_members.insert(e);
    struct Blk {
        std::size_t i;
        std::vector<double> totals;
        Matrix<double> probability;
    };
    auto matrix = [&](const Endpoint& ep, Role role) {
        Blk b;
        b.i = snapshot.index_of(ep.first);
        b.probability = detail::block_of(agents[b.i], ep.second, role);
        b.totals = detail::normalise_rows(b.probability);
        return b;
    };
    std::map<std::string, std::pair<std::vector<Blk>, std::vector<Blk>>> events;
    for (const AgentRecord& agent : agents)
        for (const std::string& action : detail::active_actions(agent)) {
            const Endpoint ep(agent.name, action);
            if (min_members.count(ep)) continue;
            std::vector<Blk> passive;
            auto it = ordinary.find(ep);
            if (it != ordinary.end())
                for (const Endpoint& p : it->second) passive.push_back(matrix(p, Role::Passive));
            events[endpoint_label(ep)] = {{matrix(ep, Role::Active)}, passive};
        }
    for (const MinSync& m : snapshot.min_syncs) {
        std::vector<Blk> a, p;
        for (const Endpoint& e : m.active) a.push_back(matrix(e, Role::Active));
        for (const Endpoint& e : m.passive) p.push_back(matrix(e, Role::Passive));
        events[endpoint_label(m.active.front())] = {a, p};
    }
    auto local_solve = [&](const std::vector<std::vector<double>>& marginals, std::map<std::string, double>& throughputs) {
        std::vector<Matrix<double>> blocks;
        for (const AgentRecord& a : agents) blocks.push_back(Matrix<double>(a.states.size(), a.states.size(), 0.0));
        for (const std::string& label : labels) {
            const auto& ev = events.at(label);
            std::vector<detail::RateLaw> distributions;
            for (const Blk& b : ev.first) distributions.push_back({b.totals, marginals[b.i]});
            const double active_rate = detail::expected_min(distributions);
            std::vector<double> enabled;
            for (const Blk& b : ev.second) {
                double s = 0.0;
                for (std::size_t j = 0; j < b.totals.size(); ++j)
                    if (b.totals[j] > 0) s += marginals[b.i][j];
                enabled.push_back(s);
            }
            double prod_enabled = 1.0;
            for (double e : enabled) prod_enabled *= e;
            throughputs[label] = active_rate * prod_enabled;
            for (std::size_t ai = 0; ai < ev.first.size(); ++ai) {
                const Blk& b = ev.first[ai];
                std::vector<detail::RateLaw> others;
                for (std::size_t o = 0; o < distributions.size(); ++o)
                    if (o != ai) others.push_back(distributions[o]);
                for (std::size_t r = 0; r < b.totals.size(); ++r) {
                    const double f = detail::expected_min(others, b.totals[r]) * prod_enabled;
                    for (std::size_t c = 0; c < b.totals.size(); ++c) blocks[b.i](r, c) += f * b.probability(r, c);
                }
            }
            for (std::size_t pidx = 0; pidx < ev.second.size(); ++pidx) {
                const Blk& b = ev.second[pidx];
                double other_enabled = 1.0;
                for (std::size_t o = 0; o < enabled.size(); ++o)
                    if (o != pidx) other_enabled *= enabled[o];
                for (std::size_t r = 0; r < b.totals.size(); ++r) {
                    const double f = (b.totals[r] > 0 ? 1.0 : 0.0) * active_rate * other_enabled;
                    for (std::size_t c = 0; c < b.totals.size(); ++c) blocks[b.i](r, c) += f * b.probability(r, c);
                }
            }
        }
        std::vector<std::vector<double>> updated;
        for (std::size_t i = 0; i < K; ++i)
            updated.push_back(detail::local_stationary(
                blocks[i], "Mean-field local chain for " + agents[i].name +
                               " is reducible; the stationary approximation is not uniquely determined."));
        return updated;
    };
    std::vector<std::vector<double>> marginals;
    for (const AgentRecord& a : agents)
        marginals.push_back(std::vector<double>(a.states.size(), 1.0 / static_cast<double>(a.states.size())));
    bool converged = false;
    double residual = detail::kInf;
    long iteration = 0;
    std::map<std::string, double> throughputs;
    for (iteration = 1; iteration <= max_iter; ++iteration) {
        const std::vector<std::vector<double>> updated = local_solve(marginals, throughputs);
        residual = 0.0;
        for (std::size_t i = 0; i < K; ++i) residual = std::max(residual, detail::l1_diff(updated[i], marginals[i]));
        if (residual <= tol) {
            converged = true;
            break;
        }
        for (std::size_t i = 0; i < K; ++i)
            for (std::size_t j = 0; j < marginals[i].size(); ++j)
                marginals[i][j] = (1 - damping) * marginals[i][j] + damping * updated[i][j];
    }
    if (iteration > max_iter) iteration = max_iter;
    throughputs.clear();
    local_solve(marginals, throughputs);
    AGResult res;
    res.method = "meanfield";
    res.exact = false;
    res.converged = converged;
    res.iterations = static_cast<int>(iteration);
    res.residual = residual;
    for (std::size_t i = 0; i < K; ++i)
        for (std::size_t j = 0; j < agents[i].states.size(); ++j)
            res.state_table.rows.push_back({agents[i].name, agents[i].states[j], marginals[i][j]});
    for (const std::string& label : labels) res.action_table.rows.push_back({label, throughputs.at(label)});
    res.state_table.attrs.method = "meanfield";
    res.state_table.attrs.exact = false;
    res.state_table.attrs.extra = {
        {"converged", converged}, {"fixed_point_residual", residual}, {"product_form_certified", false}};
    res.action_table.attrs = res.state_table.attrs;
    res.diagnostics = {{"product_form_certified", false},
                       {"fixed_point_residual", residual},
                       {"approximation", "independent local marginals"},
                       {"damping", damping},
                       {"certificate_reason", "Mean-field independence is an approximation, not an RCAT proof."}};
    return res;
}

/** Validate and complete a user partition without enumeration (`group_partition`). */
inline std::vector<std::vector<std::string>> group_partition(
    const Model& snapshot, const std::optional<std::vector<std::vector<std::string>>>& groups, long max_states) {
    if (max_states <= 0) throw value_error("group_max_states must be a positive integer");
    if (!groups || groups->empty()) throw value_error("groups must contain one or more lists of agent names");
    std::set<std::string> seen;
    std::vector<std::vector<std::string>> partition;
    for (const auto& group : *groups) {
        if (group.empty()) throw value_error("each group must be a nonempty list of agent names");
        for (const std::string& name : group)
            if (!snapshot.has_agent(name)) throw value_error("group contains an unknown agent");
        const std::set<std::string> unique(group.begin(), group.end());
        bool overlap = unique.size() != group.size();
        for (const std::string& name : group)
            if (seen.count(name)) overlap = true;
        if (overlap) throw value_error("an agent may belong to only one group");
        seen.insert(group.begin(), group.end());
        partition.push_back(group);
    }
    for (const AgentRecord& a : snapshot.agents)
        if (!seen.count(a.name)) partition.push_back({a.name});
    return partition;
}

/**
 * Grouped decomposition (`lal_grouped.solve_composition`): exact within groups,
 * mean-field across them. `source_truncated` marks a flattened truncated import,
 * which keeps a one-group solution from being reported exact.
 */
inline AGResult grouped_solve(const Model& snapshot, const std::optional<std::vector<std::vector<std::string>>>& groups,
                              long max_states = 256, double tol = 1e-4, long max_iter = 100, double damping = .5,
                              bool source_truncated = false) {
    validate_model(snapshot);
    detail::check_iteration(tol, max_iter, "Grouped");
    const std::vector<std::vector<std::string>> partition = group_partition(snapshot, groups, max_states);
    std::vector<std::string> names;
    for (const AgentRecord& a : snapshot.agents) names.push_back(a.name);
    nlohmann::json partition_json = partition;
    if (partition.size() == 1) {
        // One group is the original finite CTMC, including reducible chains and
        // the declared initial distribution. Do not infer a product form.
        AGResult res(solve_composition(snapshot, static_cast<std::size_t>(max_states)));
        const bool exact = !source_truncated;
        GroupDistribution g{names, res.states, res.probabilities};
        res.group_distributions = std::vector<GroupDistribution>{g};
        res.method = "grouped";
        res.exact = exact;
        res.converged = true;
        res.iterations = 1;
        res.residual = 0.0;
        res.diagnostics = {{"groups", partition_json},
                           {"group_states", nlohmann::json::array({res.states.size()})},
                           {"group_distributions", detail::group_json(*res.group_distributions)},
                           {"approximation", nullptr},
                           {"product_form_certified", false},
                           {"certificate_reason", "One group was solved by explicit finite CTMC."}};
        for (TableAttrs* a : {&res.state_table.attrs, &res.action_table.attrs}) {
            a->method = "grouped";
            a->exact = exact;
            a->extra["converged"] = true;
            a->extra["groups"] = partition_json;
            a->extra["product_form_certified"] = false;
        }
        return res;
    }
    const std::vector<AgentRecord>& agents = snapshot.agents;
    EventKernel kernel(snapshot);
    const std::vector<std::string>& labels = kernel.labels;
    std::map<Endpoint, std::vector<Endpoint>> ordinary;
    for (const Sync& s : snapshot.syncs) ordinary[s.active] = s.passive;
    std::set<Endpoint> min_members;
    for (const MinSync& m : snapshot.min_syncs)
        for (const Endpoint& e : m.active) min_members.insert(e);
    struct Decl {
        std::string label;
        std::vector<Endpoint> active, passive;
    };
    std::vector<Decl> declarations;
    for (const AgentRecord& agent : agents)
        for (const std::string& action : detail::active_actions(agent)) {
            const Endpoint ep(agent.name, action);
            if (min_members.count(ep)) continue;
            Decl d{endpoint_label(ep), {ep}, {}};
            auto it = ordinary.find(ep);
            if (it != ordinary.end()) d.passive = it->second;
            declarations.push_back(d);
        }
    for (const MinSync& m : snapshot.min_syncs)
        declarations.push_back(Decl{endpoint_label(m.active.front()), m.active, m.passive});

    struct Participant {
        std::size_t agent;   ///< model agent index
        std::size_t pos;     ///< position within the group
        std::string action;
        Role role;
    };
    typedef std::vector<std::size_t> GState;
    // Per agent, action, role, local state: (total, [(target, probability)]).
    auto options = [&](std::size_t a, const std::string& action, Role role, std::size_t state) {
        const AgentRecord& ag = agents[a];
        double total = 0.0;
        std::vector<std::pair<std::size_t, double>> raw;
        for (const Transition& t : ag.transitions)
            if (t.role == role && t.action == action && ag.state_index(t.source) == state && t.value > 0) {
                total += t.value;
                raw.push_back({ag.state_index(t.target), t.value});
            }
        if (total > 0)
            for (auto& r : raw) r.second /= total;
        else
            raw.clear();
        return std::make_pair(total, raw);
    };
    std::vector<std::map<std::string, std::pair<std::vector<double>, Matrix<double>>>> group_events;
    std::vector<std::vector<GState>> group_states;
    double dense_bytes = 0.0;
    for (const auto& group : partition) {
        std::map<std::string, std::size_t> positions;
        for (std::size_t i = 0; i < group.size(); ++i) positions[group[i]] = i;
        std::vector<std::pair<std::string, std::vector<Participant>>> local_events;
        for (const Decl& d : declarations) {
            std::vector<Participant> ps;
            for (const Endpoint& e : d.active)
                if (positions.count(e.first)) ps.push_back({snapshot.index_of(e.first), positions[e.first], e.second, Role::Active});
            for (const Endpoint& e : d.passive)
                if (positions.count(e.first))
                    ps.push_back({snapshot.index_of(e.first), positions[e.first], e.second, Role::Passive});
            if (!ps.empty()) local_events.push_back({d.label, ps});
        }
        std::vector<std::vector<std::size_t>> initial_choices;
        double support = 1.0;
        for (const std::string& name : group) {
            const AgentRecord& agent = agents[snapshot.index_of(name)];
            std::vector<std::size_t> c;
            if (!agent.initial_distribution)
                c.push_back(agent.state_index(agent.initial));
            else
                for (std::size_t s = 0; s < agent.states.size(); ++s)
                    if ((*agent.initial_distribution)[s] > 0) c.push_back(s);
            support *= static_cast<double>(c.size());
            initial_choices.push_back(c);
        }
        if (support > static_cast<double>(max_states))
            throw UnsupportedError(ErrorKind("StateSpace"), "Initial group support exceeds group_max_states.");
        std::vector<GState> states;
        {
            std::vector<std::size_t> idx(initial_choices.size(), 0);
            while (true) {
                GState s;
                for (std::size_t i = 0; i < idx.size(); ++i) s.push_back(initial_choices[i][idx[i]]);
                states.push_back(s);
                std::size_t d = idx.size();
                bool done = true;
                while (d > 0) {
                    --d;
                    if (++idx[d] < initial_choices[d].size()) {
                        done = false;
                        break;
                    }
                    idx[d] = 0;
                }
                if (done) break;
            }
        }
        std::map<GState, std::size_t> lookup;
        for (std::size_t i = 0; i < states.size(); ++i) lookup[states[i]] = i;
        auto transitions = [&](const GState& state, const std::vector<Participant>& participants) {
            std::vector<double> caps;
            std::vector<std::pair<std::size_t, std::vector<std::pair<std::size_t, double>>>> branches;
            std::vector<std::pair<GState, double>> choices;
            for (const Participant& p : participants) {
                const auto o = options(p.agent, p.action, p.role, state[p.pos]);
                if (o.first <= 0) return std::make_pair(0.0, std::vector<std::pair<GState, double>>());
                if (p.role == Role::Active) caps.push_back(o.first);
                branches.push_back({p.pos, o.second});
            }
            const double cap = caps.empty() ? detail::kInf : *std::min_element(caps.begin(), caps.end());
            double combos = 1.0;
            for (const auto& b : branches) combos *= static_cast<double>(b.second.size());
            if (combos > 1000000)
                throw UnsupportedError(ErrorKind("StateSpace"),
                                       "Grouped event has more than 1000000 local branch combinations.");
            std::vector<std::size_t> idx(branches.size(), 0);
            while (true) {
                GState target = state;
                double probability = 1.0;
                for (std::size_t b = 0; b < branches.size(); ++b) {
                    target[branches[b].first] = branches[b].second[idx[b]].first;
                    probability *= branches[b].second[idx[b]].second;
                }
                choices.push_back({target, probability});
                std::size_t d = idx.size();
                bool done = true;
                while (d > 0) {
                    --d;
                    if (++idx[d] < branches[d].second.size()) {
                        done = false;
                        break;
                    }
                    idx[d] = 0;
                }
                if (done) break;
            }
            return std::make_pair(cap, choices);
        };
        // Existential projection over the other groups is conservative: it may
        // admit unreachable combinations across groups, but not omit a local
        // transition. Only positive local branches enter the reachability set.
        for (std::size_t s = 0; s < states.size(); ++s)
            for (const auto& le : local_events) {
                const GState current = states[s];
                const auto tr = transitions(current, le.second);
                for (const auto& ch : tr.second)
                    if (ch.second > 0 && !lookup.count(ch.first)) {
                        if (states.size() >= static_cast<std::size_t>(max_states))
                            throw UnsupportedError(ErrorKind("StateSpace"), "Projected group exceeds group_max_states.");
                        lookup[ch.first] = states.size();
                        states.push_back(ch.first);
                    }
            }
        const double n = static_cast<double>(states.size());
        dense_bytes += static_cast<double>(local_events.size() + 1) * n * n * 8.0;
        if (dense_bytes > 256.0 * 1024 * 1024)
            throw UnsupportedError(ErrorKind("StateSpace"), "Grouped local matrices exceed the 256 MiB memory limit.");
        std::map<std::string, std::pair<std::vector<double>, Matrix<double>>> compiled;
        for (const auto& le : local_events) {
            std::vector<double> caps(states.size(), 0.0);
            Matrix<double> k(states.size(), states.size(), 0.0);
            for (std::size_t i = 0; i < states.size(); ++i) {
                const auto tr = transitions(states[i], le.second);
                caps[i] = tr.first;
                for (const auto& ch : tr.second) k(i, lookup.at(ch.first)) += ch.second;
            }
            compiled[le.first] = {caps, k};
        }
        group_events.push_back(compiled);
        group_states.push_back(states);
    }

    auto expectation = [](const std::vector<detail::RateLaw>& distributions, std::optional<double> cutoff) -> double {
        // A passive-only group has capacity infinity when enabled. Ignore
        // infinity as a breakpoint, but retain it in the survival probabilities.
        if (cutoff && *cutoff <= 0) return 0.0;
        std::set<double> points;
        for (const auto& d : distributions)
            for (double x : d.first)
                if (x > 0 && x < detail::kInf) points.insert(x);
        if (cutoff && std::isfinite(*cutoff)) {
            std::set<double> kept;
            for (double x : points)
                if (x < *cutoff) kept.insert(x);
            kept.insert(*cutoff);
            points = kept;
        }
        if (points.empty()) {
            // A finite cutoff is itself a point, so here the cutoff is absent or
            // infinite and no group offers a finite positive rate: the event is
            // disabled wherever some group reports a finite (zero) rate.
            for (const auto& d : distributions)
                for (double x : d.first)
                    if (std::isfinite(x)) return 0.0;
            throw value_error("event has no active rate");
        }
        double result = 0.0, last = 0.0;
        for (double point : points) {
            double prob = 1.0;
            for (const auto& d : distributions) {
                double s = 0.0;
                for (std::size_t i = 0; i < d.first.size(); ++i)
                    if (d.first[i] >= point) s += d.second[i];
                prob *= s;
            }
            result += (point - last) * prob;
            last = point;
        }
        return result;
    };
    const std::size_t G = partition.size();
    auto local_solve = [&](const std::vector<std::vector<double>>& marginals, std::map<std::string, double>& throughputs) {
        std::vector<Matrix<double>> blocks;
        for (const auto& s : group_states) blocks.push_back(Matrix<double>(s.size(), s.size(), 0.0));
        for (const std::string& label : labels) {
            std::vector<std::size_t> part;
            std::vector<detail::RateLaw> distributions;
            for (std::size_t i = 0; i < G; ++i) {
                auto it = group_events[i].find(label);
                if (it == group_events[i].end()) continue;
                part.push_back(i);
                distributions.push_back({it->second.first, marginals[i]});
            }
            throughputs[label] = expectation(distributions, std::nullopt);
            for (std::size_t off = 0; off < part.size(); ++off) {
                const std::size_t i = part[off];
                const auto& ev = group_events[i].at(label);
                std::vector<detail::RateLaw> other;
                for (std::size_t o = 0; o < distributions.size(); ++o)
                    if (o != off) other.push_back(distributions[o]);
                for (std::size_t r = 0; r < ev.first.size(); ++r) {
                    const double cap = ev.first[r];
                    const double f = std::isfinite(cap) ? expectation(other, cap) : expectation(other, std::nullopt);
                    for (std::size_t c = 0; c < ev.first.size(); ++c) blocks[i](r, c) += f * ev.second(r, c);
                }
            }
        }
        std::vector<std::vector<double>> updated;
        for (std::size_t i = 0; i < G; ++i) {
            std::string tuple = "(";
            for (std::size_t k = 0; k < partition[i].size(); ++k)
                tuple += (k ? ", '" : "'") + partition[i][k] + "'";
            tuple += partition[i].size() == 1 ? ",)" : ")";
            updated.push_back(detail::local_stationary(
                blocks[i], "Grouped local chain " + tuple + " is reducible; its stationary approximation is not unique."));
        }
        return updated;
    };
    std::vector<std::vector<double>> marginals;
    for (const auto& s : group_states) marginals.push_back(std::vector<double>(s.size(), 1.0 / static_cast<double>(s.size())));
    bool converged = false;
    double residual = detail::kInf;
    long iteration = 0;
    std::map<std::string, double> throughputs;
    for (iteration = 1; iteration <= max_iter; ++iteration) {
        const std::vector<std::vector<double>> updated = local_solve(marginals, throughputs);
        residual = 0.0;
        for (std::size_t i = 0; i < G; ++i) residual = std::max(residual, detail::l1_diff(updated[i], marginals[i]));
        if (residual <= tol) {
            converged = true;
            break;
        }
        for (std::size_t i = 0; i < G; ++i)
            for (std::size_t j = 0; j < marginals[i].size(); ++j)
                marginals[i][j] = (1 - damping) * marginals[i][j] + damping * updated[i][j];
    }
    if (iteration > max_iter) iteration = max_iter;
    throughputs.clear();
    local_solve(marginals, throughputs);
    std::map<std::pair<std::size_t, std::size_t>, double> local_prob;
    for (std::size_t g = 0; g < G; ++g)
        for (std::size_t pos = 0; pos < partition[g].size(); ++pos) {
            const std::size_t a = snapshot.index_of(partition[g][pos]);
            for (std::size_t v = 0; v < agents[a].states.size(); ++v) {
                double s = 0.0;
                for (std::size_t k = 0; k < group_states[g].size(); ++k)
                    if (group_states[g][k][pos] == v) s += marginals[g][k];
                local_prob[{a, v}] = s;
            }
        }
    AGResult res;
    res.method = "grouped";
    res.exact = false;
    res.converged = converged;
    res.iterations = static_cast<int>(iteration);
    res.residual = residual;
    for (std::size_t a = 0; a < agents.size(); ++a)
        for (std::size_t v = 0; v < agents[a].states.size(); ++v)
            res.state_table.rows.push_back({agents[a].name, agents[a].states[v], local_prob.at({a, v})});
    for (const std::string& label : labels) res.action_table.rows.push_back({label, throughputs.at(label)});
    std::vector<GroupDistribution> dists;
    nlohmann::json sizes = nlohmann::json::array();
    for (std::size_t g = 0; g < G; ++g) {
        dists.push_back(GroupDistribution{partition[g], group_states[g], marginals[g]});
        sizes.push_back(group_states[g].size());
    }
    res.group_distributions = dists;
    res.diagnostics = {{"groups", partition_json},
                       {"group_states", sizes},
                       {"approximation", "independent group marginals"},
                       {"damping", damping},
                       {"fixed_point_residual", residual},
                       {"product_form_certified", false},
                       {"group_distributions", detail::group_json(dists)}};
    for (TableAttrs* a : {&res.state_table.attrs, &res.action_table.attrs}) {
        a->method = "grouped";
        a->exact = false;
        a->extra["converged"] = converged;
        a->extra["groups"] = partition_json;
        a->extra["fixed_point_residual"] = residual;
        a->extra["product_form_certified"] = false;
    }
    return res;
}

/**
 * Numerically compare the product of agent marginals with the exact finite
 * CTMC (`compare_with_ctmc`). `max_probability_error`, `total_variation` and
 * `generator_residual` compare the product CONDITIONED on the reachable states.
 * Conditioning can hide product mass on states the CTMC never reaches, so that
 * mass is reported separately as `unreachable_product_mass`, and
 * `unconditioned_total_variation` compares the raw product, counting the
 * unreachable mass as error.
 */
inline nlohmann::json compare_with_ctmc(const Model& snapshot, const AGResult& result,
                                        std::optional<std::size_t> max_states = std::nullopt) {
    if (max_states && *max_states == 0) throw value_error("max_states must be None or a positive integer");
    const Result exact = solve_composition(snapshot, max_states ? *max_states : 0);
    const std::vector<AgentRecord>& agents = snapshot.agents;
    std::map<std::pair<std::string, std::string>, double> marginals;
    for (const StateRow& r : result.state_table.rows) marginals[{r.agent, r.state}] = r.probability;
    std::vector<double> product;
    if (result.group_distributions) {
        struct Lookup {
            std::vector<std::size_t> positions;
            std::map<std::vector<std::size_t>, double> probs;
        };
        std::vector<Lookup> groups;
        for (const GroupDistribution& g : *result.group_distributions) {
            Lookup l;
            for (const std::string& name : g.agents) l.positions.push_back(snapshot.index_of(name));
            for (std::size_t k = 0; k < g.states.size(); ++k) l.probs[g.states[k]] = g.probabilities[k];
            groups.push_back(l);
        }
        for (const auto& state : exact.states) {
            double p = 1.0;
            for (const Lookup& l : groups) {
                std::vector<std::size_t> key;
                for (std::size_t pos : l.positions) key.push_back(state[pos]);
                auto it = l.probs.find(key);
                p *= it == l.probs.end() ? 0.0 : it->second;
            }
            product.push_back(p);
        }
    } else {
        for (const auto& state : exact.states) {
            double p = 1.0;
            for (std::size_t a = 0; a < agents.size(); ++a) p *= marginals.at({agents[a].name, agents[a].states[state[a]]});
            product.push_back(p);
        }
    }
    double mass = 0.0;
    for (double p : product) mass += p;
    if (!std::isfinite(mass)) throw value_error("The product of agent marginals is not finite on the reachable states");
    // The marginals (or group distributions) each sum to one, so the product
    // has unit mass over the full product space; what is missing here sits on
    // unreachable states.
    const double unreachable = std::max(0.0, 1.0 - mass);
    double rawdiff = 0.0;
    for (std::size_t i = 0; i < product.size(); ++i) rawdiff += std::abs(product[i] - exact.probabilities[i]);
    const double unconditioned_tv = (rawdiff + unreachable) / 2;
    if (mass <= 0) throw value_error("The product of agent marginals has no mass on the reachable states");
    for (double& p : product) p /= mass;
    double maxdiff = 0.0, sumdiff = 0.0;
    for (std::size_t i = 0; i < product.size(); ++i) {
        const double d = std::abs(product[i] - exact.probabilities[i]);
        maxdiff = std::max(maxdiff, d);
        sumdiff += d;
    }
    double marginal_error = 0.0;
    for (const StateRow& r : exact.state_table.rows) {
        auto it = marginals.find({r.agent, r.state});
        if (it != marginals.end()) marginal_error = std::max(marginal_error, std::abs(it->second - r.probability));
    }
    double action_error = 0.0;
    for (const ActionRow& r : exact.action_table.rows)
        for (const ActionRow& a : result.action_table.rows)
            if (a.action == r.action) action_error = std::max(action_error, std::abs(a.throughput - r.throughput));
    const Matrix<double>& q = exact.compiled->generator;
    const std::vector<double> pq = detail::rowvec_mul(product, q);
    double gres = 0.0;
    for (double x : pq) gres += std::abs(x);
    return {{"states", exact.states.size()},
            {"reachable_product_mass", mass},
            {"unreachable_product_mass", unreachable},
            {"unconditioned_total_variation", unconditioned_tv},
            {"max_probability_error", maxdiff},
            {"max_marginal_error", marginal_error},
            {"max_action_throughput_error", exact.action_table.rows.empty() ? 0.0 : action_error},
            {"total_variation", sumdiff / 2},
            {"generator_residual", gres},
            {"numerical_comparison_only", true}};
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_AG_H

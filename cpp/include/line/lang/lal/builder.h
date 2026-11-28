/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_BUILDER_H
#define LINE_LANG_LAL_BUILDER_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): programmatic construction of finite agents and
 * their composition, plus the `.lal` text parser.
 *
 * Port of python/line_solver/lal/builder.py and the Parser of core.py.
 * `Agent` is a HANDLE (shared ownership) so that, as in Python, an agent added
 * to a Composition can still be modified and the change is seen by the next
 * `get_struct()`; `ActionRef` compares agents by identity.
 *
 * An agent is declared action by action: by named states with `active`,
 * `passive` and `immediate`, or by typed variables (`Agent::with_vars`) with
 * guarded `command`s. A Composition holds such agents and EMBEDDED LINE models
 * (`add`): a Network, Environment, LayeredNetwork (LQN2QN), MarkovProcess,
 * MarkovChain or Workflow, each node of a network being an agent whose
 * actions are named `Node.EVENT[class]` (`action`). The embedding itself lives
 * in embed.h, which this header includes at its foot.
 *
 * The family factories of earlier releases (queue, MMAP, PH service, MAP and
 * generator agents, LINE-object adapters) are not public any more; LAL's own
 * matrix-analytic lowering builds those agents through `detail::Records`
 * (records.h).
 */

#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "line/lang/lal/core.h"
#include "line/lang/qn/network_builder.h"
#include "line/util/lu.h"

namespace line {

namespace env {
template <class T>
class Environment;
}
namespace lqn {
template <class T>
struct LqnModel;
}
namespace lang {
namespace processes {
template <class T>
struct MarkovChainModel;
}
}  // namespace lang
namespace workflow {
template <class T>
class Workflow;
}

namespace lal {

typedef std::vector<std::pair<std::string, Matrix<double>>> NamedMatrices;
typedef std::vector<std::pair<std::string, double>> NamedWeights;

/** The valuation of the typed variables of an agent (`v` in a guard, update or rate). */
typedef std::map<std::string, long> Vars;

namespace detail {

inline const std::string& identifier(const std::string& value, const std::string& kind) {
    if (!is_identifier(value)) throw value_error(kind + " must be a valid LAL identifier");
    return value;
}

inline bool all_finite(const Matrix<double>& m) {
    for (std::size_t k = 0; k < m.size(); ++k)
        if (!std::isfinite(m[k])) return false;
    return true;
}

inline bool any_nonzero(const Matrix<double>& m) {
    for (std::size_t k = 0; k < m.size(); ++k)
        if (m[k] != 0) return true;
    return false;
}

inline double max_abs(const Matrix<double>& m) {
    double r = 0.0;
    for (std::size_t k = 0; k < m.size(); ++k) r = std::max(r, std::fabs(m[k]));
    return r;
}

/** Smallest positive normal double: the floor of a relative tolerance scale. */
inline double tiny_scale() { return std::numeric_limits<double>::min(); }

/** A copy of m multiplied by f. */
inline Matrix<double> scaled_copy(const Matrix<double>& m, double f) {
    Matrix<double> r = m;
    for (std::size_t k = 0; k < r.size(); ++k) r[k] *= f;
    return r;
}

/** A valid probability vector of length n (finite, nonnegative, sum 1 within 1e-12). */
inline bool is_probability(const std::vector<double>& p, std::size_t n) {
    if (p.size() != n) return false;
    double s = 0.0;
    for (double x : p) {
        if (!std::isfinite(x) || x < 0) return false;
        s += x;
    }
    return std::fabs(s - 1.0) <= 1e-12;
}

inline std::size_t first_positive(const std::vector<double>& p) {
    for (std::size_t i = 0; i < p.size(); ++i)
        if (p[i] > 0) return i;
    return 0;
}

/**
 * Whether every eigenvalue of a Metzler matrix T (nonnegative off-diagonal)
 * has real part strictly below s, i.e. whether its spectral abscissa is < s.
 *
 * sI - T is a Z-matrix, and a Z-matrix is a nonsingular M-matrix exactly when
 * all its leading principal minors are positive (Berman and Plemmons, Thm
 * 6.2.3), which is exactly when Gaussian elimination WITHOUT pivoting meets
 * only positive pivots. sI - T is a nonsingular M-matrix exactly when every
 * eigenvalue of T has real part below s. The test is finite and exact up to
 * rounding, and holds for a REDUCIBLE T: a power iteration does not, since its
 * Collatz-Wielandt bounds need not meet on a reducible matrix (the block
 * [[-1,1,0],[1,-1,0],[0,0,-5]] has abscissa 0 but was read as transient).
 */
inline bool metzler_abscissa_below(const Matrix<double>& T, double s) {
    const std::size_t n = T.rows();
    Matrix<double> A(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) A(i, j) = (i == j ? s : 0.0) - T(i, j);
    for (std::size_t k = 0; k < n; ++k) {
        const double p = A(k, k);
        if (!(p > 0.0)) return false;
        for (std::size_t i = k + 1; i < n; ++i) {
            const double l = A(i, k) / p;
            if (l == 0.0) continue;
            for (std::size_t j = k + 1; j < n; ++j) A(i, j) -= l * A(k, j);
        }
    }
    return true;
}

/**
 * Spectral abscissa of a Metzler matrix T, the real Perron root of T + cI
 * shifted back. It lies between max_i T(i,i) and the largest row sum, and is
 * found by bisection on `metzler_abscissa_below`, so it is right for a
 * reducible T as well. A DECISION against a threshold should call
 * `metzler_abscissa_below` directly rather than compare this value.
 */
inline double metzler_abscissa(const Matrix<double>& T) {
    const std::size_t n = T.rows();
    if (n == 0) return -std::numeric_limits<double>::infinity();
    double lo = -std::numeric_limits<double>::infinity(), rowmax = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i) {
        lo = std::max(lo, T(i, i));
        double r = 0.0;
        for (std::size_t j = 0; j < n; ++j) r += T(i, j);
        rowmax = std::max(rowmax, r);
    }
    double hi = std::max(rowmax, lo) + 1.0 + std::fabs(rowmax);
    for (int it = 0; it < 400; ++it) {
        if (hi - lo <= 1e-15 * std::max(1.0, std::max(std::fabs(lo), std::fabs(hi)))) break;
        const double mid = 0.5 * (lo + hi);
        if (metzler_abscissa_below(T, mid))
            hi = mid;
        else
            lo = mid;
    }
    return 0.5 * (lo + hi);
}

/** Python's `str(tuple)` of a typed-variable valuation: `(0,)`, `(0, 1)`. */
inline std::string valuation_name(const std::vector<long>& v) {
    std::string s = "(";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + std::to_string(v[i]);
    if (v.size() == 1) s += ",";
    return s + ")";
}

class Records;
struct Lowering;

}  // namespace detail

class Agent;

/** A named action belonging to a particular agent instance. */
struct ActionRef;

/**
 * A rate or weight of a guarded command: a number, a function `f(v)` of the
 * agent's own variables, or a function `f(v, view)` that also reads other
 * agents through the joint-state view (a functional rate).
 */
struct CommandValue {
    double constant = 0.0;
    std::function<double(const Vars&)> local;
    std::function<double(const Vars&, const StateView&)> joint;

    template <class N, typename std::enable_if<std::is_arithmetic<N>::value, int>::type = 0>
    CommandValue(N v) : constant(static_cast<double>(v)) {}
    template <class F, typename std::enable_if<!std::is_arithmetic<F>::value &&
                                                   std::is_invocable_r<double, F, const Vars&, const StateView&>::value,
                                               int>::type = 0>
    CommandValue(F f) : joint(std::move(f)) {}
    template <class F, typename std::enable_if<!std::is_arithmetic<F>::value &&
                                                   !std::is_invocable_r<double, F, const Vars&, const StateView&>::value &&
                                                   std::is_invocable_r<double, F, const Vars&>::value,
                                               int>::type = 0>
    CommandValue(F f) : local(std::move(f)) {}
};

/** Keyword arguments of `Agent::command`. */
struct CommandOptions {
    Role role = Role::Active;
    std::optional<CommandValue> rate;    ///< role Active: required
    std::optional<CommandValue> weight;  ///< role Passive or Immediate: default 1
    std::function<bool(const Vars&)> guard;
    /** The variables the command changes; an empty function changes none. */
    std::function<Vars(const Vars&)> update;
    int priority = 0;
    std::string label;
};

namespace detail {
struct Command {
    std::string action;
    Role role = Role::Active;
    CommandValue value = CommandValue(1.0);
    std::function<bool(const Vars&)> guard;
    std::function<Vars(const Vars&)> update;
    int priority = 0;
    std::string label;
};

struct AgentData {
    std::string name;
    std::vector<std::string> states;
    std::string initial;
    std::optional<std::vector<double>> initial_distribution;
    std::vector<Transition> transitions;
    std::optional<QueueInfo> queue_info;
    std::optional<std::vector<Transition>> queue_template;
    bool unbounded_queue = false;
    std::optional<long> unbounded_initial;
    std::optional<std::vector<Transition>> unbounded_template;
    bool discrete = false;
    /** Typed-variable declaration: domains in declaration order, the initial valuation and the commands. */
    bool has_vars = false;
    std::vector<std::pair<std::string, std::vector<long>>> vars;
    std::vector<long> initial_vars;
    std::vector<Command> commands;
};
}  // namespace detail

/**
 * A finite-state agent with active, weighted passive and immediate transitions
 * (handle semantics).
 *
 * Declare its states by name (`Agent(name, states, initial)`) and add
 * transitions with `active`/`passive`/`immediate`, or declare typed variables
 * (`Agent::with_vars`) and add guarded `command`s; the local state is then the
 * tuple of variable values, enumerated from the initial valuation.
 */
class Agent {
  public:
    Agent(const std::string& name, const std::vector<std::string>& states, const std::string& initial)
        : d_(std::make_shared<detail::AgentData>()) {
        d_->name = detail::identifier(name, "agent name");
        for (const std::string& s : states) d_->states.push_back(detail::identifier(s, "state name"));
        std::set<std::string> u(d_->states.begin(), d_->states.end());
        if (d_->states.empty() || u.size() != d_->states.size())
            throw value_error("states must be nonempty and unique");
        if (!u.count(initial)) throw value_error("initial state must belong to the agent");
        d_->initial = initial;
    }

    /**
     * A typed-variable agent (`Agent(name, vars={...}, initial={...})`): `vars`
     * maps each variable, in order, to its finite domain of distinct values;
     * `initial` gives every variable a value in its domain.
     */
    static Agent with_vars(const std::string& name, const std::vector<std::pair<std::string, std::vector<long>>>& vars,
                           const Vars& initial) {
        Agent a;
        a.d_ = std::make_shared<detail::AgentData>();
        a.d_->name = detail::identifier(name, "agent name");
        if (vars.empty()) throw value_error("vars must map variable names to finite domains");
        std::set<std::string> names;
        for (const auto& v : vars) {
            detail::identifier(v.first, "variable name");
            const std::set<long> u(v.second.begin(), v.second.end());
            if (v.second.empty() || u.size() != v.second.size())
                throw value_error("variable " + v.first + " needs a nonempty domain of distinct values");
            if (!names.insert(v.first).second)
                throw value_error("variable " + v.first + " needs a nonempty domain of distinct values");
        }
        std::set<std::string> given;
        for (const auto& kv : initial) given.insert(kv.first);
        if (given != names) throw value_error("initial must give a value to every variable");
        for (const auto& v : vars)
            if (std::find(v.second.begin(), v.second.end(), initial.at(v.first)) == v.second.end())
                throw value_error("initial value of " + v.first + " is outside its domain");
        a.d_->has_vars = true;
        a.d_->vars = vars;
        for (const auto& v : vars) a.d_->initial_vars.push_back(initial.at(v.first));
        return a;
    }

    const std::string& name() const { return d_->name; }
    const std::vector<std::string>& states() const { return d_->states; }
    const std::string& initial() const { return d_->initial; }
    const std::vector<Transition>& transitions() const { return d_->transitions; }
    const std::optional<std::vector<double>>& initial_distribution() const { return d_->initial_distribution; }
    const std::optional<QueueInfo>& queue_info() const { return d_->queue_info; }
    bool unbounded_queue() const { return d_->unbounded_queue; }
    bool has_vars() const { return d_->has_vars; }
    bool same(const Agent& o) const { return d_ == o.d_; }

    /**
     * Add a timed action at `rate`. `priority` orders the timed actions of
     * this agent: an action is disabled while one of the same agent with a
     * higher priority is enabled. `label` (nonempty) aliases the event label.
     */
    Agent& active(const std::string& source, const std::string& action, double rate, const std::string& target,
                  const std::optional<std::string>& label = std::nullopt, int priority = 0) {
        return add(source, action, rate, ValueFn(), target, Role::Active, priority, label);
    }
    /** A timed action whose rate is a function of the joint state. */
    Agent& active(const std::string& source, const std::string& action, ValueFn rate, const std::string& target,
                  const std::optional<std::string>& label = std::nullopt, int priority = 0) {
        return add(source, action, 0.0, std::move(rate), target, Role::Active, priority, label);
    }
    /** Add a passive reaction, chosen in proportion to `weight` among the enabled ones. */
    Agent& passive(const std::string& source, const std::string& action, const std::string& target,
                   double weight = 1.0) {
        return add(source, action, weight, ValueFn(), target, Role::Passive, 0, std::nullopt);
    }
    Agent& passive(const std::string& source, const std::string& action, const std::string& target, ValueFn weight) {
        return add(source, action, 0.0, std::move(weight), target, Role::Passive, 0, std::nullopt);
    }
    /**
     * Add a zero-time action. Immediate actions have maximal progress: in a
     * state where any is enabled, only those of the highest `priority` fire,
     * chosen in proportion to `weight`, and timed actions wait. The vanishing
     * states this creates are eliminated by the solvers.
     */
    Agent& immediate(const std::string& source, const std::string& action, const std::string& target,
                     double weight = 1.0, int priority = 0, const std::optional<std::string>& label = std::nullopt) {
        return add(source, action, weight, ValueFn(), target, Role::Immediate, priority, label);
    }
    Agent& immediate(const std::string& source, const std::string& action, const std::string& target, ValueFn weight,
                     int priority = 0, const std::optional<std::string>& label = std::nullopt) {
        return add(source, action, 0.0, std::move(weight), target, Role::Immediate, priority, label);
    }

    /** Reference an existing action (a transition or a command) for synchronisation. */
    ActionRef action(const std::string& name) const;

    /** Start the agent from a law over its states, a vector in state order. */
    Agent& set_initial_distribution(const std::vector<double>& p) {
        if (d_->has_vars) throw value_error("a typed-variable agent starts from its initial valuation");
        if (!detail::is_probability(p, d_->states.size()))
            throw value_error("the initial distribution of " + d_->name +
                              " must be a probability vector over its states");
        d_->initial_distribution = p;
        d_->initial = d_->states[detail::first_positive(p)];
        return *this;
    }
    /** Start the agent from a law over its states, by state name (missing states have probability 0). */
    Agent& set_initial_distribution(const std::map<std::string, double>& p) {
        if (d_->has_vars) throw value_error("a typed-variable agent starts from its initial valuation");
        for (const auto& kv : p)
            if (std::find(d_->states.begin(), d_->states.end(), kv.first) == d_->states.end())
                throw value_error("unknown state in the initial distribution of " + d_->name);
        std::vector<double> v;
        for (const std::string& s : d_->states) {
            auto it = p.find(s);
            v.push_back(it == p.end() ? 0.0 : it->second);
        }
        return set_initial_distribution(v);
    }
    Agent& setInitialDistribution(const std::vector<double>& p) { return set_initial_distribution(p); }
    Agent& setInitialDistribution(const std::map<std::string, double>& p) { return set_initial_distribution(p); }

    /**
     * Add a guarded command to a typed-variable agent (`command`). `guard(v)`
     * and `update(v)` take the agent's variables; `update` returns the
     * variables it changes. A command is disabled where its guard is false or
     * its update leaves a domain.
     */
    Agent& command(const std::string& action, const CommandOptions& o) {
        if (!d_->has_vars) throw value_error("command() applies to agents declared with vars; use active/passive/immediate");
        detail::identifier(action, "action name");
        detail::Command c;
        c.action = action;
        c.role = o.role;
        if (o.role == Role::Active) {
            if (!o.rate) throw value_error("an active command needs a rate");
            c.value = *o.rate;
        } else {
            c.value = o.weight ? *o.weight : CommandValue(1.0);
        }
        c.guard = o.guard;
        c.update = o.update;
        c.priority = o.priority;
        c.label = o.label;
        d_->commands.push_back(c);
        return *this;
    }
    /** `command(action, rate, guard, update[, role, priority, label])`; for a non-active role `value` is the weight. */
    Agent& command(const std::string& action, const CommandValue& value, std::function<bool(const Vars&)> guard,
                   std::function<Vars(const Vars&)> update, Role role = Role::Active, int priority = 0,
                   const std::string& label = std::string()) {
        CommandOptions o;
        o.role = role;
        if (role == Role::Active)
            o.rate = value;
        else
            o.weight = value;
        o.guard = std::move(guard);
        o.update = std::move(update);
        o.priority = priority;
        o.label = label;
        return command(action, o);
    }

    /** `n` copies of `prototype` named `<name>_0` ... `<name>_{n-1}`, labels suffixed `[i]` (`Agent.array`). */
    static std::vector<Agent> array(const Agent& prototype, long n) {
        if (n < 1) throw value_error("n must be a positive integer");
        std::vector<Agent> copies;
        for (long i = 0; i < n; ++i) {
            Agent clone;
            clone.d_ = std::make_shared<detail::AgentData>(*prototype.d_);
            clone.d_->name = detail::identifier(prototype.name() + "_" + std::to_string(i), "agent name");
            const std::string suffix = "[" + std::to_string(i) + "]";
            for (Transition& t : clone.d_->transitions)
                for (std::string& l : t.label) l += suffix;
            for (detail::Command& c : clone.d_->commands)
                if (!c.label.empty()) c.label += suffix;
            copies.push_back(clone);
        }
        return copies;
    }

    /** The immutable record (`_record`); a typed-variable agent is expanded from its initial valuation. */
    AgentRecord record() const {
        if (d_->has_vars) return expand_vars();
        if (d_->unbounded_queue && d_->unbounded_template && d_->transitions != *d_->unbounded_template)
            throw value_error("Unbounded queue transitions cannot be modified directly.");
        AgentRecord r;
        r.name = d_->name;
        r.states = d_->states;
        r.initial = d_->initial;
        r.transitions = d_->transitions;
        r.initial_distribution = d_->initial_distribution;
        r.unbounded_queue = d_->unbounded_queue;
        r.unbounded_initial = d_->unbounded_initial;
        if (d_->queue_info && d_->queue_template && d_->transitions == *d_->queue_template)
            r.queue_info = d_->queue_info;
        r.discrete = d_->discrete;
        return r;
    }

    /** Rebuild a builder agent from a parsed record (as Composition.from_string does). */
    static Agent from_record(const AgentRecord& value) {
        Agent agent(value.name, value.states, value.initial);
        agent.d_->transitions = value.transitions;
        agent.d_->initial_distribution = value.initial_distribution;
        return agent;
    }

  private:
    friend class Composition;
    friend class detail::Records;
    std::shared_ptr<detail::AgentData> d_;

    Agent() {}

    Agent& add(const std::string& source, const std::string& action, double value, ValueFn fn,
               const std::string& target, Role role, int priority, const std::optional<std::string>& label) {
        if (d_->has_vars) throw value_error("Unknown state in " + d_->name);
        detail::identifier(action, "action name");
        if (std::find(d_->states.begin(), d_->states.end(), source) == d_->states.end() ||
            std::find(d_->states.begin(), d_->states.end(), target) == d_->states.end())
            throw value_error("Unknown state in " + d_->name);
        // no label is the default `agent.action`; an EMPTY label is refused (builder.py `_add`)
        if (label && label->empty()) throw value_error("an action label must be a nonempty string");
        if (!fn && (!std::isfinite(value) || value <= 0))
            throw value_error("Rates and weights must be finite and positive");
        Transition t;
        t.source = source;
        t.action = action;
        t.role = role;
        t.value = fn ? 0.0 : value;
        t.target = target;
        t.priority = priority;
        if (label) t.label.push_back(*label);
        t.fn = std::move(fn);
        d_->transitions.push_back(t);
        return *this;
    }

    /** Enumerate the reachable valuations and expand commands into transitions (`_expand_vars`). */
    AgentRecord expand_vars() const {
        std::vector<std::string> names;
        for (const auto& v : d_->vars) names.push_back(v.first);
        auto as_vars = [&](const std::vector<long>& state) {
            Vars v;
            for (std::size_t i = 0; i < names.size(); ++i) v[names[i]] = state[i];
            return v;
        };
        auto in_domain = [&](const Vars& v) {
            for (const auto& d : d_->vars)
                if (std::find(d.second.begin(), d.second.end(), v.at(d.first)) == d.second.end()) return false;
            return true;
        };
        struct Raw {
            std::vector<long> source, target;
            const detail::Command* cmd;
            double value;
            ValueFn fn;
        };
        std::vector<std::vector<long>> states{d_->initial_vars};
        std::map<std::vector<long>, std::size_t> seen{{d_->initial_vars, 0}};
        std::vector<Raw> raw;
        for (std::size_t k = 0; k < states.size(); ++k) {
            const std::vector<long> state = states[k];
            const Vars v = as_vars(state);
            for (const detail::Command& c : d_->commands) {
                if (c.guard && !c.guard(v)) continue;
                Vars changes = c.update ? c.update(v) : Vars();
                for (const auto& kv : changes)
                    if (!v.count(kv.first))
                        throw value_error("the update of " + d_->name + "." + c.action +
                                          " must return a dict of its variables");
                Vars nxt = v;
                for (const auto& kv : changes) nxt[kv.first] = kv.second;
                if (!in_domain(nxt)) continue;
                Raw r;
                r.source = state;
                for (const std::string& n : names) r.target.push_back(nxt.at(n));
                r.cmd = &c;
                r.value = 0.0;
                if (c.value.joint) {
                    const std::function<double(const Vars&, const StateView&)> f = c.value.joint;
                    const Vars local = v;
                    r.fn = [f, local](const StateView& view) { return f(local, view); };
                } else if (c.value.local) {
                    const double val = c.value.local(v);
                    if (!std::isfinite(val) || val < 0)
                        throw value_error(d_->name + "." + c.action +
                                          ": rates and weights must be finite and nonnegative");
                    if (val == 0) continue;
                    r.value = val;
                } else {
                    r.value = c.value.constant;
                }
                raw.push_back(r);
                if (!seen.count(r.target)) {
                    seen[r.target] = states.size();
                    states.push_back(r.target);
                }
            }
        }
        AgentRecord rec;
        rec.name = d_->name;
        for (const auto& s : states) rec.states.push_back(detail::valuation_name(s));
        rec.initial = detail::valuation_name(d_->initial_vars);
        for (const Raw& r : raw) {
            Transition t;
            t.source = detail::valuation_name(r.source);
            t.action = r.cmd->action;
            t.role = r.cmd->role;
            t.value = r.value;
            t.target = detail::valuation_name(r.target);
            t.priority = r.cmd->priority;
            if (!r.cmd->label.empty()) t.label.push_back(r.cmd->label);
            t.fn = r.fn;
            rec.transitions.push_back(t);
        }
        rec.var_names = names;
        rec.var_values = states;
        return rec;
    }
};

struct ActionRef {
    Agent agent;
    std::string name;
};

inline ActionRef Agent::action(const std::string& name) const {
    detail::identifier(name, "action name");
    bool any = false;
    for (const Transition& t : d_->transitions)
        if (t.action == name) any = true;
    for (const detail::Command& c : d_->commands)
        if (c.action == name) any = true;
    if (!any) throw value_error("Unknown action " + d_->name + "." + name);
    return ActionRef{*this, name};
}

/**
 * An action of a node of an embedded LINE model (`NodeRef`): `key` is the
 * `(node, EventType, class | mode)` key, `part` the name of the embedded part
 * that owns the node.
 */
struct NodeRef {
    std::string part;
    NodeEvent key;
};

/** Keyword arguments of `Composition::add` for an embedded LINE model. */
struct AddOptions {
    /** Names the embedded part; required when two parts would share node names. */
    std::string prefix;
    /** Bounds open classes as SolverCTMC's cutoff does. */
    std::optional<double> cutoff;
};

struct ActionSpec;

Model parse(const std::string& source);

/**
 * A collection of agents and embedded LINE models with atomic
 * synchronisations (`Composition`). Changes to agents are reflected on the
 * next `get_struct()`; an embedded model is re-read after `refresh()`.
 *
 * An embedded LINE model is held by reference when added as a `qn::Network`
 * lvalue (so `refresh()` sees later edits), and must outlive the composition.
 */
class Composition {
  public:
    Composition() : Composition(std::string("LAL"), std::vector<Agent>()) {}
    explicit Composition(const std::string& name) : Composition(name, std::vector<Agent>()) {}
    explicit Composition(const char* name) : Composition(std::string(name), std::vector<Agent>()) {}
    explicit Composition(const std::vector<Agent>& agents) : Composition(std::string("LAL"), agents) {}
    Composition(const std::string& name, const std::vector<Agent>& agents) : name_(name), agents_(agents) {
        std::set<std::string> names;
        for (const Agent& a : agents) names.insert(a.name());
        if (names.size() != agents.size()) throw value_error("Agent names must be unique within a composition");
    }
    Composition(std::initializer_list<Agent> agents) : Composition(std::vector<Agent>(agents)) {}

    const std::string& name() const { return name_; }

    /** Add a hand-declared agent. */
    Composition& add(const Agent& agent) {
        for (const Agent& a : agents_)
            if (a.name() == agent.name()) throw value_error("Agent names must be unique within a composition");
        for (const auto& p : embedded_)
            if (p->name() == agent.name()) throw value_error("Agent names must be unique within a composition");
        agents_.push_back(agent);
        return *this;
    }

    /** Nest a composition: its agents, embedded models, synchronisations, hidden labels and rewards join this one. */
    Composition& add(const Composition& model) {
        std::set<std::string> names, theirs;
        for (const Agent& a : agents_) names.insert(a.name());
        for (const auto& p : embedded_) names.insert(p->name());
        for (const Agent& a : model.agents_) theirs.insert(a.name());
        for (const auto& p : model.embedded_) theirs.insert(p->name());
        std::vector<std::string> common;
        for (const std::string& n : names)
            if (theirs.count(n)) common.push_back(n);
        if (!common.empty()) {
            std::string list;
            for (const std::string& n : common) list += (list.empty() ? "'" : ", '") + n + "'";
            throw value_error("nested composition repeats part names: [" + list + "]");
        }
        bool unprefixed = false;
        for (const auto& p : embedded_) unprefixed = unprefixed || p->prefix().empty();
        for (const auto& p : model.embedded_) unprefixed = unprefixed || p->prefix().empty();
        if (!embedded_.empty() && !model.embedded_.empty() && unprefixed)
            throw value_error("several embedded models need distinct prefix= values");
        agents_.insert(agents_.end(), model.agents_.begin(), model.agents_.end());
        embedded_.insert(embedded_.end(), model.embedded_.begin(), model.embedded_.end());
        syncs_.insert(syncs_.end(), model.syncs_.begin(), model.syncs_.end());
        min_syncs_.insert(min_syncs_.end(), model.min_syncs_.begin(), model.min_syncs_.end());
        ext_syncs_.insert(ext_syncs_.end(), model.ext_syncs_.begin(), model.ext_syncs_.end());
        hidden_.insert(model.hidden_.begin(), model.hidden_.end());
        for (const auto& r : model.rewards_) set_reward_(r.first, r.second);
        return *this;
    }

    /** Embed a LINE Network held by reference: each node becomes an agent (defined in embed.h). */
    Composition& add(qn::Network<double>& network, const AddOptions& o = AddOptions());
    /** Embed a LINE Network the composition shares ownership of (defined in embed.h). */
    Composition& add(std::shared_ptr<qn::Network<double>> network, const AddOptions& o = AddOptions());
    /** Embed a LINE Environment: a stage agent plus its stage networks (defined in embed.h). */
    Composition& add(const env::Environment<double>& environment, const AddOptions& o = AddOptions());
    /** Embed a LayeredNetwork through LINE's own LQN2QN translation (defined in embed.h). */
    Composition& add(const lqn::LqnModel<double>& layered, const AddOptions& o = AddOptions());
    /** Embed a MarkovProcess (one agent) or a MarkovChain (one discrete-time agent) (defined in embed.h). */
    Composition& add(const lang::processes::MarkovChainModel<double>& chain, const AddOptions& o = AddOptions());
    /** Embed a Workflow as one renewal agent labelled by activity (defined in embed.h). */
    Composition& add(workflow::Workflow<double>& wf, const AddOptions& o = AddOptions());

    /** Add an embedded part built elsewhere (`embed_part`). */
    Composition& add_part(std::shared_ptr<EmbeddedPart> part) {
        detail::identifier(part->name(),
                           "embedded model name (give prefix= when the model name is not an identifier)");
        for (const auto& p : embedded_)
            if (p->name() == part->name())
                throw value_error("a part named " + part->name() +
                                  " is already in the composition; give a distinct prefix");
        for (const Agent& a : agents_)
            if (a.name() == part->name())
                throw value_error("a part named " + part->name() +
                                  " is already in the composition; give a distinct prefix");
        if (!embedded_.empty() && part->prefix().empty())
            throw value_error("several embedded models need distinct prefix= values");
        for (const auto& p : embedded_)
            if (p->prefix().empty()) throw value_error("several embedded models need distinct prefix= values");
        embedded_.push_back(part);
        return *this;
    }

    /**
     * Make actions internal (`hide`): they still occur, but leave the action
     * tables. Each action is named as in `getAvgAct`; an open class or a
     * trailing `[*]` hides the whole family (defined in tables.h).
     */
    Composition& hide(const ActionSpec& action);
    Composition& hide(const std::vector<ActionSpec>& actions);

    /**
     * Declare a state reward `fn(view)`, read back with `getAvgReward()`.
     * `view[agent]` is an agent's local state; `view.node(part, node)` the
     * state row of a node of an embedded LINE model.
     */
    Composition& setReward(const std::string& name, RewardFn fn) {
        if (name.empty()) throw value_error("a reward needs a nonempty name");
        if (!fn) throw value_error("a reward is a callable of the joint-state view");
        set_reward_(name, std::move(fn));
        return *this;
    }
    Composition& set_reward(const std::string& name, RewardFn fn) { return setReward(name, std::move(fn)); }

    /** Re-read every embedded LINE model after it was changed. */
    Composition& refresh() {
        for (const auto& p : embedded_) p->refresh();
        return *this;
    }

    /**
     * A node action of an embedded LINE model (`action`): `node` and
     * `jobclass` are names, `mode` a Petri-net mode for ENABLE/FIRE. Leaving
     * the class out matches every class; `part` selects the embedded part when
     * there are several.
     */
    NodeRef action(const std::string& node, lang::EventType event,
                   const std::optional<std::string>& jobclass = std::nullopt,
                   const std::optional<std::string>& mode = std::nullopt,
                   const std::optional<std::string>& part = std::nullopt) const {
        const std::shared_ptr<EmbeddedPart> p = part_of(part);
        return NodeRef{p->name(), p->resolve(node, event, jobclass, mode)};
    }
    NodeRef action(const char* node, lang::EventType event, const std::optional<std::string>& jobclass = std::nullopt,
                   const std::optional<std::string>& mode = std::nullopt,
                   const std::optional<std::string>& part = std::nullopt) const {
        return action(std::string(node), event, jobclass, mode, part);
    }
    /** The same by 1-based node and class indices of the embedded network (class 0: every class). */
    NodeRef action(std::size_t node, lang::EventType event, std::size_t jobclass = 0,
                   const std::optional<std::string>& part = std::nullopt) const {
        const std::shared_ptr<EmbeddedPart> p = part_of(part);
        const std::optional<std::string> cls =
            jobclass == 0 ? std::optional<std::string>() : std::optional<std::string>(p->class_name(jobclass));
        return NodeRef{p->name(), p->resolve(p->node_name(node), event, cls, std::nullopt)};
    }

    /** Synchronise one active action with one or more hand passive actions. */
    Composition& synchronize(const ActionRef& active, const std::vector<ActionRef>& passives) {
        return synchronize(active, passives, std::vector<NodeRef>());
    }
    Composition& synchronize(const ActionRef& active, const ActionRef& passive) {
        return synchronize(active, std::vector<ActionRef>{passive});
    }
    /** The hand action injects an arrival of an open class at a node of an embedded network. */
    Composition& synchronize(const ActionRef& active, const NodeRef& node) {
        return synchronize(active, std::vector<ActionRef>(), std::vector<NodeRef>{node});
    }
    /** One active action with hand passives and injected node arrivals. */
    Composition& synchronize(const ActionRef& active, const std::vector<ActionRef>& passives,
                             const std::vector<NodeRef>& nodes) {
        if (passives.empty() && nodes.empty())
            throw value_error("Synchronization requires at least one passive endpoint");
        if (!owns(active.agent)) throw value_error("Synchronization endpoints must belong to the composition");
        for (const ActionRef& p : passives)
            if (!owns(p.agent)) throw value_error("Synchronization endpoints must belong to the composition");
        Sync s;
        s.active = Endpoint(active.agent.name(), active.name);
        for (const ActionRef& p : passives) s.passive.push_back(Endpoint(p.agent.name(), p.name));
        for (const NodeRef& n : nodes) s.node_passive.push_back(std::make_pair(n.part, n.key));
        std::vector<std::string> agent_names{s.active.first};
        for (const Endpoint& p : s.passive) agent_names.push_back(p.first);
        for (const auto& p : s.node_passive) agent_names.push_back(p.first);
        if (std::set<std::string>(agent_names.begin(), agent_names.end()).size() != agent_names.size())
            throw value_error("Synchronization requires distinct agents");
        std::set<Endpoint> used_active, used_passive;
        for (const Sync& x : syncs_) {
            used_active.insert(x.active);
            used_passive.insert(x.passive.begin(), x.passive.end());
        }
        for (const MinSync& x : min_syncs_) used_active.insert(x.active.begin(), x.active.end());
        bool reused = used_active.count(s.active) || used_passive.count(s.active);
        for (const Endpoint& p : s.passive)
            if (used_active.count(p)) reused = true;
        if (reused) throw value_error("An endpoint can participate in only one synchronization");
        // validate_model checks roles; other passive actions may be connected
        // later, so the unconnected-passive rule waits for the full composition
        std::vector<Sync> trial = syncs_;
        trial.push_back(s);
        model_checked(&trial, nullptr);
        syncs_.push_back(s);
        return *this;
    }
    /**
     * Hand passives join every network event that carries the node key, and
     * block it while they are disabled (`synchronize(node action, passives)`).
     */
    Composition& synchronize(const NodeRef& active, const std::vector<ActionRef>& passives) {
        if (passives.empty()) throw value_error("Synchronization requires at least one passive endpoint");
        for (const ActionRef& p : passives)
            if (!owns(p.agent)) throw value_error("Synchronization endpoints must belong to the composition");
        ExtSync x;
        x.agent = active.part;
        x.pattern = active.key;
        for (const ActionRef& p : passives) x.passive.push_back(Endpoint(p.agent.name(), p.name));
        std::vector<ExtSync> trial = ext_syncs_;
        trial.push_back(x);
        model_checked(nullptr, &trial);
        ext_syncs_.push_back(x);
        return *this;
    }
    Composition& synchronize(const NodeRef& active, const ActionRef& passive) {
        return synchronize(active, std::vector<ActionRef>{passive});
    }

    /**
     * Synchronise active actions at the minimum enabled total rate. Each
     * participant's enabled transition is sampled proportionally to its local
     * rate or passive weight; any disabled participant blocks the event, and
     * the first active action names it.
     */
    Composition& synchronize_min(const std::vector<ActionRef>& actives,
                                 const std::vector<ActionRef>& passives = std::vector<ActionRef>()) {
        if (actives.size() < 2)
            throw value_error("minimum synchronization requires at least two active action references");
        for (const ActionRef& r : actives)
            if (!owns(r.agent)) throw value_error("Synchronization endpoints must belong to the composition");
        for (const ActionRef& r : passives)
            if (!owns(r.agent)) throw value_error("Synchronization endpoints must belong to the composition");
        MinSync s;
        for (const ActionRef& r : actives) s.active.push_back(Endpoint(r.agent.name(), r.name));
        for (const ActionRef& r : passives) s.passive.push_back(Endpoint(r.agent.name(), r.name));
        std::vector<Endpoint> endpoints = s.active;
        endpoints.insert(endpoints.end(), s.passive.begin(), s.passive.end());
        std::set<std::string> ag;
        for (const Endpoint& e : endpoints) ag.insert(e.first);
        if (ag.size() != endpoints.size()) throw value_error("Synchronization requires distinct agents");
        std::set<Endpoint> used;
        for (const Sync& x : syncs_) {
            used.insert(x.active);
            used.insert(x.passive.begin(), x.passive.end());
        }
        for (const MinSync& x : min_syncs_) {
            used.insert(x.active.begin(), x.active.end());
            used.insert(x.passive.begin(), x.passive.end());
        }
        for (const Endpoint& e : endpoints)
            if (used.count(e)) throw value_error("An endpoint can participate in only one synchronization");
        const Model candidate = model();
        for (const Endpoint& e : s.active) check_role(candidate, e, Role::Active);
        for (const Endpoint& e : s.passive) check_role(candidate, e, Role::Passive);
        min_syncs_.push_back(s);
        return *this;
    }

    /** The current model snapshot (`_model`). */
    Model model(const std::vector<Sync>* syncs = nullptr, const std::vector<ExtSync>* ext_syncs = nullptr) const {
        if (agents_.empty() && embedded_.empty()) throw value_error("Composition requires one or more agents");
        Model m;
        std::set<std::string> names;
        for (const Agent& a : agents_) {
            detail::identifier(a.name(), "agent name");
            names.insert(a.name());
            m.agents.push_back(a.record());
        }
        if (names.size() != agents_.size()) throw value_error("Agent names must be unique within a composition");
        m.syncs = syncs ? *syncs : syncs_;
        for (const auto& part : embedded_) {
            std::set<std::string> injected;
            for (const Sync& s : m.syncs)
                for (const auto& p : s.node_passive)
                    if (p.first == part->name() && p.second.index) injected.insert(*p.second.index);
            part->set_injected(injected);
        }
        for (const auto& part : embedded_) {
            AgentRecord r;
            r.name = part->name();
            r.embedded = part;
            m.agents.push_back(r);
        }
        m.min_syncs = min_syncs_;
        m.ext_syncs = ext_syncs ? *ext_syncs : ext_syncs_;
        m.hidden = hidden_;
        m.rewards = rewards_;
        return m;
    }

    /** Finite CTMC states, generator and labelled event matrices (`get_struct`). */
    Compiled get_struct() const {
        const Model m = model();
        validate_model(m);
        return compile_model(m);
    }

    const std::vector<Agent>& agents() const { return agents_; }
    const std::vector<std::shared_ptr<EmbeddedPart>>& embedded() const { return embedded_; }
    const std::vector<Sync>& syncs() const { return syncs_; }
    const std::vector<MinSync>& min_syncs() const { return min_syncs_; }
    const std::vector<ExtSync>& ext_syncs() const { return ext_syncs_; }
    const std::set<std::string>& hidden() const { return hidden_; }
    const std::vector<std::pair<std::string, RewardFn>>& rewards() const { return rewards_; }

    /** Parse a `.lal` declaration into a programmatic composition (`from_string`). */
    static Composition from_string(const std::string& source);
    /** Load a `.lal` declaration from a UTF-8 file (`from_file`). */
    static Composition from_file(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) throw value_error("Cannot read " + path);
        std::ostringstream os;
        os << in.rdbuf();
        return from_string(os.str());
    }

    /**
     * Provenance of a composition built over a flattened LINE CTMC: set by the
     * caller that builds one (the test helper twin of `network_ctmc`). The
     * solvers read `source_truncated`: a truncated import is not exact.
     */
    std::optional<Matrix<double>> source_state_space;
    std::vector<std::string> source_event_order;
    std::optional<std::vector<std::size_t>> source_sync;
    bool source_truncated = false;

  private:
    friend struct ActionSpec;
    friend struct detail::Lowering;
    std::string name_;
    std::vector<Agent> agents_;
    std::vector<std::shared_ptr<EmbeddedPart>> embedded_;
    std::vector<Sync> syncs_;
    std::vector<MinSync> min_syncs_;
    std::vector<ExtSync> ext_syncs_;
    std::set<std::string> hidden_;
    std::vector<std::pair<std::string, RewardFn>> rewards_;

    void set_reward_(const std::string& name, RewardFn fn) {
        for (auto& r : rewards_)
            if (r.first == name) {
                r.second = std::move(fn);
                return;
            }
        rewards_.push_back(std::make_pair(name, std::move(fn)));
    }

    std::shared_ptr<EmbeddedPart> part_of(const std::optional<std::string>& part) const {
        if (embedded_.empty()) throw value_error("the composition embeds no LINE model");
        if (!part) {
            if (embedded_.size() > 1) throw value_error("several embedded models: give part=<prefix>");
            return embedded_.front();
        }
        for (const auto& p : embedded_)
            if (p->name() == *part) return p;
        throw value_error("no embedded model named " + *part);
    }

    /** A trial snapshot validated as `_model(syncs=..., ext_syncs=...)` does: an unconnected passive may wait. */
    void model_checked(const std::vector<Sync>* syncs, const std::vector<ExtSync>* ext_syncs) const {
        const Model m = model(syncs, ext_syncs);
        try {
            validate_model(m, true);
        } catch (const InputError& exc) {
            if (std::string(exc.what()).find("Unconnected passive action") == std::string::npos) throw;
        }
    }

    bool owns(const Agent& a) const {
        for (const Agent& b : agents_)
            if (b.same(a)) return true;
        return false;
    }

    static void check_role(const Model& m, const Endpoint& ep, Role role) {
        bool any = false, bad = false;
        for (const Transition& t : m.agent(ep.first).transitions)
            if (t.action == ep.second) {
                any = true;
                if (t.role != role) bad = true;
            }
        if (!any || bad)
            throw value_error(endpoint_repr(ep) + " must have only " + role_name(role) + " transitions");
    }
};

namespace detail {

/** The `.lal` tokenizer and recursive-descent parser (`core.Parser`). */
class Parser {
  public:
    explicit Parser(const std::string& source) {
        static const std::regex token(
            R"(\s+|#[^\n]*|->|-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z_][A-Za-z_0-9]*|[{}\[\]():;,=.<>])");
        std::size_t pos = 0;
        auto line_of = [&](std::size_t p) {
            return static_cast<int>(std::count(source.begin(), source.begin() + static_cast<long>(p), '\n')) + 1;
        };
        while (pos < source.size()) {
            std::smatch m;
            const auto begin = source.begin() + static_cast<long>(pos);
            if (!std::regex_search(begin, source.end(), m, token, std::regex_constants::match_continuous) ||
                m.length(0) == 0) {
                throw value_error("Unexpected character at line " + std::to_string(line_of(pos)) + ": '" +
                                  std::string(1, source[pos]) + "'");
            }
            const std::string s = m.str(0);
            const bool space = std::all_of(s.begin(), s.end(), [](char c) { return std::isspace(static_cast<unsigned char>(c)); });
            if (!space && s[0] != '#') tokens_.push_back({s, line_of(pos)});
            pos += static_cast<std::size_t>(m.length(0));
        }
    }

    Model parse() {
        Model model;
        auto has = [&](const std::string& n) { return model.has_agent(n); };
        while (peek()) {
            const std::string kind = take();
            if (kind == "param") {
                const std::string name = this->name();
                take("=");
                const double value = number();
                take(";");
                if (params_.count(name)) throw value_error("Duplicate parameter " + name);
                params_[name] = value;
            } else if (kind == "agent") {
                const std::string name = this->name();
                take("{");
                take("state");
                std::vector<std::string> states{this->name()};
                while (peek_is(",")) {
                    take(",");
                    states.push_back(this->name());
                }
                take(";");
                take("initial");
                std::optional<std::vector<double>> distribution;
                std::string initial;
                if (peek_is("[")) {
                    // initial [p_0, ..., p_n]: a distribution over the declared states, in order
                    take("[");
                    distribution = std::vector<double>();
                    while (true) {
                        distribution->push_back(to_float(take()));
                        if (!peek_is(",")) break;
                        take(",");
                    }
                    take("]");
                    if (distribution->size() != states.size())
                        throw value_error("initial distribution of " + name + " needs one probability per state");
                    std::size_t first = 0;
                    for (std::size_t i = 0; i < distribution->size(); ++i)
                        if ((*distribution)[i] > 0) {
                            first = i;
                            break;
                        }
                    initial = states[first];
                } else {
                    initial = this->name();
                }
                take(";");
                std::vector<Transition> transitions;
                while (!peek_is("}")) {
                    Transition t;
                    t.source = this->name();
                    take(":");
                    take("(");
                    t.action = this->name();
                    take(",");
                    const std::string role = take();
                    if (role == "rate") {
                        take("=");
                        t.value = number();
                        t.role = Role::Active;
                    } else if (role == "passive") {
                        t.value = 1.0;
                        t.role = Role::Passive;
                        if (peek_is(",")) {
                            take(",");
                            take("weight");
                            take("=");
                            t.value = number();
                        }
                    } else if (role == "immediate") {
                        // s: (a, immediate[, weight = w][, priority = p]) -> t;
                        t.value = 1.0;
                        t.role = Role::Immediate;
                        while (peek_is(",")) {
                            take(",");
                            const std::string key = take();
                            take("=");
                            if (key == "weight") {
                                t.value = number();
                            } else if (key == "priority") {
                                const std::string raw = take();
                                static const std::regex integer(R"(-?\d+)");
                                if (!std::regex_match(raw, integer)) throw value_error("priority must be an integer");
                                // Python's int is unbounded; an int priority is not, so a literal
                                // past its range is the parser's input error at its line
                                try {
                                    t.priority = std::stoi(raw);
                                } catch (const std::out_of_range&) {
                                    throw value_error("Line " + std::to_string(tokens_[i_ - 1].second) +
                                                      ": priority " + raw + " is out of range");
                                }
                            } else {
                                throw value_error("Unknown immediate attribute '" + key + "'");
                            }
                        }
                    } else {
                        throw value_error("Unknown action role '" + role + "'");
                    }
                    take(")");
                    take("->");
                    t.target = this->name();
                    take(";");
                    transitions.push_back(t);
                }
                take("}");
                if (has(name)) throw value_error("Duplicate agent " + name);
                std::set<std::string> u(states.begin(), states.end());
                if (u.size() != states.size() || !u.count(initial))
                    throw value_error("Invalid states or initial state in " + name);
                for (const Transition& t : transitions)
                    if (!u.count(t.source) || !u.count(t.target)) throw value_error("Unknown state in " + name);
                AgentRecord rec;
                rec.name = name;
                rec.states = states;
                rec.initial = initial;
                rec.transitions = transitions;
                rec.initial_distribution = distribution;
                model.agents.push_back(rec);
            } else if (kind == "system") {
                take("{");
                while (!peek_is("}")) {
                    const std::string k = take();
                    if (k == "synchronize_min") {
                        MinSync s;
                        s.active.push_back(endpoint());
                        while (peek_is(",")) {
                            take(",");
                            s.active.push_back(endpoint());
                        }
                        if (peek_is("->")) {
                            take("->");
                            s.passive.push_back(endpoint());
                            while (peek_is(",")) {
                                take(",");
                                s.passive.push_back(endpoint());
                            }
                        }
                        take(";");
                        model.min_syncs.push_back(s);
                        continue;
                    }
                    if (k != "synchronize") throw value_error("Unknown synchronization '" + k + "'");
                    Sync s;
                    s.active = endpoint();
                    take("->");
                    s.passive.push_back(endpoint());
                    while (peek_is(",")) {
                        take(",");
                        s.passive.push_back(endpoint());
                    }
                    take(";");
                    model.syncs.push_back(s);
                }
                take("}");
            } else {
                throw value_error("Unknown declaration '" + kind + "'");
            }
        }
        validate_model(model, true);
        return model;
    }

  private:
    std::vector<std::pair<std::string, int>> tokens_;
    std::size_t i_ = 0;
    std::map<std::string, double> params_;

    const std::string* peek() const { return i_ < tokens_.size() ? &tokens_[i_].first : nullptr; }
    bool peek_is(const std::string& s) const { return peek() && *peek() == s; }

    std::string take(const std::string& expected = std::string()) {
        if (i_ == tokens_.size())
            throw value_error("Unexpected end of input; expected " + (expected.empty() ? std::string("token") : expected));
        const auto& tok = tokens_[i_];
        if (!expected.empty() && tok.first != expected)
            throw value_error("Line " + std::to_string(tok.second) + ": expected '" + expected + "', got '" +
                              tok.first + "'");
        ++i_;
        return tok.first;
    }

    std::string name() {
        const std::string v = take();
        if (!is_identifier(v)) throw value_error("Expected identifier, got '" + v + "'");
        return v;
    }

    /** Python float(): a full numeric literal (or inf/nan spellings), else nullopt. */
    static std::optional<double> try_float(const std::string& s) {
        std::string t = s;
        std::string low;
        for (char c : t) low += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        if (low == "inf" || low == "infinity" || low == "+inf") return HUGE_VAL;
        if (low == "-inf" || low == "-infinity") return -HUGE_VAL;
        if (low == "nan") return std::nan("");
        try {
            std::size_t used = 0;
            const double v = std::stod(t, &used);
            if (used == t.size()) return v;
        } catch (...) {
        }
        return std::nullopt;
    }

    static double to_float(const std::string& s) {
        const auto v = try_float(s);
        if (!v) throw value_error("could not convert string to float: '" + s + "'");
        return *v;
    }

    double number() {
        const std::string v = take();
        double n;
        const auto f = try_float(v);
        if (f) {
            n = *f;
        } else {
            auto it = params_.find(v);
            if (it == params_.end()) throw value_error("Unknown parameter '" + v + "'");
            n = it->second;
        }
        if (!std::isfinite(n) || n <= 0) throw value_error("Rates and weights must be finite and positive");
        return n;
    }

    Endpoint endpoint() {
        const std::string a = name();
        take(".");
        return Endpoint(a, name());
    }
};

}  // namespace detail

/** Parse a `.lal` source into a validated model record (`core.parse`). */
inline Model parse(const std::string& source) { return detail::Parser(source).parse(); }

inline Composition Composition::from_string(const std::string& source) {
    const Model record = parse(source);
    std::vector<Agent> agents;
    for (const AgentRecord& r : record.agents) agents.push_back(Agent::from_record(r));
    auto find = [&](const std::string& n) -> const Agent& {
        for (const Agent& a : agents)
            if (a.name() == n) return a;
        throw value_error("Unknown agent " + n);
    };
    Composition result(agents);
    for (const Sync& s : record.syncs) {
        std::vector<ActionRef> ps;
        for (const Endpoint& p : s.passive) ps.push_back(find(p.first).action(p.second));
        result.synchronize(find(s.active.first).action(s.active.second), ps);
    }
    for (const MinSync& s : record.min_syncs) {
        std::vector<ActionRef> as, ps;
        for (const Endpoint& p : s.active) as.push_back(find(p.first).action(p.second));
        for (const Endpoint& p : s.passive) ps.push_back(find(p.first).action(p.second));
        result.synchronize_min(as, ps);
    }
    return result;
}

}  // namespace lal
}  // namespace line

#include "line/lang/lal/records.h"
#include "line/lang/lal/tables.h"
#include "line/lang/lal/embed.h"

#endif  // LINE_LANG_LAL_BUILDER_H

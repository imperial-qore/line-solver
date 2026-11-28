/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_CORE_H
#define LINE_LANG_LAL_CORE_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the finite-agent model record, its validation,
 * the joint-state event kernels and the labelled finite CTMC compiler.
 *
 * Port of python/line_solver/lal/core.py (model record, validate_model,
 * passive_endpoints, events, selected, event_kernel, compile_model,
 * _complement, StateView, model_features). The semantics are the Python
 * ones exactly:
 *
 *  - an ACTIVE transition carries a rate, a PASSIVE one a positive weight that
 *    is normalised within each partner's current state, and an IMMEDIATE one a
 *    positive weight: it fires in zero time;
 *  - rates and weights may be FUNCTIONAL, a `std::function` of the joint-state
 *    view (`StateView`);
 *  - a synchronised active transition is blocked when any passive partner has
 *    no matching transition; unsynchronised active actions are local;
 *  - immediate actions have MAXIMAL PROGRESS: in a state where any immediate
 *    event is enabled only the immediate events of the highest priority fire,
 *    in proportion to their weights, and timed actions wait. Such VANISHING
 *    states are eliminated by stochastic complementation in `compile_model`;
 *  - timed actions of one agent are ordered by `priority`: an action is
 *    disabled while a timed action of the same agent with a higher priority is
 *    enabled;
 *  - `synchronize_min` fires at the minimum of the enabled active totals,
 *    samples each participant proportionally and is labelled by its first
 *    active endpoint;
 *  - an agent may be an EMBEDDED LINE model (`EmbeddedPart`, see embed.h),
 *    whose events carry `NodeEvent` keys `(node, EventType, class | mode)`;
 *  - self-events stay in the event matrices (they are observable) but are
 *    excluded from the generator, whose diagonal is the negated off-diagonal
 *    row sum.
 *
 * Joint states are vectors of LOCAL STATE INDICES, one per agent in
 * declaration order. For an embedded agent the local index is the global state
 * index of the embedded model. `Compiled::state_names` spells joint states as
 * the Python tuples of state names.
 *
 * Two kernels are exposed. `Events` is the extended kernel every exact path
 * reads. `EventKernel` is the legacy timed kernel of the decomposition and
 * matrix-analytic methods; it refuses compositions with immediate, embedded or
 * multi-label actions, so a path built on it cannot silently misread them.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "line/lang/lang_types.h"
#include "line/util/error.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace lal {

/** Raised when finite-state compilation exceeds a configured resource limit. */
class StateSpaceLimitError : public InputError {
  public:
    explicit StateSpaceLimitError(const std::string& what) : InputError(ErrorKind("StateSpace"), what) {}
};

/** `LINE:input:Unspecified`, the C++ spelling of the Python ValueError raised throughout LAL. */
inline InputError value_error(const std::string& what) { return InputError(what); }

/** Transition role: active (rate), passive (weight) or immediate (weight, zero time). */
enum class Role { Active, Passive, Immediate };

inline const char* role_name(Role r) {
    return r == Role::Active ? "active" : (r == Role::Passive ? "passive" : "immediate");
}

class StateView;

/** A functional rate or weight: a function of the joint-state view. */
typedef std::function<double(const StateView&)> ValueFn;

/** A state reward: a function of the joint-state view (`Composition::setReward`). */
typedef std::function<double(const StateView&)> RewardFn;

/**
 * One labelled local transition `source --(action, value)--> target`.
 *
 * `label` is empty for the default label `agent.action`; one entry is a user
 * alias; several entries credit one firing to each (a multi-label event, which
 * only the embedding of a LINE Workflow creates). `fn`, when set, makes the
 * value functional and `value` is then ignored. `priority` orders immediate
 * actions (and the timed actions of one agent).
 */
struct Transition {
    std::string source;
    std::string action;
    Role role = Role::Active;
    double value = 0.0;
    std::string target;
    int priority = 0;
    std::vector<std::string> label;
    ValueFn fn;
    /**
     * The label is a TUPLE (python `Transition.label` given as a tuple), which
     * marks a multi-label event even when it holds a single label: the
     * Workflow embedding labels its moves so.
     */
    bool tuple_label = false;

    bool functional() const { return static_cast<bool>(fn); }

    /** Value equality; two functional values compare equal by kind only (a std::function has no identity). */
    bool operator==(const Transition& o) const {
        return source == o.source && action == o.action && role == o.role && value == o.value &&
               target == o.target && priority == o.priority && label == o.label && functional() == o.functional() &&
               tuple_label == o.tuple_label;
    }
    bool operator!=(const Transition& o) const { return !(*this == o); }
};

/** `(agent, action)`. */
typedef std::pair<std::string, std::string> Endpoint;

inline std::string endpoint_label(const Endpoint& e) { return e.first + "." + e.second; }

/** Python's repr of an endpoint tuple, `('agent', 'action')`. */
inline std::string endpoint_repr(const Endpoint& e) { return "('" + e.first + "', '" + e.second + "')"; }

/**
 * Key of an embedded node action: `(node, EventType, class | mode)`.
 *
 * `model` is the embedding prefix (empty when none was given); `index` is a
 * class name, a Petri-net mode name, a stage arc `e->h`, or empty for an event
 * that names no class. Rendered for tables as `[prefix.]Node.EVENT[index]`.
 */
struct NodeEvent {
    std::string model;
    std::string node;
    lang::EventType event = lang::EventType::LOCAL;
    std::optional<std::string> index;

    std::string label() const {
        std::string out = model.empty() ? std::string() : model + ".";
        out += node + "." + lang::event_to_text(event);
        if (index) out += "[" + *index + "]";
        return out;
    }
    bool operator==(const NodeEvent& o) const {
        return model == o.model && node == o.node && event == o.event && index == o.index;
    }
    bool operator!=(const NodeEvent& o) const { return !(*this == o); }
    bool operator<(const NodeEvent& o) const {
        return std::make_tuple(model, node, static_cast<int>(event), index) <
               std::make_tuple(o.model, o.node, static_cast<int>(o.event), o.index);
    }
};

/** True when `key` is `pattern`, or `pattern` leaves the index open. */
inline bool node_event_matches(const NodeEvent& key, const NodeEvent& pattern) {
    return key.model == pattern.model && key.node == pattern.node && key.event == pattern.event &&
           (!pattern.index || key.index == pattern.index);
}

/** One arc of an embedded model: `(target, keys, rate, immediate)` (an immediate arc carries a weight). */
struct EmbeddedArc {
    std::size_t target = 0;
    std::vector<NodeEvent> keys;
    double rate = 0.0;
    bool immediate = false;
};

/**
 * An embedded LINE model seen by the LAL core (Python's `EmbeddedNetwork` /
 * `EmbeddedEnvironment` duck type).
 *
 * The local states of the agent are the global state indices of the embedded
 * model. The enumeration is LAZY: an implementation builds it on first use and
 * drops it on `refresh()`, which is why the queries are not const.
 */
class EmbeddedPart {
  public:
    virtual ~EmbeddedPart() {}
    /** The part name (the prefix, or the model name). */
    virtual const std::string& name() const = 0;
    /** The embedding prefix, empty when none was given. */
    virtual const std::string& prefix() const = 0;
    /** The global index of the initial state. */
    virtual std::size_t initial() = 0;
    /** Every node key an arc carries, in first-seen order. */
    virtual const std::vector<NodeEvent>& labels() = 0;
    /** Arcs leaving global state `s`. */
    virtual std::vector<EmbeddedArc> outgoing(std::size_t s) = 0;
    /** True when `s` is a vanishing state of the embedded model. */
    virtual bool is_vanishing(std::size_t s) = 0;
    /** True when the embedded model has any vanishing state. */
    virtual bool has_vanishing() = 0;
    /** Passive response to an injected arrival: `[(target, probability)]`; empty blocks it. */
    virtual std::vector<std::pair<std::size_t, double>> inject(std::size_t s, const NodeEvent& key) = 0;
    /** Refuse a key that a hand agent cannot drive. */
    virtual void check_injection(const NodeEvent& key) = 0;
    /** The key of a node action, validated against the model's names. */
    virtual NodeEvent resolve(const std::string& node, lang::EventType event, const std::optional<std::string>& jobclass,
                              const std::optional<std::string>& mode) = 0;
    /** Name of the 1-based node index of the model. */
    virtual std::string node_name(std::size_t node) = 0;
    /** Name of the 1-based class index of the model. */
    virtual std::string class_name(std::size_t cls) = 0;
    /** True when `key` is `pattern`, or `pattern` leaves the index open. */
    virtual bool matches(const NodeEvent& key, const NodeEvent& pattern) const {
        return node_event_matches(key, pattern);
    }
    /** `[(node name, isf)]` of the stateful node agents (isf is 1-based). */
    virtual std::vector<std::pair<std::string, std::size_t>> node_states() = 0;
    /** The state row of stateful node `isf` in global state `s`, as `[v1 v2 ...]`. */
    virtual std::string node_state_label(std::size_t s, std::size_t isf) = 0;
    /** The state row of a stateful node in global state `s`. */
    virtual std::vector<double> node_row(std::size_t s, const std::string& node) = 0;
    /** Jobs at a station in global state `s`: the total, or those of class `jobclass` when nonempty. */
    virtual double node_jobs(std::size_t s, const std::string& node, const std::string& jobclass) = 0;
    /** True for an embedded Environment, whose stage is an agent of its own. */
    virtual bool has_stages() { return false; }
    /** The stage of global state `s` (Environment only). */
    virtual std::size_t stage_of(std::size_t) { return 0; }
    /** The stage names (Environment only). */
    virtual std::vector<std::string> stage_names() { return std::vector<std::string>(); }
    /** Record the classes hand agents inject (names); a change invalidates the enumeration. */
    virtual void set_injected(const std::set<std::string>&) {}
    /** Re-read the embedded model on next use. */
    virtual void refresh() = 0;
};

/** An ordinary synchronisation: one active endpoint, hand passives and injected node arrivals. */
struct Sync {
    Endpoint active;
    std::vector<Endpoint> passive;
    /** `(embedded part, ARV key)`: the hand action injects an arrival at that node. */
    std::vector<std::pair<std::string, NodeEvent>> node_passive;
};

/** A minimum-rate synchronisation: at least two active endpoints and optional passive ones. */
struct MinSync {
    std::vector<Endpoint> active;
    std::vector<Endpoint> passive;
};

/** Hand passives that join every event of an embedded part carrying a key matching `pattern`. */
struct ExtSync {
    std::string agent;
    NodeEvent pattern;
    std::vector<Endpoint> passive;
};

/** Structured queue declaration retained while a queue agent is unmodified (`queue_info`). */
struct QueueInfo {
    std::optional<long> capacity;  ///< nullopt: unbounded
    long servers = 1;
    std::vector<std::string> arrivals;
    std::vector<std::string> departures;
    std::optional<std::string> service_input;
    std::vector<std::string> service_inputs;
    std::optional<std::string> service_phase;
    std::optional<double> service_rate;  ///< nullopt: passive service
    std::vector<std::pair<std::string, double>> routes;
};

/** The immutable agent record (`core.Agent`). */
struct AgentRecord {
    std::string name;
    std::vector<std::string> states;
    std::string initial;
    std::vector<Transition> transitions;
    std::optional<std::vector<double>> initial_distribution;
    bool unbounded_queue = false;
    std::optional<long> unbounded_initial;
    std::optional<QueueInfo> queue_info;
    /** An embedded LINE model, whose states are global state indices; null for a hand agent. */
    std::shared_ptr<EmbeddedPart> embedded;
    /** A discrete-time agent (an embedded MarkovChain). */
    bool discrete = false;
    /** Typed-variable agents: the variable names, and the valuation of each local state. */
    std::vector<std::string> var_names;
    std::vector<std::vector<long>> var_values;

    /** Zero-based index of a local state, or npos. */
    std::size_t state_index(const std::string& s) const {
        for (std::size_t i = 0; i < states.size(); ++i)
            if (states[i] == s) return i;
        return static_cast<std::size_t>(-1);
    }
};

/** A composition snapshot (`core.Model`): agents in declaration order plus synchronisations. */
struct Model {
    std::vector<AgentRecord> agents;
    std::vector<Sync> syncs;
    std::vector<MinSync> min_syncs;
    std::vector<ExtSync> ext_syncs;
    std::set<std::string> hidden;                         ///< labels removed from the action tables
    std::vector<std::pair<std::string, RewardFn>> rewards;  ///< declared state rewards, in order

    std::size_t index_of(const std::string& name) const {
        for (std::size_t i = 0; i < agents.size(); ++i)
            if (agents[i].name == name) return i;
        return static_cast<std::size_t>(-1);
    }
    bool has_agent(const std::string& name) const { return index_of(name) != static_cast<std::size_t>(-1); }
    const AgentRecord& agent(const std::string& name) const {
        const std::size_t i = index_of(name);
        if (i == static_cast<std::size_t>(-1)) throw value_error("Unknown agent " + name);
        return agents[i];
    }
    AgentRecord& agent(const std::string& name) {
        const std::size_t i = index_of(name);
        if (i == static_cast<std::size_t>(-1)) throw value_error("Unknown agent " + name);
        return agents[i];
    }
};

/**
 * Read-only view of a joint state, for functional rates and rewards (`StateView`).
 *
 * `view[agent]` is the local state name of a hand agent (the decimal global
 * state index of an embedded one); `index(agent)` the local index; `var(agent,
 * v)` the value of a typed variable; `node(agent, node)` the state row of a
 * stateful node of an embedded LINE model, as in LINE's state space; and
 * `jobs(agent, node[, class])` the jobs at one of its stations.
 */
class StateView {
  public:
    StateView(const Model& model, const std::vector<std::size_t>& state) : model_(&model), state_(&state) {}

    bool contains(const std::string& agent) const { return model_->has_agent(agent); }

    std::string operator[](const std::string& agent) const {
        const std::size_t a = position(agent);
        const AgentRecord& rec = model_->agents[a];
        if (rec.embedded) return std::to_string((*state_)[a]);
        return rec.states[(*state_)[a]];
    }

    std::size_t index(const std::string& agent) const { return (*state_)[position(agent)]; }

    long var(const std::string& agent, const std::string& variable) const {
        const std::size_t a = position(agent);
        const AgentRecord& rec = model_->agents[a];
        for (std::size_t k = 0; k < rec.var_names.size(); ++k)
            if (rec.var_names[k] == variable) return rec.var_values[(*state_)[a]][k];
        throw value_error("agent " + agent + " has no variable " + variable);
    }

    std::vector<double> node(const std::string& agent, const std::string& node) const {
        const std::size_t a = position(agent);
        const AgentRecord& rec = model_->agents[a];
        if (!rec.embedded) throw value_error(agent + " is not an embedded LINE model");
        return rec.embedded->node_row((*state_)[a], node);
    }

    double jobs(const std::string& agent, const std::string& node, const std::string& jobclass = std::string()) const {
        const std::size_t a = position(agent);
        const AgentRecord& rec = model_->agents[a];
        if (!rec.embedded) throw value_error(agent + " is not an embedded LINE model");
        return rec.embedded->node_jobs((*state_)[a], node, jobclass);
    }

    const Model& model() const { return *model_; }
    const std::vector<std::size_t>& state() const { return *state_; }

  private:
    std::size_t position(const std::string& agent) const {
        const std::size_t a = model_->index_of(agent);
        if (a == static_cast<std::size_t>(-1)) throw value_error("Unknown agent " + agent);
        return a;
    }
    const Model* model_;
    const std::vector<std::size_t>* state_;
};

/** The compiled finite CTMC (`core.Compiled`). */
struct Compiled {
    std::vector<std::vector<std::size_t>> states;  ///< joint states as local indices
    std::size_t initial = 0;
    Matrix<double> generator;
    std::vector<std::string> labels;           ///< event labels, in order
    std::vector<Matrix<double>> events;        ///< one rate matrix per label
    std::vector<double> initial_distribution;
    std::vector<std::string> agent_names;
    std::vector<std::vector<std::string>> agent_states;  ///< empty for an embedded agent
    std::size_t vanishing_eliminated = 0;

    /** The Python tuple of state names for joint state `i` (an embedded agent shows its global index). */
    std::vector<std::string> state_names(std::size_t i) const {
        std::vector<std::string> out;
        for (std::size_t a = 0; a < states[i].size(); ++a)
            out.push_back(agent_states[a].empty() ? std::to_string(states[i][a]) : agent_states[a][states[i][a]]);
        return out;
    }
    /** The rate matrix of a label; throws for an unknown label. */
    const Matrix<double>& event(const std::string& label) const {
        for (std::size_t k = 0; k < labels.size(); ++k)
            if (labels[k] == label) return events[k];
        throw value_error("Unknown event label " + label);
    }
};

namespace detail {

inline bool is_identifier(const std::string& v) {
    if (v.empty()) return false;
    auto alpha = [](char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_'; };
    if (!alpha(v[0])) return false;
    for (char c : v)
        if (!alpha(c) && !(c >= '0' && c <= '9')) return false;
    return true;
}

inline std::string repr_double(double x) {
    std::ostringstream os;
    os.precision(17);
    os << x;
    return os.str();
}

inline bool contains(const std::vector<Endpoint>& v, const Endpoint& e) {
    return std::find(v.begin(), v.end(), e) != v.end();
}

inline std::string join_sorted(const std::set<std::string>& s) {
    std::string out;
    for (const std::string& x : s) out += (out.empty() ? "" : ", ") + x;
    return out;
}

}  // namespace detail

/** Primary label of a transition (its first label when it carries several). */
inline std::string transition_label(const std::string& agent, const Transition& t) {
    return t.label.empty() ? agent + "." + t.action : t.label.front();
}

/** All labels of a transition: a multi-label transition credits one firing to each. */
inline std::vector<std::string> transition_labels(const std::string& agent, const Transition& t) {
    return t.label.empty() ? std::vector<std::string>{agent + "." + t.action} : t.label;
}

/** The value of a transition in a joint state (`_value`). */
inline double transition_value(const Transition& t, const StateView& view) { return t.fn ? t.fn(view) : t.value; }

/**
 * A deterministic text signature of a model snapshot (Python's `repr(model)`),
 * used by the solvers to cache a result against the composition it came from.
 * A functional value is represented by its callable type; an embedded part by
 * its identity (Python's default repr of the object), so a refresh alone does
 * not change the signature.
 */
inline std::string signature(const Model& m) {
    std::ostringstream os;
    os.precision(17);
    for (const AgentRecord& a : m.agents) {
        os << "A[" << a.name << "|";
        if (a.embedded) {
            os << "E:" << a.embedded->name() << ":" << static_cast<const void*>(a.embedded.get()) << "]";
            continue;
        }
        for (const std::string& s : a.states) os << s << ",";
        os << "|" << a.initial << "|";
        for (const Transition& t : a.transitions) {
            os << t.source << ":" << t.action << ":" << role_name(t.role) << ":";
            if (t.fn)
                os << "fn<" << t.fn.target_type().name() << ">";
            else
                os << t.value;
            os << ":" << t.target << ":" << t.priority;
            for (const std::string& l : t.label) os << ":" << l;
            os << ";";
        }
        if (a.initial_distribution) {
            os << "|p";
            for (double p : *a.initial_distribution) os << p << ",";
        }
        os << "|u" << a.unbounded_queue;
        if (a.unbounded_initial) os << ":" << *a.unbounded_initial;
        os << "|q" << (a.queue_info ? 1 : 0) << "|d" << a.discrete << "]";
    }
    for (const Sync& s : m.syncs) {
        os << "S[" << endpoint_label(s.active);
        for (const Endpoint& p : s.passive) os << "," << endpoint_label(p);
        for (const auto& p : s.node_passive) os << "," << p.first << ":" << p.second.label();
        os << "]";
    }
    for (const MinSync& s : m.min_syncs) {
        os << "M[";
        for (const Endpoint& p : s.active) os << endpoint_label(p) << ",";
        os << "->";
        for (const Endpoint& p : s.passive) os << endpoint_label(p) << ",";
        os << "]";
    }
    for (const ExtSync& s : m.ext_syncs) {
        os << "X[" << s.agent << ":" << s.pattern.label();
        for (const Endpoint& p : s.passive) os << "," << endpoint_label(p);
        os << "]";
    }
    for (const std::string& h : m.hidden) os << "H[" << h << "]";
    for (const auto& r : m.rewards) os << "R[" << r.first << ":" << r.second.target_type().name() << "]";
    return os.str();
}

/** Features of a model that only the extended kernel interprets (`model_features`). */
inline std::set<std::string> model_features(const Model& model) {
    std::set<std::string> features;
    for (const AgentRecord& agent : model.agents) {
        if (agent.embedded) {
            features.insert("embedded");
            continue;
        }
        for (const Transition& t : agent.transitions) {
            if (t.role == Role::Immediate) features.insert("immediate");
            if (t.fn) features.insert("functional");
            if (t.label.size() > 1 || t.tuple_label) features.insert("multilabel");
        }
    }
    if (!model.ext_syncs.empty()) features.insert("embedded");
    return features;
}

/** True when any agent of the model is discrete-time. */
inline bool has_discrete(const Model& model) {
    for (const AgentRecord& a : model.agents)
        if (a.discrete) return true;
    return false;
}

/** Validate the common agent model used by both frontends (`validate_model`). */
inline void validate_model(const Model& model, bool allow_unbounded = false) {
    const std::vector<AgentRecord>& agents = model.agents;
    if (agents.empty()) throw value_error("At least one agent is required");
    {
        std::set<std::string> names;
        for (const AgentRecord& a : agents)
            if (!names.insert(a.name).second) throw value_error("Invalid states or initial state in " + a.name);
    }
    for (const AgentRecord& agent : agents) {
        const std::string& name = agent.name;
        if (agent.embedded) {
            if (name != agent.embedded->name()) throw value_error("Invalid embedded agent name " + name);
            continue;
        }
        if (agent.unbounded_queue && !allow_unbounded)
            throw UnsupportedError(ErrorKind("Model"),
                                   "This method requires finite agents; the composition contains an unbounded queue.");
        std::set<std::string> uniq(agent.states.begin(), agent.states.end());
        if (agent.states.empty() || uniq.size() != agent.states.size() || !uniq.count(agent.initial))
            throw value_error("Invalid states or initial state in " + name);
        if (agent.initial_distribution) {
            const std::vector<double>& p = *agent.initial_distribution;
            bool ok = p.size() == agent.states.size();
            double sum = 0.0;
            for (double x : p) {
                if (!std::isfinite(x) || x < 0) ok = false;
                sum += x;
            }
            if (!ok || !(std::fabs(sum - 1.0) <= 1e-12)) throw value_error("Invalid initial distribution in " + name);
        }
        for (const Transition& t : agent.transitions) {
            if (!uniq.count(t.source) || !uniq.count(t.target)) throw value_error("Unknown state in " + name);
            if (t.fn) continue;
            if (!std::isfinite(t.value) || t.value < 0 ||
                ((t.role == Role::Passive || t.role == Role::Immediate) && t.value == 0))
                throw value_error(
                    "Rates must be finite and nonnegative; passive and immediate weights must be positive");
        }
    }
    // roles(ep): nullopt for an embedded agent, else the roles of the action's transitions
    auto roles = [&](const Endpoint& ep) -> std::optional<std::set<Role>> {
        const AgentRecord& a = model.agent(ep.first);
        if (a.embedded) return std::nullopt;
        std::set<Role> r;
        for (const Transition& t : a.transitions)
            if (t.action == ep.second) r.insert(t.role);
        return r;
    };
    if (has_discrete(model)) {
        if (agents.size() != 1 || !model.syncs.empty() || !model.min_syncs.empty() || !model.ext_syncs.empty())
            throw UnsupportedError(ErrorKind("Model"),
                                   "a discrete-time agent (MarkovChain) must be the only part of its composition: "
                                   "LINE has no composition of DTMCs.");
    }
    std::set<Endpoint> used_active, used_passive;
    for (const Sync& s : model.syncs) {
        std::vector<std::string> agent_names{s.active.first};
        for (const Endpoint& p : s.passive) agent_names.push_back(p.first);
        for (const auto& p : s.node_passive) agent_names.push_back(p.first);
        const std::set<std::string> distinct(agent_names.begin(), agent_names.end());
        bool unknown = false;
        for (const std::string& n : agent_names)
            if (!model.has_agent(n)) unknown = true;
        if ((s.passive.empty() && s.node_passive.empty()) || unknown || distinct.size() != agent_names.size())
            throw value_error("Synchronization requires distinct known agents");
        bool reused = used_active.count(s.active) || used_passive.count(s.active);
        for (const Endpoint& p : s.passive)
            if (used_active.count(p)) reused = true;
        if (reused) throw value_error("An endpoint can participate in only one synchronization");
        used_active.insert(s.active);
        used_passive.insert(s.passive.begin(), s.passive.end());
        const std::optional<std::set<Role>> r = roles(s.active);
        if (!r)
            throw value_error(endpoint_label(s.active) +
                              ": an embedded node action cannot drive a hand-agent synchronization; synchronize the "
                              "node key with hand passives instead");
        bool only_active = !r->empty() && r->size() == 1;
        for (Role x : *r)
            if (x == Role::Passive) only_active = false;
        if (!only_active) throw value_error(endpoint_repr(s.active) + " must have only active transitions");
        for (const Endpoint& b : s.passive) {
            const std::optional<std::set<Role>> rb = roles(b);
            if (!rb) throw value_error(endpoint_repr(b) + " is not an action of the embedded agent " + b.first);
            if (rb->empty() || *rb != std::set<Role>{Role::Passive})
                throw value_error(endpoint_repr(b) + " must have only passive transitions");
        }
        for (const auto& b : s.node_passive) {
            const AgentRecord& part = model.agent(b.first);
            if (!part.embedded)
                throw value_error("('" + b.first + "', " + b.second.label() + ") must have only passive transitions");
            part.embedded->check_injection(b.second);
        }
    }
    for (const MinSync& s : model.min_syncs) {
        std::vector<Endpoint> endpoints = s.active;
        endpoints.insert(endpoints.end(), s.passive.begin(), s.passive.end());
        if (s.active.size() < 2) throw value_error("minimum synchronization requires at least two active endpoints");
        const std::set<Endpoint> eps(endpoints.begin(), endpoints.end());
        bool reused = eps.size() != endpoints.size();
        for (const Endpoint& e : endpoints)
            if (used_active.count(e) || used_passive.count(e)) reused = true;
        if (reused) throw value_error("An endpoint can participate in only one synchronization");
        std::set<std::string> agents_in;
        bool unknown = false;
        for (const Endpoint& e : endpoints) {
            if (!model.has_agent(e.first)) unknown = true;
            agents_in.insert(e.first);
        }
        if (unknown || agents_in.size() != endpoints.size())
            throw value_error("Synchronization requires distinct known agents");
        for (const Endpoint& e : endpoints)
            if (model.agent(e.first).embedded)
                throw UnsupportedError(ErrorKind("Synchronization"),
                                       "synchronize_min cannot take an embedded node action: it would retime LINE's "
                                       "own event.");
        used_active.insert(s.active.begin(), s.active.end());
        used_passive.insert(s.passive.begin(), s.passive.end());
        auto check = [&](const Endpoint& ep, Role role) {
            bool any = false, bad = false;
            for (const Transition& t : model.agent(ep.first).transitions)
                if (t.action == ep.second) {
                    any = true;
                    if (t.role != role) bad = true;
                }
            if (!any || bad)
                throw value_error(endpoint_repr(ep) + " must have only " + role_name(role) + " transitions");
        };
        for (const Endpoint& p : s.active) check(p, Role::Active);
        for (const Endpoint& p : s.passive) check(p, Role::Passive);
    }
    for (const ExtSync& x : model.ext_syncs) {
        if (!model.has_agent(x.agent) || !model.agent(x.agent).embedded)
            throw value_error(x.agent + " is not an embedded agent");
        std::set<std::string> names{x.agent};
        bool unknown = false;
        for (const Endpoint& p : x.passive) {
            if (!model.has_agent(p.first)) unknown = true;
            names.insert(p.first);
        }
        if (x.passive.empty() || unknown || names.size() != x.passive.size() + 1)
            throw value_error("Synchronization requires distinct known agents");
        for (const Endpoint& b : x.passive) {
            const std::optional<std::set<Role>> rb = roles(b);
            if (!rb || *rb != std::set<Role>{Role::Passive})
                throw value_error(endpoint_repr(b) + " must have only passive transitions");
        }
        used_passive.insert(x.passive.begin(), x.passive.end());
    }
    for (const AgentRecord& agent : agents) {
        if (agent.embedded) continue;
        for (const Transition& t : agent.transitions)
            if (t.role == Role::Passive && !used_passive.count(Endpoint(agent.name, t.action)))
                throw value_error("Unconnected passive action " + agent.name + "." + t.action);
    }
}

/** Ordered event labels: hand active/immediate labels, then embedded node keys (`event_labels`). */
inline std::vector<std::string> event_labels(const Model& model) {
    std::set<Endpoint> min_members, min_heads;
    for (const MinSync& s : model.min_syncs) {
        for (const Endpoint& e : s.active) min_members.insert(e);
        min_heads.insert(s.active.front());
    }
    std::vector<std::string> labels;
    std::set<std::string> seen;
    auto add = [&](const std::string& l) {
        if (seen.insert(l).second) labels.push_back(l);
    };
    for (const AgentRecord& agent : model.agents) {
        if (agent.embedded) {
            for (const NodeEvent& k : agent.embedded->labels()) add(k.label());
            for (const Sync& s : model.syncs)
                for (const auto& p : s.node_passive)
                    if (p.second.model == agent.embedded->prefix()) add(p.second.label());
            continue;
        }
        for (const Transition& t : agent.transitions) {
            if (t.role == Role::Passive) continue;
            const Endpoint ep(agent.name, t.action);
            if (min_members.count(ep) && !min_heads.count(ep)) continue;
            for (const std::string& l : transition_labels(agent.name, t)) add(l);
        }
    }
    return labels;
}

/** One enabled joint event: successor, label indices, rate (weight if immediate), priority (`Event`). */
struct Event {
    std::vector<std::size_t> target;
    std::vector<std::size_t> labels;  ///< indices into Events::labels
    double rate = 0.0;
    bool immediate = false;
    int priority = 0;
};

/** Apply maximal progress and immediate priorities to the enabled events (`selected`). */
inline std::vector<Event> selected(const std::vector<Event>& events) {
    bool any = false;
    int top = std::numeric_limits<int>::min();
    for (const Event& e : events)
        if (e.immediate) {
            any = true;
            top = std::max(top, e.priority);
        }
    if (!any) return events;
    std::vector<Event> out;
    for (const Event& e : events)
        if (e.immediate && e.priority == top) out.push_back(e);
    return out;
}

/**
 * The extended event kernel (`events`): the ordered labels and the enabled
 * events of a joint state, in the Python iteration order: agents in order
 * (an embedded agent's arcs, a hand agent's immediate events as met and its
 * timed events of the top priority), passive choices in Cartesian-product
 * order, then each minimum synchronisation.
 *
 * The kernel keeps a reference to the model; the model must outlive it.
 */
class Events {
  public:
    explicit Events(const Model& model) : model_(model) {
        validate_model(model);
        labels = event_labels(model);
        for (std::size_t k = 0; k < labels.size(); ++k) label_index_[labels[k]] = k;
        const std::size_t n = model.agents.size();
        local_.resize(n);
        tlabels_.resize(n);
        ext_.resize(n);
        for (std::size_t a = 0; a < n; ++a) {
            const AgentRecord& ag = model.agents[a];
            if (ag.embedded) continue;
            local_[a].assign(ag.states.size(), {});
            tlabels_[a].resize(ag.transitions.size());
            for (std::size_t k = 0; k < ag.transitions.size(); ++k) {
                const Transition& t = ag.transitions[k];
                local_[a][ag.state_index(t.source)].push_back(k);
                if (t.role != Role::Passive) {
                    const Endpoint ep(ag.name, t.action);
                    bool member = false, head = false;
                    for (const MinSync& s : model.min_syncs) {
                        if (detail::contains(s.active, ep)) member = true;
                        if (s.active.front() == ep) head = true;
                    }
                    if (member && !head) continue;
                    for (const std::string& l : transition_labels(ag.name, t)) tlabels_[a][k].push_back(index_of(l));
                }
            }
        }
        for (const MinSync& s : model.min_syncs) {
            min_members_.insert(s.active.begin(), s.active.end());
            const AgentRecord& head = model.agent(s.active.front().first);
            const Transition* ht = nullptr;
            for (const Transition& t : head.transitions)
                if (t.action == s.active.front().second) {
                    ht = &t;
                    break;
                }
            if (!ht) throw value_error(endpoint_repr(s.active.front()) + " must have only active transitions");
            min_label_.push_back(index_of(transition_label(head.name, *ht)));
        }
        for (const Sync& s : model.syncs) {
            std::vector<PassiveRef> refs;
            std::vector<std::size_t> extra;
            for (const Endpoint& p : s.passive) refs.push_back(PassiveRef{model.index_of(p.first), p.second, false, NodeEvent()});
            for (const auto& p : s.node_passive) {
                refs.push_back(PassiveRef{model.index_of(p.first), std::string(), true, p.second});
                extra.push_back(index_of(p.second.label()));
            }
            sync_[s.active] = refs;
            sync_labels_[s.active] = extra;
        }
        for (const ExtSync& x : model.ext_syncs) {
            std::vector<PassiveRef> refs;
            for (const Endpoint& p : x.passive) refs.push_back(PassiveRef{model.index_of(p.first), p.second, false, NodeEvent()});
            ext_[model.index_of(x.agent)].push_back(std::make_pair(x.pattern, refs));
        }
    }

    std::vector<std::string> labels;

    std::size_t label_index(const std::string& label) const {
        auto it = label_index_.find(label);
        if (it == label_index_.end()) throw value_error("Unknown event label " + label);
        return it->second;
    }

    const Model& model() const { return model_; }

    /** The enabled events of `state` (zero-rate events are kept out). */
    std::vector<Event> outgoing(const std::vector<std::size_t>& state) const {
        std::vector<Event> out;
        const StateView view(model_, state);
        const std::size_t n = model_.agents.size();
        for (std::size_t ai = 0; ai < n; ++ai) {
            const AgentRecord& agent = model_.agents[ai];
            if (agent.embedded) {
                EmbeddedPart& emb = *agent.embedded;
                for (const EmbeddedArc& arc : emb.outgoing(state[ai])) {
                    std::vector<PassiveRef> partners;
                    for (const auto& join : ext_[ai]) {
                        bool hit = false;
                        for (const NodeEvent& k : arc.keys)
                            if (emb.matches(k, join.first)) hit = true;
                        if (hit) partners.insert(partners.end(), join.second.begin(), join.second.end());
                    }
                    std::vector<std::size_t> keys;
                    for (const NodeEvent& k : arc.keys) keys.push_back(index_of(k.label()));
                    const std::vector<std::vector<Choice>> sets = passive_choices(state, view, partners);
                    product(sets, [&](const std::vector<const Choice*>& choice) {
                        Event e;
                        e.target = state;
                        e.target[ai] = arc.target;
                        double prob = 1.0;
                        for (const Choice* c : choice) {
                            e.target[c->agent] = c->target;
                            prob *= c->prob;
                        }
                        e.labels = keys;
                        e.rate = arc.rate * prob;
                        e.immediate = arc.immediate;
                        e.priority = 0;
                        out.push_back(std::move(e));
                    });
                }
                continue;
            }
            std::vector<std::pair<int, std::vector<Event>>> timed;
            for (std::size_t k : local_[ai][state[ai]]) {
                const Transition& t = agent.transitions[k];
                if (t.role == Role::Passive) continue;
                const Endpoint endpoint(agent.name, t.action);
                if (min_members_.count(endpoint)) continue;
                const double rate = transition_value(t, view);
                if (!(rate > 0)) continue;
                const std::size_t tgt = agent.state_index(t.target);
                std::vector<std::size_t> tl = tlabels_[ai][k];
                std::vector<std::vector<Choice>> sets;
                auto sit = sync_.find(endpoint);
                if (sit != sync_.end()) {
                    sets = passive_choices(state, view, sit->second);
                    const std::vector<std::size_t>& extra = sync_labels_.at(endpoint);
                    tl.insert(tl.end(), extra.begin(), extra.end());
                }
                std::vector<Event> evs;
                product(sets, [&](const std::vector<const Choice*>& choice) {
                    Event e;
                    e.target = state;
                    e.target[ai] = tgt;
                    double prob = 1.0;
                    for (const Choice* c : choice) {
                        e.target[c->agent] = c->target;
                        prob *= c->prob;
                    }
                    e.labels = tl;
                    e.rate = rate * prob;
                    e.immediate = t.role == Role::Immediate;
                    e.priority = t.priority;
                    evs.push_back(std::move(e));
                });
                if (t.role == Role::Immediate) {
                    for (Event& e : evs) out.push_back(std::move(e));
                } else if (!evs.empty()) {
                    timed.push_back(std::make_pair(t.priority, std::move(evs)));
                }
            }
            // Priorities on timed actions: a timed action of an agent is disabled
            // while a timed action of the same agent with a higher priority is
            // enabled (e.g. preemptive priority service of one server).
            if (!timed.empty()) {
                int top = timed.front().first;
                for (const auto& p : timed) top = std::max(top, p.first);
                for (auto& p : timed)
                    if (p.first == top)
                        for (Event& e : p.second) out.push_back(std::move(e));
            }
        }
        for (std::size_t m = 0; m < model_.min_syncs.size(); ++m) {
            const MinSync& s = model_.min_syncs[m];
            std::vector<std::vector<Choice>> choices;
            std::vector<double> totals;
            std::vector<Endpoint> all = s.active;
            all.insert(all.end(), s.passive.begin(), s.passive.end());
            for (const Endpoint& e : all) {
                const std::size_t pi = model_.index_of(e.first);
                const Role role = detail::contains(s.active, e) ? Role::Active : Role::Passive;
                double total = 0.0;
                choices.push_back(candidates(pi, e.second, role, state[pi], view, &total));
                if (role == Role::Active) totals.push_back(total);
            }
            const double rate = *std::min_element(totals.begin(), totals.end());
            if (rate == 0) continue;
            product(choices, [&](const std::vector<const Choice*>& choice) {
                Event e;
                e.target = state;
                double prob = 1.0;
                for (const Choice* c : choice) {
                    e.target[c->agent] = c->target;
                    prob *= c->prob;
                }
                e.labels = std::vector<std::size_t>{min_label_[m]};
                e.rate = rate * prob;
                out.push_back(std::move(e));
            });
        }
        return out;
    }

  private:
    struct Choice {
        std::size_t agent;
        std::size_t target;
        double prob;
    };
    struct PassiveRef {
        std::size_t agent;
        std::string action;
        bool node;
        NodeEvent key;
    };

    std::size_t index_of(const std::string& label) const {
        auto it = label_index_.find(label);
        if (it == label_index_.end())
            throw InternalError(ErrorKind("LAL"), "LAL event label " + label + " is missing from the label list");
        return it->second;
    }

    std::vector<Choice> candidates(std::size_t pi, const std::string& action, Role role, std::size_t local,
                                   const StateView& view, double* total_out = nullptr) const {
        const AgentRecord& other = model_.agents[pi];
        std::vector<std::pair<const Transition*, double>> cand;
        double total = 0.0;
        for (std::size_t k : local_[pi][local]) {
            const Transition& p = other.transitions[k];
            if (p.role != role || p.action != action) continue;
            const double w = transition_value(p, view);
            if (w > 0) {
                cand.push_back(std::make_pair(&p, w));
                total += w;
            }
        }
        if (total_out) *total_out = total;
        std::vector<Choice> out;
        if (total == 0) return out;
        for (const auto& c : cand) out.push_back(Choice{pi, other.state_index(c.first->target), c.second / total});
        return out;
    }

    std::vector<std::vector<Choice>> passive_choices(const std::vector<std::size_t>& state, const StateView& view,
                                                     const std::vector<PassiveRef>& partners) const {
        std::vector<std::vector<Choice>> out;
        for (const PassiveRef& p : partners) {
            const AgentRecord& other = model_.agents[p.agent];
            if (p.node) {
                std::vector<Choice> c;
                for (const auto& r : other.embedded->inject(state[p.agent], p.key))
                    c.push_back(Choice{p.agent, r.first, r.second});
                out.push_back(c);
                continue;
            }
            out.push_back(candidates(p.agent, p.action, Role::Passive, state[p.agent], view));
        }
        return out;
    }

    /** Cartesian product of the choice sets; one empty choice when there are no sets. */
    template <class F>
    static void product(const std::vector<std::vector<Choice>>& sets, F&& f) {
        for (const auto& s : sets)
            if (s.empty()) return;
        std::vector<std::size_t> idx(sets.size(), 0);
        std::vector<const Choice*> pick(sets.size());
        while (true) {
            for (std::size_t i = 0; i < sets.size(); ++i) pick[i] = &sets[i][idx[i]];
            f(pick);
            if (sets.empty()) return;
            std::size_t d = sets.size();
            while (d > 0) {
                --d;
                if (++idx[d] < sets[d].size()) break;
                idx[d] = 0;
                if (d == 0) return;
            }
        }
    }

    const Model& model_;
    std::map<std::string, std::size_t> label_index_;
    std::vector<std::vector<std::vector<std::size_t>>> local_;    ///< hand agent -> local state -> transitions
    std::vector<std::vector<std::vector<std::size_t>>> tlabels_;  ///< hand agent -> transition -> label indices
    std::map<Endpoint, std::vector<PassiveRef>> sync_;
    std::map<Endpoint, std::vector<std::size_t>> sync_labels_;  ///< injected node keys an active event also carries
    std::set<Endpoint> min_members_;
    std::vector<std::size_t> min_label_;
    std::vector<std::vector<std::pair<NodeEvent, std::vector<PassiveRef>>>> ext_;  ///< embedded agent -> joins
};

/** One outgoing joint-state move of the legacy event kernel. */
struct Move {
    std::vector<std::size_t> target;
    std::size_t label = 0;  ///< index into EventKernel::labels
    double rate = 0.0;
};

/**
 * The legacy timed event kernel (`event_kernel`): the ordered event labels and
 * a lazy joint-state transition generator yielding `(target, label, rate)`.
 *
 * Models with immediate actions, embedded LINE objects or multi-label events
 * need the extended `Events` interface and are refused here
 * (`LINE:unsupported:Model`), so a solver path built on this kernel cannot
 * silently misread them.
 */
class EventKernel {
  public:
    explicit EventKernel(const Model& model) : model_(model), events_(check(model)) {
        labels = events_.labels;
    }

    std::vector<std::string> labels;

    std::size_t label_index(const std::string& label) const { return events_.label_index(label); }

    /**
     * Outgoing moves of `state`. When `include` is non-null only labels whose
     * index is flagged there are generated (Python's `include` set).
     */
    std::vector<Move> outgoing(const std::vector<std::size_t>& state,
                               const std::vector<bool>* include = nullptr) const {
        std::vector<Move> out;
        for (Event& e : events_.outgoing(state)) {
            const std::size_t lab = e.labels.front();
            if (include && !(*include)[lab]) continue;
            Move m;
            m.target = std::move(e.target);
            m.label = lab;
            m.rate = e.rate;
            out.push_back(std::move(m));
        }
        return out;
    }

    const Model& model() const { return model_; }

  private:
    static const Model& check(const Model& model) {
        std::set<std::string> features = model_features(model);
        std::set<std::string> refused;
        for (const std::string& f : features)
            if (f == "immediate" || f == "embedded" || f == "multilabel") refused.insert(f);
        if (!refused.empty())
            throw UnsupportedError(ErrorKind("Model"),
                                   "this LAL method supports only timed hand-declared agents; the composition uses " +
                                       detail::join_sorted(refused) + " actions.");
        return model;
    }

    const Model& model_;
    Events events_;
};

/** Options of `compile_model`. A zero limit means "no limit" (Python's None). */
struct CompileOptions {
    bool reachable_only = false;
    std::size_t max_states = 0;
    std::size_t max_dense_bytes = 0;
};

namespace detail {

inline std::size_t isqrt(std::size_t v) {
    std::size_t r = static_cast<std::size_t>(std::sqrt(static_cast<double>(v)));
    while (r * r > v) --r;
    while ((r + 1) * (r + 1) <= v) ++r;
    return r;
}

struct StateHash {
    std::size_t operator()(const std::vector<std::size_t>& v) const {
        std::size_t h = 1469598103934665603ULL;
        for (std::size_t x : v) {
            h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        }
        return h;
    }
};

/**
 * Eliminate the vanishing states by stochastic complementation (`_complement`).
 *
 * The generator over the tangible states T is `Q_TT + Q_TV N Q_VT` with
 * `N = (-Q_VV)^-1`, and each label matrix becomes
 * `R_TT + R_TV N Q_VT + Q_TV N R_VT + Q_TV N R_VV N Q_VT`: the firings made
 * inside a vanishing excursion are credited to the tangible state it started
 * from and the one it ends in. An immediate cycle with no exit is refused.
 */
inline void complement(Compiled& c, const Matrix<double>& allrates, const std::vector<bool>& vanish) {
    const std::size_t n = c.states.size();
    std::vector<std::size_t> T, V;
    for (std::size_t i = 0; i < n; ++i) (vanish[i] ? V : T).push_back(i);
    if (T.empty())
        throw UnsupportedError(ErrorKind("Model"),
                               "every reachable state is vanishing: the immediate actions never let time advance.");
    const std::size_t nt = T.size(), nv = V.size();
    Matrix<double> off = allrates;
    for (std::size_t i = 0; i < n; ++i) off(i, i) = 0.0;
    // A = -Q_VV
    Matrix<double> A(nv, nv, 0.0), At(nv, nv, 0.0);
    for (std::size_t a = 0; a < nv; ++a) {
        double out = 0.0;
        for (std::size_t j = 0; j < n; ++j) out += off(V[a], j);
        for (std::size_t b = 0; b < nv; ++b) A(a, b) = -off(V[a], V[b]);
        A(a, a) += out;
    }
    for (std::size_t a = 0; a < nv; ++a)
        for (std::size_t b = 0; b < nv; ++b) At(b, a) = A(a, b);
    Matrix<double> absorb(nv, nt, 0.0), entry(nt, nv, 0.0);  // N Q_VT and Q_TV N
    bool ok = true;
    try {
        std::vector<std::size_t> piv = lu_factor(A);
        std::vector<std::size_t> pivt = lu_factor(At);
        for (std::size_t t = 0; t < nt; ++t) {
            std::vector<double> b(nv);
            for (std::size_t a = 0; a < nv; ++a) b[a] = off(V[a], T[t]);
            lu_solve(A, piv, b);
            for (std::size_t a = 0; a < nv; ++a) absorb(a, t) = b[a];
        }
        for (std::size_t t = 0; t < nt; ++t) {
            std::vector<double> b(nv);
            for (std::size_t a = 0; a < nv; ++a) b[a] = off(T[t], V[a]);
            lu_solve(At, pivt, b);
            for (std::size_t a = 0; a < nv; ++a) entry(t, a) = b[a];
        }
    } catch (const NumericError&) {
        ok = false;
    }
    for (std::size_t a = 0; ok && a < nv; ++a) {
        double s = 0.0;
        for (std::size_t t = 0; t < nt; ++t) s += absorb(a, t);
        if (!std::isfinite(s) || std::fabs(s - 1.0) > 1e-8 + 1e-5 * 1.0) ok = false;
    }
    if (!ok)
        throw UnsupportedError(ErrorKind("Model"),
                               "the immediate actions form a cycle that never returns to a tangible state.");
    auto restrict = [&](const Matrix<double>& r) {
        Matrix<double> out(nt, nt, 0.0);
        // R_TV N Q_VT + Q_TV N R_VT + Q_TV N R_VV N Q_VT
        Matrix<double> rva(nv, nt, 0.0);  // R_VV absorb
        for (std::size_t a = 0; a < nv; ++a)
            for (std::size_t b = 0; b < nv; ++b) {
                const double x = r(V[a], V[b]);
                if (x == 0) continue;
                for (std::size_t t = 0; t < nt; ++t) rva(a, t) += x * absorb(b, t);
            }
        for (std::size_t i = 0; i < nt; ++i)
            for (std::size_t j = 0; j < nt; ++j) {
                double v = r(T[i], T[j]);
                for (std::size_t a = 0; a < nv; ++a) {
                    v += r(T[i], V[a]) * absorb(a, j);
                    v += entry(i, a) * (r(V[a], T[j]) + rva(a, j));
                }
                out(i, j) = v;
            }
        return out;
    };
    Matrix<double> q(nt, nt, 0.0);
    for (std::size_t i = 0; i < nt; ++i)
        for (std::size_t j = 0; j < nt; ++j) {
            double v = off(T[i], T[j]);
            for (std::size_t a = 0; a < nv; ++a) v += off(T[i], V[a]) * absorb(a, j);
            q(i, j) = v;
        }
    for (std::size_t i = 0; i < nt; ++i) {
        q(i, i) = 0.0;
        double s = 0.0;
        for (std::size_t j = 0; j < nt; ++j) s += q(i, j);
        q(i, i) = -s;
    }
    for (Matrix<double>& E : c.events) E = restrict(E);
    std::vector<double> p0(nt, 0.0);
    for (std::size_t t = 0; t < nt; ++t) {
        p0[t] = c.initial_distribution[T[t]];
        for (std::size_t a = 0; a < nv; ++a) p0[t] += c.initial_distribution[V[a]] * absorb(a, t);
    }
    std::vector<std::vector<std::size_t>> tangible;
    for (std::size_t t : T) tangible.push_back(c.states[t]);
    std::size_t init = 0;
    for (std::size_t t = 0; t < nt; ++t)
        if (p0[t] > 0) {
            init = t;
            break;
        }
    c.states = std::move(tangible);
    c.generator = std::move(q);
    c.initial_distribution = std::move(p0);
    c.initial = init;
    c.vanishing_eliminated = nv;
}

}  // namespace detail

/**
 * Compile the Cartesian (or, with `reachable_only`, the reachable) finite
 * state space and its event matrices (`compile_model`). Matrices hold
 * nonnegative event rates including observable self-events; the generator
 * excludes those self-events. A composition with an embedded LINE model is
 * always enumerated from its initial state. Vanishing states (an immediate
 * event enabled, or a vanishing state of an embedded model) are eliminated by
 * stochastic complementation.
 */
inline Compiled compile_model(const Model& model, const CompileOptions& opt = CompileOptions()) {
    validate_model(model);
    const Events kernel(model);
    const std::vector<std::string>& labels = kernel.labels;
    const std::set<std::string> features = model_features(model);
    const bool reachable_only = opt.reachable_only || features.count("embedded");
    std::size_t max_states = opt.max_states;
    std::string limit_note;
    if (reachable_only && opt.max_dense_bytes > 0) {
        const std::size_t cap = std::max<std::size_t>(
            1, detail::isqrt(opt.max_dense_bytes / (8 * (labels.size() + 4))));
        if (max_states == 0 || cap < max_states) {
            max_states = cap;
            limit_note = " (set by the dense matrix storage limit of " + std::to_string(opt.max_dense_bytes) +
                         " bytes)";
        }
    }
    const std::size_t n = model.agents.size();
    std::vector<std::vector<std::pair<std::size_t, double>>> choices(n);
    double support = 1.0;
    for (std::size_t a = 0; a < n; ++a) {
        const AgentRecord& agent = model.agents[a];
        if (agent.embedded) {
            choices[a].push_back({agent.embedded->initial(), 1.0});
        } else if (!agent.initial_distribution) {
            choices[a].push_back({agent.state_index(agent.initial), 1.0});
        } else {
            for (std::size_t s = 0; s < agent.states.size(); ++s)
                if ((*agent.initial_distribution)[s] > 0) choices[a].push_back({s, (*agent.initial_distribution)[s]});
        }
        support *= static_cast<double>(choices[a].size());
    }
    if (reachable_only && max_states > 0 && support > static_cast<double>(max_states))
        throw StateSpaceLimitError("initial support exceeds reachable state space limit " +
                                   std::to_string(max_states) + limit_note);
    std::vector<std::pair<std::vector<std::size_t>, double>> initial_states;
    {
        std::vector<std::size_t> idx(n, 0);
        bool done = false;
        for (const auto& c : choices)
            if (c.empty()) done = true;
        while (!done) {
            std::vector<std::size_t> st(n);
            double p = 1.0;
            for (std::size_t a = 0; a < n; ++a) {
                st[a] = choices[a][idx[a]].first;
                p *= choices[a][idx[a]].second;
            }
            initial_states.push_back({st, p});
            std::size_t d = n;
            while (true) {
                if (d == 0) {
                    done = true;
                    break;
                }
                --d;
                if (++idx[d] < choices[d].size()) break;
                idx[d] = 0;
            }
        }
    }
    std::vector<std::pair<std::size_t, EmbeddedPart*>> vanishing_parts;
    for (std::size_t a = 0; a < n; ++a)
        if (model.agents[a].embedded && model.agents[a].embedded->has_vanishing())
            vanishing_parts.push_back({a, model.agents[a].embedded.get()});
    auto enabled = [&](const std::vector<std::size_t>& state, bool& is_vanishing) {
        std::vector<Event> evs;
        for (Event& e : kernel.outgoing(state))
            if (e.rate > 0) evs.push_back(std::move(e));
        is_vanishing = false;
        for (const Event& e : evs)
            if (e.immediate) is_vanishing = true;
        for (const auto& vp : vanishing_parts)
            if (vp.second->is_vanishing(state[vp.first])) is_vanishing = true;
        return is_vanishing ? selected(evs) : evs;
    };

    Compiled c;
    std::unordered_map<std::vector<std::size_t>, std::size_t, detail::StateHash> lookup;
    std::vector<std::vector<Event>> out;
    std::vector<bool> vanish;
    if (reachable_only) {
        if (max_states > 0 && initial_states.size() > max_states)
            throw StateSpaceLimitError("reachable state space exceeds limit " + std::to_string(max_states) +
                                       limit_note);
        for (const auto& is : initial_states) {
            if (!lookup.count(is.first)) lookup[is.first] = c.states.size();
            c.states.push_back(is.first);
        }
        for (std::size_t i = 0; i < c.states.size(); ++i) {
            const std::vector<std::size_t> state = c.states[i];
            bool v = false;
            std::vector<Event> evs = enabled(state, v);
            for (const Event& e : evs) {
                if (!lookup.count(e.target)) {
                    if (max_states > 0 && c.states.size() >= max_states)
                        throw StateSpaceLimitError("reachable state space exceeds limit " +
                                                   std::to_string(max_states) + limit_note);
                    lookup[e.target] = c.states.size();
                    c.states.push_back(e.target);
                }
            }
            out.push_back(std::move(evs));
            vanish.push_back(v);
        }
    } else {
        std::vector<std::size_t> idx(n, 0);
        while (true) {
            lookup[idx] = c.states.size();
            c.states.push_back(idx);
            std::size_t d = n;
            bool done = false;
            while (true) {
                if (d == 0) {
                    done = true;
                    break;
                }
                --d;
                if (++idx[d] < model.agents[d].states.size()) break;
                idx[d] = 0;
            }
            if (done) break;
        }
        for (std::size_t i = 0; i < c.states.size(); ++i) {
            bool v = false;
            out.push_back(enabled(c.states[i], v));
            vanish.push_back(v);
        }
    }
    const std::size_t N = c.states.size();
    const double estimate = static_cast<double>(N) * static_cast<double>(N) * 8.0 * (labels.size() + 4);
    if (opt.max_dense_bytes > 0 && estimate > static_cast<double>(opt.max_dense_bytes)) {
        std::ostringstream os;
        os.precision(17);
        os << "estimated dense matrix storage is " << static_cast<unsigned long long>(estimate)
           << " bytes; limit is " << opt.max_dense_bytes;
        throw StateSpaceLimitError(os.str());
    }
    c.initial_distribution.assign(N, 0.0);
    for (const auto& is : initial_states) c.initial_distribution[lookup.at(is.first)] += is.second;
    c.initial = lookup.at(initial_states.front().first);
    c.labels = labels;
    // Retain declared labels even when an action is disabled in every state.
    c.events.assign(labels.size(), Matrix<double>(N, N, 0.0));
    Matrix<double> allrates(N, N, 0.0);
    for (std::size_t i = 0; i < N; ++i)
        for (const Event& e : out[i]) {
            const std::size_t j = lookup.at(e.target);
            allrates(i, j) += e.rate;
            for (std::size_t l : e.labels) c.events[l](i, j) += e.rate;
        }
    for (const AgentRecord& a : model.agents) {
        c.agent_names.push_back(a.name);
        c.agent_states.push_back(a.embedded ? std::vector<std::string>() : a.states);
    }
    bool any_vanishing = false;
    for (bool v : vanish) any_vanishing = any_vanishing || v;
    if (!any_vanishing) {
        c.generator = allrates;
        for (std::size_t i = 0; i < N; ++i) {
            c.generator(i, i) = 0.0;
            double s = 0.0;
            for (std::size_t j = 0; j < N; ++j) s += c.generator(i, j);
            c.generator(i, i) = -s;
        }
        return c;
    }
    detail::complement(c, allrates, vanish);
    return c;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_CORE_H

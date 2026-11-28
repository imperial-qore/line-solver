/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
// builder.h is included before the guard: it includes this header at its
// foot, once Agent and Composition are complete.
#include "line/lang/lal/builder.h"

#ifndef LINE_LANG_LAL_TABLES_H
#define LINE_LANG_LAL_TABLES_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): label lookups on LAL action tables
 * (`getAvgAct` / `getActAvg`, `Composition::hide`). Port of
 * python/line_solver/lal/tables.py.
 *
 * An action is named in one of four ways (`ActionSpec`):
 *
 *  - a label string, exactly as it appears in `getActTable()` (a trailing
 *    `[*]` sums an index family, e.g. `Queue1.DEP[*]`);
 *  - an `ActionRef` of a hand-declared agent (`agent.action("x")`);
 *  - a `NodeRef` from `Composition::action(...)`, whose open class sums the
 *    family over classes;
 *  - `(node, EventType[, class])`, resolved through `Composition::action`
 *    (`ActionSpec::key`).
 */

#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lal/core.h"

namespace line {
namespace lal {

/** One way of naming an action of a composition. */
struct ActionSpec {
    enum class Kind { Label, Agent, Node, Key };
    Kind kind = Kind::Label;
    std::string label;
    std::optional<ActionRef> ref;
    std::optional<NodeRef> node;
    // Kind::Key
    std::string node_name;
    std::size_t node_index = 0;
    bool by_index = false;
    lang::EventType event = lang::EventType::LOCAL;
    std::optional<std::string> jobclass;
    std::size_t class_index = 0;
    std::optional<std::string> mode;
    std::optional<std::string> part;

    ActionSpec(const std::string& l) : kind(Kind::Label), label(l) {}
    ActionSpec(const char* l) : kind(Kind::Label), label(l) {}
    ActionSpec(const ActionRef& r) : kind(Kind::Agent), ref(r) {}
    ActionSpec(const NodeRef& n) : kind(Kind::Node), node(n) {}

    /** `(node, EventType[, class])` by names; `mode` names a Petri-net mode of ENABLE/FIRE. */
    static ActionSpec key(const std::string& node, lang::EventType event,
                          const std::optional<std::string>& jobclass = std::nullopt,
                          const std::optional<std::string>& mode = std::nullopt,
                          const std::optional<std::string>& part = std::nullopt) {
        ActionSpec s{std::string()};
        s.kind = Kind::Key;
        s.node_name = node;
        s.event = event;
        s.jobclass = jobclass;
        s.mode = mode;
        s.part = part;
        return s;
    }
    /** `(node, EventType[, class])` by 1-based node and class indices (class 0: every class). */
    static ActionSpec key(std::size_t node, lang::EventType event, std::size_t jobclass = 0,
                          const std::optional<std::string>& part = std::nullopt) {
        ActionSpec s{std::string()};
        s.kind = Kind::Key;
        s.by_index = true;
        s.node_index = node;
        s.event = event;
        s.class_index = jobclass;
        s.part = part;
        return s;
    }
};

/** `(label, family)`: an exact label, or a prefix whose index family is summed (`resolve_labels`). */
inline std::pair<std::string, bool> resolve_labels(const Composition& composition, const ActionSpec& spec) {
    NodeEvent key;
    switch (spec.kind) {
        case ActionSpec::Kind::Label: {
            const std::string& l = spec.label;
            if (l.size() >= 3 && l.compare(l.size() - 3, 3, "[*]") == 0) return {l.substr(0, l.size() - 3), true};
            return {l, false};
        }
        case ActionSpec::Kind::Agent: {
            const ActionRef& r = *spec.ref;
            std::set<std::string> labels;
            for (const Transition& t : r.agent.transitions())
                if (t.action == r.name) labels.insert(transition_label(r.agent.name(), t));
            if (labels.size() != 1)
                throw InputError(ErrorKind("Argument"), r.agent.name() + "." + r.name + " has no single event label.");
            return {*labels.begin(), false};
        }
        case ActionSpec::Kind::Node:
            key = spec.node->key;
            break;
        case ActionSpec::Kind::Key:
            key = spec.by_index ? composition.action(spec.node_index, spec.event, spec.class_index, spec.part).key
                                : composition.action(spec.node_name, spec.event, spec.jobclass, spec.mode, spec.part).key;
            break;
    }
    return {key.label(), !key.index.has_value()};
}

/** Throughput of one action, or the sum over an open index family (`act_value`). */
template <class Table>
double act_value(const Composition& composition, const Table& table, const ActionSpec& spec) {
    const std::pair<std::string, bool> lf = resolve_labels(composition, spec);
    const std::string& label = lf.first;
    double total = 0.0;
    bool any = false;
    for (const auto& row : table.rows) {
        const std::string& a = row.action;
        const bool hit = lf.second ? (a == label || a.compare(0, label.size() + 1, label + "[") == 0) : a == label;
        if (hit) {
            any = true;
            total += row.throughput;
        }
    }
    if (!any)
        throw InputError(ErrorKind("Argument"),
                         "no action '" + label + "' in this composition; see getActTable().");
    return total;
}

inline Composition& Composition::hide(const ActionSpec& action) {
    const std::pair<std::string, bool> lf = resolve_labels(*this, action);
    hidden_.insert(lf.second ? lf.first + "[*]" : lf.first);
    return *this;
}

inline Composition& Composition::hide(const std::vector<ActionSpec>& actions) {
    for (const ActionSpec& a : actions) hide(a);
    return *this;
}

/** True when `Composition::hide` removed `label` from the action tables (`is_hidden`). */
inline bool is_hidden(const Model& snapshot, const std::string& label) {
    for (const std::string& h : snapshot.hidden) {
        if (h == label) return true;
        if (h.size() >= 3 && h.compare(h.size() - 3, 3, "[*]") == 0) {
            const std::string base = h.substr(0, h.size() - 3);
            if (label == base || label.compare(0, base.size() + 1, base + "[") == 0) return true;
        }
    }
    return false;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_TABLES_H

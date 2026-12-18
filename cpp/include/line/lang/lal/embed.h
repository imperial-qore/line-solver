/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
// builder.h is included before the guard: it includes this header at its
// foot, once Agent and Composition are complete.
#include "line/lang/lal/builder.h"

#ifndef LINE_LANG_LAL_EMBED_H
#define LINE_LANG_LAL_EMBED_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): embedding of LINE model objects into a LAL
 * composition. Port of python/line_solver/lal/embed.py.
 *
 * An embedded `Network` contributes ONE AGENT PER NODE. Its joint behaviour is
 * not re-derived here: SolverCTMC's own state-space preparation and generator
 * builder run on the network, and their per-event arcs are collected before
 * any solve (`ctmc::LalCollect`). The embedded agents therefore reproduce
 * LINE's generator exactly, including vanishing states, true BAS blocking,
 * Petri-net mode firings (`gsync`) and fork firings (`fjsync`).
 *
 * Node actions are named with LINE's own event vocabulary. A key is the triple
 * a synchronization record carries, `(node, EventType, class | mode)`,
 * rendered for tables as `Node.EVENT[index]`. Each event of the network
 * carries the keys of ALL its participants, so `getAct*` reports a departure
 * at its source node and the matching arrival at its destination as two rows
 * of the same rate. A departure whose route crosses non-stateful nodes
 * (ClassSwitch, Sink) or a pass-through Router (stateful, as in the reference,
 * but crossed in no time, `NodeDef::passthrough`) is split over those paths
 * (`sn.rtnodes`), each sub-event carrying the keys of the nodes it crosses.
 *
 * Hand-declared agents interact with the embedded nodes in two ways only:
 *
 *  - injection: a hand active action drives a node's passive ARV for an open
 *    class, resolved by the node's own state handler (`qn::after_event`);
 *  - extension: hand passives join every network event that carries a node
 *    key, so a hand agent can observe or gate it; a disabled hand passive
 *    blocks it.
 *
 * Also here: the Environment embedding (a stage agent plus its stage
 * networks), the LayeredNetwork embedding (LQN2QN), and the agents of a
 * MarkovProcess, a MarkovChain (discrete time) and a Workflow (labelled by
 * activity through its series-parallel tree).
 */

#include <algorithm>
#include <cstdio>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/io/lqn2qn.h"
#include "line/lang/distribution.h"
#include "line/lang/lal/core.h"
#include "line/lang/lal/markov.h"
#include "line/lang/lqn/lqn_reader.h"
#include "line/lang/processes/markov_chain.h"
#include "line/lang/qn/environment.h"
#include "line/lang/qn/network_builder.h"
#include "line/lang/qn/state.h"
#include "line/lang/qn/state_events.h"
#include "line/lang/workflow/workflow.h"
#include "line/solvers/ctmc/solver_ctmc.h"
#include "line/solvers/ctmc/solver_ctmc_analyzer.h"
#include "line/solvers/ctmc/solver_ctmc_waitq.h"

namespace line {
namespace lal {

namespace embed_detail {

inline std::string identifier_from(const std::string& name, const std::string& fallback) {
    return detail::is_identifier(name) ? name : fallback;
}

/** `%g` of a double. */
inline std::string fmt_g(double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", v);
    return buf;
}

/** The queue-length / phase marginal of a station row (`toMarginal`). */
inline qn::Marginal<double> station_marginal(const qn::NetworkStruct<double>& sn, std::size_t ist,
                                             const std::vector<double>& row) {
    const std::size_t K = sn.nclasses;
    std::vector<std::size_t> ph(K, 1), shift(K, 0);
    std::size_t w = 0;
    for (std::size_t k = 0; k < K; ++k) {
        ph[k] = sn.phasessz_of(ist, k + 1);
        shift[k] = w;
        w += ph[k];
    }
    return qn::to_marginal(sn, ist, row, ph, shift, sn.nvars_of(sn.node_of_station(ist)));
}

/** One step of a routing path: a node key, or the marker of a Sink crossing. */
struct Hop {
    bool sink = false;
    NodeEvent key;
};

}  // namespace embed_detail

/**
 * A LINE Network embedded as one agent per node (`EmbeddedNetwork`).
 *
 * The agent record seen by the LAL core holds the network's global states
 * (indices into LINE's enumerated space); node agents are projections of it
 * used for the state table, the rewards and injection. The enumeration is
 * LAZY: it is built on first use and dropped by `refresh()` or by a change of
 * the injected classes.
 *
 * The model is either a `qn::Network` (shared, so an lvalue added to a
 * composition is held by reference and re-read on `refresh()`) or a finished
 * `qn::NetworkStruct` (an Environment stage).
 */
class EmbeddedNetwork : public EmbeddedPart {
  public:
    EmbeddedNetwork(std::shared_ptr<qn::Network<double>> network, const std::string& prefix,
                    std::optional<double> cutoff)
        : network_(std::move(network)), prefix_(prefix), cutoff_(cutoff) {
        check_network(network_->raw_struct(), network_->raw_struct().name);
        name_ = prefix_.empty() ? network_->raw_struct().name : prefix_;
    }
    EmbeddedNetwork(const qn::NetworkStruct<double>& sn, const std::string& prefix, std::optional<double> cutoff)
        : stage_(std::make_shared<qn::NetworkStruct<double>>(sn)), prefix_(prefix), cutoff_(cutoff) {
        check_network(*stage_, stage_->name);
        name_ = prefix_.empty() ? stage_->name : prefix_;
    }

    const std::string& name() const override { return name_; }
    const std::string& prefix() const override { return prefix_; }

    std::size_t initial() override {
        build();
        return initial_;
    }
    const std::vector<NodeEvent>& labels() override {
        build();
        return labels_;
    }
    std::vector<EmbeddedArc> outgoing(std::size_t s) override {
        build();
        return arcs_[s];
    }
    const std::vector<EmbeddedArc>& arcs(std::size_t s) {
        build();
        return arcs_[s];
    }
    bool is_vanishing(std::size_t s) override {
        build();
        return vanishing_[s];
    }
    bool has_vanishing() override {
        build();
        return any_vanishing_;
    }
    std::size_t nstates() {
        build();
        return space_.size();
    }
    const qn::NetworkStruct<double>& sn() {
        build();
        return *sn_;
    }
    const std::vector<qn::NetState<double>>& space() {
        build();
        return space_;
    }
    /**
     * The global index of a network state, or npos. Under a WAITQ region the
     * index is that of the state with every region FIFO empty.
     */
    std::size_t index_of(const qn::NetState<double>& state) {
        build();
        const auto it = index_.find(key_(state, nullptr));
        return it == index_.end() ? static_cast<std::size_t>(-1) : it->second;
    }

    void refresh() override {
        built_ = false;
        clear_();
    }

    void set_injected(const std::set<std::string>& classes) override {
        if (classes != injected_) {
            injected_ = classes;
            if (built_) {
                built_ = false;
                clear_();
                    }
        }
    }

    /**
     * Passive response of a node to an injected arrival in global state `s`
     * (`inject`): `[(target, probability)]`; an empty list blocks the
     * injection (no successor within LINE's enumerated space, e.g. at the
     * cutoff).
     */
    std::vector<std::pair<std::size_t, double>> inject(std::size_t s, const NodeEvent& key) override {
        build();
        const std::size_t node = node_position(key.node);
        const std::size_t cls = class_position(key.index ? *key.index : std::string());
        const std::size_t isf = sn_->stateful_index(node);
        const qn::EventOutcome<double> out =
            qn::after_event(*sn_, node, space_[s].local[isf - 1], lang::EventType::ARV, cls);
        std::vector<std::pair<std::size_t, double>> result;
        for (std::size_t i = 0; i < out.space.size(); ++i) {
            qn::NetState<double> target = space_[s];
            target.local[isf - 1] = out.space[i];
            const auto it = index_.find(key_(target, buf_.empty() ? nullptr : &buf_[s]));
            const double p = i < out.prob.size() ? out.prob[i] : 1.0;
            if (it != index_.end() && p > 0) result.push_back(std::make_pair(it->second, p));
        }
        return result;
    }

    void check_injection(const NodeEvent& key) override {
        if (key.event != lang::EventType::ARV)
            throw value_error("only ARV node actions can be driven by a hand agent, not " + key.label());
        if (!key.index) throw value_error("an injected arrival needs a job class: " + key.label());
        const qn::NetworkStruct<double>& sn = fresh_struct();
        std::size_t node = 0, cls = 0;
        for (std::size_t i = 0; i < sn.nodes.size(); ++i)
            if (sn.nodes[i].name == key.node) node = i + 1;
        for (std::size_t r = 0; r < sn.classes.size(); ++r)
            if (sn.classes[r].name == *key.index) cls = r + 1;
        if (node == 0) throw value_error("network " + name_ + " has no node '" + key.node + "'");
        if (cls == 0) throw value_error("network " + name_ + " has no class '" + *key.index + "'");
        if (!sn.nodes[node - 1].stateful)
            throw value_error(key.node + " is not a stateful node and cannot receive an injected arrival");
        if (sn.nodes[node - 1].passthrough)
            throw value_error(key.node + " is a pass-through Router, which holds no job, and cannot receive an "
                                         "injected arrival");
        const std::vector<double> nj = sn.njobs();
        if (cls - 1 < nj.size() && std::isfinite(nj[cls - 1]))
            throw InputError(ErrorKind("Model"), "cannot inject arrivals of closed class " + *key.index + " into " +
                                                     key.node +
                                                     ": it would break the population of the chain LINE enumerates.");
    }

    NodeEvent resolve(const std::string& node, lang::EventType event, const std::optional<std::string>& jobclass,
                      const std::optional<std::string>& mode) override {
        const qn::NetworkStruct<double>& sn = names_struct();
        bool found = false;
        for (const qn::NodeDef& nd : sn.nodes)
            if (nd.name == node) found = true;
        if (!found) throw value_error("network " + name_ + " has no node '" + node + "'");
        if (mode && jobclass) throw value_error("give jobclass or mode, not both");
        std::optional<std::string> index;
        if (mode) {
            index = *mode;
        } else if (jobclass) {
            bool known = false;
            for (const qn::JobClass& c : sn.classes)
                if (c.name == *jobclass) known = true;
            if (!known) throw value_error("network " + name_ + " has no class '" + *jobclass + "'");
            index = *jobclass;
        }
        return NodeEvent{prefix_, node, event, index};
    }

    std::string node_name(std::size_t node) override {
        const qn::NetworkStruct<double>& sn = names_struct();
        if (node == 0 || node > sn.nodes.size()) throw value_error("network " + name_ + " has no node " + std::to_string(node));
        return sn.nodes[node - 1].name;
    }
    std::string class_name(std::size_t cls) override {
        const qn::NetworkStruct<double>& sn = names_struct();
        if (cls == 0 || cls > sn.classes.size())
            throw value_error("network " + name_ + " has no class " + std::to_string(cls));
        return sn.classes[cls - 1].name;
    }

    std::vector<std::pair<std::string, std::size_t>> node_states() override {
        build();
        std::vector<std::pair<std::string, std::size_t>> out;
        for (std::size_t isf = 1; isf <= sn_->stateful_nodes.size(); ++isf)
            out.push_back(std::make_pair(sn_->nodes[sn_->stateful_nodes[isf - 1] - 1].name, isf));
        return out;
    }

    std::string node_state_label(std::size_t s, std::size_t isf) override {
        build();
        const std::vector<double>& row = space_[s].local[isf - 1];
        std::string out = "[";
        for (std::size_t i = 0; i < row.size(); ++i) out += (i ? " " : "") + embed_detail::fmt_g(row[i]);
        return out + "]";
    }

    std::vector<double> node_row(std::size_t s, const std::string& node) override {
        build();
        const std::size_t ind = node_position(node);
        const std::size_t isf = sn_->stateful_index(ind);
        if (isf == 0) throw value_error(node + " is not a stateful node");
        return space_[s].local[isf - 1];
    }

    double node_jobs(std::size_t s, const std::string& node, const std::string& jobclass) override {
        build();
        const std::size_t ind = node_position(node);
        const std::size_t isf = sn_->stateful_index(ind);
        if (isf == 0) throw value_error(node + " is not a stateful node");
        const std::size_t ist = sn_->nodes[ind - 1].station;
        if (ist == 0) throw value_error(node + " is not a station and holds no jobs");
        const qn::Marginal<double> m = embed_detail::station_marginal(*sn_, ist, space_[s].local[isf - 1]);
        if (jobclass.empty()) {
            double total = 0.0;
            for (double x : m.nir) total += x;
            return total;
        }
        return m.nir[class_position(jobclass) - 1];
    }

    /** Station-by-class queue lengths and per-station service phases of global state `x` (memoized). */
    const std::pair<Matrix<double>, std::vector<std::vector<std::vector<double>>>>& queue_lengths(std::size_t x) {
        build();
        auto it = qmemo_.find(x);
        if (it != qmemo_.end()) return it->second;
        const std::size_t M = sn_->nstations, K = sn_->nclasses;
        Matrix<double> q(M, K, 0.0);
        std::vector<std::vector<std::vector<double>>> kir(M);
        for (std::size_t ist = 1; ist <= M; ++ist) {
            const std::size_t isf = sn_->stateful_of_station(ist);
            // EVERY station, the Source included, as `_queue_lengths` reads them:
            // its arrival phases take part in the phase match of `carry`. A
            // Source station's queue length is 0, as LINE's QN table reports it
            // and as SolverENV passes q to resetFun: its marginal is the EXT
            // sentinel (+Inf per class, see qn/state.h) of an infinite job pool,
            // which no reset image can match, so 'clear' could not leave an
            // open stage. A reset writing a nonzero Source entry still finds no
            // destination state.
            if (isf == 0) continue;
            const qn::Marginal<double> m = embed_detail::station_marginal(*sn_, ist, space_[x].local[isf - 1]);
            if (sn_->nodes[sn_->node_of_station(ist) - 1].nodetype != lang::NodeType::Source)
                for (std::size_t k = 0; k < K; ++k) q(ist - 1, k) = m.nir[k];
            kir[ist - 1] = m.kir;
        }
        return qmemo_.emplace(x, std::make_pair(q, kir)).first->second;
    }

  private:
    std::shared_ptr<qn::Network<double>> network_;
    std::shared_ptr<qn::NetworkStruct<double>> stage_;
    std::string prefix_, name_;
    std::optional<double> cutoff_;
    std::set<std::string> injected_;
    bool built_ = false;
    // the lazy enumeration
    std::shared_ptr<const qn::NetworkStruct<double>> sn_;
    /**
     * The class name each action key carries, indexed like `sn_->classes`.
     * Native fork-join: SolverCTMC solves a tag-augmented struct whose
     * auxiliary sibling classes (`A_f1_b1_t1`, ...) are copies of an original
     * class. Each auxiliary class is named after its original here, through
     * the fork-join class map (`sn.fjclassmap`, see lang/qn/fj_tag.h), as
     * SolverCTMC folds its metrics back (`fj_foldback`), so a key reads the
     * user's class; the vector keeps the augmented length for sn indexing.
     */
    std::vector<std::string> class_names_;
    std::vector<qn::NetState<double>> space_;
    /**
     * The region FIFOs of each state when SolverCTMC built the chain with its
     * WAITQ region walk (`LalCollect::buf`), empty otherwise: several states of
     * that walk share one network state and differ only in what is parked.
     */
    std::vector<std::vector<std::vector<std::size_t>>> buf_;
    std::map<std::vector<double>, std::size_t> index_;
    std::vector<bool> vanishing_;
    bool any_vanishing_ = false;
    std::size_t initial_ = 0;
    std::vector<std::vector<EmbeddedArc>> arcs_;
    std::vector<NodeEvent> labels_;
    std::map<std::size_t, std::pair<Matrix<double>, std::vector<std::vector<std::vector<double>>>>> qmemo_;

    void clear_() {
        sn_.reset();
        class_names_.clear();
        space_.clear();
        buf_.clear();
        index_.clear();
        vanishing_.clear();
        any_vanishing_ = false;
        arcs_.clear();
        labels_.clear();
        qmemo_.clear();
    }

    /**
     * The lookup key of a global state: the network state, then each region
     * FIFO under a WAITQ region (`ctmc::waitq_detail::waitq_key`). `buf` null
     * reads every FIFO empty.
     */
    std::vector<double> key_(const qn::NetState<double>& state,
                             const std::vector<std::vector<std::size_t>>* buf) const {
        if (buf_.empty()) return ctmc::ctmc_detail::state_key(state);
        ctmc::WaitqState<double> ws;
        ws.net = state;
        ws.buf = buf ? *buf : std::vector<std::vector<std::size_t>>(buf_.front().size());
        return ctmc::waitq_detail::waitq_key(ws);
    }

    /** The struct whose names (nodes, classes) the resolution reads: no refresh is needed for names. */
    const qn::NetworkStruct<double>& names_struct() { return network_ ? network_->raw_struct() : *stage_; }

    /** A refreshed struct of the model, as LINE builds it. */
    const qn::NetworkStruct<double>& fresh_struct() { return network_ ? network_->get_struct() : *stage_; }

  public:
    /** The embedded model's own refreshed struct (`network.get_struct()`), without any enumeration. */
    const qn::NetworkStruct<double>& model_struct() { return fresh_struct(); }

  private:

    std::size_t node_position(const std::string& node) const {
        for (std::size_t i = 0; i < sn_->nodes.size(); ++i)
            if (sn_->nodes[i].name == node) return i + 1;
        throw value_error("network " + name_ + " has no node '" + node + "'");
    }
    std::size_t class_position(const std::string& cls) const {
        for (std::size_t r = 0; r < sn_->classes.size(); ++r)
            if (sn_->classes[r].name == cls) return r + 1;
        throw value_error("network " + name_ + " has no class '" + cls + "'");
    }

    /**
     * The struct whose space is enumerated, and the placeholder emissions to
     * drop (`_enumeration_network`).
     *
     * LINE gives a class whose Source arrival is Disabled zero visits and
     * enumerates no state holding its jobs, so an arrival a hand agent injects
     * would have no state to land in. For every injected class with a
     * disabled emission, a copy of the network gives the Source a placeholder
     * Exp(1) law, which makes LINE enumerate the space it would build if the
     * class arrived; the placeholder's own emission events are dropped, and
     * the hand agent drives those arrivals instead.
     */
    qn::NetworkStruct<double> enumeration_struct(std::set<std::pair<std::size_t, std::size_t>>& placeholders) {
        const qn::NetworkStruct<double>& names = names_struct();
        std::vector<std::pair<std::size_t, std::size_t>> todo;  // (node, class), 1-based
        for (const std::string& cname : injected_) {
            std::size_t cls = 0;
            for (std::size_t r = 0; r < names.classes.size(); ++r)
                if (names.classes[r].name == cname) cls = r + 1;
            if (cls == 0) continue;
            for (std::size_t ind = 1; ind <= names.nodes.size(); ++ind) {
                const qn::NodeDef& nd = names.nodes[ind - 1];
                if (nd.nodetype != lang::NodeType::Source || nd.station == 0) continue;
                const bool disabled = nd.station - 1 >= names.service.size() ||
                                      cls - 1 >= names.service[nd.station - 1].size() ||
                                      names.service[nd.station - 1][cls - 1].type == lang::ProcessType::DISABLED;
                if (disabled) todo.push_back(std::make_pair(ind, cls));
            }
        }
        placeholders.clear();
        for (const auto& t : todo) placeholders.insert(t);
        if (network_) {
            if (todo.empty()) return network_->get_struct();
            qn::Network<double> copy = *network_;
            for (const auto& t : todo) copy.set_arrival(t.first, t.second, lang::Distrib<double>::exp_rate(1.0));
            return copy.get_struct();
        }
        qn::NetworkStruct<double> copy = *stage_;
        if (!todo.empty()) {
            for (const auto& t : todo) {
                lang::Distrib<double> d = lang::Distrib<double>::exp_rate(1.0);
                lang::dist_refresh_moments(d);
                copy.set_service(copy.nodes[t.first - 1].station, t.second, d);
            }
            copy.refresh_struct();
        }
        return copy;
    }

    /** One participant of a collected event: a sync half, a mode arc, or a fork firing. */
    struct Rec {
        enum class Kind { Sync, Mode, Fork };
        Kind kind = Kind::Sync;
        lang::EventType event = lang::EventType::LOCAL;
        std::size_t node = 0;  ///< 1-based
        std::size_t cls = 0;   ///< 1-based class, or the mode of a Transition PHASE
        std::size_t mode = 0;  ///< 1-based mode of a Mode record
        /// a passive arrival the region (or a full destination of a batch job) refused: it arrived nowhere
        bool parked = false;
        /// a head-of-line job a region release let in on this arc: an arrival at its destination
        bool released = false;
    };

    std::string mode_name(std::size_t node, std::size_t mode0) const {
        const auto it = sn_->transparam.find(node);
        if (it != sn_->transparam.end() && mode0 < it->second.modenames.size() && !it->second.modenames[mode0].empty())
            return it->second.modenames[mode0];
        return "mode" + std::to_string(mode0);
    }

    /** Translate a record into a NodeEvent (`_key`); nullopt for LOCAL or out-of-range records. */
    std::optional<NodeEvent> key_of(const Rec& r) const {
        if (r.node == 0 || r.node > sn_->nodes.size()) return std::nullopt;
        const std::string& nname = sn_->nodes[r.node - 1].name;
        if (r.kind == Rec::Kind::Fork)
            return NodeEvent{prefix_, nname, lang::EventType::DEP, class_names_[r.cls - 1]};
        if (r.event == lang::EventType::LOCAL) return std::nullopt;
        if (r.kind == Rec::Kind::Mode && (r.event == lang::EventType::ENABLE || r.event == lang::EventType::FIRE))
            return NodeEvent{prefix_, nname, r.event, mode_name(r.node, r.mode - 1)};
        if (r.event == lang::EventType::PHASE && sn_->nodes[r.node - 1].nodetype == lang::NodeType::Transition)
            return NodeEvent{prefix_, nname, r.event, mode_name(r.node, r.cls - 1)};
        std::optional<std::string> index;
        if (r.cls >= 1 && r.cls <= class_names_.size()) index = class_names_[r.cls - 1];
        return NodeEvent{prefix_, nname, r.event, index};
    }

    /** Append the DEP of the last crossed node, leaving it in class `cls` (`_close`). */
    std::vector<embed_detail::Hop> close_(std::vector<embed_detail::Hop> hops, std::size_t cls0) const {
        if (!hops.empty() && !hops.back().sink && hops.back().key.event == lang::EventType::ARV) {
            embed_detail::Hop h;
            h.key = NodeEvent{prefix_, hops.back().key.node, lang::EventType::DEP, class_names_[cls0]};
            hops.push_back(h);
        }
        return hops;
    }

    struct Path {
        double prob;
        std::vector<NodeEvent> hops;
        bool via_sink;
    };

    /**
     * Acyclic routing paths from (node_a, class_a) to (node_p, class_p) through
     * non-stateful nodes (`_paths`). A cycle among non-stateful nodes has
     * infinitely many paths and is refused.
     */
    std::vector<Path> paths_(std::size_t node_a0, std::size_t class_a0, std::size_t node_p0, std::size_t class_p0) const {
        const std::size_t K = sn_->nclasses;
        const Matrix<double>& rt = sn_->rtnodes;
        std::vector<std::pair<double, std::pair<std::vector<embed_detail::Hop>, bool>>> out;
        std::function<void(std::size_t, std::size_t, double, const std::vector<embed_detail::Hop>&,
                           const std::set<std::pair<std::size_t, std::size_t>>&)>
            walk = [&](std::size_t node, std::size_t cls, double prob, const std::vector<embed_detail::Hop>& hops,
                       const std::set<std::pair<std::size_t, std::size_t>>& seen) {
                const std::size_t row = node * K + cls;
                if (row >= rt.rows()) return;
                for (std::size_t col = 0; col < rt.cols(); ++col) {
                    const double v = rt(row, col);
                    if (!(v > 0)) continue;
                    const std::size_t nxt = col / K, ncls = col % K;
                    const double q = prob * v;
                    if (sn_->nodes[nxt].stateful && !sn_->nodes[nxt].passthrough) {
                        if (!hops.empty() && hops.back().sink) {
                            if (nxt == node_p0 && ncls == class_p0) out.push_back({q, {hops, true}});
                            continue;
                        }
                        if (nxt == node_p0 && ncls == class_p0) out.push_back({q, {close_(hops, ncls), false}});
                        continue;
                    }
                    if (seen.count(std::make_pair(nxt, ncls)))
                        throw UnsupportedError(ErrorKind("Model"),
                                               "LAL cannot embed network " + name_ +
                                                   ": the routing cycles among non-stateful nodes through " +
                                                   sn_->nodes[nxt].name + ".");
                    std::vector<embed_detail::Hop> hop = close_(hops, ncls);
                    embed_detail::Hop arv;
                    arv.key = NodeEvent{prefix_, sn_->nodes[nxt].name, lang::EventType::ARV, class_names_[ncls]};
                    hop.push_back(arv);
                    if (sn_->nodes[nxt].nodetype == lang::NodeType::Sink) {
                        embed_detail::Hop mark;
                        mark.sink = true;
                        hop.push_back(mark);
                    }
                    std::set<std::pair<std::size_t, std::size_t>> seen2 = seen;
                    seen2.insert(std::make_pair(nxt, ncls));
                    walk(nxt, ncls, q, hop, seen2);
                }
            };
        walk(node_a0, class_a0, 1.0, std::vector<embed_detail::Hop>(), std::set<std::pair<std::size_t, std::size_t>>());
        std::vector<Path> paths;
        for (const auto& o : out) {
            Path p;
            p.prob = o.first;
            for (const embed_detail::Hop& h : o.second.first)
                if (!h.sink) p.hops.push_back(h.key);
            p.via_sink = o.second.second;
            paths.push_back(p);
        }
        return paths;
    }

    /**
     * Split one event over the routing paths it takes through non-stateful
     * nodes (`_split`): `[(fraction, keys)]` with fractions summing to one. A
     * path through a Sink ends there: the Source ARV that closes it in
     * `sn.rt` is LINE's bookkeeping for the job leaving, so its key is dropped.
     *
     * Under a finite capacity region an arc can also carry region records: a
     * PARKED passive is a job the region refused (WAITQ) or destroyed (DROP),
     * which crossed the routing path but arrived nowhere, so its own ARV key is
     * dropped as a Sink's is (the hops it crossed stay); a RELEASED record is a
     * head-of-line job the arc let into the region, whose ARV is appended. A
     * BMAP batch carries the Source DEP once per job, each paired with its own
     * passive (parked when the job was lost) and routed independently, so its
     * split is the product of the per-job splits, keys repeated per job.
     */
    std::vector<std::pair<double, std::vector<NodeEvent>>> split_(const std::vector<Rec>& actives,
                                                                  const std::vector<Rec>& all_passives) const {
        std::vector<Rec> passives;
        std::vector<NodeEvent> extra;
        for (const Rec& r : all_passives) {
            if (!r.released) {
                passives.push_back(r);
                continue;
            }
            if (const auto k = key_of(r)) extra.push_back(*k);
        }
        if (actives.size() > 1 && actives.size() == passives.size()) {
            std::vector<std::pair<double, std::vector<NodeEvent>>> combos{
                std::make_pair(1.0, std::vector<NodeEvent>())};
            for (std::size_t i = 0; i < actives.size(); ++i) {
                const std::vector<std::pair<double, std::vector<NodeEvent>>> one =
                    split_(std::vector<Rec>{actives[i]}, std::vector<Rec>{passives[i]});
                std::vector<std::pair<double, std::vector<NodeEvent>>> next;
                for (const auto& c : combos)
                    for (const auto& o : one) {
                        std::vector<NodeEvent> keys = c.second;
                        keys.insert(keys.end(), o.second.begin(), o.second.end());
                        next.push_back(std::make_pair(c.first * o.first, keys));
                    }
                combos.swap(next);
            }
            for (auto& c : combos) c.second.insert(c.second.end(), extra.begin(), extra.end());
            return combos;
        }
        const bool parked = passives.size() == 1 && passives[0].parked;
        std::vector<NodeEvent> base;
        for (const Rec& r : actives)
            if (const auto k = key_of(r)) base.push_back(*k);
        if (!parked)
            for (const Rec& r : passives)
                if (const auto k = key_of(r)) base.push_back(*k);
        std::vector<NodeEvent> flat = base;
        flat.insert(flat.end(), extra.begin(), extra.end());
        const std::size_t N = sn_->nodes.size(), K = sn_->nclasses;
        const bool has_rt = sn_->rtnodes.rows() >= N * K && sn_->rtnodes.cols() >= N * K && N * K > 0;
        if (actives.size() != 1 || passives.size() != 1 || actives[0].kind != Rec::Kind::Sync ||
            actives[0].event != lang::EventType::DEP || passives[0].event != lang::EventType::ARV || !has_rt)
            return {std::make_pair(1.0, flat)};
        const Rec& a = actives[0];
        const Rec& p = passives[0];
        const std::vector<Path> paths = paths_(a.node - 1, a.cls - 1, p.node - 1, p.cls - 1);
        double total = 0.0;
        for (const Path& x : paths) total += x.prob;
        if (paths.empty() || !(total > 0)) return {std::make_pair(1.0, flat)};
        const std::optional<NodeEvent> akey = key_of(a), pkey = key_of(p);
        std::vector<std::pair<double, std::vector<NodeEvent>>> out;
        for (const Path& x : paths) {
            std::vector<NodeEvent> keys;
            if (akey) keys.push_back(*akey);
            keys.insert(keys.end(), x.hops.begin(), x.hops.end());
            if (!x.via_sink && !parked && pkey) keys.push_back(*pkey);
            keys.insert(keys.end(), extra.begin(), extra.end());
            out.push_back(std::make_pair(x.prob / total, keys));
        }
        return out;
    }

    void build() {
        if (built_) return;
        std::set<std::pair<std::size_t, std::size_t>> placeholders;
        const qn::NetworkStruct<double> net = enumeration_struct(placeholders);
        ctmc::CtmcOptions opt;
        if (cutoff_) opt.cutoff = *cutoff_;
        opt.lal_collect = std::make_shared<ctmc::LalCollect>();
        opt.lal_collect->stop = true;
        // A WAITQ region is built by SolverCTMC's augmented region walk, which
        // fills the collect itself (python `_build_fcr_waitq_ssg`).
        if (ctmc::ctmc_has_waitq_region(net))
            ctmc::solver_ctmc_analyzer_any(net, opt);
        else
            ctmc::solver_ctmc_analyzer(net, opt);
        const ctmc::LalCollect& c = *opt.lal_collect;
        if (!c.filled)
            throw UnsupportedError(ErrorKind("Model"),
                                   "LAL could not embed network " + name_ +
                                       ": SolverCTMC did not build its generator through the sync-action builder "
                                       "for this model.");
        if (c.initial_index == static_cast<std::size_t>(-1))
            throw InputError(ErrorKind("Model"),
                             "LAL could not locate the initial state of network " + name_ +
                                 " in its enumerated state space; check the initial state and the cutoff.");
        sn_ = c.sn;
        class_names_.clear();
        for (const qn::JobClass& jc : sn_->classes) class_names_.push_back(jc.name);
        // fjclassmap[a] is the 1-based ORIGINAL class of auxiliary class a+1, 0 for an original
        for (std::size_t a = 0; a < sn_->fjclassmap.size() && a < class_names_.size(); ++a) {
            const std::size_t orig = sn_->fjclassmap[a];
            if (orig >= 1 && orig <= class_names_.size()) class_names_[a] = class_names_[orig - 1];
        }
        space_ = c.space;
        buf_ = c.buf;
        index_.clear();
        for (std::size_t s = 0; s < space_.size(); ++s) index_[key_(space_[s], buf_.empty() ? nullptr : &buf_[s])] = s;
        vanishing_.assign(space_.size(), false);
        any_vanishing_ = false;
        for (std::size_t v : c.vanishing)
            if (v < vanishing_.size()) {
                vanishing_[v] = true;
                any_vanishing_ = true;
            }
        initial_ = c.initial_index;
        arcs_.assign(space_.size(), std::vector<EmbeddedArc>());
        labels_.clear();
        std::set<NodeEvent> seen;
        const std::size_t local = sn_->nodes.size() + 1;
        for (const ctmc::LalCollectedEvent& ev : c.events) {
            std::vector<Rec> actives, passives;
            if (ev.kind == ctmc::LalCollectedEvent::Kind::Sync) {
                const qn::Sync<double>& sy = c.sync[ev.index];
                if (sy.active.event == lang::EventType::DEP &&
                    placeholders.count(std::make_pair(sy.active.node, sy.active.cls)))
                    continue;  // the placeholder Source emission; the hand agent drives these arrivals
                Rec a;
                a.kind = Rec::Kind::Sync;
                a.event = sy.active.event;
                a.node = sy.active.node;
                a.cls = sy.active.cls;
                actives.push_back(a);
                if (sy.passive.node != local) {
                    Rec p;
                    p.kind = Rec::Kind::Sync;
                    p.event = sy.passive.event;
                    p.node = sy.passive.node;
                    p.cls = sy.passive.cls;
                    p.parked = ev.parked;
                    passives.push_back(p);
                }
                for (const auto& rl : ev.released) {
                    Rec p;
                    p.kind = Rec::Kind::Sync;
                    p.event = lang::EventType::ARV;
                    p.node = rl.first;
                    p.cls = rl.second;
                    p.released = true;
                    passives.push_back(p);
                }
            } else if (ev.kind == ctmc::LalCollectedEvent::Kind::Batch) {
                // the Source DEP once per job, each job paired with its own passive record
                const qn::Sync<double>& sy = c.sync[ev.index];
                Rec a;
                a.kind = Rec::Kind::Sync;
                a.event = sy.active.event;
                a.node = sy.active.node;
                a.cls = sy.active.cls;
                for (const auto& job : ev.jobs) {
                    const qn::Sync<double>& sj = c.sync[job.first];
                    Rec p;
                    p.kind = Rec::Kind::Sync;
                    p.event = sj.passive.event;
                    p.node = sj.passive.node;
                    p.cls = sj.passive.cls;
                    p.parked = job.second;
                    actives.push_back(a);
                    passives.push_back(p);
                }
            } else if (ev.kind == ctmc::LalCollectedEvent::Kind::Global) {
                const qn::GlobalSync<double>& g = c.gsync[ev.index];
                Rec a;
                a.kind = Rec::Kind::Mode;
                a.event = g.active.event;
                a.node = g.active.node;
                a.cls = g.active.cls;
                a.mode = g.active.mode;
                actives.push_back(a);
                for (const qn::ModeEvent<double>& pe : g.passive) {
                    Rec p;
                    p.kind = Rec::Kind::Mode;
                    p.event = pe.event;
                    p.node = pe.node;
                    p.cls = pe.cls;
                    p.mode = pe.mode;
                    passives.push_back(p);
                }
            } else if (ev.kind == ctmc::LalCollectedEvent::Kind::Fork) {
                const qn::FjSync<double>& f = c.fjsync[ev.index];
                Rec a;
                a.kind = Rec::Kind::Fork;
                a.event = lang::EventType::DEP;
                a.node = f.fork;
                a.cls = f.cls;
                actives.push_back(a);
            }
            // true-BAS become-blocked arcs carry no event of their own
            for (const auto& fk : split_(actives, passives)) {
                for (const NodeEvent& k : fk.second)
                    if (seen.insert(k).second) labels_.push_back(k);
                for (const auto& arc : ev.arcs) {
                    const double rate = std::get<2>(arc);
                    if (!(rate > 0)) continue;
                    EmbeddedArc e;
                    e.target = std::get<1>(arc);
                    e.keys = fk.second;
                    e.rate = rate * fk.first;
                    e.immediate = ev.immediate;
                    arcs_[std::get<0>(arc)].push_back(e);
                }
            }
        }
        built_ = true;
    }
};

/**
 * A LINE Environment embedded as a stage agent plus its stage networks
 * (`EmbeddedEnvironment`).
 *
 * The joint state is `(clock, x)`: `clock` is the stage together with the
 * phases of its running stage clocks, `x` a global state of that stage's
 * network. In stage e the network evolves with stage e's own arcs; a stage
 * clock ringing moves to the destination stage, starts its clocks afresh, and
 * carries the network state across under the arc's reset policy: no reset
 * (`keep`) matches every node's state row in the destination stage's space; a
 * queue-length reset `q -> f(q)` moves to the destination state with queue
 * lengths f(q), keeping the service phases where such a state exists; a
 * `resetStateFun` (`Environment::set_state_reset`) gives the entry law of the
 * exit state as the image of its unit vector over the tangible states.
 * Competing arcs are racing phase-type clocks; kernel arcs draw the
 * destination on entry and then run that arc's sojourn clock. Stage changes
 * carry the key `Env.STAGE[e->h]`.
 */
class EmbeddedEnvironment : public EmbeddedPart {
  public:
    EmbeddedEnvironment(const env::Environment<double>& e, const std::string& prefix, std::optional<double> cutoff)
        : env_(std::make_shared<env::Environment<double>>(e)),
          prefix_(prefix.empty() ? embed_detail::identifier_from(e.name(), "Env") : prefix),
          cutoff_(cutoff) {
        for (std::size_t s = 0; s < env_->nstages(); ++s)
            if (env_->is_lqn(s))
                throw UnsupportedError(ErrorKind("Model"),
                                       "LAL embeds an Environment of Network stages; stage " + env_->stage(s).name +
                                           " holds a LayeredNetwork.");
    }

    const std::string& name() const override { return prefix_; }
    const std::string& prefix() const override { return prefix_; }

    std::size_t initial() override {
        build();
        return initial_;
    }
    const std::vector<NodeEvent>& labels() override {
        build();
        return labels_;
    }
    bool is_vanishing(std::size_t s) override {
        build();
        const std::pair<std::size_t, std::size_t>& cx = state_list_[s];
        return nets()[clocks_[cx.first].stage]->is_vanishing(cx.second);
    }
    bool has_vanishing() override {
        for (const auto& n : nets())
            if (n->has_vanishing()) return true;
        return false;
    }

    void refresh() override {
        built_ = false;
        nets_.clear();
        tangible_.clear();
        state_list_.clear();
        state_index_.clear();
    }

    NodeEvent resolve(const std::string& node, lang::EventType event, const std::optional<std::string>& jobclass,
                      const std::optional<std::string>& mode) override {
        if (event == lang::EventType::STAGE) return NodeEvent{prefix_, "Env", lang::EventType::STAGE, jobclass};
        return nets()[0]->resolve(node, event, jobclass, mode);
    }
    std::string node_name(std::size_t node) override { return nets()[0]->node_name(node); }
    std::string class_name(std::size_t cls) override { return nets()[0]->class_name(cls); }

    void check_injection(const NodeEvent&) override {
        throw UnsupportedError(ErrorKind("Synchronization"),
                               "injection into an embedded Environment is not supported: its stage models are "
                               "re-entered with reset policies that an external arrival stream does not carry.");
    }
    std::vector<std::pair<std::size_t, double>> inject(std::size_t, const NodeEvent& key) override {
        check_injection(key);
        return std::vector<std::pair<std::size_t, double>>();
    }

    std::vector<std::pair<std::string, std::size_t>> node_states() override { return nets()[0]->node_states(); }
    std::string node_state_label(std::size_t s, std::size_t isf) override {
        build();
        const std::pair<std::size_t, std::size_t>& cx = state_list_[s];
        return nets()[clocks_[cx.first].stage]->node_state_label(cx.second, isf);
    }
    std::vector<double> node_row(std::size_t s, const std::string& node) override {
        build();
        const std::pair<std::size_t, std::size_t>& cx = state_list_[s];
        return nets()[clocks_[cx.first].stage]->node_row(cx.second, node);
    }
    double node_jobs(std::size_t s, const std::string& node, const std::string& jobclass) override {
        build();
        const std::pair<std::size_t, std::size_t>& cx = state_list_[s];
        return nets()[clocks_[cx.first].stage]->node_jobs(cx.second, node, jobclass);
    }

    bool has_stages() override { return true; }
    std::size_t stage_of(std::size_t s) override {
        build();
        return clocks_[state_list_[s].first].stage;
    }
    std::vector<std::string> stage_names() override {
        std::vector<std::string> out;
        for (std::size_t e = 0; e < env_->nstages(); ++e) {
            const std::string& n = env_->stage(e).model.name;
            out.push_back(n.empty() ? "stage" + std::to_string(e) : n);
        }
        return out;
    }

    std::vector<EmbeddedArc> outgoing(std::size_t s) override {
        build();
        const std::size_t c = state_list_[s].first, x = state_list_[s].second;
        const std::size_t e = clocks_[c].stage;
        const std::vector<std::size_t> phases = clocks_[c].phases;
        EmbeddedNetwork& net = *nets()[e];
        std::vector<EmbeddedArc> out;
        for (const EmbeddedArc& a : net.arcs(x)) {
            EmbeddedArc b = a;
            b.target = state(c, a.target);
            out.push_back(b);
        }
        const StageArcs& sa = stages_[e];
        if (sa.arcs.empty()) return out;
        auto fire = [&](std::size_t h, double rate) {
            double total = 0.0;
            for (const auto& w : entry_[h]) total += w.second;
            for (const auto& yp : carry(x, e, h)) {
                for (const auto& w : entry_[h]) {
                    EmbeddedArc b;
                    b.target = state(w.first, yp.first);
                    b.keys = std::vector<NodeEvent>{stage_key(e, h)};
                    b.rate = rate * yp.second * w.second / total;
                    b.immediate = false;
                    out.push_back(b);
                }
            }
        };
        if (sa.kernel) {
            const std::size_t k = phases[0], ph = phases[1];
            const StageArc& arc = sa.arcs[k];
            for (std::size_t j = 0; j < arc.D0.cols(); ++j)
                if (j != ph && arc.D0(ph, j) > 0) {
                    EmbeddedArc b;
                    b.target = state(clock_index_.at(Clock{e, {k, j}}), x);
                    b.rate = arc.D0(ph, j);
                    out.push_back(b);
                }
            double done = 0.0;
            for (std::size_t j = 0; j < arc.D1.cols(); ++j) done += arc.D1(ph, j);
            if (done > 0) fire(arc.dest, done);
            return out;
        }
        for (std::size_t k = 0; k < sa.arcs.size(); ++k) {
            const StageArc& arc = sa.arcs[k];
            const std::size_t ph = phases[k];
            for (std::size_t j = 0; j < arc.D0.cols(); ++j)
                if (j != ph && arc.D0(ph, j) > 0) {
                    std::vector<std::size_t> nxt = phases;
                    nxt[k] = j;
                    EmbeddedArc b;
                    b.target = state(clock_index_.at(Clock{e, nxt}), x);
                    b.rate = arc.D0(ph, j);
                    out.push_back(b);
                }
            double done = 0.0;
            for (std::size_t j = 0; j < arc.D1.cols(); ++j) done += arc.D1(ph, j);
            if (done > 0) fire(arc.dest, done);
        }
        return out;
    }

  private:
    struct StageArc {
        std::size_t dest = 0;
        Matrix<double> D0, D1;
        std::vector<double> alpha;
        double prob = 1.0;
    };
    struct StageArcs {
        bool kernel = false;
        std::vector<StageArc> arcs;
    };
    struct Clock {
        std::size_t stage;
        std::vector<std::size_t> phases;
        bool operator<(const Clock& o) const { return std::tie(stage, phases) < std::tie(o.stage, o.phases); }
    };
    /** The reset of one arc: `keep`, a queue-length map `fun`, or a state reset `state_fun`. */
    struct Reset {
        bool keep = true;
        env::ResetMarginal fun;
        env::ResetStateVec<double> state_fun;  ///< non-empty for a `resetStateFun`
    };

    /** The tangible states of a stage network, in LINE's order, and each global state's position among them. */
    struct Tangible {
        std::vector<std::size_t> states;
        std::vector<std::size_t> position;  ///< npos for a vanishing state
    };

    std::shared_ptr<env::Environment<double>> env_;
    std::map<std::size_t, Tangible> tangible_;
    std::string prefix_;
    std::optional<double> cutoff_;
    bool built_ = false;
    std::vector<std::shared_ptr<EmbeddedNetwork>> nets_;
    std::vector<StageArcs> stages_;
    std::vector<Clock> clocks_;
    std::map<Clock, std::size_t> clock_index_;
    std::vector<std::vector<std::pair<std::size_t, double>>> entry_;  ///< per stage: (clock, weight)
    std::map<std::pair<std::size_t, std::size_t>, Reset> resets_;
    std::vector<NodeEvent> labels_;
    std::size_t initial_ = 0;
    std::vector<std::pair<std::size_t, std::size_t>> state_list_;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> state_index_;

    const std::vector<std::shared_ptr<EmbeddedNetwork>>& nets() {
        if (nets_.empty())
            for (std::size_t e = 0; e < env_->nstages(); ++e)
                nets_.push_back(std::make_shared<EmbeddedNetwork>(env_->stage(e).model, prefix_, cutoff_));
        return nets_;
    }

    NodeEvent stage_key(std::size_t e, std::size_t h) const {
        return NodeEvent{prefix_, "Env", lang::EventType::STAGE, std::to_string(e) + "->" + std::to_string(h)};
    }

    std::size_t state(std::size_t clock, std::size_t x) {
        const std::pair<std::size_t, std::size_t> key(clock, x);
        const auto it = state_index_.find(key);
        if (it != state_index_.end()) return it->second;
        const std::size_t i = state_list_.size();
        state_index_[key] = i;
        state_list_.push_back(key);
        return i;
    }

    /** The tangible states of stage e's network (memoized; the index space of a `resetStateFun`). */
    const Tangible& tangible(std::size_t e) {
        auto it = tangible_.find(e);
        if (it != tangible_.end()) return it->second;
        EmbeddedNetwork& net = *nets()[e];
        Tangible t;
        t.position.assign(net.nstates(), static_cast<std::size_t>(-1));
        for (std::size_t i = 0; i < net.nstates(); ++i)
            if (!net.is_vanishing(i)) {
                t.position[i] = t.states.size();
                t.states.push_back(i);
            }
        return tangible_.emplace(e, std::move(t)).first->second;
    }

    /**
     * Classify the reset of arc e->h (`_reset_kind`): keep, a queue-length map,
     * or a state reset. A `resetStateFun` maps the exit state-probability vector
     * of stage e onto the entry vector of stage h (SolverENV statevec); applied
     * to the unit vector of the exit state it gives the entry law of that
     * state, and it takes precedence over a queue-length reset on the same arc.
     */
    Reset reset_kind(std::size_t e, std::size_t h) {
        Reset r;
        const env::EnvArc<double>& arc = env_->arc(e, h);
        if (arc.reset_state) {
            r.keep = false;
            r.state_fun = arc.reset_state;
            return r;
        }
        if (!arc.reset) return r;
        EmbeddedNetwork& net = *nets()[e];
        const std::size_t M = net.sn().nstations, K = net.sn().nclasses;
        // the probe lives where the reset is applied: a Source row is 0 in
        // every q `queue_lengths` builds, so it is 0 here too, and a reset that
        // is the identity on that domain is `keep` while one writing a nonzero
        // Source entry is a queue-length map (whose `carry` then finds no state)
        const qn::NetworkStruct<double>& sn = net.sn();
        Matrix<double> probe(M, K, 0.0);
        for (std::size_t i = 0; i < M; ++i) {
            if (sn.nodes[sn.node_of_station(i + 1) - 1].nodetype == lang::NodeType::Source) continue;
            for (std::size_t k = 0; k < K; ++k) probe(i, k) = static_cast<double>(i * K + k + 1);
        }
        const Matrix<double> out = arc.reset(probe);
        bool same = out.rows() == M && out.cols() == K;
        for (std::size_t i = 0; same && i < M; ++i)
            for (std::size_t k = 0; same && k < K; ++k)
                if (out(i, k) != probe(i, k)) same = false;
        if (same) return r;
        r.keep = false;
        r.fun = arc.reset;
        return r;
    }

    /** Entry law `[(y, p)]` in stage h of exit state x of stage e under the reset (`_carry`). */
    std::vector<std::pair<std::size_t, double>> carry(std::size_t x, std::size_t e, std::size_t h) {
        EmbeddedNetwork& src = *nets()[e];
        EmbeddedNetwork& dst = *nets()[h];
        const Reset& kind = resets_.at(std::make_pair(e, h));
        if (kind.keep) {
            const std::size_t y = dst.index_of(src.space()[x]);
            if (y != static_cast<std::size_t>(-1)) return {std::make_pair(y, 1.0)};
            throw UnsupportedError(ErrorKind("Model"),
                                   "Environment stage " + std::to_string(e) + "->" + std::to_string(h) +
                                       ": the network state of stage " + std::to_string(e) +
                                       " has no counterpart in the state space of stage " + std::to_string(h) +
                                       ", so the keep policy cannot carry it.");
        }
        if (kind.state_fun) {
            // the vectors are indexed by the TANGIBLE states, in LINE's order,
            // as SolverENV's statevec analyzer reads them
            const Tangible& src_t = tangible(e);
            const Tangible& dst_t = tangible(h);
            const std::size_t pos = src_t.position[x];
            if (pos == static_cast<std::size_t>(-1))
                throw UnsupportedError(ErrorKind("Model"), "Environment arc " + std::to_string(e) + "->" +
                                                               std::to_string(h) +
                                                               ": a resetStateFun cannot be applied in a vanishing "
                                                               "state.");
            std::vector<double> pex(src_t.states.size(), 0.0);
            pex[pos] = 1.0;
            const std::vector<double> pin = kind.state_fun(pex);
            bool ok = pin.size() == dst_t.states.size();
            double total = 0.0;
            for (std::size_t i = 0; ok && i < pin.size(); ++i) {
                if (!(pin[i] >= -1e-12)) ok = false;  // also refuses NaN
                total += pin[i];
            }
            if (!ok || !(total > 0) || !std::isfinite(total))
                throw InputError(ErrorKind("Model"), "Environment arc " + std::to_string(e) + "->" +
                                                         std::to_string(h) +
                                                         ": resetStateFun must return a nonnegative vector over the " +
                                                         std::to_string(dst_t.states.size()) + " states of stage " +
                                                         std::to_string(h) + ".");
            std::vector<std::pair<std::size_t, double>> law;
            for (std::size_t i = 0; i < pin.size(); ++i)
                if (pin[i] > 0) law.push_back(std::make_pair(dst_t.states[i], pin[i] / total));
            return law;
        }
        // queue-length reset q -> f(q): the destination state with those queue
        // lengths, keeping the service phases of the exit state where it can
        const auto& qk = src.queue_lengths(x);
        Matrix<double> target = kind.fun(qk.first);
        bool ok = target.rows() == qk.first.rows() && target.cols() == qk.first.cols();
        for (std::size_t k = 0; ok && k < target.size(); ++k)
            if (std::fabs(target[k] - std::round(target[k])) > 1e-9 || target[k] < 0) ok = false;
        if (!ok)
            throw InputError(ErrorKind("Model"), "Environment arc " + std::to_string(e) + "->" + std::to_string(h) +
                                                     ": the reset function must return nonnegative integer queue "
                                                     "lengths.");
        for (std::size_t k = 0; k < target.size(); ++k) target[k] = std::round(target[k]);
        std::optional<std::size_t> fallback;
        for (std::size_t y = 0; y < dst.nstates(); ++y) {
            const auto& qy = dst.queue_lengths(y);
            bool equal = qy.first.rows() == target.rows() && qy.first.cols() == target.cols();
            for (std::size_t k = 0; equal && k < target.size(); ++k)
                if (qy.first[k] != target[k]) equal = false;
            if (!equal) continue;
            if (qy.second == qk.second) return {std::make_pair(y, 1.0)};
            if (!fallback) fallback = y;
        }
        if (fallback) return {std::make_pair(*fallback, 1.0)};
        throw UnsupportedError(ErrorKind("Model"),
                               "Environment arc " + std::to_string(e) + "->" + std::to_string(h) + ": stage " +
                                   std::to_string(h) +
                                   " has no state with the queue lengths the reset produces (closed populations are "
                                   "conserved, and open classes are bounded by the cutoff).");
    }

    void build() {
        if (built_) return;
        const std::vector<std::shared_ptr<EmbeddedNetwork>>& ns = nets();
        const std::size_t E = ns.size();
        stages_.assign(E, StageArcs());
        for (std::size_t e = 0; e < E; ++e) {
            stages_[e].kernel = env_->is_kernel_stage(e);
            for (std::size_t h = 0; h < E; ++h) {
                const env::EnvArc<double>& a = env_->arc(e, h);
                if (!a.enabled || a.dist.disabled || a.dist.type == lang::ProcessType::DISABLED) continue;
                const mam::Map<double> m = lang::dist_to_map(a.dist);
                StageArc arc;
                arc.dest = h;
                arc.D0 = m.D0;
                arc.D1 = m.D1;
                arc.alpha = mam::map_pie(m);
                arc.prob = stages_[e].kernel ? env_->kernel_prob(e, h) : 1.0;
                stages_[e].arcs.push_back(arc);
            }
        }
        clocks_.clear();
        clock_index_.clear();
        entry_.assign(E, std::vector<std::pair<std::size_t, double>>());
        for (std::size_t e = 0; e < E; ++e) {
            const StageArcs& sa = stages_[e];
            if (sa.arcs.empty()) {
                clock_index_[Clock{e, {}}] = clocks_.size();
                entry_[e].push_back(std::make_pair(clocks_.size(), 1.0));
                clocks_.push_back(Clock{e, {}});
                continue;
            }
            if (sa.kernel) {
                for (std::size_t k = 0; k < sa.arcs.size(); ++k)
                    for (std::size_t ph = 0; ph < sa.arcs[k].D0.rows(); ++ph) {
                        const Clock c{e, {k, ph}};
                        clock_index_[c] = clocks_.size();
                        if (sa.arcs[k].alpha[ph] > 0)
                            entry_[e].push_back(std::make_pair(clocks_.size(), sa.arcs[k].prob * sa.arcs[k].alpha[ph]));
                        clocks_.push_back(c);
                    }
                continue;
            }
            std::vector<std::size_t> idx(sa.arcs.size(), 0);
            while (true) {
                const Clock c{e, idx};
                double w = 1.0;
                for (std::size_t k = 0; k < idx.size(); ++k) w *= sa.arcs[k].alpha[idx[k]];
                clock_index_[c] = clocks_.size();
                if (w > 0) entry_[e].push_back(std::make_pair(clocks_.size(), w));
                clocks_.push_back(c);
                std::size_t d = idx.size();
                bool done = false;
                while (true) {
                    if (d == 0) {
                        done = true;
                        break;
                    }
                    --d;
                    if (++idx[d] < sa.arcs[d].D0.rows()) break;
                    idx[d] = 0;
                }
                if (done) break;
            }
        }
        // A stage is entered by drawing a clock from entry_[e] in proportion to
        // its weight (`initial`, and `fire` divides by the total). The
        // Environment refuses zero stages and kernel probabilities outside
        // (0,1], so an empty or weightless entry law can only come from a stage
        // clock whose entry vector map_pie has no positive entry: refuse it by
        // name instead of indexing an empty law or dividing by zero.
        for (std::size_t e = 0; e < E; ++e) {
            double total = 0.0;
            for (const auto& w : entry_[e]) total += w.second;
            if (entry_[e].empty() || !(total > 0.0) || !std::isfinite(total))
                throw InputError(ErrorKind("Model"),
                                 "Environment stage " + std::to_string(e) +
                                     ": its stage clocks have no phase with a positive entry probability, so the "
                                     "stage cannot be entered.");
        }
        labels_.clear();
        std::set<NodeEvent> seen;
        for (const auto& n : ns)
            for (const NodeEvent& k : n->labels())
                if (seen.insert(k).second) labels_.push_back(k);
        resets_.clear();
        tangible_.clear();
        for (std::size_t e = 0; e < E; ++e)
            for (const StageArc& a : stages_[e].arcs) {
                const NodeEvent k = stage_key(e, a.dest);
                if (seen.insert(k).second) labels_.push_back(k);
                resets_[std::make_pair(e, a.dest)] = reset_kind(e, a.dest);
            }
        state_list_.clear();
        state_index_.clear();
        std::size_t start = entry_[0].front().first;
        double best = entry_[0].front().second;
        for (const auto& w : entry_[0])
            if (w.second > best) {
                best = w.second;
                start = w.first;
            }
        built_ = true;
        initial_ = state(start, ns[0]->initial());
    }
};

namespace embed_detail {

/** `(i, j, rate, labels, immediate)` and `(i, rate, labels, immediate)` of a labelled phase-type automaton. */
struct LphMove {
    std::size_t i, j;
    double rate;
    std::vector<std::string> labels;
    bool immediate;
};
struct LphExit {
    std::size_t i;
    double rate;
    std::vector<std::string> labels;
    bool immediate;
};

/**
 * A labelled absorbing phase-type automaton, for the Workflow embedding
 * (`_LPH`): internal moves, absorptions, the initial law and the zero-time
 * states. An immediate move carries a weight.
 */
struct Lph {
    std::size_t n = 0;
    std::vector<double> alpha;
    std::vector<LphMove> internal;
    std::vector<LphExit> exits;
    std::vector<bool> immediate;

    static Lph leaf(const std::string& label, const std::vector<double>& alpha, const Matrix<double>& T, bool zero_time) {
        Lph l;
        if (zero_time) {
            l.n = 1;
            l.alpha = {1.0};
            l.exits.push_back(LphExit{0, 1.0, {label}, true});
            l.immediate = {true};
            return l;
        }
        const std::size_t n = T.rows();
        l.n = n;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                if (i != j && T(i, j) > 0) l.internal.push_back(LphMove{i, j, T(i, j), {}, false});
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < n; ++j) s += T(i, j);
            if (-s > 0) l.exits.push_back(LphExit{i, -s, {label}, false});
        }
        double asum = 0.0;
        for (double a : alpha) asum += a;
        for (double a : alpha) l.alpha.push_back(a / asum);
        l.immediate.assign(n, false);
        return l;
    }

    static Lph skip() {
        Lph l;
        l.n = 1;
        l.alpha = {1.0};
        l.exits.push_back(LphExit{0, 1.0, {}, true});
        l.immediate = {true};
        return l;
    }

    Lph serial(const Lph& other) const {
        Lph out;
        out.n = n + other.n;
        out.internal = internal;
        for (const LphExit& x : exits)
            for (std::size_t j = 0; j < other.n; ++j)
                if (other.alpha[j] > 0)
                    out.internal.push_back(LphMove{x.i, n + j, x.rate * other.alpha[j], x.labels, x.immediate});
        for (const LphMove& m : other.internal)
            out.internal.push_back(LphMove{m.i + n, m.j + n, m.rate, m.labels, m.immediate});
        for (const LphExit& x : other.exits) out.exits.push_back(LphExit{x.i + n, x.rate, x.labels, x.immediate});
        out.alpha = alpha;
        out.alpha.resize(n + other.n, 0.0);
        out.immediate = immediate;
        out.immediate.insert(out.immediate.end(), other.immediate.begin(), other.immediate.end());
        return out;
    }

    Lph parallel(const Lph& other) const {
        const std::size_t n1 = n, n2 = other.n;
        auto both = [&](std::size_t i, std::size_t j) { return i * n2 + j; };
        auto only1 = [&](std::size_t i) { return n1 * n2 + i; };
        auto only2 = [&](std::size_t j) { return n1 * n2 + n1 + j; };
        Lph out;
        for (const LphMove& m : internal) {
            for (std::size_t j = 0; j < n2; ++j)
                out.internal.push_back(LphMove{both(m.i, j), both(m.j, j), m.rate, m.labels, m.immediate});
            out.internal.push_back(LphMove{only1(m.i), only1(m.j), m.rate, m.labels, m.immediate});
        }
        for (const LphMove& m : other.internal) {
            for (std::size_t i = 0; i < n1; ++i)
                out.internal.push_back(LphMove{both(i, m.i), both(i, m.j), m.rate, m.labels, m.immediate});
            out.internal.push_back(LphMove{only2(m.i), only2(m.j), m.rate, m.labels, m.immediate});
        }
        for (const LphExit& x : exits) {
            for (std::size_t j = 0; j < n2; ++j)
                out.internal.push_back(LphMove{both(x.i, j), only2(j), x.rate, x.labels, x.immediate});
            out.exits.push_back(LphExit{only1(x.i), x.rate, x.labels, x.immediate});
        }
        for (const LphExit& x : other.exits) {
            for (std::size_t i = 0; i < n1; ++i)
                out.internal.push_back(LphMove{both(i, x.i), only1(i), x.rate, x.labels, x.immediate});
            out.exits.push_back(LphExit{only2(x.i), x.rate, x.labels, x.immediate});
        }
        out.n = n1 * n2 + n1 + n2;
        out.alpha.assign(out.n, 0.0);
        for (std::size_t i = 0; i < n1; ++i)
            for (std::size_t j = 0; j < n2; ++j) out.alpha[both(i, j)] = alpha[i] * other.alpha[j];
        for (std::size_t i = 0; i < n1; ++i)
            for (std::size_t j = 0; j < n2; ++j) out.immediate.push_back(immediate[i] || other.immediate[j]);
        out.immediate.insert(out.immediate.end(), immediate.begin(), immediate.end());
        out.immediate.insert(out.immediate.end(), other.immediate.begin(), other.immediate.end());
        return out;
    }

    static Lph mixture(const std::vector<Lph>& kids, const std::vector<double>& probs) {
        Lph out;
        std::size_t k = 0;
        for (std::size_t c = 0; c < kids.size(); ++c) {
            const Lph& kid = kids[c];
            for (const LphMove& m : kid.internal)
                out.internal.push_back(LphMove{m.i + k, m.j + k, m.rate, m.labels, m.immediate});
            for (const LphExit& x : kid.exits) out.exits.push_back(LphExit{x.i + k, x.rate, x.labels, x.immediate});
            out.immediate.insert(out.immediate.end(), kid.immediate.begin(), kid.immediate.end());
            for (double a : kid.alpha) out.alpha.push_back(probs[c] * a);
            k += kid.n;
        }
        out.n = k;
        return out;
    }

    /** Geometric repetition of mean `count`, as Workflow's geometric loop composition. */
    Lph loop(double count) const {
        if (count <= 0) return skip();
        if (count < 1) return mixture({*this, skip()}, {count, 1.0 - count});
        const double p = 1.0 - 1.0 / count;
        Lph out;
        out.n = n;
        out.internal = internal;
        for (const LphExit& x : exits) {
            for (std::size_t j = 0; j < n; ++j)
                if (alpha[j] > 0)
                    out.internal.push_back(LphMove{x.i, j, x.rate * p * alpha[j], x.labels, x.immediate});
            out.exits.push_back(LphExit{x.i, x.rate * (1.0 - p), x.labels, x.immediate});
        }
        out.alpha = alpha;
        out.immediate = immediate;
        return out;
    }
};

/** The initial vector of a Markovian law with a (D0, D1) pair (`getInitProb`). */
inline std::vector<double> init_prob(const lang::Distrib<double>& d) {
    const std::size_t n = d.D0.rows();
    if ((d.type == lang::ProcessType::PH || d.type == lang::ProcessType::APH) && d.params.size() >= n)
        return std::vector<double>(d.params.begin(), d.params.begin() + static_cast<long>(n));
    for (std::size_t i = 0; i < n; ++i) {
        double out = 0.0;
        for (std::size_t j = 0; j < n; ++j) out += d.D1(i, j);
        if (!(out > 0)) continue;
        std::vector<double> alpha(n);
        for (std::size_t j = 0; j < n; ++j) alpha[j] = d.D1(i, j) / out;
        return alpha;
    }
    std::vector<double> alpha(n, 0.0);
    if (n > 0) alpha[0] = 1.0;
    return alpha;
}

/** Renewal agent of a labelled phase-type automaton: absorption restarts it (`_lph_agent`). */
inline Agent lph_agent(const std::string& name, const Lph& lph) {
    std::vector<std::string> states;
    for (std::size_t i = 0; i < lph.n; ++i) states.push_back("p" + std::to_string(i));
    std::size_t start = 0;
    for (std::size_t i = 0; i < lph.n; ++i)
        if (lph.alpha[i] > lph.alpha[start]) start = i;
    Agent agent(name, states, states[start]);
    double asum = 0.0;
    for (double a : lph.alpha) asum += a;
    std::vector<double> p0;
    for (double a : lph.alpha) p0.push_back(a / asum);
    detail::Records::set_initial_distribution(agent, p0);
    const std::string done = name + ".complete";
    std::vector<Transition> trans;
    for (std::size_t k = 0; k < lph.internal.size(); ++k) {
        const LphMove& m = lph.internal[k];
        if (!(m.rate > 0)) continue;
        Transition t;
        t.source = states[m.i];
        t.action = "m" + std::to_string(k);
        t.role = m.immediate ? Role::Immediate : Role::Active;
        t.value = m.rate;
        t.target = states[m.j];
        if (!m.labels.empty()) {
            t.label = m.labels;
            t.tuple_label = true;
        }
        trans.push_back(t);
    }
    for (const LphExit& x : lph.exits)
        for (std::size_t j = 0; j < lph.n; ++j) {
            if (!(lph.alpha[j] > 0)) continue;
            const double rate = x.rate * lph.alpha[j];
            if (!(rate > 0)) continue;
            Transition t;
            t.source = states[x.i];
            t.action = "complete";
            t.role = x.immediate ? Role::Immediate : Role::Active;
            t.value = rate;
            t.target = states[j];
            t.label.push_back(done);
            t.label.insert(t.label.end(), x.labels.begin(), x.labels.end());
            t.tuple_label = true;
            trans.push_back(t);
        }
    detail::Records::set_transitions(agent, trans);
    return agent;
}

inline std::vector<std::string> state_tags(const Matrix<double>& space, std::size_t n) {
    std::vector<std::string> tags;
    if (space.rows() != n || space.cols() == 0) {
        for (std::size_t i = 0; i < n; ++i) tags.push_back(std::to_string(i));
        return tags;
    }
    for (std::size_t i = 0; i < n; ++i) {
        std::string s = "(";
        for (std::size_t j = 0; j < space.cols(); ++j) s += (j ? "," : "") + fmt_g(space(i, j));
        tags.push_back(s + ")");
    }
    return tags;
}

}  // namespace embed_detail

/**
 * One agent for a MarkovProcess: a timed action per generator entry
 * (`_markov_process_agent`). Action `T_i_j` carries the label
 * `<agent>.T[i->j]` (state names come from the state-space rows when given).
 * The chain starts uniformly over its states, as MarkovProcess does.
 */
inline Agent markov_process_agent(const lang::processes::MarkovChainModel<double>& mp, const std::string& prefix) {
    const Matrix<double>& q = mp.mat;
    bool finite = q.rows() == q.cols() && q.rows() > 0;
    for (std::size_t k = 0; finite && k < q.size(); ++k)
        if (!std::isfinite(q[k])) finite = false;
    if (!finite) throw InputError(ErrorKind("Model"), "MarkovProcess generator must be a finite square matrix.");
    const std::string name = prefix.empty() ? std::string("MarkovProcess") : prefix;
    const std::size_t n = q.rows();
    std::vector<std::string> states;
    for (std::size_t i = 0; i < n; ++i) states.push_back("s" + std::to_string(i));
    Agent agent(name, states, states[0]);
    detail::Records::set_initial_distribution(agent, std::vector<double>(n, 1.0 / static_cast<double>(n)));
    const std::vector<std::string> tags = embed_detail::state_tags(mp.state_space, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            if (i != j && q(i, j) > 0)
                agent.active(states[i], "T_" + std::to_string(i) + "_" + std::to_string(j), q(i, j), states[j],
                             name + ".T[" + tags[i] + "->" + tags[j] + "]");
    return agent;
}

/**
 * One discrete-time agent for a MarkovChain (`_markov_chain_agent`).
 * Transition probabilities become per-step weights, self-steps included as
 * observable self-events. A DTMC with matrix P has the stationary law of the
 * CTMC with generator P - I, so the CTMC solver returns its stationary
 * distribution exactly and action throughputs read as per-step frequencies;
 * every method with a time semantics refuses it.
 */
inline Agent markov_chain_agent(const lang::processes::MarkovChainModel<double>& mc, const std::string& prefix) {
    const Matrix<double>& p = mc.mat;
    bool ok = p.rows() == p.cols() && p.rows() > 0;
    for (std::size_t k = 0; ok && k < p.size(); ++k)
        if (!(p[k] >= 0)) ok = false;
    for (std::size_t i = 0; ok && i < p.rows(); ++i) {
        double s = 0.0;
        for (std::size_t j = 0; j < p.cols(); ++j) s += p(i, j);
        if (!(std::fabs(s - 1.0) <= 1e-8 + 1e-5)) ok = false;
    }
    if (!ok) throw InputError(ErrorKind("Model"), "MarkovChain transition matrix must be square and stochastic.");
    const std::string name = prefix.empty() ? std::string("MarkovChain") : prefix;
    const std::size_t n = p.rows();
    std::vector<std::string> states;
    for (std::size_t i = 0; i < n; ++i) states.push_back("s" + std::to_string(i));
    Agent agent(name, states, states[0]);
    detail::Records::set_initial_distribution(agent, std::vector<double>(n, 1.0 / static_cast<double>(n)));
    detail::Records::set_discrete(agent, true);
    const std::vector<std::string> tags = embed_detail::state_tags(mc.state_space, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            if (p(i, j) > 0)
                agent.active(states[i], "T_" + std::to_string(i) + "_" + std::to_string(j), p(i, j), states[j],
                             name + ".T[" + tags[i] + "->" + tags[j] + "]");
    return agent;
}

/**
 * One renewal agent for a Workflow, labelled by activity (`_workflow_agent`).
 *
 * The series-parallel tree of the workflow is composed as a labelled
 * automaton with the same operators `to_ph()` uses (serial, AND-parallel,
 * OR-mixture, geometric loop), so its absorption law is the workflow's
 * phase-type law. The completion of activity A is the event `<agent>.A`; the
 * completion of the whole workflow also counts as `<agent>.complete` and
 * restarts it from its initial law. Zero-time activities and skipped loop
 * branches are immediate actions. A workflow that is not series-parallel
 * carries LINE's block-reduction law with the completion as its only event.
 */
inline Agent workflow_agent(workflow::Workflow<double>& wf, const std::string& prefix) {
    check_workflow(wf);
    const std::string wname = wf.name().empty() ? std::string("Workflow") : wf.name();
    const std::string name = prefix.empty() ? embed_detail::identifier_from(wname, "Workflow") : prefix;
    const workflow::SPTree<double>* tree = wf.sp_tree();
    if (!tree) {
        const lang::Distrib<double> ph = wf.to_ph();
        embed_detail::Lph lph = embed_detail::Lph::leaf(name + ".complete", embed_detail::init_prob(ph), ph.D0, false);
        for (embed_detail::LphExit& x : lph.exits) x.labels.clear();
        return embed_detail::lph_agent(name, lph);
    }
    std::function<embed_detail::Lph(std::size_t)> build = [&](std::size_t k) -> embed_detail::Lph {
        const workflow::SPNode<double>& node = tree->nodes[k];
        switch (node.type) {
            case workflow::SPNodeType::LEAF: {
                const workflow::WorkflowActivity<double>& act = wf.activity_at(node.act);
                const bool zero = act.host_demand().type == lang::ProcessType::IMMEDIATE ||
                                  act.host_demand_mean() <= lang::GlobalConstants::FineTol;
                const workflow::PhLaw<double> law = act.ph_representation();
                return embed_detail::Lph::leaf(name + "." + act.name(), law.alpha, law.S, zero);
            }
            case workflow::SPNodeType::SERIAL: {
                embed_detail::Lph out = build(node.kids[0]);
                for (std::size_t c = 1; c < node.kids.size(); ++c) out = out.serial(build(node.kids[c]));
                return out;
            }
            case workflow::SPNodeType::PAR: {
                embed_detail::Lph out = build(node.kids[0]);
                for (std::size_t c = 1; c < node.kids.size(); ++c) out = out.parallel(build(node.kids[c]));
                return out;
            }
            case workflow::SPNodeType::OR: {
                std::vector<embed_detail::Lph> kids;
                for (std::size_t c : node.kids) kids.push_back(build(c));
                return embed_detail::Lph::mixture(kids, node.probs);
            }
            case workflow::SPNodeType::LOOP:
                return build(node.kids[0]).loop(node.count);
        }
        throw UnsupportedError(ErrorKind("Model"), "unknown workflow node type");
    };
    return embed_detail::lph_agent(name, build(tree->root));
}

// --------------------------------------------------------------- Composition::add

inline Composition& Composition::add(std::shared_ptr<qn::Network<double>> network, const AddOptions& o) {
    if (!network) throw value_error("expected a LINE Network");
    return add_part(std::make_shared<EmbeddedNetwork>(network, o.prefix, o.cutoff));
}

inline Composition& Composition::add(qn::Network<double>& network, const AddOptions& o) {
    // held by reference: refresh() re-reads the caller's network
    return add(std::shared_ptr<qn::Network<double>>(&network, [](qn::Network<double>*) {}), o);
}

inline Composition& Composition::add(const env::Environment<double>& environment, const AddOptions& o) {
    check_environment(environment);
    return add_part(std::make_shared<EmbeddedEnvironment>(environment, o.prefix, o.cutoff));
}

inline Composition& Composition::add(const lqn::LqnModel<double>& layered, const AddOptions& o) {
    check_layered(lqn::lqn_finalize(layered), layered.name);
    const std::string name = o.prefix.empty() ? embed_detail::identifier_from(layered.name, "LQN") : o.prefix;
    auto network = std::make_shared<qn::Network<double>>(io::lqn2qn(layered, "auto", layered.name));
    return add_part(std::make_shared<EmbeddedNetwork>(network, name, o.cutoff));
}

inline Composition& Composition::add(const lang::processes::MarkovChainModel<double>& chain, const AddOptions& o) {
    if (o.cutoff) throw value_error("cutoff applies to models with open classes");
    const Agent part = chain.discrete ? markov_chain_agent(chain, o.prefix) : markov_process_agent(chain, o.prefix);
    for (const Agent& a : agents_)
        if (a.name() == part.name())
            throw value_error("a part named " + part.name() + " is already in the composition; give a prefix");
    for (const auto& p : embedded_)
        if (p->name() == part.name())
            throw value_error("a part named " + part.name() + " is already in the composition; give a prefix");
    agents_.push_back(part);
    return *this;
}

inline Composition& Composition::add(workflow::Workflow<double>& wf, const AddOptions& o) {
    if (o.cutoff) throw value_error("cutoff applies to models with open classes");
    const Agent part = workflow_agent(wf, o.prefix);
    for (const Agent& a : agents_)
        if (a.name() == part.name())
            throw value_error("a part named " + part.name() + " is already in the composition; give a prefix");
    for (const auto& p : embedded_)
        if (p->name() == part.name())
            throw value_error("a part named " + part.name() + " is already in the composition; give a prefix");
    agents_.push_back(part);
    return *this;
}

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_EMBED_H

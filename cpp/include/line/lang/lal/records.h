/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
// builder.h is included before the guard: it includes this header at its
// foot, once Agent and Composition are complete.
#include "line/lang/lal/builder.h"

#ifndef LINE_LANG_LAL_RECORDS_H
#define LINE_LANG_LAL_RECORDS_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): private record constructors of LAL agents (not
 * part of the public API). Port of python/line_solver/lal/_records.py.
 *
 * LAL agents are declared action by action, or obtained by embedding LINE
 * model objects. These constructors build the same finite agents for LAL's own
 * internal use: SolverMAM's lowering of embedded Queue and Source nodes into
 * the level and source agents its recognizers read (mam_lowering.h), the
 * synthetic marked stream that its traffic fitting substitutes for a source
 * (mam_reduced.h), and the embedding of MarkovProcess, MarkovChain and
 * Workflow objects (embed.h). They were public `Agent` factories until
 * 2026-11-15.
 */

#include <cmath>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "line/api/mam/map_max.h"
#include "line/api/mam/map_moment.h"
#include "line/api/mam/mmap_lambda.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"

namespace line {
namespace lal {
namespace detail {

/** Keyword arguments of `Records::queue`. `capacity = nullopt` declares an unbounded queue. */
struct QueueOptions {
    std::optional<long> capacity;
    std::optional<double> service_rate;
    std::vector<std::string> arrivals;
    std::optional<NamedWeights> departures;
    long servers = 1;
    long initial = 0;
    std::optional<std::string> service_input;
    std::optional<std::vector<std::string>> service_inputs;
    std::optional<std::string> service_phase;
};

inline bool all_close(const Matrix<double>& a, const Matrix<double>& b, double rtol, double atol) {
    if (a.rows() != b.rows() || a.cols() != b.cols()) return false;
    for (std::size_t k = 0; k < a.size(); ++k)
        if (!(std::abs(a[k] - b[k]) <= atol + rtol * std::abs(b[k]))) return false;
    return true;
}

/** The private constructors (`_Records`); a friend of `Agent`. */
class Records {
  public:
    /**
     * A single-class queue; `capacity = nullopt` is unbounded (`_Records.queue`).
     * `arrivals` names separate passive inputs; `departures` maps active output
     * names to fixed routing probabilities summing to one. A full queue
     * disables its inputs. For an external service clock, leave
     * `service_rate` unset and give `service_input(s)` and, if needed,
     * `service_phase`; this mode has one server.
     */
    static Agent queue(const std::string& name, const QueueOptions& o) {
        const bool unbounded = !o.capacity.has_value();
        long capacity = 0, servers = o.servers, initial = o.initial;
        std::optional<long> unbounded_initial;
        if (unbounded) {
            if (servers < 1) throw value_error("servers must be an integer >= 1");
            if (servers > 1000) throw value_error("an unbounded queue supports at most 1000 servers");
            capacity = servers + 1;
            if (initial < 0) throw value_error("initial must be an integer >= 0");
            unbounded_initial = initial;
            initial = std::min(initial, capacity);
        } else {
            capacity = *o.capacity;
        }
        if (capacity < 1) throw value_error("capacity must be an integer >= 1");
        if (servers < 1) throw value_error("servers must be an integer >= 1");
        if (initial < 0) throw value_error("initial must be an integer >= 0");
        if (initial > capacity) throw value_error("initial cannot exceed capacity");
        if (o.service_inputs && o.service_input) throw value_error("specify service_input or service_inputs, not both");
        std::vector<std::string> service_inputs;
        if (o.service_inputs) {
            service_inputs = *o.service_inputs;
            if (service_inputs.empty()) throw value_error("service_inputs must be nonempty");
        } else if (o.service_input) {
            service_inputs.push_back(*o.service_input);
        }
        double service_rate = 0.0;
        if (service_inputs.empty()) {
            if (o.service_phase) throw value_error("service_phase requires service_input");
            if (!o.service_rate || !std::isfinite(*o.service_rate) || *o.service_rate <= 0)
                throw value_error("service_rate must be finite and positive");
            service_rate = *o.service_rate;
        } else if (o.service_rate || o.departures || servers != 1) {
            throw value_error("passive service requires service_rate=None, no departures and one server");
        }
        const std::vector<std::string>& arrivals = o.arrivals;
        {
            std::set<std::string> u(arrivals.begin(), arrivals.end());
            if (u.size() != arrivals.size()) throw value_error("arrivals must contain distinct action names");
        }
        for (const std::string& l : arrivals) identifier(l, "arrival action");
        NamedWeights departures;
        if (o.departures) departures = *o.departures;
        else if (service_inputs.empty()) departures.push_back({"departure", 1.0});
        if (service_inputs.empty() && departures.empty())
            throw value_error("departures must map action names to routing probabilities");
        NamedWeights routes;
        for (const auto& kv : departures) {
            identifier(kv.first, "departure action");
            if (!std::isfinite(kv.second) || kv.second <= 0)
                throw value_error("routing probabilities must be finite and positive");
            for (const auto& r : routes)
                if (r.first == kv.first) throw value_error("Duplicate departure " + kv.first);
            routes.push_back(kv);
        }
        std::vector<std::string> passive_service = service_inputs;
        if (o.service_phase) passive_service.push_back(*o.service_phase);
        for (const std::string& l : passive_service) identifier(l, "service action");
        {
            std::set<std::string> ps(passive_service.begin(), passive_service.end());
            bool clash = ps.size() != passive_service.size();
            for (const std::string& a : arrivals) {
                if (ps.count(a)) clash = true;
                for (const auto& r : routes)
                    if (r.first == a) clash = true;
            }
            if (clash) throw value_error("arrival and departure action names must be distinct");
        }
        if (service_inputs.empty()) {
            double s = 0.0;
            for (const auto& r : routes) s += r.second;
            if (!(std::fabs(s - 1.0) <= 1e-12)) throw value_error("routing probabilities must sum to one");
        }
        std::vector<std::string> states;
        for (long n = 0; n <= capacity; ++n) states.push_back("n_" + std::to_string(n));
        Agent agent(name, states, states[static_cast<std::size_t>(initial)]);
        for (long n = 0; n < capacity; ++n)
            for (const std::string& l : arrivals) agent.passive(states[n], l, states[n + 1]);
        for (long n = 1; n <= capacity; ++n) {
            if (!service_inputs.empty()) {
                for (const std::string& a : service_inputs) agent.passive(states[n], a, states[n - 1]);
                if (o.service_phase) agent.passive(states[n], *o.service_phase, states[n]);
            }
            for (const auto& r : routes)
                agent.active(states[n], r.first, static_cast<double>(std::min(n, servers)) * service_rate * r.second,
                             states[n - 1]);
        }
        QueueInfo qi;
        if (!unbounded) qi.capacity = capacity;
        qi.servers = servers;
        qi.arrivals = arrivals;
        for (const auto& r : routes) qi.departures.push_back(r.first);
        qi.service_input = o.service_input;
        qi.service_inputs = service_inputs;
        qi.service_phase = o.service_phase;
        if (service_inputs.empty()) qi.service_rate = service_rate;
        qi.routes = routes;
        agent.d_->queue_info = qi;
        agent.d_->queue_template = agent.d_->transitions;
        if (unbounded) {
            agent.d_->unbounded_queue = true;
            agent.d_->unbounded_initial = unbounded_initial;
            agent.d_->unbounded_template = agent.d_->transitions;
        }
        return agent;
    }

    /**
     * Append transitions to a queue agent and keep it recognized as the queue
     * it was built as (the full-queue loss self-events of the MAM lowering).
     */
    static void extend_queue(Agent& agent, const std::vector<Transition>& extra) {
        agent.d_->transitions.insert(agent.d_->transitions.end(), extra.begin(), extra.end());
        if (agent.d_->queue_template) agent.d_->queue_template = agent.d_->transitions;
        if (agent.d_->unbounded_template) agent.d_->unbounded_template = agent.d_->transitions;
    }

    /** Append one prepared transition (any role, labels or priority) without the public checks. */
    static void add_transition(Agent& agent, const Transition& t) { agent.d_->transitions.push_back(t); }

    /** Replace the transition list. */
    static void set_transitions(Agent& agent, const std::vector<Transition>& ts) { agent.d_->transitions = ts; }

    /** Set the initial law over the states without the public checks (the embedding's uniform start). */
    static void set_initial_distribution(Agent& agent, const std::vector<double>& p) {
        agent.d_->initial_distribution = p;
    }

    /** Mark an agent discrete-time (an embedded MarkovChain). */
    static void set_discrete(Agent& agent, bool discrete) { agent.d_->discrete = discrete; }

    /** A finite agent from an MMAP and its named mark matrices (`_Records.mmap`). */
    static Agent mmap(const std::string& name, const Matrix<double>& D0, const NamedMatrices& marks,
                      std::size_t initial = 0) {
        return mmap_impl(name, D0, marks, initial, nullptr);
    }
    /** MMAP agent with an initial probability vector. */
    static Agent mmap(const std::string& name, const Matrix<double>& D0, const NamedMatrices& marks,
                      const std::vector<double>& initial) {
        return mmap_impl(name, D0, marks, 0, &initial);
    }

    /** Two independent Poisson inputs paired through bounded unmatched buffers (`buffered_join`). */
    static Agent buffered_join(const std::string& name, double left_rate, double right_rate, long capacity,
                               const std::string& output = "complete") {
        if (!std::isfinite(left_rate) || !std::isfinite(right_rate) || left_rate <= 0 || right_rate <= 0)
            throw value_error("input rates must be finite and positive");
        mam::Map<double> l{Matrix<double>{{-left_rate}}, Matrix<double>{{left_rate}}};
        mam::Map<double> r{Matrix<double>{{-right_rate}}, Matrix<double>{{right_rate}}};
        return buffered_map_join(name, l, r, capacity, output);
    }

    /** Pair two MAP streams, freezing a whole input at its full buffer (`buffered_map_join`). */
    static Agent buffered_map_join(const std::string& name, const mam::Map<double>& left,
                                   const mam::Map<double>& right, long capacity,
                                   const std::string& output = "complete") {
        if (capacity < 1) throw value_error("capacity must be a positive integer");
        const double order = static_cast<double>(left.D0.rows()) * right.D0.rows() * (2.0 * capacity + 1);
        if (order > 512) throw value_error("buffered MAP join exceeds 512 phases");
        mmap("_LeftValidation", left.D0, {{"arrival", left.D1}});
        mmap("_RightValidation", right.D0, {{"arrival", right.D1}});
        mam::Mmap<double> a{left.D0, left.D1, {left.D1}};
        mam::Mmap<double> b{right.D0, right.D1, {right.D1}};
        const mam::Mmap<double> m = mam::mmap_max(a, b, static_cast<unsigned>(capacity));
        return mmap(name, m.D0, {{output, m.D1}});
    }

    /** Pair two MMAP streams, marking each completion by its later arrival (`buffered_mmap_join`). */
    static Agent buffered_mmap_join(const std::string& name, const mam::Mmap<double>& left,
                                    const mam::Mmap<double>& right, long capacity,
                                    const std::vector<std::string>& labels) {
        if (capacity < 1) throw value_error("capacity must be a positive integer");
        if (left.Dc.empty() || left.Dc.size() != right.Dc.size())
            throw value_error("inputs must be M3A lists with matching mark counts");
        {
            std::set<std::string> u(labels.begin(), labels.end());
            if (labels.size() != left.Dc.size() || u.size() != labels.size())
                throw value_error("labels must contain one distinct name per mark");
        }
        const double order = static_cast<double>(left.D0.rows()) * right.D0.rows() * (2.0 * capacity + 1);
        if (order > 512) throw value_error("buffered MMAP join exceeds 512 phases");
        for (const mam::Mmap<double>* v : {&left, &right}) {
            NamedMatrices marks;
            for (std::size_t k = 0; k < labels.size(); ++k) marks.push_back({labels[k], v->Dc[k]});
            mmap("_JoinValidation", v->D0, marks);
            Matrix<double> s(v->D0.rows(), v->D0.cols(), 0.0);
            for (const Matrix<double>& m : v->Dc)
                for (std::size_t k = 0; k < s.size(); ++k) s[k] += m[k];
            bool close = v->D1.rows() == s.rows() && v->D1.cols() == s.cols();
            for (std::size_t k = 0; close && k < s.size(); ++k)
                if (!(std::fabs(v->D1[k] - s[k]) <= 1e-12 + 1e-12 * std::fabs(s[k]))) close = false;
            if (!close) throw value_error("the aggregate mark matrix must equal the sum of the mark matrices");
        }
        const mam::Mmap<double> m = mam::mmap_max(left, right, static_cast<unsigned>(capacity));
        NamedMatrices marks;
        for (std::size_t k = 0; k < labels.size(); ++k) marks.push_back({labels[k], m.Dc[k]});
        return mmap(name, m.D0, marks);
    }

    /** A PH service clock (`ph_service`) with one completion action. */
    static Agent ph_service(const std::string& name, const std::vector<double>& alpha, const Matrix<double>& T,
                            const std::string& completion = "complete") {
        return ph_service(name, alpha, T, NamedWeights{{completion, 1.0}});
    }
    /** PH service clock with a routing-probability map of completion actions. */
    static Agent ph_service(const std::string& name, const std::vector<double>& alpha, const Matrix<double>& T,
                            const NamedWeights& completion) {
        const std::size_t n = alpha.size();
        bool ok = n > 0 && T.rows() == n && T.cols() == n && all_finite(T);
        double asum = 0.0;
        for (double a : alpha) {
            if (!std::isfinite(a) || a < 0) ok = false;
            asum += a;
        }
        if (!ok || !(std::fabs(asum - 1.0) <= 1e-12))
            throw value_error("alpha and T must define a finite PH distribution");
        std::vector<double> exit_rates(n, 0.0);
        bool bad = false;
        // Relative to the largest rate, so a slow but valid PH is accepted.
        const double tscale = std::max(tiny_scale(), max_abs(T));
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                s += T(i, j);
                if (i != j && T(i, j) < 0) bad = true;
            }
            if (T(i, i) >= 0) bad = true;
            exit_rates[i] = -s;
            if (exit_rates[i] < -1e-12 * tscale) bad = true;
        }
        if (bad || !metzler_abscissa_below(scaled_copy(T, 1.0 / tscale), -1e-12))
            throw value_error("T must be a transient PH subgenerator");
        for (double& e : exit_rates) e = std::max(e, 0.0);
        if (completion.empty())
            throw value_error("completion must be an action name or routing-probability mapping");
        double psum = 0.0;
        for (const auto& kv : completion) {
            identifier(kv.first, "completion action");
            if (!std::isfinite(kv.second) || kv.second <= 0)
                throw value_error("completion routing probabilities must be finite and positive");
            psum += kv.second;
        }
        if (!(std::fabs(psum - 1.0) <= 1e-12))
            throw value_error("completion routing probabilities must sum to one");
        NamedMatrices marks;
        for (const auto& kv : completion) {
            Matrix<double> b(n, n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) b(i, j) = exit_rates[i] * alpha[j] * kv.second;
            marks.push_back({kv.first, b});
        }
        return mmap(name, T, marks, alpha);
    }

    /** From a stationary marked MAP in M3A form (`from_marked_map`); only the per-mark blocks are used. */
    static Agent from_marked_map(const std::string& name, const mam::Mmap<double>& process,
                                 const std::vector<std::string>& labels, std::size_t initial = 0) {
        return mmap(name, process.D0, marked_blocks(process, labels), initial);
    }
    static Agent from_marked_map(const std::string& name, const mam::Mmap<double>& process,
                                 const std::vector<std::string>& labels, const std::vector<double>& initial) {
        return mmap(name, process.D0, marked_blocks(process, labels), initial);
    }

    /** From a stationary MAP, including MMPP2 (`from_map`). */
    static Agent from_map(const std::string& name, const mam::Map<double>& process,
                          const std::string& action = "arrival", std::size_t initial = 0) {
        return mmap(name, process.D0, {{action, process.D1}}, initial);
    }
    static Agent from_map(const std::string& name, const mam::Map<double>& process, const std::string& action,
                          const std::vector<double>& initial) {
        return mmap(name, process.D0, {{action, process.D1}}, initial);
    }

    /** One finite agent from a CTMC generator and optional event filters (`from_generator`). */
    static Agent from_generator(const std::string& name, const Matrix<double>& generator,
                                const NamedMatrices& events = NamedMatrices(), std::size_t initial = 0) {
        return generator_impl(name, generator, events, initial, nullptr);
    }
    static Agent from_generator(const std::string& name, const Matrix<double>& generator,
                                const NamedMatrices& events, const std::vector<double>& initial) {
        return generator_impl(name, generator, events, 0, &initial);
    }

    /**
     * One stationary MAP/MMAP process of a LINE network struct
     * (`from_network_process`). `station` and `jobclass` are zero-based. A
     * marked source must be imported from its first-mark carrier with one
     * label per mark; with no labels a MAP is labelled `arrival`.
     */
    static Agent from_network_process(const std::string& name, const qn::NetworkStruct<double>& sn,
                                      std::size_t station, std::size_t jobclass,
                                      const std::optional<std::vector<std::string>>& labels = std::nullopt,
                                      std::size_t initial = 0) {
        if (station >= sn.nstations || jobclass >= sn.nclasses || station >= sn.service.size() ||
            jobclass >= sn.service[station].size())
            throw value_error("station or jobclass is absent from the network struct");
        const lang::Distrib<double>& d = sn.service[station][jobclass];
        const lang::ProcessType kind = d.type;
        const bool marked = kind == lang::ProcessType::MMAP || kind == lang::ProcessType::MPH;
        if (kind != lang::ProcessType::MAP && kind != lang::ProcessType::MMPP2 && !marked)
            throw value_error(std::string("unsupported network process type ") + lang::process_to_text(kind) +
                              "; expected stationary MAP or MMAP");
        if (!d.has_map() || d.D1.rows() == 0)
            throw value_error("network process has no stationary matrix representation");
        if (marked) {
            if (sn.markidx_of(station + 1, jobclass + 1) > 1)
                throw value_error("import a marked source from its first-mark carrier");
            const std::vector<Matrix<double>>& blocks = d.Dmark;
            bool ok = !blocks.empty();
            if (ok) {
                Matrix<double> total(d.D1.rows(), d.D1.cols(), 0.0);
                for (const Matrix<double>& b : blocks) {
                    if (b.rows() != total.rows() || b.cols() != total.cols()) {
                        ok = false;
                        break;
                    }
                    for (std::size_t k = 0; k < b.size(); ++k) total[k] += b[k];
                }
                ok = ok && all_close(d.D1, total, 1e-12, 1e-12);
            }
            if (!ok) throw value_error("invalid M3A aggregate or missing mark matrices");
            if (!labels) throw value_error("labels must contain one distinct name per mark");
            const std::set<std::string> unique(labels->begin(), labels->end());
            if (labels->size() != blocks.size() || unique.size() != labels->size())
                throw value_error("labels must contain one distinct name per mark");
            NamedMatrices marks;
            for (std::size_t k = 0; k < blocks.size(); ++k) marks.push_back({(*labels)[k], blocks[k]});
            return mmap(name, d.D0, marks, initial);
        }
        const std::vector<std::string> l = labels ? *labels : std::vector<std::string>{"arrival"};
        if (l.size() != 1) throw value_error("a MAP requires exactly one action label");
        return mmap(name, d.D0, NamedMatrices{{l[0], d.D1}}, initial);
    }

  private:
    static NamedMatrices marked_blocks(const mam::Mmap<double>& process, const std::vector<std::string>& labels) {
        std::set<std::string> u(labels.begin(), labels.end());
        if (labels.size() != process.Dc.size() || u.size() != labels.size())
            throw value_error("labels must contain one distinct name per mark");
        NamedMatrices marks;
        for (std::size_t k = 0; k < labels.size(); ++k) marks.push_back({labels[k], process.Dc[k]});
        return marks;
    }

    static Agent mmap_impl(const std::string& name, const Matrix<double>& d0, const NamedMatrices& marks,
                           std::size_t initial, const std::vector<double>* initial_vec) {
        if (d0.rows() == 0 || d0.rows() != d0.cols()) throw value_error("D0 must be a nonempty square matrix");
        if (!all_finite(d0)) throw value_error("D0 must be finite");
        const std::size_t n = d0.rows();
        std::size_t initial_index = initial;
        if (!initial_vec) {
            if (initial >= n) throw value_error("initial must be a valid zero-based phase index");
        } else {
            if (!is_probability(*initial_vec, n)) throw value_error("initial must be a valid probability vector");
            initial_index = first_positive(*initial_vec);
        }
        if (marks.empty()) throw value_error("marks must be a nonempty mapping of names to matrices");
        Matrix<double> off = d0;
        for (std::size_t i = 0; i < n; ++i) off(i, i) = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                if (off(i, j) < 0 || d0(i, i) > 0)
                    throw value_error("D0 requires nonnegative off-diagonals and nonpositive diagonals");
        std::set<std::string> seen;
        Matrix<double> total = d0;
        for (const auto& kv : marks) {
            identifier(kv.first, "mark name");
            if (kv.first == "_phase") throw value_error("mark name _phase is reserved for internal phase changes");
            if (!seen.insert(kv.first).second) throw value_error("Duplicate mark " + kv.first);
            const Matrix<double>& b = kv.second;
            bool ok = b.rows() == n && b.cols() == n && all_finite(b);
            for (std::size_t k = 0; ok && k < b.size(); ++k)
                if (b[k] < 0) ok = false;
            if (!ok) throw value_error("mark " + kv.first + " must be a finite nonnegative matrix of D0 order");
            for (std::size_t k = 0; k < b.size(); ++k) total[k] += b[k];
        }
        const double scale = std::max({tiny_scale(), max_abs(total), max_abs(d0)});
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < n; ++j) s += total(i, j);
            if (!(std::fabs(s) <= 1e-12 * scale)) throw value_error("D0 plus mark matrices must have zero row sums");
        }
        std::vector<std::string> states;
        for (std::size_t i = 0; i < n; ++i) states.push_back("phase_" + std::to_string(i));
        Agent agent(name, states, states[initial_index]);
        if (initial_vec) agent.d_->initial_distribution = *initial_vec;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                if (off(i, j) != 0) agent.active(states[i], "_phase", off(i, j), states[j]);
        for (const auto& kv : marks) {
            if (!any_nonzero(kv.second)) {
                // an all-zero mark keeps its label as a zero-rate placeholder
                Transition t;
                t.source = states[0];
                t.action = kv.first;
                t.role = Role::Active;
                t.value = 0.0;
                t.target = states[0];
                agent.d_->transitions.push_back(t);
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    if (kv.second(i, j) != 0) agent.active(states[i], kv.first, kv.second(i, j), states[j]);
        }
        return agent;
    }

    static Agent generator_impl(const std::string& name, const Matrix<double>& q, const NamedMatrices& events,
                                std::size_t initial, const std::vector<double>* initial_vec) {
        if (q.rows() == 0 || q.rows() != q.cols() || !all_finite(q))
            throw value_error("generator must be a finite nonempty square matrix");
        const std::size_t n = q.rows();
        const double tolerance = 1e-12 * std::max(tiny_scale(), max_abs(q));
        Matrix<double> off = q;
        for (std::size_t i = 0; i < n; ++i) off(i, i) = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                s += q(i, j);
                if (off(i, j) < -tolerance)
                    throw value_error("generator must have nonnegative off-diagonals and zero row sums");
            }
            if (q(i, i) > tolerance || std::fabs(s) > tolerance)
                throw value_error("generator must have nonnegative off-diagonals and zero row sums");
        }
        for (std::size_t k = 0; k < off.size(); ++k) off[k] = std::max(off[k], 0.0);
        NamedMatrices blocks;
        std::set<std::string> seen;
        Matrix<double> labelled(n, n, 0.0);
        for (const auto& kv : events) {
            identifier(kv.first, "action name");
            if (kv.first == "_internal") throw value_error("action name _internal is reserved");
            if (!seen.insert(kv.first).second) throw value_error("Duplicate event " + kv.first);
            const Matrix<double>& b = kv.second;
            bool ok = b.rows() == n && b.cols() == n && all_finite(b);
            for (std::size_t k = 0; ok && k < b.size(); ++k)
                if (b[k] < 0) ok = false;
            if (!ok) throw value_error("event " + kv.first + " must be a finite nonnegative matrix of generator order");
            blocks.push_back(kv);
            for (std::size_t k = 0; k < b.size(); ++k) labelled[k] += b[k];
        }
        for (std::size_t i = 0; i < n; ++i) labelled(i, i) = 0.0;
        Matrix<double> remainder(n, n, 0.0);
        for (std::size_t k = 0; k < off.size(); ++k) {
            remainder[k] = off[k] - labelled[k];
            if (remainder[k] < -tolerance) throw value_error("event filters exceed the generator; filters may overlap");
            remainder[k] = std::max(remainder[k], 0.0);
        }
        std::vector<std::string> states;
        for (std::size_t i = 0; i < n; ++i) states.push_back("state_" + std::to_string(i));
        std::size_t initial_index = initial;
        if (!initial_vec) {
            if (initial >= n) throw value_error("initial must be a valid zero-based state index");
        } else {
            if (!is_probability(*initial_vec, n)) throw value_error("initial must be a valid probability vector");
            initial_index = first_positive(*initial_vec);
        }
        Agent agent(name, states, states[initial_index]);
        if (initial_vec) agent.d_->initial_distribution = *initial_vec;
        if (any_nonzero(remainder)) blocks.push_back({"_internal", remainder});
        for (const auto& kv : blocks) {
            if (!any_nonzero(kv.second)) {
                Transition t;
                t.source = states[0];
                t.action = kv.first;
                t.role = Role::Active;
                t.value = 0.0;
                t.target = states[0];
                agent.d_->transitions.push_back(t);
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    if (kv.second(i, j) != 0) agent.active(states[i], kv.first, kv.second(i, j), states[j]);
        }
        return agent;
    }
};

}  // namespace detail
}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_RECORDS_H

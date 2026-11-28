/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_SOLVERS_H
#define LINE_LANG_LAL_SOLVERS_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): SolverCTMC and SolverSSA on a finite
 * composition (the `_lal_composition` arms of Python's SolverCTMC and
 * SolverSSA).
 *
 * Python dispatches on the model type inside the network solvers; the C++
 * network solvers take a NetworkStruct, so the LAL arms are separate classes
 * here, `line::lal::SolverCTMC` and `line::lal::SolverSSA`, with the same
 * method names, option names, refusals and cache rule. A result is recomputed
 * whenever the composition signature, its truncation flag or the options
 * change.
 */

#include <cctype>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lal/builder.h"
#include "line/lang/lal/ctmc.h"
#include "line/lang/lal/ssa.h"
#include "line/lang/lal/tables.h"
#include "line/solvers/method_registry.h"
#include "line/util/expm.h"

namespace line {
namespace lal {

/** Solve a composition by exact finite CTMC (`lal.ctmc.solve_composition(model)`). */
inline Result solve_composition(const Composition& model, std::size_t max_states = 0,
                                std::size_t max_dense_bytes = kDefaultMaxDenseBytes) {
    const Model snapshot = model.model();
    return solve_composition(snapshot, max_states, max_dense_bytes);
}

namespace detail {

inline std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

inline std::string strip_prefix(const std::string& s, const std::string& p) {
    return s.compare(0, p.size(), p) == 0 ? s.substr(p.size()) : s;
}

inline std::string network_metric_refusal(const std::string& caller) {
    return caller + " requires queueing-network station and class metrics; "
                    "a general LAL composition provides state and action tables instead.";
}

}  // namespace detail

/** Options of the LAL arm of SolverCTMC. */
struct CTMCOptions {
    std::string method = "default";
    std::size_t ctmc_max_states = 3000000;  ///< hard cap on enumerated global states
    std::optional<std::pair<double, double>> timespan;  ///< refused when set
    std::optional<std::vector<double>> init_sol;        ///< refused when set
    nlohmann::json config = nlohmann::json::object();   ///< refused when nonempty

    std::string key() const {
        return detail::lower(method) + "|" + std::to_string(ctmc_max_states) + "|" +
               (timespan ? detail::repr_double(timespan->first) + "," + detail::repr_double(timespan->second) : "None") + "|" +
               (init_sol ? std::to_string(init_sol->size()) : "None") + "|" + config.dump();
    }
};

/**
 * Exact finite CTMC enumeration or MDD aggregation of a composition.
 * Methods: `default`/`exact` (explicit CTMC; `default` falls back to `mdd` on a
 * state-space limit when MDD supports the model) and `mdd`.
 */
class SolverCTMC {
  public:
    /**
     * The solver REFERENCES `model`, as Python's re-reads `self.model` on every
     * query: a later edit (an added agent or sync, hide, setReward) changes the
     * signature and the next query re-solves. `model` must outlive the solver,
     * so a temporary is refused at compile time.
     */
    explicit SolverCTMC(const Composition& model, CTMCOptions options = CTMCOptions())
        : options(std::move(options)), model_(&model) {}
    SolverCTMC(const Composition&&, CTMCOptions = CTMCOptions()) = delete;

    CTMCOptions options;

    static bool supports(const Composition&) { return true; }

    std::pair<bool, std::optional<std::string>> supportsModelMethod(const std::string& method) const {
        const std::string m = detail::lower(method);
        if (m == "default" || m == "exact") return {true, std::nullopt};
        if (m == "mdd") {
            const Model snapshot = model_->model();
            const std::set<std::string> features = model_features(snapshot);
            if (!features.empty())
                return {false, std::string("LAL MDD supports timed hand-declared agents only; the composition uses ") +
                                   detail::join_sorted(features) + " actions."};
            if (!snapshot.min_syncs.empty())
                return {false, std::string("LAL MDD does not support minimum-rate synchronization.")};
            for (const AgentRecord& a : snapshot.agents)
                if (a.initial_distribution) {
                    std::size_t nz = 0;
                    for (double p : *a.initial_distribution)
                        if (p != 0) ++nz;
                    if (nz != 1) return {false, std::string("LAL MDD requires deterministic initial states.")};
                }
            return {true, std::nullopt};
        }
        return {false, std::string("LAL compositions support exact finite CTMC enumeration and restricted MDD aggregation.")};
    }

    SolverCTMC& runAnalyzer() {
        std::string method = detail::lower(options.method);
        auto ok = supportsModelMethod(method);
        if (!ok.first) throw UnsupportedError(ErrorKind("Method"), *ok.second);
        if (options.timespan || options.init_sol || !options.config.empty())
            throw UnsupportedError(ErrorKind("Option"),
                                   "LAL SolverCTMC does not support timespan, init_sol or config options; "
                                   "use the composition initial distribution and getTranProbSys(t).");
        const Model snapshot = model_->model();
        const bool truncated = model_->source_truncated;
        std::optional<std::string> fallback_reason;
        std::optional<Result> solved;
        if (method != "mdd") {
            try {
                solved = solve_(snapshot);
            } catch (const UnsupportedError& exc) {
                if (method != "default" || exc.id() != "LINE:unsupported:StateSpace") throw;
                if (!supportsModelMethod("mdd").first) throw;
                fallback_reason = exc.what();
                method = "mdd";
            }
        }
        result_ = State();
        if (method == "mdd") {
            MddSolution mdd = solve_mdd(snapshot, std::min<std::size_t>(options.ctmc_max_states, 100000));
            const bool exact = mdd.mcd.no_aggregation && !truncated;
            mdd.table.attrs.method = "mdd";
            mdd.table.attrs.exact = exact;
            mdd.table.attrs.truncated = truncated;
            mdd.table.attrs.fallback_reason = fallback_reason;
            mdd.table.attrs.extra["approximation"] =
                exact ? nlohmann::json(nullptr) : nlohmann::json("MDD level aggregation");
            result_.state_table = mdd.table;
            result_.method = "mdd";
            result_.exact = exact;
            result_.truncated = truncated;
            result_.mdd = std::move(mdd.mcd);
        } else {
            Result& r = *solved;
            for (TableAttrs* a : {&r.state_table.attrs, &r.action_table.attrs}) {
                a->method = "ctmc";
                a->exact = !truncated;
                a->truncated = truncated;
            }
            result_.state_table = r.state_table;
            result_.action_table = r.action_table;
            result_.rewards = r.rewards;
            result_.discrete = has_discrete(snapshot);
            result_.pi = r.probabilities;
            result_.space = r.states;
            result_.compiled = std::move(r.compiled);
            result_.method = "ctmc";
            result_.exact = !truncated;
            result_.truncated = truncated;
        }
        signature_ = key_();
        return *this;
    }

    void reset() { signature_.reset(); }

    StateTable getAvgTable() { return ensure_().state_table; }

    ActionTable getActTable() {
        const State& r = ensure_();
        if (r.method == "mdd")
            throw UnsupportedError(ErrorKind("Metric"), "LAL MDD does not yet calculate action throughputs.");
        return *r.action_table;
    }
    ActionTable getActT() { return getActTable(); }
    ActionTable getActionTable() { return getActTable(); }

    /**
     * Throughput of one LAL action (`getAvgAct`): named by label, by
     * `agent.action("x")`, by `composition.action(...)` or by
     * `ActionSpec::key(node, EventType[, class])`; an open class or a trailing
     * `[*]` sums the family.
     */
    double getAvgAct(const ActionSpec& action) { return act_value(*model_, getActTable(), action); }
    double getAvgAct(const std::string& node, lang::EventType event,
                     const std::optional<std::string>& jobclass = std::nullopt,
                     const std::optional<std::string>& mode = std::nullopt) {
        return getAvgAct(ActionSpec::key(node, event, jobclass, mode));
    }
    double getAvgAct(std::size_t node, lang::EventType event, std::size_t jobclass = 0) {
        return getAvgAct(ActionSpec::key(node, event, jobclass));
    }
    /** Throughputs of several actions, each named as in `getAvgAct`. */
    std::vector<double> getActAvg(const std::vector<ActionSpec>& actions) {
        std::vector<double> out;
        for (const ActionSpec& a : actions) out.push_back(getAvgAct(a));
        return out;
    }
    double get_avg_act(const ActionSpec& action) { return getAvgAct(action); }
    std::vector<double> get_act_avg(const std::vector<ActionSpec>& actions) { return getActAvg(actions); }

    /** The rewards declared with `Composition::setReward`, on the stationary law: `(R, names)`. */
    std::pair<std::vector<double>, std::vector<std::string>> getAvgReward() {
        const State& r = ensure_();
        if (r.method == "mdd") throw UnsupportedError(ErrorKind("Metric"), "LAL MDD does not evaluate rewards.");
        std::pair<std::vector<double>, std::vector<std::string>> out;
        for (const auto& kv : r.rewards) {
            out.first.push_back(kv.second);
            out.second.push_back(kv.first);
        }
        return out;
    }

    /** Joint stationary distribution in `getStateSpace` order (MATLAB getProbSys). */
    std::vector<double> getProbSys() {
        const State& r = ensure_();
        if (r.method == "mdd")
            throw UnsupportedError(ErrorKind("Metric"),
                                   "MDD aggregation does not return a joint stationary distribution.");
        return r.pi;
    }

    Matrix<double> getInfGen() {
        const State& r = ensure_();
        if (r.method == "mdd")
            throw UnsupportedError(ErrorKind("Metric"), "MDD aggregation does not construct a joint generator.");
        return r.compiled->generator;
    }

    /** The generator and the event filters, in `getEventLabels` order. */
    std::pair<Matrix<double>, std::vector<Matrix<double>>> getGenerator() {
        const Matrix<double> q = getInfGen();
        return {q, ensure_().compiled->events};
    }

    std::vector<std::string> getEventLabels() {
        const State& r = ensure_();
        if (r.method == "mdd") throw UnsupportedError(ErrorKind("Metric"), "LAL MDD does not expose event filters.");
        return r.compiled->labels;
    }

    /**
     * Joint state names, one row per state and one column per agent, plus the
     * per-agent columns (Python returns the object array and its column slices).
     */
    std::pair<std::vector<std::vector<std::string>>, std::vector<std::vector<std::string>>> getStateSpace() {
        const State& r = ensure_();
        if (r.method == "mdd")
            throw UnsupportedError(ErrorKind("Metric"), "MDD aggregation does not return the joint state space.");
        std::vector<std::vector<std::string>> space;
        for (std::size_t i = 0; i < r.space.size(); ++i) space.push_back(r.compiled->state_names(i));
        std::vector<std::vector<std::string>> local(r.compiled->agent_names.size());
        for (const auto& row : space)
            for (std::size_t a = 0; a < row.size(); ++a) local[a].push_back(row[a]);
        return {space, local};
    }

    /** Transient joint distribution `pi0 exp(Q t)`. */
    std::vector<double> getTranProbSys(double t) {
        if (!std::isfinite(t) || t < 0)
            throw InputError(ErrorKind("Argument"), "t must be finite and nonnegative.");
        const State& r = ensure_();
        if (r.method == "mdd")
            throw UnsupportedError(ErrorKind("Metric"), "LAL MDD does not provide transient probabilities.");
        if (r.discrete) {
            // a MarkovChain part: the generator is P - I, and t counts steps
            if (std::fabs(t - std::round(t)) > 1e-12)
                throw InputError(ErrorKind("Argument"),
                                 "a discrete-time composition advances one step per unit of time, so getTranProbSys "
                                 "requires a nonnegative integer number of steps.");
            const Matrix<double>& Q = r.compiled->generator;
            std::vector<double> p = r.compiled->initial_distribution;
            const long steps = static_cast<long>(std::llround(t));
            for (long k = 0; k < steps; ++k) {
                std::vector<double> next(p.size(), 0.0);
                for (std::size_t i = 0; i < p.size(); ++i) {
                    if (p[i] == 0) continue;
                    for (std::size_t j = 0; j < p.size(); ++j) next[j] += p[i] * (Q(i, j) + (i == j ? 1.0 : 0.0));
                }
                p.swap(next);
            }
            return p;
        }
        Matrix<double> qt = r.compiled->generator;
        for (std::size_t k = 0; k < qt.size(); ++k) qt[k] *= t;
        const Matrix<double> e = expm(qt);
        const std::vector<double>& p0 = r.compiled->initial_distribution;
        std::vector<double> out(p0.size(), 0.0);
        for (std::size_t i = 0; i < p0.size(); ++i)
            for (std::size_t j = 0; j < p0.size(); ++j) out[j] += p0[i] * e(i, j);
        return out;
    }

    /** MDD aggregation details (Python's `_result.mdd`); throws unless the method run was mdd. */
    const mdd::MddMcdResult<double>& getMDDResult() {
        const State& r = ensure_();
        if (r.method != "mdd") throw UnsupportedError(ErrorKind("Metric"), "No MDD aggregation was run.");
        return *r.mdd;
    }

    std::string getResultMethod() { return ensure_().method; }

    void getAvg() const { throw UnsupportedError(ErrorKind("Metric"), detail::network_metric_refusal("getAvg")); }
    void getAvgQLen() const {
        throw UnsupportedError(ErrorKind("Metric"), detail::network_metric_refusal("getAvgQLen"));
    }

    /** Test seam: replaces the explicit CTMC call (Python tests monkeypatch it). */
    std::function<Result(const Model&, std::size_t)> ctmc_backend;

  private:
    struct State {
        std::string method;
        bool exact = false;
        bool truncated = false;
        StateTable state_table;
        std::optional<ActionTable> action_table;
        std::vector<double> pi;
        std::vector<std::vector<std::size_t>> space;
        std::optional<Compiled> compiled;
        std::optional<mdd::MddMcdResult<double>> mdd;
        std::vector<std::pair<std::string, double>> rewards;
        bool discrete = false;
    };

    const Composition* model_;
    State result_;
    std::optional<std::string> signature_;

    Result solve_(const Model& snapshot) {
        if (ctmc_backend) return ctmc_backend(snapshot, options.ctmc_max_states);
        return solve_composition(snapshot, options.ctmc_max_states);
    }
    std::string key_() const {
        return signature(model_->model()) + (model_->source_truncated ? "|T|" : "|F|") + options.key();
    }
    const State& ensure_() {
        if (!signature_ || *signature_ != key_()) runAnalyzer();
        return result_;
    }
};

/** Options of the LAL arm of SolverSSA. */
struct SSAOptions {
    std::string method = "default";
    long samples = 10000;         ///< deprecated alias of events
    std::optional<long> events;   ///< event budget; overrides samples
    unsigned long long seed = 0;
    std::optional<double> warmupfrac;
    std::pair<double, double> timespan{0.0, std::numeric_limits<double>::infinity()};
    nlohmann::json config = nlohmann::json::object();
    std::optional<double> timestep;
    bool record_events = false;
    bool record_syspath = false;
    double timeout = std::numeric_limits<double>::infinity();
    double cutoff = std::numeric_limits<double>::infinity();

    std::string key() const {
        std::ostringstream os;
        os << detail::lower(method) << '|' << samples << '|' << (events ? std::to_string(*events) : "None") << '|'
           << seed << '|' << (warmupfrac ? detail::repr_double(*warmupfrac) : "None") << '|' << detail::repr_double(timespan.first)
           << ',' << detail::repr_double(timespan.second) << '|' << config.dump() << '|'
           << (timestep ? detail::repr_double(*timestep) : "None") << '|' << record_events << record_syspath << '|'
           << detail::repr_double(timeout) << '|' << detail::repr_double(cutoff);
        return os.str();
    }
};

/** Serial Gillespie (`serial`, `ssa`, `default`) and next-reaction (`nrm`) simulation of a composition. */
class SolverSSA {
  public:
    /** References `model`, which must outlive the solver (see SolverCTMC). */
    explicit SolverSSA(const Composition& model, SSAOptions options = SSAOptions())
        : options(std::move(options)), model_(&model) {}
    SolverSSA(const Composition&&, SSAOptions = SSAOptions()) = delete;

    SSAOptions options;

    static bool supports(const Composition&) { return true; }

    /**
     * `listValidMethods`: SolverSSA.m answers this solver's row of the method
     * registry (doc/line-methods.json) whatever the model, a Composition
     * included; `supportsModelMethod` then says which of them a composition
     * takes (serial, ssa, default and nrm).
     */
    static std::vector<std::string> listValidMethods() { return ::line::method_registry::methods("SSA"); }
    static std::vector<std::string> list_valid_methods() { return listValidMethods(); }

    std::pair<bool, std::optional<std::string>> supportsModelMethod(const std::string& method) const {
        const std::string m = detail::strip_prefix(detail::lower(method), "ssa.");
        const Model snapshot = model_->model();
        if (has_discrete(snapshot))
            return {false, std::string("SolverSSA simulates continuous time; a discrete-time composition (MarkovChain) "
                                       "has no holding times to sample.")};
        if (m == "nrm") {
            const std::set<std::string> features = model_features(snapshot);
            if (!features.empty())
                return {false, "the next-reaction method supports timed hand-declared agents only; the composition "
                               "uses " + detail::join_sorted(features) + " actions (use serial)."};
        }
        if (m == "default" || m == "serial" || m == "ssa" || m == "nrm") return {true, std::nullopt};
        return {false, std::string("LAL compositions support serial SSA and NRM only.")};
    }

    SolverSSA& runAnalyzer() {
        auto ok = supportsModelMethod(options.method);
        if (!ok.first) throw UnsupportedError(ErrorKind("Method"), *ok.second);
        if (options.timespan.first != 0.0 || !std::isinf(options.timespan.second) || !options.config.empty() ||
            options.timestep || options.record_events || options.record_syspath || !std::isinf(options.timeout) ||
            !std::isinf(options.cutoff))
            throw UnsupportedError(ErrorKind("Option"),
                                   "LAL SSA does not yet support finite timespan, config, timestep, "
                                   "path recording, timeout or cutoff options.");
        const Model snapshot = model_->model();
        const double warmupfrac = options.warmupfrac ? *options.warmupfrac : 0.0;
        const long count = options.events ? *options.events : options.samples;
        const std::string m = detail::strip_prefix(detail::lower(options.method), "ssa.");
        SSAResult r = simulate(snapshot, count, options.seed, warmupfrac, m == "nrm" ? "nrm" : "ssa");
        const bool truncated = model_->source_truncated;
        for (TableAttrs* a : {&r.state_table.attrs, &r.action_table.attrs}) {
            a->method = r.method;
            a->exact = false;
            a->truncated = truncated;
            a->extra["statistical"] = true;
            a->extra["seed"] = options.seed;
            a->extra["events"] = r.events;
            a->extra["duration"] = r.duration;
            a->extra["absorbed"] = r.absorbed;
            a->extra["warmupfrac"] = warmupfrac;
        }
        result_ = std::move(r);
        signature_ = key_();
        return *this;
    }

    void reset() { signature_.reset(); }
    StateTable getAvgTable() { return ensure_().state_table; }
    ActionTable getActTable() { return ensure_().action_table; }
    ActionTable getActT() { return getActTable(); }
    ActionTable getActionTable() { return getActTable(); }
    const SSAResult& getResult() { return ensure_(); }
    /**
     * `getAvgTard()`, inherited by the reference from NetworkSolver: mean class
     * tardiness against the JobClass deadlines, as {Tard, SysTard}. It solves
     * first when no result is held (`getAvgTard.m` calls `getAvg`) and returns
     * what the result carries. A composition declares no JobClass and no
     * deadline, so no LAL result carries a tardiness and both matrices are
     * empty, as the reference returns `[]` for them.
     */
    std::vector<Matrix<double>> getAvgTard() {
        ensure_();
        return {Matrix<double>(), Matrix<double>()};
    }
    std::vector<Matrix<double>> get_avg_tard() { return getAvgTard(); }

    /** Throughput estimate of one LAL action (named as in SolverCTMC::getAvgAct). */
    double getAvgAct(const ActionSpec& action) { return act_value(*model_, getActTable(), action); }
    double getAvgAct(const std::string& node, lang::EventType event,
                     const std::optional<std::string>& jobclass = std::nullopt,
                     const std::optional<std::string>& mode = std::nullopt) {
        return getAvgAct(ActionSpec::key(node, event, jobclass, mode));
    }
    double getAvgAct(std::size_t node, lang::EventType event, std::size_t jobclass = 0) {
        return getAvgAct(ActionSpec::key(node, event, jobclass));
    }
    /** Throughput estimates of several actions, each named as in `getAvgAct`. */
    std::vector<double> getActAvg(const std::vector<ActionSpec>& actions) {
        std::vector<double> out;
        for (const ActionSpec& a : actions) out.push_back(getAvgAct(a));
        return out;
    }

    /** Estimates of the rewards declared with `Composition::setReward`: `(R, names)`. */
    std::pair<std::vector<double>, std::vector<std::string>> getAvgReward() {
        const SSAResult& r = ensure_();
        std::pair<std::vector<double>, std::vector<std::string>> out;
        for (const auto& kv : r.rewards) {
            out.first.push_back(kv.second);
            out.second.push_back(kv.first);
        }
        return out;
    }

    /**
     * `getTotalSimulatedTime`: the measured horizon of the LAL SSA run, the
     * time its state and action estimates are averaged over (after warm-up);
     * +inf when the run was absorbed, as the tables' `duration` attribute
     * reads. The network counterpart is `SsaSolution::simulated_time`.
     */
    double getTotalSimulatedTime() { return ensure_().duration; }
    /**
     * `getSampleCount`: the measured events of the LAL SSA run (after
     * warm-up), the tables' `events` attribute. The network counterpart is
     * `SsaSolution::samples`.
     */
    long getSampleCount() { return ensure_().events; }

    void getAvg() const {
        throw UnsupportedError(ErrorKind("Metric"), "getAvg requires queueing-network station and class metrics; "
                                                    "use the LAL state and action tables.");
    }
    void sample() const {
        throw UnsupportedError(ErrorKind("Analysis"), "LAL SSA sample paths are not yet exposed.");
    }

  private:
    const Composition* model_;
    SSAResult result_;
    std::optional<std::string> signature_;

    std::string key_() const {
        return signature(model_->model()) + (model_->source_truncated ? "|T|" : "|F|") + options.key();
    }
    const SSAResult& ensure_() {
        if (!signature_ || *signature_ != key_()) runAnalyzer();
        return result_;
    }
};

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_SOLVERS_H

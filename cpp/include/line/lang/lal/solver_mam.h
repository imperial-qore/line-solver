/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_SOLVER_MAM_H
#define LINE_LANG_LAL_SOLVER_MAM_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the SolverMAM binding of a `Composition`
 * (the `_lal_composition` branches of
 * python/line_solver/solvers/solver_mam/__init__.py).
 *
 * The solver selects one of the LAL lowerings:
 *
 *  - `finiteqbd` (mam_qbd.h), `reachableqbd` (mam_reachable_qbd.h) and the
 *    traffic-reduced finite QBD (mam_reduced.h) for a finite composition;
 *  - `infiniteqbd` (mam_infinite_qbd.h) for one unbounded queue;
 *  - `jackson` (mam_jackson.h), `parallelqbd` (mam_parallel_qbd.h),
 *    `dec.source` (mam_map_network.h) and `marked.thinning`
 *    (mam_marked_network.h) for several unbounded queues,
 *
 * with the same dispatch order, fallbacks and refusal messages as Python.
 * Dictionaries Python returns (`getCompositionCapabilities`,
 * `getMAMDiagnostics`, the traffic dictionary inside them) are
 * `nlohmann::json` objects, whose keys are sorted rather than kept in
 * insertion order.
 */

#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "json.hpp"
#include "line/lang/lal/builder.h"
#include "line/lang/lal/core.h"
#include "line/lang/lal/ctmc.h"
#include "line/lang/lal/mam_common.h"
#include "line/lang/lal/mam_infinite_qbd.h"
#include "line/lang/lal/mam_jackson.h"
#include "line/lang/lal/mam_lowering.h"
#include "line/lang/lal/mam_map_network.h"
#include "line/lang/lal/mam_marked_network.h"
#include "line/lang/lal/mam_qbd.h"
#include "line/lang/lal/mam_reachable_qbd.h"
#include "line/lang/lal/mam_reduced.h"
#include "line/lang/lal/mam_traffic.h"
#include "line/lang/lal/tables.h"

namespace line {
namespace lal {

/** Exact marginal QBDs of independent stations sharing marked sources (mam_parallel_qbd.h). */
inline MamResult parallel_qbd(const Composition& model, double max_phases = 64, double max_states = 50000,
                              long max_iter = 100, double tol = 1e-4);

/**
 * The options of SolverMAM on a LAL composition (`SolverMAMOptions`).
 *
 * `lal_max_phases` and `lal_max_states` are held as doubles so that a
 * non-integral value reaches `supportsModelMethod`, which refuses it as
 * Python refuses a non-`int`. `config`, `arith`, `timespan` and `cutoff`
 * exist only to be refused by `runAnalyzer`, as in Python.
 */
struct MAMOptions {
    std::string method = "default";
    double tol = 1e-4;
    long max_iter = 100;
    long space_max = 1000;
    nlohmann::json config = nlohmann::json::object();
    bool verbose = false;
    double timeout = std::numeric_limits<double>::infinity();
    std::string lang = "python";
    std::optional<std::string> arith;
    std::optional<nlohmann::json> timespan;  ///< refused when set
    std::optional<nlohmann::json> cutoff;    ///< refused when set
    double lal_max_phases = 64;
    double lal_max_states = 50000;
    std::optional<std::string> lal_level_agent;
    std::string lal_traffic_method = "auto";
    std::string lal_compress_method = "exponential";
    double lal_fit_time = 1.0;
    double lal_fit_tolerance = 0.05;

    /** The cache key (Python `repr(self.options)`). */
    std::string key() const {
        std::ostringstream os;
        os << method << '|' << detail::repr_double(tol) << '|' << max_iter << '|' << space_max << '|' << config.dump()
           << '|' << verbose << '|' << detail::repr_double(timeout) << '|' << lang << '|' << (arith ? *arith : "None")
           << '|' << (timespan ? timespan->dump() : "None") << '|' << (cutoff ? cutoff->dump() : "None") << '|'
           << detail::repr_double(lal_max_phases) << '|' << detail::repr_double(lal_max_states) << '|'
           << (lal_level_agent ? *lal_level_agent : "None") << '|' << lal_traffic_method << '|' << lal_compress_method
           << '|' << detail::repr_double(lal_fit_time) << '|' << detail::repr_double(lal_fit_tolerance);
        return os.str();
    }

    /**
     * Options from Python-style keyword arguments (`SolverMAM(model, **kwargs)`).
     * A name that is not a SolverMAMOptions field, `timespan` and `cutoff`
     * included, is refused with `LINE:unsupported:Option`, as Python refuses
     * it at construction on a LAL composition.
     */
    static MAMOptions from_kwargs(const nlohmann::json& kwargs, const std::string& method = "default") {
        static const std::set<std::string> fields{
            "method", "tol", "max_iter", "space_max", "config", "verbose", "timeout", "lang", "arith",
            "lal_max_phases", "lal_max_states", "lal_level_agent", "lal_traffic_method", "lal_compress_method",
            "lal_fit_time", "lal_fit_tolerance"};
        if (!kwargs.is_null() && !kwargs.is_object()) throw InputError("SolverMAM keyword arguments must be an object");
        std::set<std::string> unknown;
        if (kwargs.is_object())
            for (auto it = kwargs.begin(); it != kwargs.end(); ++it)
                if (!fields.count(it.key())) unknown.insert(it.key());
        if (!unknown.empty()) {
            std::string joined;
            for (const std::string& u : unknown) joined += (joined.empty() ? "" : ", ") + u;
            throw UnsupportedError(ErrorKind("Option"), "Unsupported LAL MAM option(s): " + joined);
        }
        MAMOptions o;
        o.method = method;
        if (!kwargs.is_object()) return o;
        auto opt_str = [&](const char* k) -> std::optional<std::string> {
            const nlohmann::json& v = kwargs.at(k);
            if (v.is_null()) return std::nullopt;
            return v.get<std::string>();
        };
        for (auto it = kwargs.begin(); it != kwargs.end(); ++it) {
            const std::string& k = it.key();
            const nlohmann::json& v = it.value();
            if (k == "method") continue;  // Python keeps the positional method
            if (k == "tol") o.tol = v.get<double>();
            else if (k == "max_iter") o.max_iter = v.get<long>();
            else if (k == "space_max") o.space_max = v.get<long>();
            else if (k == "config") o.config = v;
            else if (k == "verbose") o.verbose = v.get<bool>();
            else if (k == "timeout") o.timeout = v.get<double>();
            else if (k == "lang") o.lang = v.get<std::string>();
            else if (k == "arith") o.arith = opt_str("arith");
            else if (k == "lal_max_phases") o.lal_max_phases = v.is_boolean() ? -1.0 : v.get<double>();
            else if (k == "lal_max_states") o.lal_max_states = v.is_boolean() ? -1.0 : v.get<double>();
            else if (k == "lal_level_agent") o.lal_level_agent = opt_str("lal_level_agent");
            else if (k == "lal_traffic_method") o.lal_traffic_method = v.get<std::string>();
            else if (k == "lal_compress_method") o.lal_compress_method = v.get<std::string>();
            else if (k == "lal_fit_time") o.lal_fit_time = v.get<double>();
            else if (k == "lal_fit_tolerance") o.lal_fit_tolerance = v.get<double>();
        }
        return o;
    }
};

namespace detail {

inline nlohmann::json num_json(double x) {
    if (std::isfinite(x) && x == std::floor(x) && std::fabs(x) < 9e15) return static_cast<long long>(x);
    return x;
}

/** Python's `f'{n}'` of an exact integer count held as a double. */
inline std::string int_str(double x) {
    if (std::isfinite(x) && std::fabs(x) < 9e18) return std::to_string(static_cast<long long>(x));
    char buf[400];
    std::snprintf(buf, sizeof(buf), "%.0f", x);
    return buf;
}

inline nlohmann::json opt_json(const std::optional<std::string>& s) {
    return s ? nlohmann::json(*s) : nlohmann::json(nullptr);
}

inline nlohmann::json opt_marked_json(const std::optional<MarkedMatrices>& m) {
    return m ? matrices_json(*m) : nlohmann::json(nullptr);
}

/** The traffic dictionary of a result as a json object (Python `result.traffic`). */
inline nlohmann::json traffic_json(const Traffic& t) {
    nlohmann::json j = t.extra.is_object() ? t.extra : nlohmann::json::object();
    j["kind"] = t.kind;
    j["method"] = t.method;
    if (t.compression) j["compression"] = *t.compression;
    j["exact"] = t.exact;
    if (t.feasible) j["feasible"] = *t.feasible;
    j["sources"] = t.sources;
    j["marks"] = t.marks;
    if (!t.targets.empty()) j["targets"] = t.targets;
    if (!t.streams.empty()) {
        nlohmann::json s = nlohmann::json::array();
        for (const MarkedMatrices& m : t.streams) s.push_back(matrices_json(m));
        j["streams"] = s;
    }
    j["matrices"] = opt_marked_json(t.matrices);
    if (t.blocking) j["blocking"] = *t.blocking;
    if (t.kind != "offered" || t.original_matrices || !t.original_streams.empty() || t.fitted_matrices) {
        j["original_matrices"] = opt_marked_json(t.original_matrices);
        nlohmann::json s = nlohmann::json::array();
        for (const MarkedMatrices& m : t.original_streams) s.push_back(matrices_json(m));
        j["original_streams"] = s;
        j["fitted_matrices"] = opt_marked_json(t.fitted_matrices);
    }
    if (t.fit_time) j["fit_time"] = *t.fit_time;
    if (t.fit_tolerance) j["fit_tolerance"] = *t.fit_tolerance;
    if (!t.original_rates.empty()) j["original_rates"] = t.original_rates;
    if (!t.fitted_rates.empty()) j["fitted_rates"] = t.fitted_rates;
    if (t.original_count_covariance) j["original_count_covariance"] = matrix_json(*t.original_count_covariance);
    if (t.fitted_count_covariance) j["fitted_count_covariance"] = matrix_json(*t.fitted_count_covariance);
    if (t.rate_error) j["rate_error"] = *t.rate_error;
    if (t.count_covariance_error) j["count_covariance_error"] = *t.count_covariance_error;
    if (t.unavailable) j["unavailable"] = *t.unavailable;
    if (t.fallback_reason) j["fallback_reason"] = *t.fallback_reason;
    return j;
}

inline bool positive_integer(double x) { return std::isfinite(x) && x > 0 && x == std::floor(x); }

inline bool in_list(const std::string& x, std::initializer_list<const char*> list) {
    for (const char* s : list)
        if (x == s) return true;
    return false;
}

}  // namespace detail

/** SolverMAM on a LAL composition. */
class SolverMAM {
  public:
    typedef std::pair<bool, std::string> Support;
    /// The Cartesian finite-QBD backend (Python's module-level
    /// `lal_qbd.solve_composition`); replaceable so a test can intercept it.
    typedef std::function<MamResult(const Composition&, double, double, const std::optional<std::string>&)>
        FiniteQBDBackend;

    explicit SolverMAM(const Composition& model, MAMOptions options = MAMOptions())
        : options(std::move(options)), model_(&model), original_(&model) {
        init_lowering_();
    }
    /** `SolverMAM(model, method, **kwargs)` with keyword arguments as a json object. */
    SolverMAM(const Composition& model, const std::string& method, const nlohmann::json& kwargs = nlohmann::json::object())
        : options(MAMOptions::from_kwargs(kwargs, method)), model_(&model), original_(&model) {
        init_lowering_();
    }
    SolverMAM(const Composition&&, MAMOptions = MAMOptions()) = delete;
    SolverMAM(const Composition&&, const std::string&, const nlohmann::json& = nlohmann::json::object()) = delete;

    MAMOptions options;

    static MAMOptions defaultOptions() { return MAMOptions(); }
    std::string getName() const { return "MAM"; }

    /** Methods available for a LAL Composition (MATLAB `SolverMAM.listLALMethods`). */
    static std::vector<std::string> listLALMethods() {
        return {"default", "finiteqbd", "reachableqbd", "infiniteqbd", "jackson", "dec.source", "parallelqbd", "marked.thinning"};
    }

    /** Clear the stored result (`reset`). */
    void reset() {
        result_.reset();
        signature_.reset();
    }

    /** Whether a result is stored (Python `solver.result is not None`). */
    bool hasResult() const { return result_.has_value(); }

    /** Method-aware structural gate (`supportsModelMethod`); the reason is empty when supported. */
    Support supportsModelMethod(const std::string& method) const {
        if (lowering_reason_) return {false, *lowering_reason_};
        const Model snapshot = model_->model();
        const MAMOptions& o = options;
        if (!detail::positive_integer(o.lal_max_phases) || !detail::positive_integer(o.lal_max_states))
            return {false, "lal_max_phases and lal_max_states must be positive integers."};
        const std::set<std::string> features = model_features(snapshot);
        if (!features.empty() || has_discrete(snapshot))
            return {false, "SolverMAM LAL methods recognize timed hand-declared agents only; the composition uses " +
                               (features.empty() ? std::string("discrete-time") : detail::join_sorted(features)) +
                               " actions."};
        std::vector<std::size_t> unbounded;
        for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
            if (snapshot.agents[a].unbounded_queue) unbounded.push_back(a);
        const bool traffic_ok = detail::in_list(o.lal_traffic_method, {"auto", "exact", "compress", "interpos"});
        const char* traffic_msg = "lal_traffic_method must be auto, exact, compress or interpos.";
        if (!unbounded.empty()) {
            if (unbounded.size() > 1 || method == "jackson") {
                if (!detail::in_list(method, {"default", "jackson", "dec.source", "parallelqbd", "marked.thinning"}))
                    return {false, "Multiple unbounded queues require jackson, dec.source, parallelqbd or marked.thinning."};
                if (o.lal_level_agent) return {false, "This network lowering does not select a single level agent."};
                if (!traffic_ok) return {false, traffic_msg};
                const auto jr = recognize_jackson(snapshot);
                const std::string jackson_reason = jr.second;
                if (!detail::in_list(method, {"dec.source", "parallelqbd", "marked.thinning"}) && jr.first) {
                    if (!detail::in_list(o.lal_traffic_method, {"auto", "exact"}))
                        return {false, "Jackson lowering does not use marked-traffic fitting."};
                    return {true, ""};
                }
                if (method == "jackson") return {false, jr.second};
                const auto mr = recognize_map(snapshot);
                const std::string map_reason = mr.second;
                if (method == "dec.source") return {mr.first.has_value(), mr.second};
                const auto pr = recognize_parallel(snapshot);
                std::string parallel_reason = pr.second;
                if (method != "marked.thinning" && pr.first) {
                    if (detail::in_list(o.lal_traffic_method, {"auto", "exact"})) return {true, ""};
                    if (method == "parallelqbd") return {false, "Parallel QBD currently requires exact source phases."};
                }
                if (method == "parallelqbd") return {false, parallel_reason};
                if (method != "marked.thinning" && mr.first) return {true, ""};
                const auto sr = recognize_map(snapshot, true);
                std::string reason = sr.second;
                if (!sr.first && method == "default") {
                    // Each recognizer was tried in turn: report why each refused,
                    // not only the last one consulted.
                    if (pr.first) parallel_reason = "Parallel QBD currently requires exact source phases.";
                    reason = "No LAL network lowering applies. jackson: " + jackson_reason + " dec.source: " + map_reason +
                             " parallelqbd: " + parallel_reason + " marked.thinning: " + reason;
                }
                return {sr.first.has_value(), reason};
            }
            if (o.lal_level_agent && *o.lal_level_agent != snapshot.agents[unbounded[0]].name)
                return {false, "Infinite QBD requires the unbounded queue as its selected level."};
            if (method != "default" && method != "infiniteqbd")
                return {false, "Unbounded LAL queues support the infiniteqbd MAM method."};
            if (!traffic_ok) return {false, traffic_msg};
            return {true, ""};
        }
        if (!detail::in_list(method, {"default", "finiteqbd", "reachableqbd"}))
            return {false, "Finite LAL compositions support the finiteqbd and reachableqbd MAM methods."};
        if (method == "reachableqbd" && !detail::in_list(o.lal_traffic_method, {"auto", "exact"}))
            return {false, "reachableqbd does not use traffic reduction."};
        if (!traffic_ok) return {false, traffic_msg};
        const bool limited = o.lal_traffic_method == "exact" && method != "reachableqbd";
        const auto st = qbd_structure(snapshot, limited ? o.lal_max_phases : kMamNoLimit,
                                      limited ? o.lal_max_states : kMamNoLimit, o.lal_level_agent);
        return {st.first.has_value(), st.second};
    }

    /** Run the selected lowering and store the result (`runAnalyzer`). */
    SolverMAM& runAnalyzer() {
        const MAMOptions& o = options;
        if (o.lang != "python") throw UnsupportedError(ErrorKind("Language"), "LAL MAM requires lang=\"python\".");
        const Support ok = supportsModelMethod(o.method);
        if (!ok.first) throw UnsupportedError(ErrorKind("Method"), ok.second);
        if (!o.config.empty() || o.arith || o.timespan || o.cutoff)
            throw UnsupportedError(ErrorKind("Option"), "Finite QBD does not support config, arith, timespan or cutoff options.");
        if (o.timeout != std::numeric_limits<double>::infinity())
            throw UnsupportedError(ErrorKind("Option"), "LAL MAM does not implement a timeout option.");
        if (!std::isfinite(o.tol) || o.tol <= 0 || o.max_iter <= 0)
            throw InputError("LAL MAM tol and max_iter must be finite and positive");
        const Model snapshot = model_->model();
        const std::string signature = key_();
        std::vector<std::size_t> unbounded;
        for (std::size_t a = 0; a < snapshot.agents.size(); ++a)
            if (snapshot.agents[a].unbounded_queue) unbounded.push_back(a);
        const bool has_unbounded = !unbounded.empty();
        std::string traffic_method = o.lal_traffic_method;
        std::optional<std::string> fallback_reason;
        std::optional<MamResult> reachable_result;
        const bool use_network = unbounded.size() > 1 ||
                                 detail::in_list(o.method, {"jackson", "dec.source", "parallelqbd", "marked.thinning"});
        bool jackson_match = false, map_match = false, parallel_match = false;
        if (use_network) {
            jackson_match = recognize_jackson(snapshot).first.has_value();
            map_match = recognize_map(snapshot).first.has_value();
            parallel_match = recognize_parallel(snapshot).first.has_value();
        }
        auto network_fallback = [&](bool map) {
            return map ? map_network(*model_, o.tol, o.max_iter, o.lal_max_phases, o.lal_traffic_method,
                                     o.lal_compress_method, o.lal_fit_time, o.lal_fit_tolerance, native_backend_)
                       : marked_thinning(*model_, o.tol, o.max_iter, o.lal_max_phases, o.lal_traffic_method,
                                         o.lal_compress_method, o.lal_fit_time, o.lal_fit_tolerance, native_backend_);
        };
        auto level_of = [&]() -> std::string {
            if (has_unbounded) return snapshot.agents[unbounded[0]].name;
            const auto st = qbd_structure(snapshot, kMamNoLimit, kMamNoLimit, o.lal_level_agent);
            if (!st.first) throw detail::mam_refusal("Model", st.second);
            return *st.first;
        };
        if (use_network && (o.method == "jackson" || (o.method == "default" && jackson_match))) {
            reachable_result = jackson(*model_, o.lal_max_states);
        } else if (use_network && (o.method == "parallelqbd" ||
                                   (o.method == "default" && parallel_match &&
                                    detail::in_list(o.lal_traffic_method, {"auto", "exact"})))) {
            try {
                reachable_result = parallel_qbd(*model_, o.lal_max_phases, o.lal_max_states, o.max_iter, o.tol);
            } catch (const UnsupportedError& exc) {
                if (o.method != "default" || exc.id() != "LINE:unsupported:StateSpace") throw;
                if (!recognize_map(snapshot, true).first) throw;
                fallback_reason = std::string("Exact parallel QBD exceeded a resource limit: ") + exc.what();
                reachable_result = network_fallback(map_match);
            }
        } else if (use_network && (o.method == "marked.thinning" || (o.method == "default" && !map_match))) {
            reachable_result = network_fallback(false);
        } else if (use_network) {
            reachable_result = network_fallback(true);
        } else if (!has_unbounded && o.method == "reachableqbd") {
            reachable_result = reachable_qbd(*model_, o.lal_max_phases, o.lal_max_states, o.lal_level_agent);
        } else if (traffic_method == "auto") {
            const std::string level = level_of();
            double phase_count = 1.0;
            for (const AgentRecord& a : snapshot.agents)
                if (a.name != level) phase_count *= static_cast<double>(a.states.size());
            const double boundary = phase_count * static_cast<double>(snapshot.agent(level).states.size());
            if (phase_count > o.lal_max_phases || boundary > o.lal_max_states) {
                fallback_reason = "Exact QBD requires " + detail::int_str(phase_count) + " phases and " +
                                  detail::int_str(boundary) + " boundary states, exceeding configured limits.";
                if (!has_unbounded) {
                    try {
                        reachable_result = reachable_qbd(*model_, o.lal_max_phases, o.lal_max_states, o.lal_level_agent);
                    } catch (const UnsupportedError& exc) {
                        if (exc.id() != "LINE:unsupported:StateSpace") throw;
                    }
                }
                if (!reachable_result) traffic_method = snapshot.agents.size() > 2 ? "interpos" : "compress";
            } else {
                traffic_method = "exact";
            }
        }
        MamResult result;
        if (reachable_result) {
            result = std::move(*reachable_result);
        } else if (has_unbounded && traffic_method == "exact") {
            result = infinite_qbd(*model_, o.lal_max_phases, o.lal_max_states, o.lal_level_agent, o.max_iter, o.tol);
        } else if (traffic_method == "exact") {
            try {
                result = finite_backend_(*model_, o.lal_max_phases, o.lal_max_states, o.lal_level_agent);
            } catch (const UnsupportedError& exc) {
                const std::string msg = exc.what();
                if (o.method != "default" ||
                    (msg.find("unique closed class") == std::string::npos && exc.id() != "LINE:unsupported:Numerical"))
                    throw;
                result = reachable_qbd(*model_, o.lal_max_phases, o.lal_max_states, o.lal_level_agent);
                fallback_reason = "Cartesian QBD could not be used (" + msg + "); restricted to initial reachability.";
            }
        } else {
            result = solve_reduced(*model_, level_of(), traffic_method, o.lal_compress_method, o.lal_fit_time,
                                   o.lal_fit_tolerance, o.lal_max_phases, o.lal_max_states, o.max_iter, o.tol);
        }
        if (!fallback_reason) fallback_reason = result.fallback_reason;
        result.fallback_reason = fallback_reason;
        if (fallback_reason) {
            if (result.traffic) result.traffic->fallback_reason = fallback_reason;
            result.state_table.attrs.fallback_reason = fallback_reason;
            result.action_table.attrs.fallback_reason = fallback_reason;
            if (result.queue_measures) result.queue_measures->attrs.fallback_reason = fallback_reason;
        }
        if (lowered_) {
            // some recognizers name rows agent.action; a lowered model reads
            // them as LINE node events (Q.DEP[Jobs]); getQueueTable keeps the
            // per-route rows it needs in raw_action_table
            result.raw_action_table = result.action_table;
            result.action_table = relabel_action_table(result.action_table, lowered_labels_);
        }
        if (signature != key_()) {
            result_.reset();
            signature_.reset();
            throw UnsupportedError(ErrorKind("Model"),
                                   "The LAL model or solver options changed during MAM analysis; retry with a stable snapshot.");
        }
        result_ = std::move(result);
        signature_ = signature;
        return *this;
    }

    /** Agent-state probabilities (`getAvgTable`). */
    StateTable getAvgTable() { return ensure_().state_table; }

    /** Labelled event throughputs (`getActTable` and its aliases). */
    ActionTable getActTable() { return ensure_().action_table; }
    ActionTable get_act_table() { return getActTable(); }
    ActionTable act_table() { return getActTable(); }
    ActionTable GetActTable() { return getActTable(); }
    ActionTable getActT() { return getActTable(); }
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
    ActionTable actT() { return getActTable(); }
    ActionTable getActionTable() { return getActTable(); }

    /** Throughput of one LAL action (named as in SolverCTMC::getAvgAct, against the original composition). */
    double getAvgAct(const ActionSpec& action) { return act_value(*original_, getActTable(), action); }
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

    /** The composition the solver analyzes: the lowered one when an embedded network was lowered. */
    const Composition& model() const { return *model_; }

    /** Queue measures of unchanged structured queue declarations (`getQueueTable`). */
    QueueTable getQueueTable() {
        const MamResult& r = ensure_();
        if (r.queue_measures) return *r.queue_measures;
        const Model snapshot = model_->model();
        std::map<Endpoint, std::string> events;
        for (const Sync& s : snapshot.syncs) {
            const std::string label = endpoint_label(s.active);
            for (const Endpoint& e : s.passive) events[e] = label;
        }
        for (const MinSync& s : snapshot.min_syncs) {
            const std::string label = endpoint_label(s.active[0]);
            for (const Endpoint& e : s.active) events[e] = label;
            for (const Endpoint& e : s.passive) events[e] = label;
        }
        QueueTable table;
        for (const AgentRecord& agent : snapshot.agents) {
            if (!agent.queue_info) continue;
            const QueueInfo& info = *agent.queue_info;
            double busy = 0.0, occupancy = 0.0, busy_servers = 0.0;
            for (const StateRow& row : r.state_table.rows) {
                if (row.agent != agent.name) continue;
                const bool tail = row.state.compare(0, 5, "n_ge_") == 0;
                const long n = std::stol(tail ? row.state.substr(5) : row.state.substr(2));
                if (!tail) occupancy += static_cast<double>(n) * row.probability;
                if (n) busy += row.probability;
                busy_servers += static_cast<double>(std::min(n, info.servers)) * row.probability;
            }
            if (agent.unbounded_queue) {
                if (!r.queue_means.empty()) occupancy = r.queue_means.at(agent.name);
                else occupancy = r.mean_level ? *r.mean_level : std::numeric_limits<double>::quiet_NaN();
            }
            std::vector<std::string> arrivals, departures;
            for (const std::string& a : info.arrivals) {
                auto it = events.find(Endpoint(agent.name, a));
                if (it != events.end()) arrivals.push_back(it->second);
            }
            for (const std::string& a : info.departures) {
                auto it = events.find(Endpoint(agent.name, a));
                departures.push_back(it != events.end() ? it->second : agent.name + "." + a);
            }
            for (const std::string& a : info.service_inputs) {
                auto it = events.find(Endpoint(agent.name, a));
                if (it != events.end()) departures.push_back(it->second);
            }
            // Every queue input/output appears at most once in a sync; retain
            // unique labels if a multiparty event supplies several endpoints.
            const ActionTable& action_values = r.raw_action_table ? *r.raw_action_table : r.action_table;
            auto throughput = [&](const std::vector<std::string>& labels) {
                std::set<std::string> seen;
                double total = 0.0;
                for (const std::string& l : labels)
                    if (seen.insert(l).second) total += action_values.throughput(l);
                return total;
            };
            const double arrival_rate = throughput(arrivals), departure_rate = throughput(departures);
            QueueRow q;
            q.agent = agent.name;
            q.qlen = occupancy;
            q.busy = busy;
            q.util = busy_servers / static_cast<double>(info.servers);
            q.arvr = arrival_rate;
            q.tput = departure_rate;
            q.respt = departure_rate > 0 ? occupancy / departure_rate : std::numeric_limits<double>::quiet_NaN();
            table.rows.push_back(q);
        }
        table.attrs.method = r.method;
        table.attrs.exact = r.exact;
        table.attrs.truncated = r.truncated;
        return table;
    }
    QueueTable get_queue_table() { return getQueueTable(); }

    /** The binding described before solving, with runtime conditions (`getCompositionCapabilities`). */
    nlohmann::json getCompositionCapabilities() const {
        const MAMOptions& o = options;
        const Support ok = supportsModelMethod(o.method);
        const std::string& traffic_method = o.lal_traffic_method;
        const Model snapshot = model_->model();
        std::size_t unbounded_count = 0;
        for (const AgentRecord& a : snapshot.agents)
            if (a.unbounded_queue) ++unbounded_count;
        const bool has_unbounded = unbounded_count > 0;
        bool jackson_sel = false, map_sel = false, parallel_sel = false, marked_sel = false;
        if (unbounded_count > 1 || detail::in_list(o.method, {"jackson", "dec.source", "parallelqbd", "marked.thinning"})) {
            jackson_sel = !detail::in_list(o.method, {"dec.source", "parallelqbd", "marked.thinning"}) &&
                          recognize_jackson(snapshot).first.has_value();
            if (!jackson_sel) {
                parallel_sel = !detail::in_list(o.method, {"dec.source", "marked.thinning"}) &&
                               detail::in_list(traffic_method, {"auto", "exact"}) &&
                               recognize_parallel(snapshot).first.has_value();
                if (!parallel_sel) {
                    map_sel = !detail::in_list(o.method, {"parallelqbd", "marked.thinning"}) &&
                              recognize_map(snapshot).first.has_value();
                    marked_sel = !map_sel;
                }
            }
        }
        nlohmann::json c = nlohmann::json::object();
        c["solver"] = "MAM";
        c["requested_method"] = o.method;
        if (ok.first) {
            c["selected_method"] = jackson_sel    ? "jackson"
                                   : map_sel      ? "dec.source"
                                   : parallel_sel ? "parallelqbd"
                                   : marked_sel   ? "marked.thinning"
                                   : has_unbounded ? "infiniteqbd"
                                   : (o.method == "reachableqbd" ? "reachableqbd" : "finiteqbd");
            c["exactness"] = (map_sel || marked_sel) ? "approximate"
                             : detail::in_list(traffic_method, {"exact", "auto"}) ? "conditional"
                                                                                 : "approximate";
        } else {
            c["selected_method"] = nullptr;
            c["exactness"] = nullptr;
        }
        c["supported"] = ok.first;
        c["reason"] = ok.second;
        std::vector<std::string> conditions{"Events change the selected level by at most one.",
                                            "The block system is numerically solvable."};
        if (marked_sel || jackson_sel || map_sel || parallel_sel)
            conditions.push_back("Routing is open and every queue is stable.");
        else if (has_unbounded)
            conditions.push_back("The homogeneous phase process has one closed class and negative drift.");
        else
            conditions.push_back("The Cartesian method requires a unique closed class; reachableqbd handles multiple classes.");
        c["conditions"] = conditions;
        std::vector<std::string> transformations;
        if (marked_sel) transformations = {"visit_thinning", "poisson_feedback_if_needed"};
        else if (map_sel) transformations = {"native_queue_decomposition"};
        if (traffic_method != "exact") transformations.push_back(traffic_method);
        c["transformations"] = transformations;
        c["limits"] = {{"phases", detail::num_json(o.lal_max_phases)}, {"states", detail::num_json(o.lal_max_states)}};
        c["measures"] = {"agent-state probabilities", "labelled action throughputs",
                         "structured queue occupancy, utilization and throughput"};
        const std::vector<std::string> fitted_unavailable{"original source phase probabilities if fitted",
                                                          "original source internal action throughputs if fitted"};
        if (map_sel || marked_sel) c["unavailable"] = {"queue-state distributions", "convergence certificate"};
        else if (parallel_sel) c["unavailable"] = {"joint queue-state distribution"};
        else if (traffic_method == "exact") c["unavailable"] = nlohmann::json::array();
        else c["unavailable"] = fitted_unavailable;
        if (ok.first && result_ && signature_ && *signature_ == key_()) {
            const MamResult& r = *result_;
            c["selected_method"] = r.method;
            c["exactness"] = r.exact ? "exact" : "approximate";
            c["fallback_reason"] = detail::opt_json(r.fallback_reason);
            if (r.method == "dec.source" || r.method == "marked.thinning") {
                nlohmann::json u = {"queue-state distributions", "convergence certificate"};
                for (const std::string& name : r.unavailable_clock_phases) u.push_back(name + " phase probabilities");
                for (const std::string& name : r.unavailable_busy_probabilities) u.push_back(name + " busy probability");
                c["unavailable"] = u;
            } else if (r.method == "parallelqbd") {
                c["unavailable"] = {"joint queue-state distribution"};
            } else if (r.traffic && !r.traffic->exact) {
                c["unavailable"] = fitted_unavailable;
            } else {
                c["unavailable"] = nlohmann::json::array();
            }
            if (r.method == "marked.thinning") c["transformations"] = {"visit_thinning", "poisson_feedback_if_needed"};
            if (!r.phase_dependent_routing.empty()) c["transformations"].push_back("mean_service_routing_probabilities");
            if (!r.correlated_service_reset.empty()) c["transformations"].push_back("independent_ph_service");
        }
        return c;
    }
    nlohmann::json get_composition_capabilities() const { return getCompositionCapabilities(); }

    /**
     * Diagnostics, optionally compared with the finite CTMC (`getMAMDiagnostics`).
     * The comparison rows are json objects with the columns of Python's merged
     * frames (`Agent, State, Probability_mam, Probability_ctmc, AbsoluteError`
     * and `Action, Throughput_mam, Throughput_ctmc, AbsoluteError`); a NaN
     * error is an unavailable MAM value.
     */
    nlohmann::json getMAMDiagnostics(bool compare_ctmc = false, std::size_t max_states = 1000) {
        const MamResult& r = ensure_();
        nlohmann::json d = nlohmann::json::object();
        d["method"] = r.method;
        d["exact"] = r.exact;
        d["truncated"] = r.truncated;
        d["residual"] = r.residual;
        d["residual_kind"] = r.residual_kind ? *r.residual_kind : std::string("stationary_balance");
        d["fallback_reason"] = detail::opt_json(r.fallback_reason);
        d["traffic"] = r.traffic ? detail::traffic_json(*r.traffic) : nlohmann::json(nullptr);
        d["approximation"] = detail::opt_json(r.approximation);
        d["converged"] = nullptr;  // no LAL MAM lowering exposes a convergence certificate
        d["phase_dependent_routing"] = r.phase_dependent_routing;
        d["correlated_service_reset"] = r.correlated_service_reset;
        d["unavailable_clock_phases"] = r.unavailable_clock_phases;
        d["unavailable_busy_probabilities"] = r.unavailable_busy_probabilities;
        d["native_time_scale"] = r.native_time_scale ? nlohmann::json(*r.native_time_scale) : nlohmann::json(nullptr);
        d["native_time_scales"] = r.native_time_scales;
        d["poissonised_visit_excess"] = r.poissonised_visit_excess;
        d["native_internal_fitting"] = r.native_internal_fitting;
        if (compare_ctmc) {
            const Model snapshot = model_->model();
            for (const AgentRecord& a : snapshot.agents)
                if (a.unbounded_queue)
                    throw UnsupportedError(ErrorKind("Model"), "CTMC comparison requires a finite composition.");
            const Result reference = solve_composition(snapshot, max_states);
            nlohmann::json states = nlohmann::json::array(), actions = nlohmann::json::array();
            const double nan = std::numeric_limits<double>::quiet_NaN();
            double max_state = nan, max_action = nan;
            long compared_states = 0, missing_states = 0, compared_actions = 0, missing_actions = 0;
            for (const StateRow& m : r.state_table.rows)
                for (const StateRow& c : reference.state_table.rows) {
                    if (m.agent != c.agent || m.state != c.state) continue;
                    const double err = std::fabs(m.probability - c.probability);
                    states.push_back({{"Agent", m.agent}, {"State", m.state}, {"Probability_mam", m.probability},
                                      {"Probability_ctmc", c.probability}, {"AbsoluteError", err}});
                    if (std::isnan(err)) ++missing_states;
                    else {
                        ++compared_states;
                        if (std::isnan(max_state) || err > max_state) max_state = err;
                    }
                }
            for (const ActionRow& m : r.action_table.rows)
                for (const ActionRow& c : reference.action_table.rows) {
                    if (m.action != c.action) continue;
                    const double err = std::fabs(m.throughput - c.throughput);
                    actions.push_back({{"Action", m.action}, {"Throughput_mam", m.throughput},
                                       {"Throughput_ctmc", c.throughput}, {"AbsoluteError", err}});
                    if (std::isnan(err)) ++missing_actions;
                    else {
                        ++compared_actions;
                        if (std::isnan(max_action) || err > max_action) max_action = err;
                    }
                }
            d["ctmc_comparison"] = {{"states", states},
                                    {"actions", actions},
                                    {"max_state_error", max_state},
                                    {"max_action_error", max_action},
                                    {"compared_state_rows", compared_states},
                                    {"unavailable_state_rows", missing_states},
                                    {"compared_action_rows", compared_actions},
                                    {"unavailable_action_rows", missing_actions},
                                    {"reference_states", reference.states.size()}};
        }
        return d;
    }
    nlohmann::json get_mam_diagnostics(bool compare_ctmc = false, std::size_t max_states = 1000) {
        return getMAMDiagnostics(compare_ctmc, max_states);
    }

    /** Queueing-network averages are refused on a composition (`getAvg`). */
    [[noreturn]] void getAvg() const {
        throw UnsupportedError(ErrorKind("Metric"), "Use getAvgTable() and getActTable() for LAL composition results.");
    }

    /** The result container, solving first if needed (`getMAMResult`). */
    const MamResult& getMAMResult() { return ensure_(); }

    /** Replace the Cartesian finite-QBD backend (Python tests monkeypatch it). */
    void setFiniteQBDBackend(FiniteQBDBackend backend) {
        finite_backend_ = std::move(backend);
        reset();
    }

    /**
     * Replace the native `dec.source` solve behind the MAP-network and
     * marked-thinning decompositions (Python tests monkeypatch
     * `SolverMAM.getAvgTable`); an empty function restores the native solver.
     */
    void setNativeDecSourceBackend(NativeDecSourceBackend backend) {
        native_backend_ = std::move(backend);
        reset();
    }

  private:
    const Composition* model_;
    const Composition* original_;
    std::shared_ptr<Composition> lowered_;
    std::map<std::string, std::string> lowered_labels_;
    std::optional<std::string> lowering_reason_;

    /**
     * Embedded LINE networks are lowered to the level and source agents the
     * LAL methods recognize (mam_lowering.h); a network outside that structure
     * is refused by supportsModelMethod.
     */
    void init_lowering_() {
        if (original_->embedded().empty()) return;
        try {
            LoweredComposition lc = lower(*original_);
            lowered_ = std::make_shared<Composition>(lc.composition);
            lowered_labels_ = lc.labels;
            model_ = lowered_.get();
        } catch (const UnsupportedError& exc) {
            lowering_reason_ = exc.what();
        }
    }

    FiniteQBDBackend finite_backend_ = [](const Composition& m, double phases, double states,
                                          const std::optional<std::string>& level) {
        return finite_qbd(m, phases, states, level);
    };
    NativeDecSourceBackend native_backend_;
    std::optional<MamResult> result_;
    std::optional<std::string> signature_;

    std::string key_() const {
        return signature(model_->model()) + "|" + (model_->source_truncated ? "T" : "F") + "|" + options.key();
    }

    const MamResult& ensure_() {
        if (!result_ || !signature_ || *signature_ != key_()) runAnalyzer();
        return *result_;
    }
};

}  // namespace lal
}  // namespace line

#include "line/lang/lal/mam_parallel_qbd.h"

#endif  // LINE_LANG_LAL_SOLVER_MAM_H

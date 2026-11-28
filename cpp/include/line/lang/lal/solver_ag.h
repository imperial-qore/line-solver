/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_SOLVER_AG_H
#define LINE_LANG_LAL_SOLVER_AG_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): SolverAG on a finite composition (the
 * `_lal_composition` arm of Python's SolverAG).
 *
 * The C++ network SolverAG takes a NetworkStruct, so the LAL arm is a separate
 * class, `line::lal::SolverAG`, with Python's method names, option names,
 * refusals, fallback rule and cache rule. A result is recomputed whenever the
 * composition signature, its truncation flag or the options change.
 *
 * Methods (`listLALMethods`, SolverAG's row of doc/line-methods.json restricted
 * to the finite LAL branch): `default`, `inap`, `inaprc`, `ctmc`, `rcat`,
 * `meanfield`, `grouped`. `default` and `ctmc` solve the explicit CTMC bounded
 * by `lal_ctmc_max_states`; on a state-space refusal `default` falls back to
 * `inaprc` when that is structurally supported and to `meanfield` otherwise,
 * then tries the exact RCAT certificate, and `ctmc` re-raises.
 */

#include <functional>
#include <iostream>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "line/lang/lal/ag.h"
#include "line/lang/lal/builder.h"
#include "line/lang/lal/ctmc.h"
#include "line/lang/lal/tables.h"
#include "line/lang/qn/solver_feature_sets.h"

namespace line {
namespace lal {

/** Options of the LAL arm of SolverAG (`SolverAGOptions`). */
struct AGOptions {
    std::string method = "default";
    double tol = 1e-4;
    long max_iter = 100;
    /// bound on the explicit CTMC of `default`/`ctmc`; nullopt is Python's None (dense-storage bound only)
    std::optional<std::size_t> lal_ctmc_max_states = std::size_t(1000);
    std::optional<std::vector<std::vector<std::string>>> groups;
    long group_max_states = 256;

    /** The cache key (Python `repr(self.options)`). */
    std::string key() const {
        std::ostringstream os;
        os << method << '|' << detail::repr_double(tol) << '|' << max_iter << '|'
           << (lal_ctmc_max_states ? std::to_string(*lal_ctmc_max_states) : std::string("None")) << '|'
           << (groups ? nlohmann::json(*groups).dump() : std::string("None")) << '|' << group_max_states;
        return os.str();
    }
};

/**
 * SolverAG on a finite LAL composition. The solver keeps a reference to the
 * composition, as Python does, so agent mutations made after construction are
 * seen by the next query.
 */
class SolverAG {
  public:
    /// The explicit-CTMC backend of `default`/`ctmc` (Python's module-level
    /// `lal_ctmc.solve_composition`); replaceable so a test can force a refusal.
    typedef std::function<Result(const Model&, std::optional<std::size_t>)> CTMCBackend;

    explicit SolverAG(const Composition& model, AGOptions options = AGOptions())
        : options(std::move(options)), model_(&model) {}
    SolverAG(const Composition&&, AGOptions = AGOptions()) = delete;

    AGOptions options;

    static AGOptions defaultOptions() { return AGOptions(); }

    /** Methods available for a finite LAL Composition (`listLALMethods`). */
    static std::vector<std::string> listLALMethods() {
        return {"default", "inap", "inaprc", "ctmc", "rcat", "meanfield", "grouped"};
    }

    /**
     * `listValidMethods`: on a Composition the reference answers
     * `listLALMethods` (SolverAG.m), so this solver, which only takes one,
     * answers the same list.
     */
    static std::vector<std::string> listValidMethods() { return listLALMethods(); }
    static std::vector<std::string> list_valid_methods() { return listValidMethods(); }

    /**
     * `getFeatureSet`, static as in SolverAG.m: the RCAT feature envelope of
     * the network arm, `qn::ag_feature_set`. Every AG method is the same
     * decomposition, so the envelope does not vary by method. A composition is
     * not gated by it; see `supports`.
     */
    static qn::FeatureSet getFeatureSet() { return qn::ag_feature_set("default"); }
    static qn::FeatureSet get_feature_set() { return getFeatureSet(); }

    /**
     * `supports(model)`: a LAL composition has no queueing-network feature set,
     * so the reference answers true (with an empty feature set) and leaves the
     * per-method gate to `supportsModelMethod`. Same convention as the LAL
     * SolverCTMC and SolverSSA.
     */
    static bool supports(const Composition&) { return true; }

    /**
     * `getStruct`: on a Composition the reference returns `model.getStruct()`,
     * the finite CTMC states, generator and labelled event matrices
     * (`Composition::get_struct`, which validates the composition first).
     */
    Compiled getStruct() const { return model_->get_struct(); }
    Compiled get_struct() const { return getStruct(); }

    /** The identity: `default` is gated as itself (`resolveMethod`). */
    std::string resolveMethod() const { return options.method; }

    /** Structural gate for the requested method (`supportsModelMethod`). */
    Support supportsModelMethod(const std::string& method) const {
        const std::vector<std::string> methods = listLALMethods();
        if (std::find(methods.begin(), methods.end(), method) == methods.end()) {
            std::string list;
            for (std::size_t i = 0; i < methods.size(); ++i) list += (i ? ", " : "") + methods[i];
            return {false, "Finite LAL compositions support " + list + "; other RCAT methods are not implemented."};
        }
        Model snapshot;
        try {
            // Every AG LAL path needs finite agents; a support query answers
            // validate_model's refusal (e.g. an unbounded queue) instead of raising it.
            snapshot = model_->model();
            validate_model(snapshot);
        } catch (const Error& exc) {
            return {false, std::string(exc.what())};
        }
        const std::set<std::string> features = model_features(snapshot);
        if (!features.empty() && method != "default" && method != "ctmc")
            // the RCAT, mean-field and grouped paths read the timed finite
            // kernel; the exact CTMC path interprets every extension
            return {false, "SolverAG method " + method + " supports timed hand-declared agents only; the composition "
                           "uses " + detail::join_sorted(features) + " actions (use ctmc)."};
        if (!features.empty() && method == "default") return {true, std::nullopt};
        if (method == "inap" || method == "inaprc" || method == "rcat") {
            const Support s = structural_support(snapshot, method);
            if (s.ok && method == "rcat") return certificate_support(snapshot);
            return s;
        }
        if (method == "grouped") {
            try {
                group_partition(snapshot, options.groups, options.group_max_states);
            } catch (const InputError& exc) {
                return {false, std::string(exc.what())};
            }
        }
        return {true, std::nullopt};
    }

    /** Run the selected method and store the result (`runAnalyzer`). */
    SolverAG& runAnalyzer() {
        std::string method = resolveMethod();
        const Support ok = supportsModelMethod(method);
        if (!ok.ok) throw UnsupportedError(ErrorKind("Method"), *ok.reason);
        const Model snapshot = model_->model();
        const std::string signature = key_();
        std::optional<std::string> fallback_reason;
        AGResult result;
        if (method == "default" || method == "ctmc") {
            try {
                result = AGResult(backend_(snapshot, options.lal_ctmc_max_states));
            } catch (const UnsupportedError& exc) {
                if (method != "default" || exc.id() != "LINE:unsupported:StateSpace") throw;
                if (!model_features(snapshot).empty()) throw;  // no approximate method reads the extended actions
                const bool supported = supportsModelMethod("inaprc").ok;
                fallback_reason = exc.what();
                method = supported ? "inaprc" : "meanfield";
            }
        }
        if (method == "inap" || method == "inaprc" || method == "rcat") {
            try {
                result = rcat_solve(snapshot, options.tol, options.max_iter, method == "rcat" ? "inaprc" : method);
            } catch (const UnsupportedError& exc) {
                if (!fallback_reason) throw;
                throw UnsupportedError(ErrorKind("StateSpace"),
                                       *fallback_reason + " AG decomposition also refused the model: " + exc.what());
            }
            if (!result.converged) warn_("SolverAG LAL " + method + " did not converge within the iteration limit.");
            if (method == "rcat" || fallback_reason) {
                const std::pair<bool, std::string> cert = certify_result(snapshot, result, options.tol);
                if (method == "rcat" && !cert.first)
                    throw UnsupportedError(ErrorKind("ProductForm"),
                                           "RCAT product form could not be certified: " + cert.second);
                if (fallback_reason && !cert.first) result.diagnostics["certificate_reason"] = cert.second;
            }
        }
        if (method == "meanfield") {
            try {
                result = meanfield_solve(snapshot, options.tol, options.max_iter);
            } catch (const UnsupportedError& exc) {
                if (!fallback_reason) throw;
                throw UnsupportedError(ErrorKind("StateSpace"), *fallback_reason +
                                                                    " Mean-field decomposition also refused the model: " +
                                                                    exc.what());
            }
            if (!result.converged) warn_("SolverAG LAL meanfield did not converge within the iteration limit.");
        }
        if (method == "grouped") {
            result = grouped_solve(snapshot, options.groups, options.group_max_states, options.tol, options.max_iter, .5,
                                   model_->source_truncated);
            if (!result.converged) warn_("SolverAG LAL grouped did not converge within the iteration limit.");
        }
        // A flattened LINE import with an explicit cutoff represents that
        // finite truncation, not the original unbounded network.
        result.truncated = model_->source_truncated;
        if (result.truncated && result.exact) {
            result.exact = false;
            result.state_table.attrs.exact = false;
            result.action_table.attrs.exact = false;
        }
        if (method == "ctmc" || (method == "default" && !fallback_reason)) {
            result.exact = !result.truncated;
            result.state_table.attrs.exact = result.exact;
            result.action_table.attrs.exact = result.exact;
        }
        result.fallback_reason = fallback_reason;
        for (TableAttrs* a : {&result.state_table.attrs, &result.action_table.attrs}) {
            a->truncated = result.truncated;
            a->fallback_reason = fallback_reason;
        }
        result_ = std::move(result);
        signature_ = signature;
        return *this;
    }

    /** State probabilities (`getAvgTable`). */
    StateTable getAvgTable() { return ensure_().state_table; }

    /** Steady-state labelled event rates (`getActTable`). */
    ActionTable getActTable() { return ensure_().action_table; }
    ActionTable getActT() { return getActTable(); }
    ActionTable actT() { return getActTable(); }
    ActionTable getActionTable() { return getActTable(); }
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

    /** Throughput of one LAL action (named as in SolverCTMC::getAvgAct). */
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

    /** Queueing-network averages are refused on a general composition (`getAvg`). */
    [[noreturn]] void getAvg() const {
        throw UnsupportedError(ErrorKind("Metric"),
                               "Queueing-network averages are not defined for a general LAL composition; "
                               "use getAvgTable() for state probabilities or getActTable() for event rates.");
    }

    /** The result container, solving first if needed (`getAGResult`). */
    const AGResult& getAGResult() { return ensure_(); }

    /**
     * Diagnostics, optionally with a CTMC comparison (`getAGDiagnostics`).
     * `max_states = nullopt` bounds the comparison CTMC only by the dense
     * storage limit of the LAL CTMC path.
     */
    nlohmann::json getAGDiagnostics(bool compare_ctmc = false, std::optional<std::size_t> max_states = std::nullopt) {
        const AGResult& r = ensure_();
        nlohmann::json diagnostics = r.diagnostics;
        if (diagnostics.empty())
            diagnostics = {{"product_form_certified", false},
                           {"certificate_reason", "The selected method is finite CTMC analysis."}};
        if (compare_ctmc) {
            const std::vector<std::string> ag{"inap", "inaprc", "rcat", "meanfield", "grouped"};
            if (std::find(ag.begin(), ag.end(), r.method) == ag.end())
                throw UnsupportedError(ErrorKind("Method"), "CTMC comparison requires an AG decomposition result.");
            diagnostics["ctmc_comparison"] = compare_with_ctmc(model_->model(), r, max_states);
        }
        return diagnostics;
    }

    /** Replace the explicit-CTMC backend (Python tests monkeypatch it). */
    void setCTMCBackend(CTMCBackend backend) {
        backend_ = std::move(backend);
        signature_.reset();
    }

    /** Warnings raised by the last solves, in order (also written to std::cerr). */
    const std::vector<std::string>& warnings() const { return warnings_; }

  private:
    const Composition* model_;
    CTMCBackend backend_ = [](const Model& m, std::optional<std::size_t> max_states) {
        return solve_composition(m, max_states ? *max_states : 0);
    };
    std::optional<AGResult> result_;
    std::optional<std::string> signature_;
    std::vector<std::string> warnings_;

    std::string key_() const {
        return signature(model_->model()) + "|" + (model_->source_truncated ? "T" : "F") + "|" + options.key();
    }

    const AGResult& ensure_() {
        if (!result_ || !signature_ || *signature_ != key_()) runAnalyzer();
        return *result_;
    }

    void warn_(const std::string& message) {
        warnings_.push_back(message);
        std::cerr << "RuntimeWarning: " << message << std::endl;
    }
};

}  // namespace lal
}  // namespace line

#endif  // LINE_LANG_LAL_SOLVER_AG_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_REDUCED_H
#define LINE_LANG_LAL_MAM_REDUCED_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): the fitted-traffic QBD (`lal_traffic.solve_reduced`).
 *
 * The independent offered streams are fitted (compression or interposition),
 * replaced by one synthetic MMAP agent `_MAMTraffic`, and the reduced
 * two-agent composition is solved by the finite or infinite QBD. Original
 * source phase probabilities and internal transition rates have no generally
 * valid inverse mapping and are reported as NaN: every row of every source
 * agent in the state table, every `<source>._phase` row and any label the
 * reduced composition does not fire in the action table. Callers must treat
 * these NaNs as "not computed", never as zero; `traffic.unavailable` names them.
 */

#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "line/lang/lal/mam_infinite_qbd.h"
#include "line/lang/lal/mam_qbd.h"
#include "line/lang/lal/mam_traffic.h"

namespace line {
namespace lal {

/** Fit the offered streams, then solve the reduced QBD (`solve_reduced`). */
inline MamResult solve_reduced(const Composition& model, const std::string& level_name, const std::string& method,
                               const std::string& compress_method, double fit_time, double fit_tolerance,
                               double max_phases, double max_states, long max_iter = 100, double tol = 1e-4) {
    auto refuse = [](const std::string& message) { return detail::mam_refusal("Model", message); };
    if (!std::isfinite(fit_time) || fit_time <= 0) throw InputError("lal_fit_time must be finite and positive");
    if (!std::isfinite(fit_tolerance) || fit_tolerance < 0)
        throw InputError("lal_fit_tolerance must be finite and nonnegative");
    const Model snapshot = model.model();
    double phase_order = 1.0, local_bytes = 0.0;
    std::size_t label_count = 0;
    for (const AgentRecord& a : snapshot.agents) {
        if (a.name == level_name) continue;
        std::set<std::string> labels;
        for (const Transition& t : a.transitions)
            if (t.role == Role::Active) labels.insert(t.action);
        const double n = static_cast<double>(a.states.size());
        phase_order *= n;
        label_count += labels.size();
        local_bytes += n * n * (2.0 + labels.size()) * 8;
    }
    const bool materialize = phase_order * phase_order * (label_count + 2.0) * 8 <= 32.0 * 1024 * 1024;
    if (method == "compress" && !materialize)
        throw refuse("The original offered MMAP exceeds the 32 MiB compression diagnostics limit; use interposition.");
    if (local_bytes > 32.0 * 1024 * 1024 || label_count > 64)
        throw refuse("The individual offered streams or their mark statistics exceed the fit-diagnostics limit.");
    const std::optional<Traffic> traffic = offered_traffic(snapshot, level_name, materialize);
    if (!traffic)
        throw refuse("Traffic fitting requires independent marked sources synchronized only with the chosen level agent.");
    const std::optional<MarkedMatrices> original = materialize ? traffic->matrices : std::nullopt;
    const TrafficFit fit = fit_traffic(*traffic, original, method, compress_method, fit_time, fit_tolerance);
    const Agent* level_builder = nullptr;
    for (const Agent& a : model.agents())
        if (a.name() == level_name) level_builder = &a;
    if (!level_builder) throw InternalError("solve_reduced: level agent " + level_name + " is not in the composition");
    const std::string synthetic_name = "_MAMTraffic";
    if (snapshot.has_agent(synthetic_name)) throw refuse("Agent name _MAMTraffic is reserved for reduced traffic analysis.");
    NamedMatrices marks;
    for (std::size_t i = 0; i < traffic->marks.size(); ++i) marks.push_back({"mark_" + std::to_string(i), fit.fitted[i + 2]});
    const Agent synthetic = detail::Records::mmap(synthetic_name, fit.fitted[0], marks);
    Composition reduced(std::vector<Agent>{synthetic, *level_builder});
    for (std::size_t i = 0; i < traffic->targets.size(); ++i)
        reduced.synchronize(synthetic.action("mark_" + std::to_string(i)), level_builder->action(traffic->targets[i]));
    MamResult result = level_builder->unbounded_queue()
                           ? infinite_qbd(reduced, max_phases, max_states, level_name, max_iter, tol)
                           : finite_qbd(reduced, max_phases, max_states, level_name);
    std::map<std::string, std::string> label_map;
    for (std::size_t i = 0; i < traffic->marks.size(); ++i)
        label_map[synthetic_name + ".mark_" + std::to_string(i)] = traffic->marks[i];
    std::map<std::string, double> values;
    for (const ActionRow& row : result.action_table.rows) {
        if (row.action == synthetic_name + "._phase") continue;
        auto it = label_map.find(row.action);
        values[it != label_map.end() ? it->second : row.action] = row.throughput;
    }
    ActionTable actions;
    for (const std::string& label : detail::kernel_labels(snapshot)) {
        auto it = values.find(label);
        actions.rows.push_back(ActionRow{label, it != values.end() ? it->second : std::numeric_limits<double>::quiet_NaN()});
    }
    StateTable states;
    for (const AgentRecord& a : snapshot.agents) {
        if (a.name == level_name) {
            for (const StateRow& r : result.state_table.rows)
                if (r.agent == level_name) states.rows.push_back(r);
        } else {
            for (const std::string& s : a.states) states.rows.push_back(StateRow{a.name, s, std::numeric_limits<double>::quiet_NaN()});
        }
    }
    result.action_table = actions;
    result.state_table = states;
    result.exact = false;
    result.truncated = model.source_truncated;
    Traffic t;
    t.kind = "offered";
    t.method = method;
    if (method == "compress") t.compression = compress_method;
    t.feasible = true;
    t.exact = false;
    t.marks = traffic->marks;
    t.original_matrices = original;
    t.original_streams = traffic->streams;
    t.fitted_matrices = fit.fitted;
    t.fit_time = fit_time;
    t.fit_tolerance = fit_tolerance;
    t.original_rates = fit.before_rate;
    t.fitted_rates = fit.after_rate;
    t.original_count_covariance = fit.before_cov;
    t.fitted_count_covariance = fit.after_cov;
    t.rate_error = fit.rate_error;
    t.count_covariance_error = fit.covariance_error;
    t.unavailable = std::string("Original source phase probabilities and internal action throughputs.");
    result.traffic = t;
    for (TableAttrs* at : {&result.state_table.attrs, &result.action_table.attrs}) {
        at->method = result.method;
        at->exact = false;
        at->truncated = result.truncated;
        at->extra["traffic_method"] = method;
        at->extra["fit_time"] = fit_time;
        at->extra["fit_tolerance"] = fit_tolerance;
    }
    return result;
}

}  // namespace lal
}  // namespace line

#endif

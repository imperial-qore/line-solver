/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_LANG_LAL_MAM_MARKED_NETWORK_H
#define LINE_LANG_LAL_MAM_MARKED_NETWORK_H

/**
 * @file
 * @ingroup line_lang
 * LINE Agent Language (LAL): marked-source network decomposition with explicit
 * visit thinning (solver_mam/lal_marked_network.py, method `marked.thinning`).
 *
 * Every station is analysed as a MAP/PH/1 queue fed by the thinned marked
 * sources, solved by the C++ native `dec.source` (`mam::mam_dispatch`).
 */

#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "line/lang/lal/mam_map_network.h"

namespace line {
namespace lal {

/** Visit-thinning decomposition of a recognised MAP network (`lal_marked_network.solve_composition`). */
inline MamResult marked_thinning(const Composition& model, double tol = 1e-4, long max_iter = 100, double max_phases = 64,
                                 const std::string& traffic_method = "auto", const std::string& compress_method = "exponential",
                                 double fit_time = 1.0, double fit_tolerance = .05,
                                 const NativeDecSourceBackend& native_backend = NativeDecSourceBackend()) {
    const Model snapshot = model.model();
    validate_model(snapshot, true);
    const auto rec = recognize_map(snapshot, true);
    if (!rec.first) throw detail::mam_refusal("Model", rec.second);
    const MapMatch& m = *rec.first;
    double source_bytes = 0.0;
    std::size_t mark_total = 0;
    for (std::size_t a : m.sources) {
        const AgentRecord& s = snapshot.agents[a];
        const double n = static_cast<double>(s.states.size());
        source_bytes += n * n * (m.marks.at(s.name).size() + 2.0) * 8;
        mark_total += m.marks.at(s.name).size();
    }
    if (m.queues.size() > 100 || mark_total > 64 || source_bytes > 32.0 * 1024 * 1024)
        throw detail::mam_refusal("StateSpace", "Marked network exceeds its queue or mark limit.");
    const std::size_t count = m.queues.size();
    std::map<std::string, std::size_t> qidx;
    for (std::size_t i = 0; i < count; ++i) qidx[snapshot.agents[m.queues[i]].name] = i;
    const Matrix<double> routing = detail::map_routing(snapshot, m, qidx);
    if (detail::spectral_radius_nonneg(routing) >= 1 - 1e-12)
        throw detail::mam_refusal("Stability", "Marked network routing must be open.");
    Matrix<double> visits(count, count, 0.0);
    try {
        Matrix<double> lu(count, count, 0.0);
        for (std::size_t i = 0; i < count; ++i)
            for (std::size_t j = 0; j < count; ++j) lu(i, j) = (i == j ? 1.0 : 0.0) - routing(i, j);
        const std::vector<std::size_t> piv = lu_factor(lu);
        for (std::size_t col = 0; col < count; ++col) {
            std::vector<double> b(count, 0.0);
            b[col] = 1.0;
            lu_solve(lu, piv, b);
            for (std::size_t i = 0; i < count; ++i) visits(i, col) = b[i];
        }
    } catch (const NumericError&) {
        throw detail::mam_refusal("Numerical", "Marked network visit equations are singular.");
    }
    struct Stream {
        std::size_t agent;
        Matrix<double> d0;
        std::vector<std::pair<std::string, Matrix<double>>> marked;
    };
    std::vector<Stream> streams;
    std::map<std::string, std::vector<double>> distributions;
    std::map<std::string, double> action_rates;
    for (std::size_t a : m.sources) {
        const AgentRecord& source = snapshot.agents[a];
        const std::vector<std::string>& marks = m.marks.at(source.name);
        const double n = static_cast<double>(source.states.size());
        if (n * n * (marks.size() + 2.0) * 8 > 32.0 * 1024 * 1024)
            throw detail::mam_refusal("StateSpace", "Marked source exceeds the storage limit.");
        std::vector<double> phase_reward;
        const MarkedMatrices stream = detail::source_stream(source, marks, phase_reward);
        const Matrix<double> generator = detail::add(stream[0], stream[1]);
        if (detail::strong_count_positive(generator) != 1)
            throw detail::mam_refusal("Model", "Marked source phases must be irreducible.");
        const std::vector<double> pi = detail::stationary(generator);
        distributions[source.name] = pi;
        double pr = 0.0;
        for (std::size_t i = 0; i < pi.size(); ++i) pr += pi[i] * phase_reward[i];
        action_rates[source.name + "._phase"] = pr;
        Stream s{a, stream[0], {}};
        for (std::size_t k = 0; k < marks.size(); ++k) {
            const std::vector<double> rs = detail::row_sums(stream[k + 2]);
            double rate = 0.0;
            for (std::size_t i = 0; i < pi.size(); ++i) rate += pi[i] * rs[i];
            action_rates[source.name + "." + marks[k]] = rate;
            s.marked.push_back({marks[k], stream[k + 2]});
        }
        streams.push_back(s);
    }
    std::vector<double> external(count, 0.0);
    for (const Stream& s : streams) {
        const std::string& sname = snapshot.agents[s.agent].name;
        for (const auto& mk : s.marked) external[qidx.at(m.sync.at(Endpoint(sname, mk.first)))] += action_rates[sname + "." + mk.first];
    }
    std::vector<double> rates(count, 0.0);
    for (std::size_t j = 0; j < count; ++j)
        for (std::size_t i = 0; i < count; ++i) rates[j] += visits(i, j) * external[i];
    for (double r : rates)
        if (!std::isfinite(r) || r < -1e-10)
            throw detail::mam_refusal("Numerical", "Marked network traffic equations produced invalid rates.");
    for (double& r : rates) r = std::max(r, 0.0);
    for (std::size_t i = 0; i < count; ++i)
        if (rates[i] <= 0 && m.clocks.count(snapshot.agents[m.queues[i]].name))
            throw detail::mam_refusal("Initial", "A PH station with no arrivals can retain an initial-dependent idle phase.");
    std::vector<double> means(count);
    for (std::size_t i = 0; i < count; ++i) {
        const AgentRecord& q = snapshot.agents[m.queues[i]];
        auto it = m.clocks.find(q.name);
        means[i] = it != m.clocks.end() ? it->second.mean : 1.0 / *q.queue_info->service_rate;
    }
    for (std::size_t i = 0; i < count; ++i)
        if (rates[i] * means[i] >= static_cast<double>(snapshot.agents[m.queues[i]].queue_info->servers) * (1 - 1e-12))
            throw detail::mam_refusal("Stability", "A marked network queue is unstable or critically loaded.");
    QueueTable qt;
    nlohmann::json native_scales = nlohmann::json::object();
    nlohmann::json station_fits = nlohmann::json::array();
    std::vector<std::vector<std::pair<std::string, double>>> feedback_rates;
    for (std::size_t j = 0; j < count; ++j) {
        const AgentRecord& queue = snapshot.agents[m.queues[j]];
        std::vector<MarkedMatrices> inputs;
        std::vector<std::string> labels;
        std::vector<std::pair<std::string, double>> station_feedback;
        for (const Stream& s : streams) {
            const std::string& sname = snapshot.agents[s.agent].name;
            const std::size_t n = s.d0.rows();
            std::vector<double> probabilities;
            for (const auto& mk : s.marked) probabilities.push_back(visits(qidx.at(m.sync.at(Endpoint(sname, mk.first))), j));
            for (double p : probabilities)
                if (p < -1e-10) throw detail::mam_refusal("Numerical", "Marked network produced a negative visit count.");
            std::vector<double> excess;
            double excess_total = 0.0;
            for (std::size_t k = 0; k < s.marked.size(); ++k) {
                const double e = std::max(0.0, probabilities[k] - 1) * action_rates[sname + "." + s.marked[k].first];
                excess.push_back(e);
                excess_total += e;
                if (e > 0) {
                    const std::string label = sname + "." + s.marked[k].first;
                    bool found = false;
                    for (auto& kv : station_feedback)
                        if (kv.first == label) {
                            kv.second = e;
                            found = true;
                        }
                    if (!found) station_feedback.push_back({label, e});
                }
            }
            std::vector<Matrix<double>> kept;
            bool any_positive = false;
            for (std::size_t k = 0; k < s.marked.size(); ++k) {
                const double p = std::max(0.0, std::min(1.0, probabilities[k]));
                Matrix<double> x = detail::scaled(s.marked[k].second, p);
                for (std::size_t i = 0; i < n; ++i) x(i, i) += excess[k];
                for (std::size_t e = 0; e < x.size(); ++e)
                    if (x[e] > 0) any_positive = true;
                kept.push_back(x);
            }
            if (!any_positive) continue;
            Matrix<double> hidden(n, n, 0.0), visible(n, n, 0.0);
            for (std::size_t k = 0; k < s.marked.size(); ++k) {
                const double p = std::max(0.0, std::min(1.0, probabilities[k]));
                hidden = detail::add(hidden, detail::scaled(s.marked[k].second, 1 - p));
                visible = detail::add(visible, kept[k]);
            }
            Matrix<double> d0 = detail::add(s.d0, hidden);
            for (std::size_t i = 0; i < n; ++i) d0(i, i) -= excess_total;
            MarkedMatrices in{d0, visible};
            in.insert(in.end(), kept.begin(), kept.end());
            inputs.push_back(in);
            for (const auto& mk : s.marked) labels.push_back(sname + "." + mk.first);
        }
        feedback_rates.push_back(station_feedback);
        double qlen = 0.0;
        const long servers = queue.queue_info->servers;
        if (inputs.empty() || rates[j] <= 0) {
            station_fits.push_back(nullptr);
            native_scales[queue.name] = nullptr;
        } else {
            double order = 1.0;
            for (const MarkedMatrices& in : inputs) order *= static_cast<double>(in[0].rows());
            std::string selected = traffic_method;
            if (selected == "auto")
                selected = order <= std::min(64.0, max_phases) ? "exact" : (inputs.size() > 1 ? "interpos" : "compress");
            const bool materialize = order * order * (labels.size() + 2.0) * 8 <= 32.0 * 1024 * 1024;
            std::optional<MarkedMatrices> aggregate;
            if (materialize) {
                mam::Mmap<double> combined = detail::to_mmap(inputs[0]);
                for (std::size_t k = 1; k < inputs.size(); ++k) combined = mam::mmap_super(combined, detail::to_mmap(inputs[k]));
                aggregate = detail::from_mmap(combined);
            }
            nlohmann::json fit = nullptr;
            double fitted_rate = rates[j];
            if (selected != "exact") {
                Traffic description;
                description.streams = inputs;
                description.marks = labels;
                const TrafficFit f = fit_traffic(description, aggregate, selected, compress_method, fit_time, fit_tolerance);
                fit = nlohmann::json::object();
                fit["method"] = selected;
                fit["marks"] = labels;
                fit["original_rates"] = f.before_rate;
                fit["fitted_rates"] = f.after_rate;
                fit["original_count_covariance"] = detail::matrix_json(f.before_cov);
                fit["fitted_count_covariance"] = detail::matrix_json(f.after_cov);
                fit["rate_error"] = f.rate_error;
                fit["count_covariance_error"] = f.covariance_error;
                fit["fit_time"] = fit_time;
                fit["fit_tolerance"] = fit_tolerance;
                fitted_rate = detail::sum(f.after_rate);
                aggregate = f.fitted;
            }
            if (!aggregate || static_cast<double>((*aggregate)[0].rows()) > max_phases)
                throw detail::mam_refusal("StateSpace", "A marked station exceeds the phase limit.");
            auto ck = m.clocks.find(queue.name);
            if (ck != m.clocks.end() &&
                static_cast<double>((*aggregate)[0].rows() * snapshot.agents[ck->second.agent].states.size()) > max_phases)
                throw detail::mam_refusal("StateSpace", "A marked MAP/PH station exceeds the phase limit.");
            if (fitted_rate * means[j] >= static_cast<double>(servers) * (1 - 1e-12))
                throw detail::mam_refusal("Stability", "A fitted marked station is unstable.");
            const double service_scale = ck != m.clocks.end() ? detail::max_abs(ck->second.T) : *queue.queue_info->service_rate;
            const double native_scale = std::max({detail::max_abs((*aggregate)[0]), detail::max_abs((*aggregate)[1]), service_scale});
            if (!std::isfinite(native_scale) || native_scale <= 0)
                throw detail::mam_refusal("Numerical", "Marked station has an invalid time scale.");
            native_scales[queue.name] = native_scale;
            std::vector<std::pair<std::optional<std::pair<std::vector<double>, Matrix<double>>>, double>> services;
            if (ck != m.clocks.end())
                services.push_back({std::make_pair(ck->second.alpha, detail::scaled(ck->second.T, 1.0 / native_scale)), 0.0});
            else
                services.push_back({std::nullopt, *queue.queue_info->service_rate / native_scale});
            const auto native = detail::run_native_dec_source(
                native_backend, detail::scaled((*aggregate)[0], 1.0 / native_scale), detail::scaled((*aggregate)[1], 1.0 / native_scale), services,
                std::vector<long>{servers}, Matrix<double>(1, 1, 0.0), 0, "LAL_Marked_Station", "Queue", tol, max_iter, max_phases);
            qlen = native.first[0];
            if (!std::isfinite(qlen) || qlen < 0)
                throw detail::mam_refusal("Numerical", "Marked station decomposition returned invalid queue length.");
            const double native_throughput = native.second[0] * native_scale;
            const double throughput_scale = std::max(std::fabs(fitted_rate), detail::tiny());
            if (!std::isfinite(native_throughput) || std::fabs(native_throughput - fitted_rate) > 1e-6 * throughput_scale)
                throw detail::mam_refusal("Numerical", "Native MAM station did not preserve the fitted traffic rate.");
            station_fits.push_back(fit);
        }
        const double util = rates[j] * means[j] / static_cast<double>(servers);
        const double busy = servers == 1 ? util : std::numeric_limits<double>::quiet_NaN();
        const double response = rates[j] > 0 ? qlen / rates[j] : std::numeric_limits<double>::quiet_NaN();
        qt.rows.push_back(QueueRow{queue.name, qlen, busy, util, rates[j], rates[j], response});
    }
    MamResult res;
    detail::clock_rows_and_rates(snapshot, m, rates, qidx, distributions, action_rates, res.state_table);
    for (const std::string& label : detail::active_labels(snapshot))
        res.action_table.rows.push_back(ActionRow{label, detail::rate_of(action_rates, label)});
    const bool truncated = model.source_truncated;
    for (TableAttrs* at : {&res.state_table.attrs, &res.action_table.attrs, &qt.attrs}) {
        at->method = "marked.thinning";
        at->exact = false;
        at->truncated = truncated;
    }
    double residual = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        double r = rates[i] - external[i];
        for (std::size_t k = 0; k < count; ++k) r -= routing(k, i) * rates[k];
        residual = std::max(residual, std::fabs(r));
    }
    res.method = "marked.thinning";
    res.exact = false;
    res.truncated = truncated;
    res.residual = residual;
    res.queue_measures = qt;
    res.approximation = std::string(
        "Visit thinning ignores queue-induced changes to source correlations and network delays; "
        "visits beyond the first are approximated as independent Poisson events.");
    detail::clock_fidelity(snapshot, m, res);
    for (std::size_t i = 0; i < count; ++i)
        if (snapshot.agents[m.queues[i]].queue_info->servers > 1)
            res.unavailable_busy_probabilities.push_back(snapshot.agents[m.queues[i]].name);
    // Expected visits of a mark beyond the first are clipped from the marked
    // stream and re-injected as independent Poisson traffic (the rate below).
    nlohmann::json excess = nlohmann::json::object();
    std::vector<std::string> excess_order;
    double total = 0.0;
    nlohmann::json feedback_json = nlohmann::json::array();
    for (std::size_t j = 0; j < count; ++j) {
        nlohmann::json station = nlohmann::json::object();
        for (const auto& kv : feedback_rates[j]) station[kv.first] = kv.second;
        feedback_json.push_back(station);
        if (feedback_rates[j].empty()) continue;
        const std::string& qname = snapshot.agents[m.queues[j]].name;
        excess[qname] = station;
        excess_order.push_back(qname);
        for (const auto& kv : feedback_rates[j]) total += kv.second;
    }
    res.poissonised_visit_excess = excess;
    if (!excess_order.empty()) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.6g", total);
        std::string joined;
        for (std::size_t k = 0; k < excess_order.size(); ++k) joined += (k ? ", " : "") + excess_order[k];
        *res.approximation += std::string(" Poissonised visit excess (rate ") + buf + " in total) at: " + joined + ".";
    }
    res.residual_kind = "traffic_balance";
    res.has_converged = false;  // Python reports converged = None
    res.native_internal_fitting = "not exposed by native dec.source";
    res.extra["routing"] = detail::matrix_json(routing);
    res.extra["queue_rates"] = rates;
    res.native_time_scales = native_scales;
    Traffic t;
    t.method = "marked.thinning";
    t.exact = false;
    t.extra["visits"] = detail::matrix_json(visits);
    std::vector<std::string> stations;
    for (std::size_t q : m.queues) stations.push_back(snapshot.agents[q].name);
    t.extra["stations"] = stations;
    t.extra["station_fits"] = station_fits;
    t.extra["feedback_poisson_rates"] = feedback_json;
    t.extra["poissonised_visit_excess"] = excess;
    res.traffic = t;
    return res;
}

}  // namespace lal
}  // namespace line

#endif

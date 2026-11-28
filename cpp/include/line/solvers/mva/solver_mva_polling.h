/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MVA_SOLVER_MVA_POLLING_H
#define LINE_SOLVERS_MVA_SOLVER_MVA_POLLING_H

/**
 * @file
 * @ingroup line_solvers
 * The multiclass open polling analyzer (ladder branch 5).
 *
 * Templated port of `matlab/src/solvers/MVA/solver_mva_polling_analyzer.m`.
 *
 * A polling system is a single server that visits each class's buffer in turn,
 * switching over between them. Each CLASS is a queue of the polling model, and
 * the mean waiting time of every class follows from the pseudo-conservation
 * laws of its discipline: EXHAUSTIVE (serve until the buffer empties), GATED
 * (serve exactly what was present at the visit), 1-limited (one job per visit)
 * and DECREMENTING. The `polling_qsys_*` routines carry those laws; this
 * analyzer builds their two-moment inputs from the arrival, service and
 * switchover distributions and maps the resulting waiting times back onto the
 * per-class [Q,U,R,T] block.
 *
 * SUPPORTED. One server and one polling type: EXHAUSTIVE, GATED,
 * K-limited (the `polling_qsys_1limited` law at K = 1, Fuhrmann's relation
 * `polling_qsys_klimited` for K > 1, default method only) and DECREMENTING
 * (symmetric systems exactly, asymmetric ones by the pseudo-conservation-law
 * approximation), and G-limited with K = 1 (which is 1-limited). A polling table is answered exactly by
 * `polling_qsys_table` for EXHAUSTIVE / GATED with Poisson arrivals; a
 * load-dependent order or a visit timer is refused. `exact` is available only for EXHAUSTIVE / GATED with
 * Poisson arrivals on the polled classes. `polling_reason` is the one gate,
 * read by solver_mva_run_analyzer ahead of the dispatch and again here.
 *
 * Arithmetic: TRANSCENDENTAL. The pseudo-conservation laws are field
 * arithmetic, but the input SCVs come from distribution moments that are only
 * defined at a transcendental T.
 */

#include <cmath>
#include <string>
#include <vector>

#include "line/api/polling/polling_qsys_1limited.h"
#include "line/api/polling/polling_qsys_exhaustive.h"
#include "line/api/polling/polling_qsys_klimited.h"
#include "line/api/polling/polling_qsys_table.h"
#include "line/lang/distribution.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/mva/mva_types.h"

namespace line {
namespace mva {

namespace detail {

/**
 * True where class r has an enabled service at queue station `q` (1-based):
 * the buffers the server visits, in cyclic order. A disabled class (rate NaN
 * or zero) is dropped from the cycle together with its switchover leg, as
 * State.pollingInfo and the JAR/Python analyzers do.
 */
template <class T>
std::vector<std::size_t> polling_polled_classes(const qn::NetworkStruct<T>& L, std::size_t q) {
    std::vector<std::size_t> polled;
    for (std::size_t r = 0; r < L.nclasses; ++r) {
        const double mu = num_traits<T>::to_double(L.rates(q - 1, r));
        const bool disabled = r < L.service[q - 1].size() && L.service[q - 1][r].disabled;
        if (!disabled && !std::isnan(mu) && mu > 0.0) polled.push_back(r);
    }
    return polled;
}

}  // namespace detail

/**
 * Why SolverMVA cannot answer a model holding a POLLING station under
 * `method`, or "" when it can (or there is no polling station).
 *
 * Port of MATLAB `SolverMVA.supportsPolling` and JAR
 * `Solver_mva_polling_analyzer.pollingReason`. A POLLING station is served by
 * the station-time analyzer alone, for an open multiclass Source -> Queue ->
 * Sink system; anywhere else it would reach the AMVA core, which has no polling
 * arm and leaves its wait at zero. The analyzer answers 'default' and 'exact'
 * (an `amva.` prefix is ignored) for one cyclic server and one polling type,
 * K-limited only at K = 1; 'exact' further needs Poisson arrivals on the polled
 * classes and an exhaustive or gated discipline.
 */
template <class T>
std::string polling_reason(const qn::NetworkStruct<T>& L, const std::string& method) {
    using qn::NodeType;
    bool any = false;
    for (const qn::Station<T>& st : L.stations)
        if (st.sched == qn::SchedStrategy::POLLING) any = true;
    if (!any) return "";
    std::string base = method.empty() ? std::string("default") : method;
    if (base.rfind("amva.", 0) == 0) base = base.substr(5);
    int nsrc = 0, nq = 0, nsnk = 0;
    for (const qn::NodeDef& nd : L.nodes) {
        if (nd.nodetype == NodeType::Source) ++nsrc;
        else if (nd.nodetype == NodeType::Queue) ++nq;
        else if (nd.nodetype == NodeType::Sink) ++nsnk;
    }
    const bool shape = L.nof_nodes() == 3 && nsrc == 1 && nq == 1 && nsnk == 1 &&
                       L.nclosedjobs() == 0.0 && L.nclasses > 1;
    if (!shape)
        return "SolverMVA serves a POLLING station only as an open multiclass single-station "
               "system (Source -> Queue -> Sink); use SolverLDES or SolverJMT for this model.";
    if (base != "default" && base != "exact")
        return "the polling analyzer answers 'default' and 'exact' only; the '" + base +
               "' method has no polling arm";
    std::size_t src = 0, q = 0;
    for (std::size_t i = 0; i < L.nstations; ++i) {
        if (L.stations[i].nodetype == NodeType::Source) src = i + 1;
        if (L.stations[i].nodetype == NodeType::Queue) q = i + 1;
    }
    const qn::Station<T>& qst = L.stations[q - 1];
    if (!(std::isfinite(qst.nservers) && std::llround(qst.nservers) == 1))
        return "the polling analyzer models a single cyclic server; this station has more than one server.";
    const std::vector<std::size_t> polled = detail::polling_polled_classes(L, q);
    if (polled.empty() || qst.polling_type.empty())
        return "the polling analyzer requires one polling type, declared for every class the station serves.";
    const lang::PollingType pt = qst.polling_type[0];
    for (std::size_t r : polled)
        if (r >= qst.polling_type.size() || qst.polling_type[r] != pt)
            return "the polling analyzer requires one polling type, declared for every class the station serves.";
    if (qst.polling_order != lang::PollingOrder::CYCLIC)
        return "the polling analyzer has no load-dependent polling order (PollingOrder); use "
               "SolverCTMC, SolverSSA or SolverLDES.";
    if (qst.polling_timer_scope != lang::PollingTimer::NONE)
        return "the polling analyzer has no time-limited visits (PollingTimer); use SolverCTMC, "
               "SolverSSA or SolverLDES.";
    if (!qst.polling_table.empty()) {
        // Exact buffer-occupancy recursion over the table (Eisenberg 1972):
        // exhaustive or gated service with Poisson arrivals.
        bool poisson = true;
        for (std::size_t r : polled)
            if (std::fabs(std::sqrt(num_traits<T>::to_double(L.scv(src - 1, r))) - 1.0) > 1e-8)
                poisson = false;
        if (!(pt == lang::PollingType::EXHAUSTIVE || pt == lang::PollingType::GATED) || !poisson)
            return "the polling-table analyzer requires exhaustive or gated service and Poisson arrivals.";
    }
    // G-limited with K=1 is 1-limited; for K>1 there is no station-time
    // formula, and the K-limited one does not apply since arrivals during the
    // visit are not eligible.
    if (pt == lang::PollingType::GLIMITED && qst.polling_par != 1)
        return "the polling analyzer has no formula for G-limited polling with K>1 (only K=1, "
               "which is 1-limited); use SolverCTMC, SolverSSA or SolverLDES.";
    // polling_qsys_klimited is Fuhrmann's approximation, not exact
    if (base == "exact" && pt == lang::PollingType::KLIMITED && qst.polling_par != 1)
        return "MVA exact method unavailable for K-limited polling with K>1 (only the "
               "approximation in method default).";
    if (base == "exact") {
        bool poisson = true;
        for (std::size_t r : polled)
            if (num_traits<T>::to_double(L.scv(src - 1, r)) != 1.0) poisson = false;
        if (!(poisson && (pt == lang::PollingType::EXHAUSTIVE || pt == lang::PollingType::GATED)))
            return "MVA exact method unavailable for this model.";
    }
    return "";
}

/**
 * The reference's `line_warning` for method 'default' when a polled class has a
 * non-Poisson arrival process (SCV != 1): the station-time formulas use only
 * the arrival rate, so the answer treats it as Poisson. Empty otherwise.
 * Method 'exact' refuses such a model in `polling_reason` instead. This port
 * has no warning channel, so mva_dispatch carries the text on
 * DispatchResult::warning (see the note there).
 */
template <class T>
std::string polling_poisson_warning(const qn::NetworkStruct<T>& L) {
    std::size_t src = 0, q = 0;
    for (std::size_t i = 0; i < L.nstations; ++i) {
        if (L.stations[i].nodetype == qn::NodeType::Source) src = i + 1;
        if (L.stations[i].nodetype == qn::NodeType::Queue) q = i + 1;
    }
    if (src == 0 || q == 0) return "";
    for (std::size_t r : detail::polling_polled_classes(L, q)) {
        const double v = num_traits<T>::to_double(L.scv(src - 1, r));
        if (std::isfinite(v) && std::fabs(v - 1.0) > 1e-8)
            return "The MVA polling analyzer assumes Poisson arrivals, but some classes have a "
                   "non-exponential arrival process (SCV ~= 1). The result treats them as Poisson "
                   "with the same rate; use SolverCTMC, SolverSSA or SolverLDES for an accurate "
                   "solution.";
    }
    return "";
}

/**
 * Port of `solver_mva_polling_analyzer.m`.
 *
 * The station-time formulas of Takagi (1988) read only the arrival rate, the
 * first two service moments and the switchover mean and variance, so those are
 * passed as moments. They are the moments of the LAW, not of the process
 * representation: `convertToMAP` replaces a non-Markovian law by an Erlang fit
 * that matches the SCV only up to its phase cap (Erlang-20 for a Det, so E[S^2]
 * off by 5%), and a Det switchover has no MAP at all.
 */
template <class T>
MvaSolution<T> solver_mva_polling_analyzer(const qn::NetworkStruct<T>& L, const MvaOptions& opt) {
    using qn::NodeType;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)L;
        (void)opt;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_mva_polling_analyzer: the two-moment polling inputs come from distribution "
            "SCVs, which need a transcendental T");
    } else {
    {
        const std::string why = polling_reason(L, opt.method);
        if (!why.empty()) throw UnsupportedError(ErrorKind{"Structure"}, "SolverMVA: " + why);
    }
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const std::size_t M = L.nstations, K = L.nclasses;

    std::size_t src = 0, q = 0;
    for (std::size_t i = 0; i < M; ++i) {
        if (L.stations[i].nodetype == NodeType::Source) src = i + 1;
        if (L.stations[i].nodetype == NodeType::Queue) q = i + 1;
    }
    const qn::Station<T>& qst = L.stations[q - 1];
    const std::size_t qstateful = L.stateful_of_station(q);
    // the queue's visit ratio per class, summed over chains: each open class
    // sits in its own chain, so reading only chain 0 would zero every class but
    // the first
    std::vector<T> Vq(K, zero);
    for (std::size_t c = 0; c < L.nchains; ++c)
        for (std::size_t r = 0; r < K; ++r) Vq[r] += L.visits[c](qstateful - 1, r);

    const std::vector<std::size_t> polled = detail::polling_polled_classes(L, q);
    const std::size_t nP = polled.size();
    polling::PollingMoments<T> pm;
    pm.lambda.assign(nP, zero);
    pm.b.assign(nP, zero);
    pm.b2.assign(nP, zero);
    pm.r.assign(nP, zero);
    pm.delta2.assign(nP, zero);
    const T imm = T(one / num_traits<T>::from_double(GlobalConstants::Immediate));
    for (std::size_t jj = 0; jj < nP; ++jj) {
        const std::size_t r = polled[jj];
        const T mu = L.rates(q - 1, r);
        const T lr = L.rates(src - 1, r);
        pm.lambda[jj] = std::isnan(num_traits<T>::to_double(lr)) ? zero : T(lr * Vq[r]);
        pm.b[jj] = T(one / mu);
        pm.b2[jj] = T(T(one + L.scv(q - 1, r)) / T(mu * mu));
        // Takagi's r_i is the switchover OUT of buffer i; Queue refuses the
        // pairwise (from, to) form at a polling queue, so there is one leg per
        // buffer. An undeclared, Immediate or zero-mean leg is charged as the
        // exponential of rate GlobalConstants.Immediate, because the
        // station-time equations divide by the total switchover time and have
        // no R = 0 limit in this form.
        T so_mean = zero, so_var = zero;
        if (r < qst.switchover.size() && !qst.switchover[r].disabled &&
            !qst.switchover[r].is_immediate()) {
            so_mean = qst.switchover[r].mean;
            so_var = T(qst.switchover[r].scv * so_mean * so_mean);
        }
        const double m = num_traits<T>::to_double(so_mean);
        if (!(m > 0.0) || std::isinf(m)) {
            so_mean = imm;
            so_var = T(imm * imm);
        }
        pm.r[jj] = so_mean;
        pm.delta2[jj] = so_var;
    }

    const lang::PollingType pt = qst.polling_type[polled[0]];
    std::vector<T> Wp;
    if (!qst.polling_table.empty()) {
        // Polling table (polling_reason admits it for exhaustive and gated
        // service only): exact buffer-occupancy solution, with the legs read
        // per table position, the table switchover of that position or else
        // the class switchover of its entry.
        const std::size_t Mt = qst.polling_table.size();
        std::vector<std::size_t> tabjj(Mt);
        std::vector<T> s_mean(Mt), s_var(Mt);
        for (std::size_t t = 0; t < Mt; ++t) {
            const std::size_t cls = qst.polling_table[t] - 1;
            std::size_t jj = 0;
            while (jj < nP && polled[jj] != cls) ++jj;
            if (jj == nP)
                throw InputError(ErrorKind{"Model"},
                                 "solver_mva_polling_analyzer: the polling table lists a class the station does not serve");
            tabjj[t] = jj + 1;
            if (t < qst.polling_table_sw.size() && !qst.polling_table_sw[t].disabled) {
                const lang::Distrib<T>& d = qst.polling_table_sw[t];
                T m = d.is_immediate() ? zero : d.mean;
                T v = d.is_immediate() ? zero : T(d.scv * m * m);
                if (!(num_traits<T>::to_double(m) > 0.0)) {
                    m = imm;
                    v = T(imm * imm);
                }
                s_mean[t] = m;
                s_var[t] = v;
            } else {
                s_mean[t] = pm.r[jj];
                s_var[t] = pm.delta2[jj];
            }
        }
        Wp = polling::polling_qsys_table(pm.lambda, pm.b, pm.b2, tabjj, s_mean, s_var,
                                         pt == lang::PollingType::GATED);
    } else
    switch (pt) {
        case lang::PollingType::EXHAUSTIVE:
            Wp = polling::polling_qsys_exhaustive(pm);
            break;
        case lang::PollingType::GATED:
            Wp = polling::polling_qsys_gated(pm);
            break;
        case lang::PollingType::GLIMITED:
            // polling_reason admits K=1 only, where G-limited and 1-limited coincide
            Wp = polling::polling_qsys_1limited(pm);
            break;
        case lang::PollingType::KLIMITED:
            if (qst.polling_par == 1)
                Wp = polling::polling_qsys_1limited(pm);
            else  // Fuhrmann's k-limited relation (Haverkort eq. 9.27)
                Wp = polling::polling_qsys_klimited(pm, static_cast<long>(qst.polling_par));
            break;
        case lang::PollingType::DECREMENTING:
            Wp = polling::polling_qsys_decrementing(pm);
            break;
        default:
            throw UnsupportedError(ErrorKind{"SchedStrategy_POLLING"},
                                   "solver_mva_polling_analyzer: unsupported polling type");
    }

    // R = W + 1/mu, then scale by the queue's visit ratio, as the reference does
    MvaSolution<T> out;
    out.Q = Matrix<T>(M, K, zero);
    out.U = Matrix<T>(M, K, zero);
    out.R = Matrix<T>(M, K, zero);
    out.Tp = Matrix<T>(M, K, zero);
    out.C.assign(K, zero);
    out.X.assign(K, zero);
    for (std::size_t jj = 0; jj < nP; ++jj) {
        const std::size_t r = polled[jj];
        const T mu = L.rates(q - 1, r);
        const T Rr = T(T(Wp[jj] + T(one / mu)) * Vq[r]);
        out.R(q - 1, r) = Rr;
        out.C[r] = Rr;
        out.Tp(src - 1, r) = pm.lambda[jj];
        out.Tp(q - 1, r) = pm.lambda[jj];
        out.X[r] = pm.lambda[jj];
        out.U(q - 1, r) = T(pm.lambda[jj] / mu);
        out.Q(q - 1, r) = T(pm.lambda[jj] * Rr);
    }
    out.method = "stationtime";
    out.lG = 0.0;
    return out;
    }
}

}  // namespace mva
}  // namespace line

#endif  // LINE_SOLVERS_MVA_SOLVER_MVA_POLLING_H

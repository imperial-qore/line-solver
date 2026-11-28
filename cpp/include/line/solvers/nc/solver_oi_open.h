/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_OI_OPEN_H
#define LINE_SOLVERS_NC_SOLVER_OI_OPEN_H

/**
 * @file
 * @ingroup line_solvers
 * Exact analysis of an OPEN queueing network mixing order-independent (OI)
 * stations with BCMP product-form stations, and the premise check every OI
 * route shares.
 *
 * Ports `solver_oi_open_analyzer.m` and `nc_oi_refusal.m`. Shared by SolverNC
 * (`solver_nc_oi_analyzer`) and SolverMVA (`solver_mva_oi_analyzer`), as in the
 * reference: an open product-form network decomposes station by station and
 * both solvers would otherwise carry the same code under two names. The header
 * depends on nothing NC-specific (only `mva_types.h` and the api layer), which
 * is what lets the MVA dispatch include it.
 *
 * An OI queue is quasi-reversible (Berezner, Kriel, Krzesinski 1995), so with
 * Poisson arrivals and Markov routing the joint law is the product of the
 * isolated station marginals, each fed by its traffic-equation load
 * lambda_ir = lambda_r * V(i,r):
 *   - OI station: `pfqn_oi_open`, exact (saturation recursion) or 'oi.trunc';
 *   - INF: Poisson, Q_ir = lambda_ir / rate_ir;
 *   - c-server PS / LCFS-PR / class-independent-rate FCFS / SIRO: the
 *     load-dependent BCMP station with capacity min(k,c), i.e. the Erlang-C
 *     total queue length split in proportion to the class loads rho_ir.
 * The isolated OI LOSS queue (`qn::is_oi_loss`) is answered by `qsys_oi_loss`
 * under the route label 'oi.loss'.
 *
 * An unstable station follows the getAvg instability convention (open-class
 * QN/RN Inf, UN split to a station total of 1, TN untouched). OI stations are
 * exempt from the runner's own rho test (`cap_unstable_open_stations`), which
 * reads sn.rates, the single-job rate mu([r]) of an OI station, so the decision
 * is taken here from the OI rate itself.
 *
 * Arithmetic: the Erlang-C length, lG and the Inf of an unstable station are
 * transcendental, so the analyzer is guarded on `has_transcendental`; the OI
 * kernels it calls are field arithmetic in T.
 */

#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "line/api/pfqn/pfqn_oi_open.h"
#include "line/api/qsys/qsys_oi_loss.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/mva/mva_types.h"
#include "line/util/error.h"

namespace line {
namespace nc {

namespace detail {

/** The canonical ordered microstate holding n_r jobs of class r (1-based tags). */
inline std::vector<std::size_t> oi_open_microstate(const std::vector<int>& n) {
    std::vector<std::size_t> c;
    for (std::size_t r = 0; r < n.size(); ++r)
        for (int a = 0; a < n[r]; ++a) c.push_back(r + 1);
    return c;
}

/** An OI station's svcRateFun as a function of the per-class count vector. */
template <class T>
std::function<T(const std::vector<int>&)> oi_open_rate(const qn::Station<T>& st) {
    const std::function<T(const std::vector<std::size_t>&)> f = st.svc_rate_fun;
    return [f](const std::vector<int>& n) { return f(oi_open_microstate(n)); };
}

/** Per-class visits normalized to each class's reference station. */
template <class T>
Matrix<T> oi_open_visits(const qn::NetworkStruct<T>& sn) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = sn.nstations, K = sn.nclasses;
    Matrix<T> V(M, K, zero);
    for (std::size_t r = 0; r < K; ++r) {
        std::size_t chain = 0;
        for (std::size_t c = 0; c < sn.nchains; ++c)
            if (sn.chains[c][r]) chain = c + 1;
        if (chain == 0) continue;
        for (std::size_t i = 0; i < M; ++i)
            V(i, r) = sn.visits[chain - 1](sn.stateful_of_station(i + 1) - 1, r);
        const T vref = V(sn.classes[r].refstat - 1, r);
        if (vref > zero)
            for (std::size_t i = 0; i < M; ++i) V(i, r) = T(V(i, r) / vref);
    }
    return V;
}

/** Mean number in an M/M/c queue with offered load a < c, and P(empty), as `oi_erlangc_len`. */
inline void oi_open_erlangc_len(double a, double c, double& Ltot, double& P0) {
    if (a == 0.0) {
        Ltot = 0.0;
        P0 = 1.0;
        return;
    }
    const double la = std::log(std::max(a, std::numeric_limits<double>::min()));
    const int ci = static_cast<int>(c);
    std::vector<double> logterms(static_cast<std::size_t>(ci));
    double mx = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < ci; ++k) {
        logterms[static_cast<std::size_t>(k)] = k * la - std::lgamma(k + 1.0);
        mx = std::max(mx, logterms[static_cast<std::size_t>(k)]);
    }
    const double lastlog = c * la - std::lgamma(c + 1.0) - std::log(1.0 - a / c);
    mx = std::max(mx, lastlog);
    double S = std::exp(lastlog - mx);
    for (double lt : logterms) S += std::exp(lt - mx);
    P0 = std::exp(-mx) / S;
    const double PC = std::exp(lastlog - mx) / S;  // Erlang-C probability of waiting
    Ltot = a + PC * (a / c) / (1.0 - a / c);
}

/**
 * getAvg instability convention for one station row, as `oi_unstable_row`: Inf
 * queue length for the offered classes, utilization split to a station total of 1.
 */
template <class T>
void oi_open_unstable_row(const std::vector<double>& load, Matrix<T>& QN, Matrix<T>& UN,
                          std::size_t i) {
    double s = 0.0;
    for (double v : load) s += v;
    const T inf = num_traits<T>::from_double(std::numeric_limits<double>::infinity());
    for (std::size_t r = 0; r < load.size(); ++r) {
        QN(i, r) = load[r] > 0.0 ? inf : num_traits<T>::from_int(0);
        UN(i, r) = num_traits<T>::from_double(s > 0.0 ? load[r] / s : 0.0);
    }
}

}  // namespace detail

/**
 * Port of `nc_oi_refusal.m`: may the order-independent route ROUTE run on this
 * model? Empty when it may, otherwise the reason it may not.
 *
 *   ROUTE = "oi"   the exact OI routes (closed convolution, open product form,
 *                  mixed closed-lattice tables, isolated loss queue);
 *   ROUTE = "pas"  the importance sampler of the two-station pass-and-swap
 *                  tandem (and an OI model asked for by 'is' or 'sampling').
 */
template <class T>
std::string nc_oi_refusal(const qn::NetworkStruct<T>& sn, const std::string& route = "oi") {
    using qn::SchedStrategy;
    const bool pas = (route == "pas" || route == "PAS");
    const std::string who = pas ? "solver_nc_pas_is" : "solver_nc_oi";
    for (std::size_t c = 0; c < sn.nchains; ++c)
        if (sn.inchain[c].size() > 1) return who + " requires one class per chain (no class switching).";
    bool anyOpen = false;
    for (const qn::JobClass& c : sn.classes)
        if (std::isinf(c.population)) anyOpen = true;
    if (anyOpen) {
        // The exact route serves closed, open and mixed networks (an OI station is
        // quasi-reversible); the sampler places a fixed population and needs a
        // closed one.
        if (pas) return who + " requires a closed queueing network.";
        // A finite buffer at an open OI station makes it a LOSS queue, which is
        // not quasi-reversible: the open product form would silently ignore the
        // cap. Only the total cap and the OPEN classes' caps count: a closed
        // class's class cap defaults to its population and binds nothing. The
        // one exception is the isolated loss queue, which qsys_oi_loss solves.
        if (!qn::is_oi_loss(sn))
            for (std::size_t i = 0; i < sn.nstations; ++i) {
                const SchedStrategy s = sn.stations[i].sched;
                if (s != SchedStrategy::OI && s != SchedStrategy::PAS) continue;
                bool finite = i < sn.cap.size() && std::isfinite(sn.cap[i]);
                if (!finite && i < sn.classcap.size())
                    for (std::size_t r = 0; r < sn.nclasses && r < sn.classcap[i].size(); ++r)
                        if (std::isinf(sn.classes[r].population) && std::isfinite(sn.classcap[i][r]))
                            finite = true;
                if (finite)
                    return who + ": open OI station " + std::to_string(i + 1) +
                           " has a finite buffer, which makes it a loss queue rather than a "
                           "quasi-reversible OI station; only an isolated Source -> OI -> Sink "
                           "loss queue is solved exactly. Remove the cap or use "
                           "SolverCTMC/SolverLDES.";
            }
    }
    for (const qn::NodeDef& nd : sn.nodes)
        if (nd.nodetype == qn::NodeType::Fork)
            return who + " cannot serve a fork-join model: the fork-join transformation carries "
                         "the parallelism as open auxiliary classes, and the order-independent "
                         "routes are stated for a closed network.";
    for (const qn::Station<T>& st : sn.stations)
        if (!st.lldscaling.empty() || static_cast<bool>(st.cdscaling) ||
            static_cast<bool>(st.jdscaling))
            return who + " builds every BCMP station table from the server count and reads no "
                         "load-, class- or joint-dependent rate; declare the dependence through "
                         "the OI rank rate instead.";
    const std::size_t M = sn.nstations;
    for (std::size_t i = 0; i < M; ++i) {
        const SchedStrategy s = sn.stations[i].sched;
        if (s != SchedStrategy::OI && s != SchedStrategy::PAS) continue;
        if (!sn.stations[i].svc_rate_fun)
            return "OI station " + std::to_string(i + 1) +
                   " has no service rate function; set it via setService(@(c) ...).";
    }
    if (pas) {
        if (M != 2)
            return who + " models a two-station pass-and-swap tandem (got " + std::to_string(M) +
                   " stations).";
        const Matrix<T> V = detail::oi_open_visits(sn);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < sn.nclasses; ++r) {
                const double vir = num_traits<T>::to_double(V(i, r));
                if (sn.classes[r].population > 0.0 && std::fabs(vir - 1.0) > 1e-9)
                    return who + " requires unit per-class visits (station " + std::to_string(i + 1) +
                           ", class " + std::to_string(r + 1) + ", V=" + std::to_string(vir) + ").";
            }
    }
    return "";
}

/**
 * Port of the `oi_loss_station` branch of `solver_oi_open_analyzer.m`: the
 * isolated OI loss queue, offered traffic at the Source row, carried traffic at
 * the queue (the M/M/1/K convention of SolverNC's mm1k.loss branch).
 */
template <class T>
mva::MvaSolution<T> solver_oi_loss_station(const qn::NetworkStruct<T>& sn, std::size_t qist) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = sn.nstations, K = sn.nclasses;
    std::size_t src = 0;
    for (std::size_t i = 0; i < M; ++i)
        if (sn.stations[i].nodetype == qn::NodeType::Source) src = i + 1;
    std::vector<T> lam(K, zero);
    for (std::size_t r = 0; r < K; ++r) {
        const double l = num_traits<T>::to_double(sn.rates(src - 1, r));
        if (std::isfinite(l) && l > 0.0) lam[r] = sn.rates(src - 1, r);
    }
    std::vector<double> Kr(K, std::numeric_limits<double>::infinity());
    for (std::size_t r = 0; r < K && r < sn.classcap[qist - 1].size(); ++r)
        Kr[r] = sn.classcap[qist - 1][r];
    const qsys::OiLossResult<T> lr =
        qsys::qsys_oi_loss<T>(lam, detail::oi_open_rate(sn.stations[qist - 1]), sn.cap[qist - 1], Kr);
    double sv = sn.stations[qist - 1].nservers;
    if (!std::isfinite(sv) || sv <= 0.0) sv = 1.0;
    mva::MvaSolution<T> out;
    out.Q = Matrix<T>(M, K, zero);
    out.U = Matrix<T>(M, K, zero);
    out.R = Matrix<T>(M, K, zero);
    out.Tp = Matrix<T>(M, K, zero);
    out.C.assign(K, zero);
    out.X = lr.Xadm;
    for (std::size_t r = 0; r < K; ++r) {
        out.Q(qist - 1, r) = lr.Q[r];
        out.U(qist - 1, r) = T(lr.Usir[r] / num_traits<T>::from_double(sv));
        out.Tp(qist - 1, r) = lr.Xadm[r];
        out.Tp(src - 1, r) = lam[r];
        if (lr.Xadm[r] > zero) out.R(qist - 1, r) = T(lr.Q[r] / lr.Xadm[r]);
        out.C[r] = out.R(qist - 1, r);  // one visit to the queue per job
    }
    out.lG = -num_traits<T>::log_as_double(lr.P0);
    out.iter = 1;
    out.method = "oi.loss";
    return out;
}

/** Return value of oi_open_traffic, mirroring [L, lam] (plus the visits it is built from). */
template <class T>
struct OiOpenTraffic {
    Matrix<T> L;         ///< (M x K) class-r traffic offered to station i, lambda_r * V(i,r)
    std::vector<T> lam;  ///< (K) class-r arrival rate at its Source (0 when not finite and positive)
    Matrix<T> V;         ///< (M x K) visits normalized to each class's reference station
};

/**
 * Port of `oi_open_traffic.m`: the station traffic of an OPEN network. Shared by
 * `solver_oi_open_analyzer` and `solver_oi_open_cdfrespt`.
 */
template <class T>
OiOpenTraffic<T> oi_open_traffic(const qn::NetworkStruct<T>& sn) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t M = sn.nstations, K = sn.nclasses;
    OiOpenTraffic<T> out;
    out.lam.assign(K, zero);
    for (std::size_t r = 0; r < K; ++r) {
        const std::size_t ref = sn.classes[r].refstat;
        const double l = num_traits<T>::to_double(sn.rates(ref - 1, r));
        if (std::isfinite(l) && l > 0.0) out.lam[r] = sn.rates(ref - 1, r);
    }
    out.V = detail::oi_open_visits(sn);
    out.L = Matrix<T>(M, K, zero);
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t r = 0; r < K; ++r) out.L(i, r) = T(out.V(i, r) * out.lam[r]);
    return out;
}

/**
 * Port of `solver_oi_open_analyzer.m`.
 *
 * @param sn  the refreshed struct of a fully OPEN network
 * @param tol the 'oi.trunc' tolerance (the solver's options.tol, as the
 *            reference passes its options struct to pfqn_oi_open)
 * @return the solution; `method` carries the route label ('oi', 'oi.trunc' or 'oi.loss')
 */
template <class T>
mva::MvaSolution<T> solver_oi_open_analyzer(const qn::NetworkStruct<T>& sn, double tol) {
    using qn::SchedStrategy;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)sn;
        (void)tol;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_oi_open_analyzer: the Erlang-C station length, lG = -sum log P0 and the Inf "
            "of an unstable station are transcendental; this backend has no transcendental "
            "arithmetic");
    } else {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t M = sn.nstations, K = sn.nclasses;
        for (const qn::JobClass& c : sn.classes)
            if (!std::isinf(c.population))
                throw UnsupportedError(ErrorKind{"Structure"},
                    "solver_oi_open_analyzer serves open networks only.");
        const std::string why = nc_oi_refusal(sn, "oi");
        if (!why.empty()) throw UnsupportedError(ErrorKind{"Structure"}, why);
        std::size_t qist = 0;
        if (qn::is_oi_loss(sn, &qist)) return solver_oi_loss_station(sn, qist);

        // ---- per-class arrival rate and station traffic lambda_ir ----
        const OiOpenTraffic<T> tr = oi_open_traffic(sn);
        const std::vector<T>& lam = tr.lam;
        const Matrix<T>& V = tr.V;
        const Matrix<T>& L = tr.L;

        pfqn::OiMixedOptions kopt;
        kopt.tol = tol;
        mva::MvaSolution<T> out;
        out.Q = Matrix<T>(M, K, zero);
        out.U = Matrix<T>(M, K, zero);
        out.R = Matrix<T>(M, K, zero);
        out.Tp = Matrix<T>(M, K, zero);
        double lG = 0.0;
        bool trunc = false, anyUnstable = false;
        for (std::size_t i = 0; i < M; ++i) {
            const qn::Station<T>& st = sn.stations[i];
            for (std::size_t r = 0; r < K; ++r) out.Tp(i, r) = L(i, r);
            if (st.nodetype == qn::NodeType::Source) continue;
            double sv = st.nservers;
            if (st.sched == SchedStrategy::OI || st.sched == SchedStrategy::PAS) {
                std::vector<T> li(K, zero);
                for (std::size_t r = 0; r < K; ++r) li[r] = L(i, r);
                const pfqn::OiOpenResult<T> res =
                    pfqn::pfqn_oi_open<T>(li, detail::oi_open_rate(st), kopt);
                if (res.method == "oi.trunc") trunc = true;
                if (!std::isfinite(sv) || sv <= 0.0) sv = 1.0;
                if (res.stable) {
                    for (std::size_t r = 0; r < K; ++r) {
                        out.Q(i, r) = res.Q[r];
                        out.U(i, r) = T(res.Usir[r] / num_traits<T>::from_double(sv));
                    }
                    lG -= num_traits<T>::log_as_double(res.P0);
                } else {
                    anyUnstable = true;
                    std::vector<double> load(K, 0.0);
                    for (std::size_t r = 0; r < K; ++r) load[r] = num_traits<T>::to_double(L(i, r));
                    detail::oi_open_unstable_row(load, out.Q, out.U, i);
                }
            } else if (st.sched == SchedStrategy::INF) {
                for (std::size_t r = 0; r < K; ++r) {
                    const double rate = num_traits<T>::to_double(sn.rates(i, r));
                    T rho = zero;
                    if (std::isfinite(rate) && rate > 0.0) rho = T(L(i, r) / sn.rates(i, r));
                    out.Q(i, r) = rho;
                    out.U(i, r) = rho;
                    lG += num_traits<T>::to_double(rho);
                }
            } else {
                // c-server BCMP station; class-independent FCFS/SIRO already gated.
                std::vector<double> rho(K, 0.0);
                double a = 0.0;
                for (std::size_t r = 0; r < K; ++r) {
                    const double rate = num_traits<T>::to_double(sn.rates(i, r));
                    const double lir = num_traits<T>::to_double(L(i, r));
                    if (std::isfinite(rate) && rate > 0.0 && lir > 0.0) rho[r] = lir / rate;
                    if (!std::isfinite(rho[r])) rho[r] = 0.0;
                    a += rho[r];
                }
                if (!std::isfinite(sv) || sv <= 0.0) sv = 1.0;
                if (a >= sv) {
                    anyUnstable = true;
                    detail::oi_open_unstable_row(rho, out.Q, out.U, i);
                    continue;
                }
                double Ltot = 0.0, P0 = 1.0;
                detail::oi_open_erlangc_len(a, sv, Ltot, P0);
                for (std::size_t r = 0; r < K; ++r) {
                    if (a > 0.0) out.Q(i, r) = num_traits<T>::from_double(Ltot * rho[r] / a);
                    out.U(i, r) = num_traits<T>::from_double(rho[r] / sv);
                }
                lG -= std::log(P0);
            }
        }
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r)
                if (out.Tp(i, r) > zero) out.R(i, r) = T(out.Q(i, r) / out.Tp(i, r));
        // per-class system response time: the visit-weighted sum of the
        // per-visit response times (visits normalized to the Source)
        out.C.assign(K, zero);
        for (std::size_t r = 0; r < K; ++r)
            for (std::size_t i = 0; i < M; ++i)
                if (sn.stations[i].nodetype != qn::NodeType::Source && V(i, r) > zero)
                    out.C[r] += T(out.R(i, r) * V(i, r));
        out.X = lam;
        out.lG = anyUnstable ? std::numeric_limits<double>::infinity() : lG;
        out.iter = 1;
        out.method = trunc ? "oi.trunc" : "oi";
        return out;
    }
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_OI_OPEN_H

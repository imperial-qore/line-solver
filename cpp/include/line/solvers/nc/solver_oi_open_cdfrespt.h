/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_OI_OPEN_CDFRESPT_H
#define LINE_SOLVERS_NC_SOLVER_OI_OPEN_CDFRESPT_H

/**
 * @file
 * @ingroup line_solvers
 * Per-visit response-time distributions of an OPEN network of order-independent
 * (OI) and BCMP stations: the getCdfRespT route of SolverNC for the models
 * `solver_oi_open_analyzer` solves.
 *
 * Port of `solver_oi_open_cdfrespt.m`. Every station is quasi-reversible, so in
 * an open network it sees Poisson traffic of rate lambda_ir and its sojourn-time
 * law is that of the isolated station:
 *   - OI station whose rate is a NESTED collaborative pool: the phase-type law
 *     of `pfqn_oi_respt` (Gardner, Righter 2020, Thm 4.5);
 *   - INF: the service law;
 *   - c-server FCFS with a class-independent exponential rate mu: the M/M/c
 *     sojourn, Exp(mu) plus an Erlang-C-weighted Exp(c*mu - lambda), as a
 *     2-phase PH.
 * Anything else is refused by name (UnsupportedError, kind "Analysis", the
 * reference's LINE:unsupported:Analysis): no response-time theorem is known for
 * a general OI rate, PS, LCFS-PR or SIRO companions have no phase-type sojourn
 * law of this form, and the OI loss queue and unstable stations have no
 * stationary Poisson-fed sojourn. A model `nc_oi_refusal` rejects raises with
 * kind "Structure", as the reference's LINE:unsupported:Structure.
 *
 * RD[i][r] is [F(t) t] on a common logarithmic grid of 100 points spanning two
 * decades below to one above the largest mean sojourn; Source rows and classes
 * with no traffic at a station are empty.
 *
 * ARITHMETIC. map_cdf and the grid are transcendental, so a non-transcendental
 * backend is refused by name.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/mam/map_cdf.h"
#include "line/api/mam/map_moment.h"
#include "line/api/pfqn/pfqn_oi_respt.h"
#include "line/lang/distribution.h"
#include "line/lang/lang_types.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/nc/solver_oi_open.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace nc {

/** Return value of solver_oi_open_cdfrespt: RD{ist,r} = [F(t) t] and the shared grid. */
template <class T>
struct OiOpenCdfRespT {
    std::vector<std::vector<Matrix<T> > > RD;
    std::vector<T> tset;
};

namespace detail {

/** Erlang-C probability of waiting in an M/M/c queue with offered load a < c, as `erlang_c`. */
inline double oi_open_erlang_c(double a, double c) {
    if (a <= 0.0) return 0.0;
    const int ci = static_cast<int>(c);
    std::vector<double> logterms(static_cast<std::size_t>(ci));
    double mx = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < ci; ++k) {
        logterms[static_cast<std::size_t>(k)] = k * std::log(a) - std::lgamma(k + 1.0);
        mx = std::max(mx, logterms[static_cast<std::size_t>(k)]);
    }
    const double lastlog = c * std::log(a) - std::lgamma(c + 1.0) - std::log(1.0 - a / c);
    mx = std::max(mx, lastlog);
    double S = std::exp(lastlog - mx);
    for (double lt : logterms) S += std::exp(lt - mx);
    return std::exp(lastlog - mx) / S;
}

}  // namespace detail

/**
 * Port of `solver_oi_open_cdfrespt.m`.
 *
 * @param sn  the refreshed struct of a fully OPEN network
 * @param tol the tolerance passed to the saturation search of pfqn_oi_respt
 *            (the solver's options.tol, as the reference passes its options)
 */
template <class T>
OiOpenCdfRespT<T> solver_oi_open_cdfrespt(const qn::NetworkStruct<T>& sn, double tol) {
    using qn::SchedStrategy;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)sn;
        (void)tol;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_oi_open_cdfrespt: the sojourn-time laws are evaluated by a matrix "
            "exponential on a logarithmic time grid; this backend has no transcendental "
            "arithmetic");
    } else {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t M = sn.nstations, K = sn.nclasses;
        for (const qn::JobClass& c : sn.classes)
            if (!std::isinf(c.population))
                throw UnsupportedError(ErrorKind{"Analysis"},
                    "solver_oi_open_cdfrespt serves open networks only.");
        const std::string oiReason = nc_oi_refusal(sn, "oi");
        if (!oiReason.empty()) throw UnsupportedError(ErrorKind{"Structure"}, oiReason);
        if (qn::is_oi_loss(sn))
            throw UnsupportedError(ErrorKind{"Analysis"},
                "getCdfRespT has no exact law for the order-independent LOSS queue; use SolverCTMC "
                "or SolverLDES.");
        const Matrix<T> L = oi_open_traffic(sn).L;
        pfqn::OiMixedOptions kopt;
        kopt.tol = tol;
        std::vector<std::vector<mam::Map<T> > > laws(M, std::vector<mam::Map<T> >(K));
        for (std::size_t i = 0; i < M; ++i) {
            const qn::Station<T>& st = sn.stations[i];
            if (st.nodetype == qn::NodeType::Source) continue;
            const std::string name = st.name;
            if (st.sched == SchedStrategy::OI || st.sched == SchedStrategy::PAS) {
                std::vector<T> li(K, zero);
                for (std::size_t r = 0; r < K; ++r) li[r] = L(i, r);
                const pfqn::OiResptResult<T> ph =
                    pfqn::pfqn_oi_respt<T>(li, detail::oi_open_rate(st), kopt);
                if (!ph.ok) {
                    std::string msg;
                    if (ph.why == "unstable")
                        msg = "station '" + name + "' is unstable, so it has no stationary response time.";
                    else if (ph.why == "not support-only")
                        msg = "the rate of OI station '" + name +
                              "' depends on how many jobs of a class are present; the exact "
                              "response-time law (Gardner, Righter 2020) needs a collaborative server "
                              "pool, whose rate depends only on which classes are present.";
                    else if (ph.why == "not nested")
                        msg = "two classes at OI station '" + name +
                              "' share some but not all servers; the exact response-time law "
                              "(Gardner, Righter 2020) needs a NESTED compatibility structure.";
                    else if (ph.why == "not a pool")
                        msg = "the rate of OI station '" + name +
                              "' is not the rate of a nested collaborative server pool, which the "
                              "exact response-time law (Gardner, Righter 2020) requires.";
                    else
                        msg = "OI station '" + name + "' has more than 16 classes with traffic.";
                    throw UnsupportedError(ErrorKind{"Analysis"},
                        "getCdfRespT: " + msg +
                            " Use SolverCTMC, SolverSSA or SolverLDES for this model.");
                }
                for (std::size_t r = 0; r < K; ++r)
                    if (L(i, r) > zero) laws[i][r] = ph.PH[r];
            } else if (st.sched == SchedStrategy::INF) {
                for (std::size_t r = 0; r < K; ++r)
                    if (L(i, r) > zero) laws[i][r] = lang::dist_to_map(sn.service[i][r]);
            } else if (st.sched == SchedStrategy::FCFS) {
                T a = zero;
                std::size_t rpos = K;  // first class with traffic
                for (std::size_t r = 0; r < K; ++r) {
                    if (!(L(i, r) > zero)) continue;
                    if (rpos == K) rpos = r;
                    const double rate = num_traits<T>::to_double(sn.rates(i, r));
                    if (!std::isfinite(rate) || !(rate > 0.0)) continue;
                    const T rho = T(L(i, r) / sn.rates(i, r));
                    if (std::isfinite(num_traits<T>::to_double(rho))) a += rho;
                }
                double c = st.nservers;
                if (!std::isfinite(c) || c <= 0.0) c = 1.0;
                if (num_traits<T>::to_double(a) >= c)
                    throw UnsupportedError(ErrorKind{"Analysis"},
                        "getCdfRespT: station '" + name +
                            "' is unstable, so it has no stationary response time.");
                if (rpos == K) continue;
                const T mu = sn.rates(i, rpos);  // class-independent, gated by nc_oi_refusal
                const T PC = num_traits<T>::from_double(
                    detail::oi_open_erlang_c(num_traits<T>::to_double(a), c));
                const T cT = num_traits<T>::from_double(c);
                const T gap = T(cT * mu - a * mu);
                mam::Map<T> law;
                law.D0 = Matrix<T>(2, 2, zero);
                law.D0(0, 0) = T(-gap);
                law.D0(0, 1) = gap;
                law.D0(1, 1) = T(-mu);
                const T one = num_traits<T>::from_int(1);
                const T alpha[2] = {PC, T(one - PC)};
                law.D1 = Matrix<T>(2, 2, zero);
                for (std::size_t p = 0; p < 2; ++p) {
                    const T ex = T(-(law.D0(p, 0) + law.D0(p, 1)));
                    for (std::size_t q = 0; q < 2; ++q) law.D1(p, q) = T(ex * alpha[q]);
                }
                for (std::size_t r = rpos; r < K; ++r)
                    if (L(i, r) > zero) laws[i][r] = law;
            } else {
                throw UnsupportedError(ErrorKind{"Analysis"},
                    "getCdfRespT on an open order-independent network supports OI, INF and FCFS "
                    "stations; station '" + name + "' is " + lang::sched_to_text(st.sched) +
                        ". Use SolverCTMC, SolverSSA or SolverLDES for this model.");
            }
        }
        // common grid around the largest mean sojourn
        double Tm = 0.0;
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r)
                if (laws[i][r].order() > 0)
                    Tm = std::max(Tm, num_traits<T>::to_double(mam::map_mean(laws[i][r])));
        OiOpenCdfRespT<T> out;
        out.RD.assign(M, std::vector<Matrix<T> >(K));
        if (!(Tm > 0.0)) return out;
        const std::size_t npts = 100;
        const double lo = std::log10(Tm) - 2.0;
        out.tset.assign(npts, zero);
        for (std::size_t j = 0; j < npts; ++j) {
            const double e = lo + 3.0 * static_cast<double>(j) / static_cast<double>(npts - 1);
            out.tset[j] = num_traits<T>::from_double(std::pow(10.0, e));
        }
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t r = 0; r < K; ++r) {
                if (laws[i][r].order() == 0) continue;
                const std::vector<T> F = mam::map_cdf(laws[i][r], out.tset);
                Matrix<T> A(npts, 2, zero);
                for (std::size_t j = 0; j < npts; ++j) {
                    A(j, 0) = F[j];
                    A(j, 1) = out.tset[j];
                }
                out.RD[i][r] = A;
            }
        return out;
    }
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_OI_OPEN_CDFRESPT_H

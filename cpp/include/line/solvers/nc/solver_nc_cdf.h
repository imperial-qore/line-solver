/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_NC_SOLVER_NC_CDF_H
#define LINE_SOLVERS_NC_SOLVER_NC_CDF_H

/**
 * @file
 * @ingroup line_solvers
 * Port of `@@SolverNC/getCdfRespT.m`, and of its two aliases `getSjrnT` and
 * `sjrnT`.
 *
 * WHAT IT ADDS OVER THE AVERAGE TABLE. `getAvg` reports E[R]; this reports the
 * whole law Pr[R <= t], which is what a percentile or a service-level target
 * needs. The two are not interchangeable: a product-form response time is not
 * exponential, so E[R] does not determine its tail.
 *
 * TWO KINDS OF STATION, TWO DIFFERENT LAWS. At an FCFS queue the sojourn time
 * is the tagged-job passage time through a closed network and comes from
 * `pfqn_stdf` (exact) or `pfqn_stdf_heur` (the `rd` heuristic). At a delay
 * station there is no queueing at all, so the sojourn time IS the service time
 * and the law is the distribution's own CDF, taken through `map_cdf`. The
 * reference computes both and returns them in one station-indexed table.
 *
 * WHY THE TIME GRID IS WHAT IT IS. The reference builds
 * `logspace(log10 T - 2, log10 T + 1, 100)`, where T is sum(N) times the mean
 * service time (averaged over the classes a station serves) at the slowest FCFS
 * station, or a Delay's longest mean service time when that is longer. It is
 * reproduced exactly, because the grid is part of the answer -- the CDF is
 * reported AT these points. The former `logspace(0, 2 log10 T, 100)` started
 * at t = 1 whatever the scale, so a fast system was at CDF ~ 1 on its first
 * point; for T < 1 it ran DOWN to T^2 and at T = 1 it collapsed to a hundred
 * identical points. See `_kb/06-solver-catalog.md` (NC, getCdfRespT).
 *
 * ORDER-INDEPENDENT MODELS (`nc_is_oi_model`) are intercepted first: an open
 * one goes to `solver_oi_open_cdfrespt`, a closed or mixed one is refused
 * (UnsupportedError, kind "Analysis"), as in the reference. Every other
 * fully open model goes to `solver_nc_open_cdfrespt` (exact per-visit laws of
 * an open product-form network, or a refusal by name).
 *
 * REFUSED, as the reference refuses it: a model with no FCFS station. MATLAB
 * warns and returns an empty cell array, which reads as a completed analysis
 * with no data; this throws instead.
 *
 * ARITHMETIC. `pfqn_stdf` and `map_cdf` are transcendental, and the grid itself
 * is a `logspace`, so a non-transcendental backend is refused by name.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "line/api/mam/map_cdf.h"
#include "line/api/pfqn/pfqn_stdf.h"
#include "line/api/pfqn/pfqn_stdf_heur.h"
#include "line/lang/distribution.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/nc/nc_types.h"
#include "line/solvers/nc/sn_pf_params.h"
#include "line/solvers/nc/solver_nc_oi.h"
#include "line/solvers/nc/solver_oi_open_cdfrespt.h"
#include "line/solvers/nc/solver_nc_open_cdfrespt.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace nc {

/**
 * The response-time distributions, station by class.
 *
 * `RD[i][r]` is a two-column matrix whose first column is F(t) and whose second
 * is t, which is the shape `setDistribResults` stores in the reference. An
 * empty entry means the station-class pair has no law (a Queue that is not
 * FCFS, or a class the station does not serve).
 */
template <class T>
struct CdfRespTResult {
    std::vector<std::vector<Matrix<T>>> RD;
    std::vector<T> tset;  ///< the shared evaluation grid
    /**
     * Non-empty when the reference WARNS AND RETURNS EMPTY rather than
     * computing: today only "applies only to FCFS nodes". `RD` is then empty,
     * which a caller can test by size -- unlike the zero table the
     * normalizing-constant path returns when a method declines a model.
     */
    std::string warning;
};

/**
 * Port of `@@SolverNC/getCdfRespT.m`.
 *
 * @param sn  the refreshed struct
 * @param opt solver controls; `opt.cdf_algorithm` selects 'exact' or 'rd'
 */
template <class T>
CdfRespTResult<T> solver_nc_cdf_respt(const qn::NetworkStruct<T>& sn, const NcSolverOptions& opt) {
    CdfRespTResult<T> out;
    if constexpr (!num_traits<T>::has_transcendental) {
        (void)sn;
        (void)opt;
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_nc_cdf_respt: the sojourn-time law is evaluated on a logarithmic time grid "
            "and inverts a generating function; it needs transcendental arithmetic");
    } else {
        const T zero = num_traits<T>::from_int(0);
        const std::size_t M = sn.nstations, R = sn.nclasses;

        // Order-independent models take their own route, as `getCdfRespT.m`
        // since Phase 3 of the OI work: an open OI network has exact per-visit
        // laws (solver_oi_open_cdfrespt, Gardner-Righter for nested
        // collaborative pools); a closed or mixed one has no known
        // response-time law, and the FCFS tagged-job passage below would
        // silently treat its OI stations as something they are not. The
        // config algorithm ('exact'/'rd') selects between passage-time
        // inversions and is not read on this route.
        if (nc_is_oi_model(sn)) {
            for (const qn::JobClass& c : sn.classes)
                if (!std::isinf(c.population))
                    throw UnsupportedError(ErrorKind{"Analysis"},
                        "getCdfRespT has no exact law for a closed or mixed network with "
                        "order-independent stations; use SolverCTMC, SolverSSA or SolverLDES for "
                        "this model.");
            OiOpenCdfRespT<T> oi = solver_oi_open_cdfrespt(sn, opt.tol);
            out.RD = oi.RD;
            out.tset = oi.tset;
            return out;
        }
        // Every other open network takes the open product-form route
        // (`solver_nc_open_cdfrespt.m`): exact per-visit laws at FCFS and INF
        // stations, and at single-server PS and LCFS-PR stations that no route
        // feeds back to; anything outside product form is refused by name
        // there. The tagged-job passage below is defined on a closed network.
        {
            bool allOpen = true;
            for (const qn::JobClass& c : sn.classes)
                if (!std::isinf(c.population)) allOpen = false;
            if (allOpen) {
                OiOpenCdfRespT<T> op = solver_nc_open_cdfrespt(sn);
                out.RD = op.RD;
                out.tset = op.tset;
                return out;
            }
        }

        if (opt.cdf_algorithm != "exact" && opt.cdf_algorithm != "rd")
            throw UnsupportedError(ErrorKind{"Option"}, "solver_nc_cdf_respt: config.algorithm '" + opt.cdf_algorithm +
                                   "' is unsupported; use 'exact' (pfqn_stdf) or 'rd' "
                                   "(pfqn_stdf_heur)");

        // The reference indexes fcfsNodes into the rows of the NON-DELAY
        // stations and fcfsNodeIds into all stations; both are kept, because
        // pfqn_stdf is given the queueing rows only while the result is
        // reported against the full station list.
        std::vector<std::size_t> fcfsStations, delayStations;
        for (std::size_t i = 0; i < M; ++i) {
            if (sn.stations[i].sched == qn::SchedStrategy::INF) {
                delayStations.push_back(i + 1);
            } else if (sn.stations[i].sched == qn::SchedStrategy::FCFS) {
                fcfsStations.push_back(i + 1);
            }
        }
        if (fcfsStations.empty()) {
            // ALIGNED TO MATLAB (the empty-result ruling of 2026-07-25, register
            // row N1 in a second shape). `getCdfRespT.m:44-45` warns
            // "getCdfRespT applies only to FCFS nodes" and RETURNS with RD = {},
            // never calling setDistribResults. This returns the same empty
            // result rather than throwing. It is less lossy than N1's zero
            // table: a caller can detect an empty result by SIZE, where a table
            // of zeros is indistinguishable from a model that holds no jobs.
            out.warning = "getCdfRespT applies only to FCFS nodes.";
            return out;
        }
        for (double n : sn.njobs())
            if (!std::isfinite(n))
                throw UnsupportedError(ErrorKind{"OpenClass"},
                    "solver_nc_cdf_respt: the tagged-job sojourn-time law is defined on a CLOSED "
                    "network; this model has an open class");

        const PfParams<T> pf = sn_get_product_form_params(sn);

        // The FCFS stations in the index space of the NON-DELAY stations, which
        // is `fcfsNodes` in the reference and is what pfqn_stdf wants: the rows
        // of D are the Queue nodes, and on a closed model the non-delay
        // stations are exactly those.
        std::vector<std::size_t> fcfsNonDelayPos;
        {
            std::size_t pos = 0;
            for (std::size_t i = 0; i < M; ++i) {
                if (sn.stations[i].sched == qn::SchedStrategy::INF) continue;
                ++pos;
                if (sn.stations[i].sched == qn::SchedStrategy::FCFS) fcfsNonDelayPos.push_back(pos);
            }
        }

        // T is the time scale of a sojourn, as `getCdfRespT.m` computes it since
        // 2026-10-16: sum(N) times the mean (over the classes the station serves)
        // of 1/rate, at the slowest FCFS station; a Delay's own longest mean
        // service when that is longer, since its CDF is reported on the same
        // grid. MATLAB reads a disabled pair as NaN: `mean(...,2,'omitnan')`
        // skips it and `max` ignores a row that is NaN throughout.
        double Nsum = 0.0;
        for (double n : sn.njobs()) Nsum += n;
        double Tmax = 0.0;
        bool anyRow = false;
        for (std::size_t ist : fcfsStations) {
            double acc = 0.0;
            std::size_t cnt = 0;
            for (std::size_t r = 0; r < R; ++r) {
                if (sn.disabled[ist - 1][r]) continue;
                acc += 1.0 / num_traits<T>::to_double(sn.rates(ist - 1, r));
                ++cnt;
            }
            if (cnt == 0) continue;
            const double v = Nsum * acc / static_cast<double>(cnt);
            if (!anyRow || v > Tmax) Tmax = v;
            anyRow = true;
        }
        for (std::size_t ist : delayStations)
            for (std::size_t r = 0; r < R; ++r) {
                if (sn.disabled[ist - 1][r]) continue;
                const double v = 1.0 / num_traits<T>::to_double(sn.rates(ist - 1, r));
                if (!anyRow || v > Tmax) Tmax = v;
                anyRow = true;
            }
        if (!anyRow || !(Tmax > 0.0) || !std::isfinite(Tmax))
            throw NumericError(ErrorKind{"Degenerate"},
                "solver_nc_cdf_respt: the time grid has no scale; every FCFS station's service "
                "rate is undefined or non-positive");

        // logspace(log10(T)-2, log10(T)+1, 100): two decades below T, one above.
        const std::size_t npts = 100;
        const double lo = std::log10(Tmax) - 2.0;
        out.tset.assign(npts, zero);
        for (std::size_t j = 0; j < npts; ++j) {
            const double e = lo + 3.0 * static_cast<double>(j) / static_cast<double>(npts - 1);
            out.tset[j] = num_traits<T>::from_double(std::pow(10.0, e));
        }

        // pfqn_stdf wants the FCFS stations as 0-based indices into the ROWS OF
        // D, which are the Queue nodes. On a closed model the non-delay
        // stations ARE the queues, so the reference's `fcfsNodes` is already in
        // that space and only needs rebasing to zero.
        std::vector<std::size_t> fcfsRows;
        for (std::size_t pos : fcfsNonDelayPos) {
            if (pos > pf.queue_stations.size())
                throw UnsupportedError(ErrorKind{"SchedStrategy_FCFS"},
                    "solver_nc_cdf_respt: an FCFS station has no row in the product-form demand "
                    "matrix; the model has a non-Queue, non-Delay station between them");
            fcfsRows.push_back(pos - 1);
        }
        Matrix<T> rates(pf.queue_stations.size(), R, zero);
        for (std::size_t i = 0; i < pf.queue_stations.size(); ++i)
            for (std::size_t r = 0; r < R; ++r)
                if (!sn.disabled[pf.queue_stations[i] - 1][r])
                    rates(i, r) = sn.rates(pf.queue_stations[i] - 1, r);

        std::vector<int> N(R, 0);
        for (std::size_t r = 0; r < R; ++r)
            N[r] = static_cast<int>(std::llround(pf.N[r]));

        // pfqn_stdf takes integer server counts; an infinite one cannot appear
        // here because every row of D is a Queue node.
        std::vector<int> S(pf.S.size(), 1);
        for (std::size_t i = 0; i < pf.S.size(); ++i) {
            if (!std::isfinite(pf.S[i]))
                throw UnsupportedError(ErrorKind{"DelayStation"},
                    "solver_nc_cdf_respt: a queueing station has infinitely many servers, which "
                    "the tagged-job passage time cannot represent");
            S[i] = static_cast<int>(std::llround(pf.S[i]));
        }
        const pfqn::StdfResult<T> sd =
            opt.cdf_algorithm == "exact"
                ? pfqn::pfqn_stdf(pf.D, N, pf.Z, S, fcfsRows, rates, out.tset)
                : pfqn::pfqn_stdf_heur(pf.D, N, pf.Z, S, fcfsRows, rates, out.tset);

        out.RD.assign(M, std::vector<Matrix<T>>(R));
        for (std::size_t i = 0; i < fcfsStations.size() && i < sd.RD.size(); ++i)
            for (std::size_t r = 0; r < R && r < sd.RD[i].size(); ++r)
                out.RD[fcfsStations[i] - 1][r] = sd.RD[i][r];

        // A delay station queues for nothing, so its sojourn law is the service
        // distribution itself.
        for (std::size_t ist : delayStations)
            for (std::size_t r = 0; r < R; ++r) {
                if (sn.disabled[ist - 1][r]) continue;
                const std::vector<T> F = mam::map_cdf(
                    lang::dist_to_map(sn.service[ist - 1][r]), out.tset);
                Matrix<T> A(npts, 2, zero);
                for (std::size_t j = 0; j < npts; ++j) {
                    A(j, 0) = F[j];
                    A(j, 1) = out.tset[j];
                }
                out.RD[ist - 1][r] = A;
            }
        return out;
    }
}

/** Port of `@@SolverNC/getSjrnT.m`: an alias of getCdfRespT. */
template <class T>
CdfRespTResult<T> solver_nc_sjrnt(const qn::NetworkStruct<T>& sn, const NcSolverOptions& opt) {
    return solver_nc_cdf_respt(sn, opt);
}

}  // namespace nc
}  // namespace line

#endif  // LINE_SOLVERS_NC_SOLVER_NC_CDF_H

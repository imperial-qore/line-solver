/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_SOLVERS_MAM_SOLVER_MAM_PASSAGE_TIME_H
#define LINE_SOLVERS_MAM_SOLVER_MAM_PASSAGE_TIME_H

/**
 * @file
 * @ingroup line_solvers
 * Port of `solver_mam_passage_time.m`: the response-time (sojourn-time)
 * distribution of a single open queue, which is what `getCdfRespT`,
 * `getSjrnT` / `sjrnT` and the CDF path of `getPerctRespT` return.
 *
 * THE REGIME IS NARROW AND THE REFERENCE SAYS SO. The whole analyzer is inside
 * `if M == 2 && all(isinf(N))`: exactly two stations, a Source and one queue,
 * every class open. Anything else makes MATLAB warn and return with NO result
 * at all -- an empty `RD` that then surfaces as a confusing failure further up.
 * The port refuses by name instead, which is the same information delivered
 * where it can be acted on.
 *
 * TWO ENGINES, chosen by the queue's discipline:
 *
 *  - FCFS / HOL: the sojourn time is a phase-type law read straight out of the
 *    age process (`mmapph1fcfs_stdistr_ph`). The evaluation grid is the
 *    reference's: start at mean + 5 sigma and widen until the CDF is within
 *    FineTol of one, then lay down `num_cdf_pts` points from zero.
 *  - PS with POISSON arrivals and any phase-type service (or class-dependent
 *    exponential rates): the station is one M/G/1-PS queue whose requirement
 *    is the rate-weighted mix of the class laws, and class k's law is Ott's
 *    V(x) averaged over its own requirement (`qsys_mg1_ps` with `tagAlpha`),
 *    exact by PASTA. The grid ends at the first mean + n sigma (n = 10, 20,
 *    ..., 1280) holding 1 - FineTol, linear over the bulk and logarithmic
 *    over the tail beyond mean + 10 sigma.
 *  - PS otherwise: the MAP/M/1-PS sojourn law of `map_m1ps_cdfrespt`, which
 *    returns the COMPLEMENTARY CDF, so the port takes 1 - W_bar as the
 *    reference does. The grid there is 10x the M/M/1-PS mean, and that law
 *    needs exponential service (order-1 subgenerator) and, for several
 *    classes, identical service rates -- both refused by name here.
 *  - A PS station with more than one server is refused: both laws are those
 *    of a single egalitarian server.
 *
 * PRIORITIES: distinct class priorities under HOL reach BUTools'
 * `MMAPPH1NPPR`, and under FCFSPRPRIO `MMAPPH1PRPR` (`mmapph1prio.h`). Neither
 * exports a PH form, so the law is TABULATED as the reference does: one solve
 * for two sojourn moments sizes a shared grid (max over classes of mean +
 * 10 sigma), a second evaluates the CDF on it, with F(0) = 0 prepended since
 * the Erlangization cannot be evaluated at t = 0.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "line/api/mam/map_cdf.h"
#include "line/api/mam/map_m1ps.h"
#include "line/api/mam/map_moment.h"
#include "line/api/mam/map_transform.h"
#include "line/api/mam/mmap_assemble.h"
#include "line/api/mam/mmapph1fcfs.h"
#include "line/api/mam/mmapph1prio.h"
#include "line/api/qsys/qsys_mg1_ps.h"
#include "line/lang/distribution.h"
#include "line/lang/qn/network_struct.h"
#include "line/solvers/mam/mam_types.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace mam {

/** One class's response-time CDF, the reference's `RD{station, class} = [F, X]`. */
template <class T>
struct RespTCdf {
    std::vector<T> F;  ///< CDF values
    std::vector<T> X;  ///< the points they are evaluated at
};

/**
 * Port of `solver_mam_passage_time.m`.
 *
 * @return one entry per class, in class order; the Source contributes none
 *         (the reference leaves `RD{idx_arv,k}` empty)
 */
template <class T>
std::vector<RespTCdf<T>> solver_mam_passage_time(const qn::NetworkStruct<T>& L,
                                                 const MamOptions& opt) {
    if constexpr (!num_traits<T>::has_transcendental) {
        throw UnsupportedError(ErrorKind{"Arithmetic"},
            "solver_mam_passage_time: the sojourn-time law comes from the age process, whose "
            "first-return matrix is a tolerance-terminated Riccati doubling; rerun with "
            "--arith double or --arith real");
    } else {
    using lang::GlobalConstants;
    using lang::SchedStrategy;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const std::size_t M = L.nstations, K = L.nclasses;

    bool allopen = true;
    for (const qn::JobClass& c : L.classes)
        if (!std::isinf(c.population)) allopen = false;
    if (M != 2 || !allopen)
        throw UnsupportedError(ErrorKind{"Topology"},
            "solver_mam_passage_time: the MAM response-time distribution covers a single open "
            "queue only (exactly two stations, a Source and one queue, every class open); this "
            "model has " + std::to_string(M) + " stations" + (allopen ? "" : " and a closed class") +
            ". The reference warns and returns no result at all for it");

    std::size_t src = 0, q = 0;
    for (std::size_t i = 1; i <= M; ++i) {
        if (L.stations[i - 1].sched == SchedStrategy::EXT) src = i;
        else q = i;
    }
    if (src == 0 || q == 0)
        throw UnsupportedError(ErrorKind{"Topology"},
            "solver_mam_passage_time: the model must have a Source and one queueing station");

    const SchedStrategy qs = L.stations[q - 1].sched;
    if (!(qs == SchedStrategy::FCFS || qs == SchedStrategy::HOL ||
          qs == SchedStrategy::FCFSPRPRIO || qs == SchedStrategy::PS))
        throw UnsupportedError(ErrorKind{"SchedStrategy"}, std::string("solver_mam_passage_time: the ") +
                               lang::sched_to_text(qs) +
                               " discipline is not covered; the reference supports FCFS, HOL, "
                               "FCFSPRPRIO and PS only");
    // Priorities select the law only under a priority DISCIPLINE -- a plain
    // FCFS or PS queue serves in arrival or processor order whatever the prio
    // column says, exactly as the other three codebases gate it
    bool prio_distinct = false;
    if (qs == SchedStrategy::HOL || qs == SchedStrategy::FCFSPRPRIO)
        for (std::size_t r = 1; r < K; ++r)
            if (L.classes[r].prio != L.classes[0].prio) prio_distinct = true;

    const std::size_t npts =
        opt.num_cdf_pts > 0 ? opt.num_cdf_pts : static_cast<std::size_t>(100);

    // The arrival MMAP: each class's source process marked as its own class.
    Mmap<T> A;
    {
        std::vector<Mmap<T>> parts;
        for (std::size_t r = 0; r < K; ++r) {
            Mmap<T> m;
            const Map<T> s = lang::dist_to_map(L.service[src - 1][r]);
            m.D0 = s.D0;
            m.D1 = s.D1;
            m.Dc.assign(1, s.D1);
            parts.push_back(m);
        }
        A = parts[0];
        for (std::size_t p = 1; p < parts.size(); ++p)
            A = mmap_super(A, parts[p]);
    }

    std::vector<RespTCdf<T>> out(K);

    if (qs == SchedStrategy::PS && L.stations[q - 1].nservers != 1.0)
        throw UnsupportedError(ErrorKind{"Structure"},
            "solver_mam_passage_time: getCdfRespT on a PS queue needs a single server; this "
            "station has " + std::to_string(static_cast<long long>(L.stations[q - 1].nservers)) + ".");

    if (qs == SchedStrategy::PS) {
        // Route choice: Poisson arrivals (an order-one arrival MMAP) take the
        // exact M/PH/1-PS law whenever MAP/M/1-PS does not already cover the
        // service mix, i.e. a non-exponential class or class-dependent rates.
        std::vector<Map<T>> svk(K);
        bool allexp = true;
        for (std::size_t r = 0; r < K; ++r) {
            svk[r] = lang::dist_to_map(L.service[q - 1][r]);
            if (svk[r].D0.rows() != 1) allexp = false;
        }
        if (allexp)
            for (std::size_t r = 1; r < K; ++r)
                if (std::fabs(num_traits<T>::to_double(svk[r].D0(0, 0)) -
                              num_traits<T>::to_double(svk[0].D0(0, 0))) > GlobalConstants::FineTol)
                    allexp = false;
        if (A.order() == 1 && !allexp) {
            // One M/G/1-PS queue whose requirement is the rate-weighted mix of
            // the class laws. A job of requirement x has the sojourn V(x) of
            // Ott (1984) whatever its class, and by PASTA its class is
            // independent of the state it finds, so class k's law is V(x)
            // averaged over its OWN requirement law.
            std::vector<double> lamk(K, 0.0);
            double lam = 0.0;
            for (std::size_t r = 0; r < K; ++r) {
                lamk[r] = num_traits<T>::to_double(A.Dc[r](0, 0));
                lam += lamk[r];
            }
            std::vector<std::size_t> off(K + 1, 0);
            std::size_t n = 0;
            std::vector<std::vector<double>> pie(K);
            for (std::size_t r = 0; r < K; ++r) {
                off[r] = n;
                if (lamk[r] > 0.0) {
                    const std::vector<T> pr = map_pie(svk[r]);
                    for (const T& v : pr) pie[r].push_back(num_traits<T>::to_double(v));
                    n += svk[r].D0.rows();
                }
            }
            off[K] = n;
            std::vector<double> amix(n, 0.0);
            Matrix<double> Tmix(n, n, 0.0);
            for (std::size_t r = 0; r < K; ++r) {
                if (!(lamk[r] > 0.0)) continue;
                const std::size_t nk = svk[r].D0.rows();
                for (std::size_t i = 0; i < nk; ++i) {
                    amix[off[r] + i] = (lamk[r] / lam) * pie[r][i];
                    for (std::size_t j = 0; j < nk; ++j)
                        Tmix(off[r] + i, off[r] + j) = num_traits<T>::to_double(svk[r].D0(i, j));
                }
            }
            if (npts < 2)
                throw InputError("solver_mam_passage_time: the PS CDF grid needs at least two "
                                 "points, since F(0) = 0 is prepended rather than evaluated");
            for (std::size_t r = 0; r < K; ++r) {
                if (!(lamk[r] > 0.0)) continue;  // no traffic: left empty, as the reference
                qsys::Mg1PsOptions mo;
                mo.tagAlpha.assign(n, 0.0);
                for (std::size_t i = 0; i < pie[r].size(); ++i) mo.tagAlpha[off[r] + i] = pie[r][i];
                const qsys::Mg1PsResult mom = qsys::qsys_mg1_ps(lam, amix, Tmix, mo);
                // A PS sojourn is far from Gaussian when a service phase is
                // slow, so the support grows until it holds 1 - FineTol, from
                // candidate ends mean + n sigma tabulated in one call.
                const double sd = std::sqrt(std::max(mom.varUncond, 0.0));
                qsys::Mg1PsOptions to = mo;
                for (int j = 0; j < 8; ++j)
                    to.t.push_back(mom.meanUncond + 10.0 * std::pow(2.0, j) * sd);
                const qsys::Mg1PsResult tail = qsys::qsys_mg1_ps(lam, amix, Tmix, to);
                std::size_t ipos = 8;
                for (std::size_t j = 0; j < 8; ++j)
                    if (1.0 - tail.cdfUncond[j] <= GlobalConstants::FineTol) { ipos = j; break; }
                if (ipos == 8) {
                    ipos = 7;
                    std::cerr << "[LINE] Warning: the PS response time CDF of class " << (r + 1)
                              << " holds only " << tail.cdfUncond[7]
                              << " of its mass on the computed support.\n";
                }
                const double xmax = to.t[ipos];
                std::vector<double> x(npts, 0.0);
                if (ipos == 0) {
                    for (std::size_t i = 0; i < npts; ++i)
                        x[i] = xmax * static_cast<double>(i) / static_cast<double>(npts - 1);
                } else {
                    // linear over the bulk, logarithmic over the slow tail
                    const std::size_t nlin = (npts + 1) / 2;
                    const double x0 = to.t[0];
                    for (std::size_t i = 0; i < nlin; ++i)
                        x[i] = x0 * static_cast<double>(i) / static_cast<double>(nlin - 1);
                    const std::size_t nlog = npts - nlin + 1;
                    const double l0 = std::log10(x0), l1 = std::log10(xmax);
                    for (std::size_t i = 1; i < nlog; ++i)
                        x[nlin - 1 + i] = std::pow(10.0, l0 + (l1 - l0) * static_cast<double>(i) /
                                                             static_cast<double>(nlog - 1));
                }
                qsys::Mg1PsOptions go = mo;
                go.t.assign(x.begin() + 1, x.end());
                const qsys::Mg1PsResult res = qsys::qsys_mg1_ps(lam, amix, Tmix, go);
                out[r].X.resize(npts);
                out[r].F.resize(npts);
                for (std::size_t i = 0; i < npts; ++i) {
                    out[r].X[i] = num_traits<T>::from_double(x[i]);
                    out[r].F[i] = i == 0 ? zero : num_traits<T>::from_double(res.cdfUncond[i - 1]);
                }
            }
            return out;
        }
        // MAP/M/1-PS: exponential service and, with several classes, one
        // shared rate.
        std::vector<T> mu(K, zero);
        for (std::size_t r = 0; r < K; ++r) {
            const Map<T> sv = lang::dist_to_map(L.service[q - 1][r]);
            if (sv.D0.rows() != 1)
                throw UnsupportedError(ErrorKind{"NonExponential"},
                    "solver_mam_passage_time: a PS queue fed by a non-Poisson MAP requires "
                    "exponential (order-1) service times; with Poisson arrivals any phase-type "
                    "service is solved exactly");
            mu[r] = T(-sv.D0(0, 0));
        }
        for (std::size_t r = 1; r < K; ++r)
            if (std::fabs(num_traits<T>::to_double(mu[r]) - num_traits<T>::to_double(mu[0])) >
                GlobalConstants::FineTol)
                throw UnsupportedError(ErrorKind{"MultiClass"},
                    "solver_mam_passage_time: a multiclass PS queue fed by a non-Poisson MAP "
                    "requires identical exponential service rates; with Poisson arrivals "
                    "class-dependent rates are solved exactly");

        Matrix<T> Dagg(A.order(), A.order(), zero);
        for (std::size_t c = 0; c < A.classes(); ++c)
            for (std::size_t i = 0; i < Dagg.rows(); ++i)
                for (std::size_t j = 0; j < Dagg.cols(); ++j) Dagg(i, j) += A.Dc[c](i, j);
        const T lambda = map_lambda(Map<T>{A.D0, Dagg});
        const T rho = T(lambda / mu[0]);
        if (!(num_traits<T>::to_double(rho) < 1.0))
            throw NumericError(ErrorKind{"Instability"},
                "solver_mam_passage_time: the PS queue is unstable, so it has no sojourn-time "
                "distribution");
        const T mean = T(one / T(mu[0] * T(one - rho)));
        const T xmax = T(mean * num_traits<T>::from_int(10));
        std::vector<T> x(npts, zero);
        for (std::size_t i = 0; i < npts; ++i)
            x[i] = (npts == 1) ? xmax
                               : T(xmax * num_traits<T>::from_double(
                                              static_cast<double>(i) /
                                              static_cast<double>(npts - 1)));
        const MapM1psResult<T> res = map_m1ps_cdfrespt(A.D0, Dagg, mu[0], x);
        for (std::size_t r = 0; r < K; ++r) {
            out[r].X = x;
            out[r].F.resize(npts);
            for (std::size_t i = 0; i < npts; ++i) out[r].F[i] = T(one - res.w_bar[i]);
        }
        return out;
    }

    // FCFS / HOL: the sojourn law is phase-type, straight out of the age process.
    std::vector<PhService<T>> svc(K);
    for (std::size_t r = 0; r < K; ++r) {
        const double ns = L.stations[q - 1].nservers;
        const Map<T> raw = lang::dist_to_map(L.service[q - 1][r]);
        const T target = std::isfinite(ns)
                             ? T(map_mean(raw) / num_traits<T>::from_double(ns))
                             : map_mean(raw);
        const Map<T> sc = map_scale(raw, target);
        svc[r].sigma = map_pie(sc);
        svc[r].S = sc.D0;
    }

    if (prio_distinct) {
        // BUTools orders the marks LOWEST priority first and LINE's lower prio
        // is the higher priority, so the classes go in descending prio; output
        // j belongs to class iK[j].
        std::vector<std::size_t> iK(K);
        for (std::size_t r = 0; r < K; ++r) iK[r] = r;
        std::stable_sort(iK.begin(), iK.end(), [&L](std::size_t a, std::size_t b) {
            return L.classes[a].prio > L.classes[b].prio;
        });
        for (std::size_t j = 1; j < K; ++j)
            if (L.classes[iK[j]].prio == L.classes[iK[j - 1]].prio)
                throw UnsupportedError(ErrorKind{"Priority"},
                    "solver_mam_passage_time: SolverMAM requires either identical priorities or "
                    "all distinct priorities");
        Mmap<T> pa;
        pa.D0 = A.D0;
        pa.D1 = A.D1;
        std::vector<PhService<T>> sl;
        for (std::size_t j = 0; j < K; ++j) {
            pa.Dc.push_back(A.Dc[iK[j]]);
            sl.push_back(svc[iK[j]]);
        }
        const bool pr = (qs == SchedStrategy::FCFSPRPRIO);
        const std::vector<std::vector<T>> moms =
            pr ? mmapph1prpr_stmoms(pa, sl, 2) : mmapph1nppr_stmoms(pa, sl, 2);
        double xmax = 0.0;
        for (std::size_t j = 0; j < K; ++j) {
            const double m1 = num_traits<T>::to_double(moms[j][0]);
            const double m2 = num_traits<T>::to_double(moms[j][1]);
            xmax = std::max(xmax, m1 + 10.0 * std::sqrt(std::max(m2 - m1 * m1, 0.0)));
        }
        std::vector<T> x(npts, zero);
        for (std::size_t i = 0; i < npts; ++i)
            x[i] = (npts == 1) ? num_traits<T>::from_double(xmax)
                               : num_traits<T>::from_double(xmax * static_cast<double>(i) /
                                                            static_cast<double>(npts - 1));
        if (npts < 2)
            throw InputError("solver_mam_passage_time: the priority CDF grid needs at least two "
                             "points, since F(0) = 0 is prepended rather than evaluated");
        const std::vector<T> pts(x.begin() + 1, x.end());
        const std::vector<std::vector<T>> dist =
            pr ? mmapph1prpr_stdistr(pa, sl, pts) : mmapph1nppr_stdistr(pa, sl, pts);
        for (std::size_t j = 0; j < K; ++j) {
            RespTCdf<T>& o = out[iK[j]];
            o.X = x;
            o.F.assign(1, zero);
            o.F.insert(o.F.end(), dist[j].begin(), dist[j].end());
        }
        return out;
    }

    const std::vector<StDistrPh<T>> ph = mmapph1fcfs_stdistr_ph(A, svc);

    for (std::size_t r = 0; r < K; ++r) {
        // Read the PH pair back as the MAP {A, (-A e) alpha} the moment and CDF
        // routines take.
        const std::size_t n = ph[r].A.rows();
        Matrix<T> D1(n, n, zero);
        for (std::size_t i = 0; i < n; ++i) {
            T s = zero;
            for (std::size_t j = 0; j < n; ++j) s += ph[r].A(i, j);
            for (std::size_t j = 0; j < n; ++j) D1(i, j) = T(-s * ph[r].alpha[j]);
        }
        const Map<T> RDph{ph[r].A, D1};
        const T mean = map_mean(RDph);
        const T sigma = num_traits<T>::from_double(
            std::sqrt(num_traits<T>::to_double(map_var(RDph))));
        // Widen until the tail beyond the grid is negligible, as the reference does.
        int nsig = 5;
        for (;;) {
            const T probe = T(mean + num_traits<T>::from_int(nsig) * sigma);
            const std::vector<T> c = map_cdf(RDph, std::vector<T>{probe});
            if (num_traits<T>::to_double(c[0]) >= 1.0 - GlobalConstants::FineTol) break;
            if (++nsig > 1000)
                throw NumericError(ErrorKind{"NonConvergence"},
                    "solver_mam_passage_time: the sojourn-time CDF did not reach one within 1000 "
                    "standard deviations");
        }
        const T xmax = T(mean + num_traits<T>::from_int(nsig) * sigma);
        std::vector<T> x(npts, zero);
        for (std::size_t i = 0; i < npts; ++i)
            x[i] = (npts == 1) ? xmax
                               : T(xmax * num_traits<T>::from_double(
                                              static_cast<double>(i) /
                                              static_cast<double>(npts - 1)));
        out[r].X = x;
        out[r].F = map_cdf(RDph, x);
    }
    return out;
    }  // if constexpr has_transcendental
}

/**
 * Port of the CDF path of `@@SolverMAM/getPerctRespT.m`: linear interpolation of
 * the response-time CDF at the requested percentile levels.
 *
 * Duplicate CDF values are collapsed keeping the LAST, as MATLAB's
 * `unique(probs,'last')` does, so a flat tail interpolates from the largest
 * time carrying that probability rather than the smallest.
 *
 * The FJ_codes branch of the reference is not taken here: it lives in
 * `solver_mam_get_perct_respt`, which reads `solver_mam_fj_percentiles` for a
 * homogeneous fork-join and refuses any other fork-join before calling this.
 */
template <class T>
std::vector<T> mam_percentiles_from_cdf(const RespTCdf<T>& cdf, const std::vector<double>& pcts) {
    const T zero = num_traits<T>::from_int(0);
    if (cdf.F.empty()) throw InputError("mam_percentiles_from_cdf: the CDF is empty");
    std::vector<double> p, t;
    for (std::size_t i = 0; i < cdf.F.size(); ++i) {
        const double fi = num_traits<T>::to_double(cdf.F[i]);
        if (!p.empty() && std::fabs(fi - p.back()) < 1e-15) {
            t.back() = num_traits<T>::to_double(cdf.X[i]);  // keep the LAST
            continue;
        }
        p.push_back(fi);
        t.push_back(num_traits<T>::to_double(cdf.X[i]));
    }
    std::vector<T> out(pcts.size(), zero);
    for (std::size_t k = 0; k < pcts.size(); ++k) {
        // Percentiles above 1 are read as percentages, as the reference does.
        const double want = pcts[k] > 1.0 ? pcts[k] / 100.0 : pcts[k];
        if (p.size() == 1) {
            out[k] = num_traits<T>::from_double(t[0]);
            continue;
        }
        std::size_t lo = 0;
        while (lo + 2 < p.size() && p[lo + 1] < want) ++lo;
        const double denom = p[lo + 1] - p[lo];
        const double frac = (std::fabs(denom) < 1e-300) ? 0.0 : (want - p[lo]) / denom;
        out[k] = num_traits<T>::from_double(t[lo] + frac * (t[lo + 1] - t[lo]));
    }
    return out;
}

}  // namespace mam
}  // namespace line

#endif  // LINE_SOLVERS_MAM_SOLVER_MAM_PASSAGE_TIME_H

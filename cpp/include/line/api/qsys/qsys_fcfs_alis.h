/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_FCFS_ALIS_H
#define LINE_API_QSYS_QSYS_FCFS_ALIS_H

/**
 * @file
 * @ingroup api_qsys
 * Exact steady-state means of an isolated FCFS parallel-server system with
 * job-server compatibilities under Assign Longest Idle Server (ALIS).
 *
 * Templated port of matlab/src/api/qsys/qsys_fcfs_alis.m. C job classes arrive
 * as Poisson streams at rates LAMBDA, M servers serve at rates MU that depend on
 * the server only (exponential, noncollaborative: one server per job), a
 * class-c job may only be served by the servers m with COMPAT(c,m) true, a
 * server that frees up takes the OLDEST waiting job it is compatible with, and
 * an arriving job that finds compatible idle servers starts on the one that has
 * been idle longest.
 *
 * PRODUCT FORM. With the partially aggregated state of Adan and Weiss
 * (Gardner, Righter 2020, Thm 5.2): the idle servers s in the order they became
 * idle, the busy servers b in the arrival order of the jobs they serve, and
 * n_j the number of waiting jobs between the j-th and (j+1)-th job in service,
 *
 *   pi(s, b, n) = G * prod_j alpha_j^{n_j} / mu(b_1..b_j) * prod_j 1/lambda(C(s_1..s_j)),
 *
 * alpha_j = lambda(R(b_1..b_j)) / mu(b_1..b_j), where R(B) are the classes
 * whose compatible servers all lie in B and C(S) the classes compatible with
 * some server of S. Given (s, b) the n_j are independent geometric, and each
 * job of segment j is class c in R(b_1..b_j) with probability
 * lambda_c / lambda(R(b_1..b_j)), which gives the mean waiting counts Qw.
 *
 * PER-CLASS MEANS. The classes of the jobs in service are not part of that
 * state, so the in-service means come from the matching rates X(c,m), the rate
 * at which class-c jobs start service at server m: a completion at b_j hands
 * the server to the first waiting job it is compatible with (scanning the
 * segments i >= j in order, segment i holds none with probability
 * (1 - alpha_i) / (1 - alpha_i q_i), q_i the probability that one of its jobs
 * is incompatible with b_j), and an arrival of class c that finds compatible
 * idle servers starts at the first of them in s. Then E[in service, class c] =
 * sum_m X(c,m) / mu_m and Q = Qw plus that.
 *
 * The system is exact only IN ISOLATION: the noncollaborative ALIS pool has no
 * balance function independent of lambda, so it does not compose into a
 * product-form network. It is the textbook ALIS, which orders individual
 * SERVERS by idle time, NOT HeteroSchedPolicy::ALIS, so no solver route uses it.
 *
 * Cost: two depth-first passes, one over the ordered busy sets and one over the
 * ordered idle sets (about e * M! visits each), joined by complementary bit
 * masks; at most 9 servers with traffic.
 *
 * References: Adan, Weiss (2014), Stochastic Systems 4(1):250-299; Gardner,
 * Righter (2020), Queueing Systems 96:3-51, Sec. 3.2 and 5.1.
 *
 * ARITHMETIC. Field arithmetic, exact under Rational. An UNSTABLE pool reports
 * Q = Qw = Inf and X, U, P0 = NaN, which exist only in floating point: under
 * exact arithmetic that case raises instead.
 */

#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

/** Return value of qsys_fcfs_alis, mirroring [Q, Qw, X, U, P0, stable]. */
template <class T>
struct FcfsAlisResult {
    std::vector<T> Q;    ///< (C) mean number of class-c jobs in the system
    std::vector<T> Qw;   ///< (C) mean number of class-c jobs waiting (not in service)
    Matrix<T> X;         ///< (C x M) matching rates: class-c service starts per unit time at server m
    std::vector<T> U;    ///< (M) probability that server m is busy
    T P0;                ///< probability that the system is empty
    bool stable = true;  ///< false when lambda(A) >= mu(S(A)) for some class subset A
};

namespace detail {

/** The two depth-first passes of qsys_fcfs_alis over the reduced (traffic-only) system. */
template <class T>
struct FcfsAlisDfs {
    struct Seg {
        std::vector<std::size_t> R;  // classes needing only servers in b_1..b_j
        T lr;                        // lambda(R)
        T a;                         // lambda(R) / mu(b_1..b_j)
    };

    std::size_t Cr = 0, Mr = 0, nmask = 0;
    std::vector<T> lam, mus;
    std::vector<std::vector<bool> > A;  // Cr x Mr
    std::vector<std::size_t> smask;     // class c's server set as a bit mask
    T zero, one, thr;
    bool stable = true;

    std::vector<T> WB;                  // nmask: sum over orderings of the busy weight
    std::vector<std::vector<T> > WBq;   // nmask x Cr: ... times the mean waiting count
    std::vector<std::vector<T> > RBq;   // nmask x Cr*Mr: ... times the queue-start rate
    std::vector<T> WI;                  // nmask: sum over orderings of the idle weight
    std::vector<std::vector<T> > RIa;   // nmask x Cr*Mr: ... times the arrival-start rate

    T mu_of(std::size_t mask) const {
        T s = zero;
        for (std::size_t m = 0; m < Mr; ++m)
            if (mask & (std::size_t(1) << m)) s += mus[m];
        return s;
    }

    void busy(const std::vector<std::size_t>& b, std::size_t bmask, const T& wb,
              const std::vector<Seg>& seg) {
        const std::size_t l = b.size();
        if (l > 0) {
            WB[bmask] += wb;
            std::vector<T> qv(Cr, zero);
            for (std::size_t j = 0; j < l; ++j) {
                if (!(seg[j].lr > zero)) continue;
                for (std::size_t c : seg[j].R)
                    qv[c] += T(lam[c] / seg[j].lr * seg[j].a / T(one - seg[j].a));
            }
            for (std::size_t c = 0; c < Cr; ++c) WBq[bmask][c] += T(wb * qv[c]);
            std::vector<T> rv(Cr * Mr, zero);
            for (std::size_t j = 0; j < l; ++j) {
                const std::size_t m = b[j];
                T surv = one;
                for (std::size_t i = j; i < l; ++i) {
                    if (!(seg[i].lr > zero)) continue;
                    std::vector<std::size_t> comp;
                    for (std::size_t c : seg[i].R)
                        if (A[c][m]) comp.push_back(c);
                    if (comp.empty()) continue;
                    T lc = zero;
                    for (std::size_t c : comp) lc += lam[c];
                    const T q = T(one - lc / seg[i].lr);
                    const T pnone = T(T(one - seg[i].a) / T(one - seg[i].a * q));
                    for (std::size_t c : comp)
                        rv[c + Cr * m] += T(mus[m] * surv * T(one - pnone) * lam[c] / lc);
                    surv = T(surv * pnone);
                }
            }
            for (std::size_t k = 0; k < Cr * Mr; ++k) RBq[bmask][k] += T(wb * rv[k]);
        }
        for (std::size_t m = 0; m < Mr; ++m) {
            const std::size_t bit = std::size_t(1) << m;
            if (bmask & bit) continue;
            const std::size_t nm = bmask + bit;
            Seg s;
            s.lr = zero;
            for (std::size_t c = 0; c < Cr; ++c)
                if ((smask[c] & nm) == smask[c]) {
                    s.R.push_back(c);
                    s.lr += lam[c];
                }
            const T muj = mu_of(nm);
            s.a = T(s.lr / muj);
            if (s.a >= thr) {
                stable = false;
                return;
            }
            std::vector<Seg> sg = seg;
            sg.push_back(s);
            std::vector<std::size_t> bb = b;
            bb.push_back(m);
            busy(bb, nm, T(wb / T(muj * T(one - s.a))), sg);
            if (!stable) return;
        }
    }

    void idle(const std::vector<std::size_t>& s, std::size_t smk, const T& wi) {
        if (!s.empty()) {
            WI[smk] += wi;
            for (std::size_t c = 0; c < Cr; ++c)
                for (std::size_t k = 0; k < s.size(); ++k)
                    if (A[c][s[k]]) {
                        RIa[smk][c + Cr * s[k]] += T(wi * lam[c]);
                        break;
                    }
        }
        for (std::size_t m = 0; m < Mr; ++m) {
            const std::size_t bit = std::size_t(1) << m;
            if (smk & bit) continue;
            const std::size_t nm = smk + bit;
            T cover = zero;
            for (std::size_t c = 0; c < Cr; ++c)
                if (smask[c] & nm) cover += lam[c];
            std::vector<std::size_t> ss = s;
            ss.push_back(m);
            idle(ss, nm, T(wi / cover));
        }
    }
};

}  // namespace detail

/**
 * @brief Exact means of the isolated FCFS-ALIS pool.
 *
 * @param lambda (C) arrival rates (>= 0)
 * @param mu     (M) server rates (> 0)
 * @param compat (C x M) compatibility matrix (nonzero = compatible)
 *
 * A class with lambda_c = 0 and a server no class with traffic can use are left
 * out (the server stays idle).
 */
template <class T>
FcfsAlisResult<T> qsys_fcfs_alis(const std::vector<T>& lambda, const std::vector<T>& mu,
                                 const std::vector<std::vector<bool> >& compat) {
    const std::size_t C = lambda.size(), M = mu.size();
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    bool shape = compat.size() == C;
    for (std::size_t c = 0; shape && c < C; ++c) shape = compat[c].size() == M;
    if (!shape)
        throw InputError(ErrorKind{"Argument"}, "qsys_fcfs_alis: compat must be " + std::to_string(C) +
                                                    " x " + std::to_string(M) + " (classes x servers).");
    for (const T& l : lambda)
        if (!std::isfinite(num_traits<T>::to_double(l)) || l < zero)
            throw InputError(ErrorKind{"Argument"}, "qsys_fcfs_alis: lambda must be finite and nonnegative.");
    for (const T& m : mu)
        if (!std::isfinite(num_traits<T>::to_double(m)) || !(m > zero))
            throw InputError(ErrorKind{"Argument"}, "qsys_fcfs_alis: mu must be finite and positive.");

    FcfsAlisResult<T> out;
    out.Q.assign(C, zero);
    out.Qw.assign(C, zero);
    out.X = Matrix<T>(C, M, zero);
    out.U.assign(M, zero);
    out.P0 = one;
    out.stable = true;

    std::vector<std::size_t> cls, srv;
    for (std::size_t c = 0; c < C; ++c)
        if (lambda[c] > zero) cls.push_back(c);
    if (cls.empty()) return out;
    for (std::size_t c : cls) {
        bool any = false;
        for (std::size_t m = 0; m < M; ++m) any = any || compat[c][m];
        if (!any)
            throw InputError(ErrorKind{"Argument"},
                "qsys_fcfs_alis: every class with traffic needs at least one compatible server.");
    }
    for (std::size_t m = 0; m < M; ++m) {
        bool any = false;
        for (std::size_t c : cls) any = any || compat[c][m];
        if (any) srv.push_back(m);
    }
    if (srv.size() > 9)
        throw InputError(ErrorKind{"Argument"},
            "qsys_fcfs_alis: at most 9 servers with traffic are supported (got " +
                std::to_string(srv.size()) + "): the cost grows as M!.");

    detail::FcfsAlisDfs<T> d;
    d.Cr = cls.size();
    d.Mr = srv.size();
    d.nmask = std::size_t(1) << d.Mr;
    d.zero = zero;
    d.one = one;
    d.thr = T(one - num_traits<T>::from_double(1e-14));
    for (std::size_t c : cls) d.lam.push_back(lambda[c]);
    for (std::size_t m : srv) d.mus.push_back(mu[m]);
    d.A.assign(d.Cr, std::vector<bool>(d.Mr, false));
    d.smask.assign(d.Cr, 0);
    for (std::size_t c = 0; c < d.Cr; ++c)
        for (std::size_t m = 0; m < d.Mr; ++m)
            if (compat[cls[c]][srv[m]]) {
                d.A[c][m] = true;
                d.smask[c] |= std::size_t(1) << m;
            }
    const std::size_t CM = d.Cr * d.Mr;

    // ---- busy orderings ----
    d.WB.assign(d.nmask, zero);
    d.WBq.assign(d.nmask, std::vector<T>(d.Cr, zero));
    d.RBq.assign(d.nmask, std::vector<T>(CM, zero));
    d.WB[0] = one;
    d.busy(std::vector<std::size_t>(), 0, one, std::vector<typename detail::FcfsAlisDfs<T>::Seg>());
    if (!d.stable) {
        out.stable = false;
        if constexpr (!num_traits<T>::has_transcendental) {
            throw NumericError(ErrorKind{"Instability"},
                "qsys_fcfs_alis: the pool is unstable (lambda(A) >= mu(S(A)) for some class "
                "subset A) and its mean queue lengths are infinite, which exact arithmetic "
                "cannot represent");
        } else {
            const T inf = num_traits<T>::from_double(std::numeric_limits<double>::infinity());
            const T nan = num_traits<T>::from_double(std::numeric_limits<double>::quiet_NaN());
            for (std::size_t c = 0; c < C; ++c) {
                out.Q[c] = lambda[c] > zero ? inf : zero;
                out.Qw[c] = out.Q[c];
            }
            out.X = Matrix<T>(C, M, nan);
            out.U.assign(M, nan);
            out.P0 = nan;
            return out;
        }
    }

    // ---- idle orderings ----
    d.WI.assign(d.nmask, zero);
    d.RIa.assign(d.nmask, std::vector<T>(CM, zero));
    d.WI[0] = one;
    d.idle(std::vector<std::size_t>(), 0, one);

    // ---- join the complementary halves ----
    const std::size_t full = d.nmask - 1;
    T W = zero;
    std::vector<T> Wq(d.Cr, zero), Rm(CM, zero);
    for (std::size_t bm = 0; bm <= full; ++bm) {
        const std::size_t im = full - bm;
        if (d.WB[bm] == zero || d.WI[im] == zero) continue;
        W += T(d.WB[bm] * d.WI[im]);
        for (std::size_t c = 0; c < d.Cr; ++c) Wq[c] += T(d.WBq[bm][c] * d.WI[im]);
        for (std::size_t k = 0; k < CM; ++k)
            Rm[k] += T(d.RBq[bm][k] * d.WI[im] + d.WB[bm] * d.RIa[im][k]);
    }
    for (std::size_t c = 0; c < d.Cr; ++c) {
        const T qw = T(Wq[c] / W);
        T insvc = zero;
        for (std::size_t m = 0; m < d.Mr; ++m) {
            const T x = T(Rm[c + d.Cr * m] / W);
            out.X(cls[c], srv[m]) = x;
            insvc += T(x / d.mus[m]);
        }
        out.Qw[cls[c]] = qw;
        out.Q[cls[c]] = T(qw + insvc);
    }
    for (std::size_t m = 0; m < d.Mr; ++m) {
        T s = zero;
        for (std::size_t c = 0; c < d.Cr; ++c) s += out.X(cls[c], srv[m]);
        out.U[srv[m]] = T(s / d.mus[m]);
    }
    out.P0 = T(d.WI[full] / W);  // every server idle (busy part is the empty ordering)
    return out;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_FCFS_ALIS_H

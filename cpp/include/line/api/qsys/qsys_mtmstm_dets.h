/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MTMSTM_DETS_H
#define LINE_API_QSYS_QSYS_MTMSTM_DETS_H

/**
 * @file
 * @ingroup api_qsys
 * DETS, the delay estimator under time-varying staffing of Konrad and Liu
 * (WSC 2023): waiting-time distribution of a customer who arrives at time 0 to
 * the FCFS Mt/M/st+M queue and finds all servers busy with nq customers waiting
 * ahead.
 *
 * Port of matlab/src/api/qsys/qsys_mtmstm_dets.m, cross-checked against
 * python/line_solver/api/qsys/dets.py.
 *
 * METHOD. The tagged customer's position in the queue is a transient CTMC.
 * Between two staffing changes it moves down at rate s*mu + q*theta, and it is
 * absorbed when the customer enters service. At a change it jumps by a matrix
 * L(k), so
 *   P(W > tau) = beta0 prod_k exp(Q(k-1)(t_k - t_(k-1))) L(k) exp(Q(K)(tau - t_K)) e
 * (Theorem 1). Customers behind the tagged one never overtake it, so the result
 * holds for any arrival process (Gt) as well.
 *
 * POLICY says what happens to a busy server whose shift ends:
 *   "pe"  preemptive: its customer goes back to the head of the queue
 *   "ec"  exhaustive completion: it finishes its customer first and serves
 *         nobody else
 *   "eh"  exhaustive handoff: it keeps its customer until a staying server
 *         frees up and takes the customer over, which needs a second state
 *         variable, the number r of servers still waiting to leave
 * A server joining under "eh" first takes over a leaving server's customer.
 * The three policies agree when the staffing only increases; "pe" and "eh"
 * agree when mu = theta. The [added, removed] form of the changes differs from
 * the net form only under "ec" (Remark 2).
 *
 * RIGHT-CONTINUITY. The change at tk[k] is applied at tau = tk[k] itself, so Fc
 * is the right-continuous P(W > tau): a server added at tk[k] can admit the
 * tagged customer exactly then, giving the law an atom there. The paper's
 * Theorem 1 applies only the changes strictly before tau, which gives the left
 * limit P(W >= tau) at the change points and the same values everywhere else.
 *
 * WAIT. "pwt" is the potential waiting time (an infinitely patient customer),
 * "awt" the actual waiting time min(W, patience) (Remark 1): the AWT chain is
 * the PWT chain killed at rate theta. The means integrate the CCDF piece by
 * piece exactly, a finite piece through the block exponential [Q e; 0 0] and the
 * last through (-Q)^{-1} e; meanPWT is Inf when the final staffing is 0 and
 * theta = 0 (a customer at the head of the queue then waits forever).
 *
 * INDEXING. The vectors are 0-based C++ vectors; the internal state (q, r) has
 * index r*(qbar+1) + q, as the MATLAB index minus one. No random numbers.
 *
 * Reference: K. Konrad, Y. Liu, "Real-time estimations for the waiting-time
 * distribution in time-varying queues", Proc. Winter Simulation Conference
 * 2023, 315-326.
 */

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <string>
#include <vector>

#include "line/util/error.h"
#include "line/util/expm.h"
#include "line/util/linalg.h"
#include "line/util/lu.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

/** DETS result. */
struct DetsResult {
    std::vector<double> Fc;    ///< P(W > tau) at each tau
    std::vector<double> cdf;   ///< 1 - Fc
    double meanPWT = 0;        ///< E[W]; Inf when the final staffing is 0 and theta = 0
    double meanAWT = 0;        ///< E[min(W, A)]
    double poa = 0;            ///< probability of abandonment, theta * meanAWT
    std::vector<int> s;        ///< staffing level after each change
};

namespace detail_dets {

[[noreturn]] inline void input(const char* kind, const std::string& msg) {
    throw InputError(ErrorKind{kind}, std::string("qsys_mtmstm_dets: ") + msg);
}

/**
 * Transient generator over (q, r), q = 0..qbar, r = 0..rbar, index
 * r*(qbar+1) + q. Level r = 0 moves down in q at rate s*mu + q*theta and is
 * absorbed from q = 0. A level r > 0 (servers due to leave under EH) drops to
 * r - 1 at rate (s + r)*mu and moves down in q by abandonment only. Qa is the
 * same chain killed at rate theta.
 */
inline void dets_generator(int qbar, int rbar, int s, double mu, double theta, Matrix<double>& Qp, Matrix<double>& Qa) {
    const std::size_t nq1 = static_cast<std::size_t>(qbar) + 1;
    const std::size_t n = nq1 * (static_cast<std::size_t>(rbar) + 1);
    Qp = Matrix<double>(n, n, 0.0);
    for (int r = 0; r <= rbar; ++r) {
        for (int q = 0; q <= qbar; ++q) {
            const std::size_t i = static_cast<std::size_t>(r) * nq1 + static_cast<std::size_t>(q);
            double out;
            if (r == 0) {
                out = s * mu + q * theta;
                if (q > 0) Qp(i, i - 1) = out;
            } else {
                out = (s + r) * mu + q * theta;
                Qp(i, i - nq1) = (s + r) * mu;
                if (q > 0) Qp(i, i - 1) = q * theta;
            }
            Qp(i, i) = -out;
        }
    }
    Qa = Qp;
    for (std::size_t i = 0; i < n; ++i) Qa(i, i) = Qp(i, i) - theta;
}

/** The staffing change at t_k applied to the row vector v over (q, r); qn < 0 means every state was absorbed. */
inline std::vector<double> dets_jump(const std::vector<double>& v, int qbar, int rbar, int add, int rem,
                                     const std::string& policy, int& qn, int& rn) {
    const int net = add - rem;
    const int nq1 = qbar + 1;
    if (policy == "pe") {
        qn = qbar - net;
        rn = 0;
    } else if (policy == "ec") {
        qn = qbar - add;
        rn = 0;
    } else if (net >= 0) {  // eh
        qn = qbar - std::max(net - rbar, 0);
        rn = std::max(rbar - net, 0);
    } else {
        qn = qbar;
        rn = rbar - net;
    }
    if (qn < 0) return std::vector<double>();
    std::vector<double> vnew(static_cast<std::size_t>(qn + 1) * static_cast<std::size_t>(rn + 1), 0.0);
    for (int r = 0; r <= rbar; ++r) {
        for (int q = 0; q <= qbar; ++q) {
            const double w = v[static_cast<std::size_t>(r * nq1 + q)];
            if (w == 0.0) continue;
            int q2, r2;
            if (policy == "pe") {
                q2 = q - net;
                r2 = 0;
            } else if (policy == "ec") {
                q2 = q - add;
                r2 = 0;
            } else if (net >= 0) {
                q2 = q - std::max(net - r, 0);
                r2 = std::max(r - net, 0);
            } else {
                q2 = q;
                r2 = r - net;
            }
            if (q2 >= 0) {  // q2 < 0: the customer entered service
                const std::size_t j = static_cast<std::size_t>(r2 * (qn + 1) + q2);
                vnew[j] = vnew[j] + w;
            }
        }
    }
    return vnew;
}

inline double vsum(const std::vector<double>& x) {
    double s = 0.0;
    for (double v : x) s += v;
    return s;
}

/**
 * Integral over [0, inf) of v_k exp(Q_k (x - t_k)) e exp(-theta t_k) on each
 * piece: a finite piece by the block exponential [Q e; 0 0], the last by
 * (-Q)^{-1} e, Inf when the last chain has no server and no killing.
 */
inline double dets_mean(const std::vector<std::vector<double>>& v, const std::vector<Matrix<double>>& Qs,
                        const std::vector<double>& tb, const std::vector<char>& alive, double theta, int sK,
                        double kill) {
    const std::size_t K = tb.size() - 1;
    double m = 0.0;
    for (std::size_t k = 0; k <= K; ++k) {
        if (!alive[k]) break;
        const Matrix<double>& Q = Qs[k];
        const std::size_t n = Q.rows();
        const double f = std::exp(-theta * tb[k]);
        std::vector<double> w(v[k].size());
        bool any = false;
        for (std::size_t i = 0; i < w.size(); ++i) {
            w[i] = f * v[k][i];
            if (w[i] != 0.0) any = true;
        }
        if (!any) continue;
        if (k < K) {
            const double d = tb[k + 1] - tb[k];
            Matrix<double> B(n + 1, n + 1, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) B(i, j) = Q(i, j) * d;
                B(i, n) = 1.0 * d;
            }
            const Matrix<double> E = line::expm(B);
            double acc = 0.0;
            for (std::size_t i = 0; i < n; ++i) acc += w[i] * E(i, n);
            m = m + acc;
        } else if (sK == 0 && kill == 0.0) {
            m = std::numeric_limits<double>::infinity();
        } else {
            Matrix<double> negQ(n, n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) negQ(i, j) = -Q(i, j);
            const std::vector<double> x = line::solve(negQ, std::vector<double>(n, 1.0));
            double acc = 0.0;
            for (std::size_t i = 0; i < n; ++i) acc += w[i] * x[i];
            m = m + acc;
        }
    }
    return m;
}

inline std::string lower(const std::string& s) {
    std::string o = s;
    for (char& c : o) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return o;
}

/** The common body once the changes are split into added and removed servers. */
inline DetsResult dets_core(double mu, double theta, int s0, const std::vector<double>& tk,
                            const std::vector<int>& add, const std::vector<int>& rem, int nq,
                            const std::vector<double>& tau, const std::string& pol, const std::string& wt) {
    const std::size_t K = tk.size();
    std::vector<int> s(K);
    long long cur = s0;
    for (std::size_t k = 0; k < K; ++k)
        if (add[k] < 0 || rem[k] < 0) input("Argument", "The staffing changes must be integers.");
    for (std::size_t k = 0; k < K; ++k) {
        cur += static_cast<long long>(add[k]) - rem[k];
        if (cur < 0) input("Argument", "The staffing level becomes negative.");
        s[k] = static_cast<int>(cur);
    }
    bool tok = !tau.empty();
    for (double v : tau) tok = tok && std::isfinite(v) && v >= 0.0;
    if (!tok) input("Argument", "TAU must be a non-empty vector of finite nonnegative times.");

    // piecewise chains: piece k (0..K) runs on [t_k, t_(k+1)) with sk[k] servers
    std::vector<int> sk(K + 1);
    std::vector<double> tb(K + 1);
    sk[0] = s0;
    tb[0] = 0.0;
    for (std::size_t k = 0; k < K; ++k) {
        sk[k + 1] = s[k];
        tb[k + 1] = tk[k];
    }
    std::vector<int> qbar(K + 1, 0), rbar(K + 1, 0);
    qbar[0] = nq;
    std::vector<std::vector<double>> v(K + 1);
    v[0].assign(static_cast<std::size_t>(nq) + 1, 0.0);
    v[0].back() = 1.0;  // beta0: state (q = nq, r = 0)
    std::vector<Matrix<double>> Qp(K + 1), Qa(K + 1);
    dets_generator(qbar[0], rbar[0], sk[0], mu, theta, Qp[0], Qa[0]);
    std::vector<char> alive(K + 1, 1);  // 0 once every state is absorbed
    for (std::size_t k = 0; k < K; ++k) {
        if (!alive[k]) {
            alive[k + 1] = 0;
            continue;
        }
        // state at t_(k+1)^- under the PWT chain (the AWT chain is the PWT one
        // killed at rate theta, so it carries the factor exp(-theta t) and the same L)
        const std::vector<double> vend = line::vecmul(v[k], line::expm(Qp[k], tb[k + 1] - tb[k]));
        int qn = 0, rn = 0;
        v[k + 1] = dets_jump(vend, qbar[k], rbar[k], add[k], rem[k], pol, qn, rn);
        qbar[k + 1] = qn;
        rbar[k + 1] = rn;
        if (qn < 0) {
            alive[k + 1] = 0;
        } else {
            dets_generator(qn, rn, sk[k + 1], mu, theta, Qp[k + 1], Qa[k + 1]);
        }
    }

    // CCDF at the targets; changes at t_k <= tau are applied
    DetsResult res;
    res.Fc.assign(tau.size(), 0.0);
    for (std::size_t i = 0; i < tau.size(); ++i) {
        std::size_t k = 0;
        for (std::size_t j = 0; j <= K; ++j)
            if (tb[j] <= tau[i]) k = j;
        if (!alive[k]) {
            res.Fc[i] = 0.0;
            continue;
        }
        if (wt == "pwt") {
            res.Fc[i] = vsum(line::vecmul(v[k], line::expm(Qp[k], tau[i] - tb[k])));
        } else {
            res.Fc[i] = std::exp(-theta * tb[k]) * vsum(line::vecmul(v[k], line::expm(Qa[k], tau[i] - tb[k])));
        }
    }

    res.meanPWT = dets_mean(v, Qp, tb, alive, 0.0, sk[K], 0.0);
    res.meanAWT = dets_mean(v, Qa, tb, alive, theta, sk[K], theta);
    res.cdf.resize(res.Fc.size());
    for (std::size_t i = 0; i < res.Fc.size(); ++i) res.cdf[i] = 1.0 - res.Fc[i];
    res.poa = theta * res.meanAWT;
    res.s = s;
    return res;
}

/** The checks MATLAB runs before splitting DSK, in its order; returns {policy, wait} lower-cased. */
inline std::array<std::string, 2> check_common(double mu, double theta, int s0, const std::vector<double>& tk,
                                               int nq, const std::string& policy, const std::string& wait) {
    const std::string wt = lower(wait);
    if (wt != "pwt" && wt != "awt") input("Option", "options.wait must be 'pwt' or 'awt'.");
    const std::string pol = lower(policy);
    if (pol != "pe" && pol != "ec" && pol != "eh") input("Argument", "POLICY must be 'pe', 'ec' or 'eh'.");
    if (!std::isfinite(mu) || !(mu > 0.0)) input("Argument", "MU must be a positive finite rate.");
    if (!std::isfinite(theta) || theta < 0.0) input("Argument", "THETA must be a nonnegative finite rate.");
    if (s0 < 0) input("Argument", "S0 must be a nonnegative integer.");
    if (nq < 0) input("Argument", "NQ must be a nonnegative integer.");
    for (std::size_t k = 0; k < tk.size(); ++k) {
        if (!std::isfinite(tk[k]) || !(tk[k] > 0.0) || (k > 0 && !(tk[k] - tk[k - 1] > 0.0)))
            input("Argument", "TK must be strictly increasing, finite and positive.");
    }
    return {{pol, wt}};
}

}  // namespace detail_dets

/**
 * DETS waiting-time CCDF with the staffing changes given as net signed changes.
 *
 * @param mu     service rate (> 0)
 * @param theta  abandonment rate of a waiting customer (>= 0)
 * @param s0     servers at time 0 (>= 0), all busy
 * @param tk     staffing change times, strictly increasing and > 0, measured
 *               from the tagged customer's arrival (empty: constant staffing,
 *               the myopic predictor of the paper)
 * @param dsk    net change at each tk (one entry per change time)
 * @param nq     customers waiting ahead of the tagged customer (>= 0)
 * @param tau    waiting-time targets (finite, >= 0)
 * @param policy "pe", "ec" or "eh"
 * @param wait   "pwt" (default) or "awt"
 * @throws InputError LINE:input:Argument on a bad argument, LINE:input:Option on a bad wait
 */
inline DetsResult qsys_mtmstm_dets(double mu, double theta, int s0, const std::vector<double>& tk,
                                   const std::vector<int>& dsk, int nq, const std::vector<double>& tau,
                                   const std::string& policy, const std::string& wait = "pwt") {
    const std::array<std::string, 2> pw = detail_dets::check_common(mu, theta, s0, tk, nq, policy, wait);
    const std::size_t K = tk.size();
    if (K == 0 && !dsk.empty()) detail_dets::input("Argument", "DSK must be empty when TK is.");
    if (dsk.size() != K)
        detail_dets::input("Argument",
                           "DSK must have one entry per change time, or be a K-by-2 [added, removed] matrix.");
    std::vector<int> add(K), rem(K);
    for (std::size_t k = 0; k < K; ++k) {
        add[k] = std::max(dsk[k], 0);
        rem[k] = std::max(-dsk[k], 0);
    }
    return detail_dets::dets_core(mu, theta, s0, tk, add, rem, nq, tau, pw[0], pw[1]);
}

/**
 * DETS with the staffing changes given as [added, removed] pairs, for servers
 * joining and leaving at the same time (differs from the net form only under
 * "ec", Remark 2). Otherwise as the net-change overload.
 */
inline DetsResult qsys_mtmstm_dets(double mu, double theta, int s0, const std::vector<double>& tk,
                                   const std::vector<std::array<int, 2>>& dsk, int nq,
                                   const std::vector<double>& tau, const std::string& policy,
                                   const std::string& wait = "pwt") {
    const std::array<std::string, 2> pw = detail_dets::check_common(mu, theta, s0, tk, nq, policy, wait);
    const std::size_t K = tk.size();
    if (K == 0 && !dsk.empty()) detail_dets::input("Argument", "DSK must be empty when TK is.");
    if (dsk.size() != K)
        detail_dets::input("Argument",
                           "DSK must have one entry per change time, or be a K-by-2 [added, removed] matrix.");
    std::vector<int> add(K), rem(K);
    for (std::size_t k = 0; k < K; ++k) {
        add[k] = dsk[k][0];
        rem[k] = dsk[k][1];
    }
    return detail_dets::dets_core(mu, theta, s0, tk, add, rem, nq, tau, pw[0], pw[1]);
}

/**
 * Brace-list spelling of the net-change form, so that qsys_mtmstm_dets(...,
 * {}, {}, ...) and qsys_mtmstm_dets(..., {-1, -1}, ...) pick the net form
 * rather than being ambiguous with the pair overload.
 */
inline DetsResult qsys_mtmstm_dets(double mu, double theta, int s0, const std::vector<double>& tk,
                                   std::initializer_list<int> dsk, int nq, const std::vector<double>& tau,
                                   const std::string& policy, const std::string& wait = "pwt") {
    return qsys_mtmstm_dets(mu, theta, s0, tk, std::vector<int>(dsk), nq, tau, policy, wait);
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MTMSTM_DETS_H

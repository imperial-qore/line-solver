/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MMCK_H
#define LINE_API_QSYS_QSYS_MMCK_H

/**
 * @file
 * @ingroup api_qsys
 * Exact analysis of the M/M/c/K queue (truncated Erlang form).
 *
 * Templated port of matlab/src/api/qsys/qsys_mmck.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mmck.java.
 *
 *   a = lambda/mu,  rho = a/c
 *   p_n = a^n/n! p_0                    0 <= n <= c
 *   p_n = a^c/c! rho^(n-c) p_0          c <= n <= K
 *   p_0 = 1 / [ sum_{n<c} a^n/n! + (a^c/c!) sum_{n=0}^{K-c} rho^n ]
 *
 * All exponents are integers and the normalization is a finite sum, so the
 * whole computation stays in the field of the inputs and is exact for
 * T = Rational. The exact instantiation is not academic here: MATLAB builds
 * the unnormalized vector as a^n/n! and warns about overflow, which is the
 * failure mode for large a and K; in rational arithmetic the intermediate
 * magnitudes are irrelevant.
 *
 * Unlike the unbounded M/M/c, no stability condition is needed: a finite
 * capacity makes every load admissible, rho >= 1 included.
 */

#include <cstddef>
#include <vector>

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

template <class T>
struct MmckResult {
    T meanQueueLength;    ///< L, mean number in system
    T meanQueueLengthQ;   ///< Lq, mean number waiting
    T meanWaitingTime;    ///< Wq = Lq/lambda_eff
    T meanSojournTime;    ///< W  = L /lambda_eff
    T utilization;        ///< per-server utilization lambda_eff/(c mu)
    T throughput;         ///< lambda_eff = lambda (1 - p_K)
    T lossProbability;    ///< p_K
    std::vector<T> queueLengthDist;  ///< p_0 ... p_K
    T varQueueLength;                ///< variance of the number in system
    std::vector<T> arrivalDist;      ///< Pi_n = p_n/(1-p_K), n = 0..K-1, seen by admitted arrivals
    T probWait;                      ///< P(an admitted arrival waits)
    T condMeanWaitingTime;           ///< E[W | W > 0], 0 when no arrival waits
    T varWaitingTime;                ///< Var[W] from the Erlang(m, c mu) mixture
    T varSojournTime;                ///< Var[W] + 1/mu^2
};

/**
 * @brief Exact analysis of the M/M/c/K queue (truncated Erlang form).
 *
 * @param lambda Poisson arrival rate
 * @param mu     exponential service rate of one server
 * @param c      number of servers, c >= 1
 * @param K      system capacity, K >= c
 */
template <class T>
MmckResult<T> qsys_mmck(const T& lambda, const T& mu, unsigned c, unsigned K) {
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    if (lambda <= zero) throw InputError("qsys_mmck: lambda must be a positive real scalar");
    if (mu <= zero) throw InputError("qsys_mmck: mu must be a positive real scalar");
    if (c < 1) throw InputError("qsys_mmck: c must be a positive integer");
    if (K < c) throw InputError("qsys_mmck: K must be an integer >= c");

    const T a = lambda / mu;
    // Recur outwards from a mode so weights stay bounded, including in rational arithmetic.
    unsigned mode = 0;
    while (mode < K && num_traits<T>::from_int(std::min(mode + 1, c)) <= a) ++mode;
    std::vector<T> p(K + 1, zero);
    p[mode] = one;
    for (unsigned n = mode; n > 0; --n)
        p[n-1] = p[n] * (num_traits<T>::from_int(std::min(n, c)) / a);
    for (unsigned n = mode + 1; n <= K; ++n)
        p[n] = p[n-1] * (a / num_traits<T>::from_int(std::min(n, c)));

    T S = zero;
    for (const T& v : p) S += v;
    if (S <= zero) throw NumericError(ErrorKind{"Degenerate"}, "qsys_mmck: stationary distribution failed to normalize");
    for (T& v : p) v /= S;

    MmckResult<T> r;
    r.queueLengthDist = p;
    T L = zero, Lq = zero;
    for (unsigned n = 0; n <= K; ++n) {
        L += num_traits<T>::from_int(static_cast<long>(n)) * p[n];
        if (n > c) Lq += num_traits<T>::from_int(static_cast<long>(n - c)) * p[n];
    }
    r.meanQueueLength = L;
    r.meanQueueLengthQ = Lq;
    r.lossProbability = p[K];
    T admitted = zero;
    for (unsigned n = 0; n < K; ++n) admitted += p[n];
    const T lambdaEff = lambda * admitted;
    r.throughput = lambdaEff;
    r.utilization = lambdaEff / (num_traits<T>::from_int(static_cast<long>(c)) * mu);
    if (lambdaEff > zero) {
        r.meanWaitingTime = Lq / lambdaEff;
        r.meanSojournTime = L / lambdaEff;
    } else {
        r.meanWaitingTime = zero;
        r.meanSojournTime = zero;
    }
    T EN2 = zero;
    for (unsigned n = 0; n <= K; ++n) EN2 += num_traits<T>::from_int(static_cast<long>(n) * n) * p[n];
    r.varQueueLength = EN2 - L * L;
    r.arrivalDist.resize(K);
    for (unsigned n = 0; n < K; ++n) r.arrivalDist[n] = p[n] / admitted;
    // an admitted arrival finding nw >= c jobs waits Erlang(nw-c+1, c mu)
    const T theta = num_traits<T>::from_int(static_cast<long>(c)) * mu;
    T probWait = zero, EW2 = zero;
    for (unsigned nw = c; nw + 1 <= K; ++nw) {
        const long m = static_cast<long>(nw - c + 1);
        probWait += r.arrivalDist[nw];
        EW2 += r.arrivalDist[nw] * num_traits<T>::from_int(m * (m + 1));
    }
    EW2 /= theta * theta;
    r.probWait = probWait;
    r.condMeanWaitingTime = probWait > zero ? T(r.meanWaitingTime / probWait) : zero;
    r.varWaitingTime = EW2 - r.meanWaitingTime * r.meanWaitingTime;
    r.varSojournTime = r.varWaitingTime + one / (mu * mu);
    return r;
}

/**
 * @brief The distributional part of qsys_mmck: waiting/sojourn CDFs and percentiles.
 *
 * Port of the tPoints/percentiles options of matlab/src/api/qsys/qsys_mmck.m.
 * An arriving (admitted) job sees the arrival law Pi; one that finds m-1 jobs
 * waiting waits an Erlang(m, c mu) time, and its sojourn adds an Exp(mu)
 * service. Returns a `QsysRes` holding the `tPoints`, `waitingTimeCdf`,
 * `sojournTimeCdf`, `percentiles`, `waitingTimePercentile` and
 * `sojournTimePercentile` fields the options call for, and `analyzer`.
 */
inline QsysRes qsys_mmck_dist(double lambda, double mu, unsigned c, unsigned K,
                              const QsysResOptions& o = QsysResOptions()) {
    using namespace resdetail;
    const MmckResult<double> r = qsys_mmck(lambda, mu, c, K);
    const std::vector<double> Pi = r.arrivalDist;
    std::vector<double> Piw, m;
    for (unsigned nw = c; nw + 1 <= K; ++nw) {
        Piw.push_back(Pi[nw]);
        m.push_back(static_cast<double>(nw - c + 1));
    }
    const double theta = c * mu;
    const std::function<double(double)> Wccdf = [Piw, m, theta](double t) {
        if (t < 0.0) return 1.0;
        double v = 0.0;
        for (std::size_t i = 0; i < m.size(); ++i) v += Piw[i] * gammainc_upper(theta * t, m[i]);
        return v;
    };
    const std::function<double(double)> Tccdf = [Pi, Piw, m, theta, mu, c](double t) {
        if (t < 0.0) return 1.0;
        double s0 = 0.0;
        for (std::size_t i = 0; i < std::min<std::size_t>(c, Pi.size()); ++i) s0 += Pi[i];
        double v = s0 * std::exp(-mu * t);
        if (m.empty()) return v;
        if (c == 1) {
            for (std::size_t i = 0; i < m.size(); ++i) v += Piw[i] * gammainc_upper(mu * t, m[i] + 1.0);
        } else {
            const double d = theta - mu;
            for (std::size_t i = 0; i < m.size(); ++i) {
                const double lower = gammainc_lower(d * t, m[i]);
                const double cross =
                    lower > 0.0 ? std::exp(m[i] * std::log(theta / d) - mu * t + std::log(lower)) : 0.0;
                v += Piw[i] * (gammainc_upper(theta * t, m[i]) + cross);
            }
        }
        return v;
    };
    QsysRes res;
    if (!o.tPoints.empty()) {
        res.set("tPoints", o.tPoints);
        res.set("waitingTimeCdf", cdf_of(Wccdf, o.tPoints));
        res.set("sojournTimeCdf", cdf_of(Tccdf, o.tPoints));
    }
    if (!o.percentiles.empty()) {
        for (double p : o.percentiles)
            if (p <= 0.0 || p >= 100.0) throw Error("qsys_mmck: percentiles must lie in (0, 100)");
        const double hiT = (K + 50.0) / std::min(mu, theta);
        res.set("percentiles", o.percentiles);
        res.set("waitingTimePercentile", pct_of(Wccdf, o.percentiles, hiT));
        res.set("sojournTimePercentile", pct_of(Tccdf, o.percentiles, hiT));
    }
    res.analyzer = "exact:M/M/" + std::to_string(c) + "/" + std::to_string(K);
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MMCK_H

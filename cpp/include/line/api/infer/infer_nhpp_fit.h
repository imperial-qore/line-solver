/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_INFER_NHPP_FIT_H
#define LINE_API_INFER_NHPP_FIT_H

/**
 * @file
 * @ingroup api_infer
 * Fitting a nonstationary Poisson process from ONE observed sequence of
 * arrival times.
 *
 * Templated port of matlab/src/api/infer/infer_nhpp_leemis.m and
 * infer_nhpp_powerlaw.m, cross-checked against
 * jar/src/main/java/jline/api/infer/InferNhppFit.java.
 *
 * TWO NONPARAMETRIC ESTIMATORS. The step-function estimator Lambdabar(t) counts
 * the arrivals in (0,t]. It is unbiased for Lambda(t) and, a Poisson count
 * having its mean as variance, carries the approximate pointwise interval
 * Lambdabar(t) -/+ z sqrt(Lambdabar(t)), whose width grows with t: from one
 * path the count by time t is the only information about Lambda(t), so the
 * estimate is NOT consistent as T grows. For simulation the piecewise-linear
 * estimator of Leemis (1991) interpolates it,
 *   Lambdahat(t) = iN/(N+1) + N(t-T_i)/((N+1)(T_{i+1}-T_i)),
 * whose derivative is constant on each gap between arrivals: exactly an NHPP
 * schedule (see lang::dist_fit_nhpp).
 *
 * THE POWER LAW. Lambda(t) = (a t)^b has the closed-form maximum likelihood
 * estimator b = N/(N ln T - sum ln T_i), a = N^(1/b)/T, and the inverse of the
 * observed information matrix gives Wald intervals.
 *
 * ARITHMETIC. sqrt, log and pow: transcendental only.
 *
 * Reference: B. L. Nelson, L. M. Leemis (2020). The ease of fitting but
 * futility of testing a nonstationary Poisson process from one sample path.
 * Proc. Winter Simulation Conference, 266-276; L. M. Leemis (1991).
 * Nonparametric estimation of the cumulative intensity function for a
 * nonhomogeneous Poisson process. Management Science 37(7), 886-900.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "line/api/sim/sim_dist.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace infer {

/** Outcome of infer_nhpp_leemis. */
template <class T>
struct NhppLeemisResult {
    std::size_t n = 0;          ///< number of arrivals N
    T horizon;                  ///< the observation horizon
    std::vector<T> knots;       ///< breakpoints [0, times, T], length N+2
    std::vector<T> knotValues;  ///< piecewise-linear estimate at the knots
    std::vector<T> rates;       ///< piecewise-constant rate on each gap, length N+1
    std::vector<T> tq;          ///< query points
    std::vector<T> cumRate;     ///< piecewise-linear estimate at tq
    std::vector<T> step;        ///< step-function estimate at tq
    std::vector<T> lower;       ///< lower pointwise bound at tq, floored at zero
    std::vector<T> upper;       ///< upper pointwise bound at tq
};

/** Outcome of infer_nhpp_powerlaw. */
template <class T>
struct NhppPowerLawResult {
    std::size_t n = 0;          ///< number of arrivals N
    T horizon;                  ///< the observation horizon
    T scale;                    ///< the power-law scale a
    T shape;                    ///< the power-law shape b
    T loglik;                   ///< maximised log-likelihood
    T info[2][2];               ///< observed information, order (a, b)
    T cov[2][2];                ///< its inverse
    T se[2];                    ///< standard errors of (a, b)
    T scaleCI[2];               ///< Wald interval for a
    T shapeCI[2];               ///< Wald interval for b
};

namespace detail {

/** The knots [0, sorted times, T], checked to be strictly increasing. */
template <class T>
std::vector<T> nhpp_fit_knots(const std::vector<T>& times, const T& horizon, const char* caller) {
    const T zero = num_traits<T>::from_int(0);
    if (!(horizon > zero) || !std::isfinite(num_traits<T>::to_double(horizon)))
        throw InputError(std::string(caller) + ": the horizon T must be a positive finite scalar");
    if (times.empty())
        throw InputError(std::string(caller) + ": at least one arrival is needed to estimate the rate");
    std::vector<T> t = times;
    std::sort(t.begin(), t.end());
    if (!(t.front() > zero) || t.back() > horizon)
        throw InputError(std::string(caller) + ": the arrival times must lie in (0,T]");
    std::vector<T> k;
    k.reserve(t.size() + 2);
    k.push_back(zero);
    k.insert(k.end(), t.begin(), t.end());
    k.push_back(horizon);
    for (std::size_t i = 1; i < k.size(); ++i)
        if (!(k[i] > k[i - 1]))
            throw InputError(std::string(caller) +
                             ": the arrival times must be distinct and strictly below T: a tie "
                             "gives the piecewise-linear estimator a jump that no finite rate "
                             "carries");
    return k;
}

/** Number of entries of the sorted range [first, last) that are <= x. */
template <class T, class It>
std::size_t nhpp_fit_upper(It first, It last, const T& x) {
    return static_cast<std::size_t>(std::upper_bound(first, last, x) - first);
}

}  // namespace detail

/**
 * @brief Nonparametric integrated-rate estimate of an NHPP from one sample
 *        path: the step-function estimator with its pointwise interval and
 *        the piecewise-linear estimator of Leemis (1991).
 *
 * @param times distinct arrival epochs in (0,T]
 * @param horizon the observation horizon T
 * @param tq    query points in [0,T]; the knots [0, times, T] when empty
 * @param alpha significance level of the pointwise interval
 */
template <class T>
NhppLeemisResult<T> infer_nhpp_leemis(const std::vector<T>& times, const T& horizon,
                                      const std::vector<T>& tq = std::vector<T>(),
                                      double alpha = 0.05) {
    static_assert(num_traits<T>::has_transcendental, "infer_nhpp_leemis needs sqrt for the interval");
    using std::sqrt;
    const std::vector<T> k = detail::nhpp_fit_knots(times, horizon, "infer_nhpp_leemis");
    const std::size_t n = k.size() - 2;
    if (!(alpha > 0.0 && alpha < 1.0))
        throw InputError("infer_nhpp_leemis: alpha must lie in (0,1)");
    const T zero = num_traits<T>::from_int(0);
    const T nT = num_traits<T>::from_int(static_cast<long>(n));
    const T n1 = num_traits<T>::from_int(static_cast<long>(n + 1));

    NhppLeemisResult<T> r;
    r.n = n;
    r.horizon = horizon;
    r.knots = k;
    r.knotValues.resize(n + 2);
    for (std::size_t i = 0; i <= n; ++i)
        r.knotValues[i] = num_traits<T>::from_int(static_cast<long>(i)) * nT / n1;
    r.knotValues[n + 1] = nT;
    r.rates.resize(n + 1);
    for (std::size_t i = 0; i <= n; ++i) r.rates[i] = nT / (n1 * (k[i + 1] - k[i]));

    if (tq.empty()) {
        r.tq = k;
    } else {
        r.tq = tq;
        for (const T& x : r.tq)
            if (x < zero || x > horizon)
                throw InputError("infer_nhpp_leemis: the query points must lie in [0,T]");
    }
    const T z = num_traits<T>::from_double(line::sim::sim_norminv(1.0 - alpha / 2.0));
    const std::size_t m = r.tq.size();
    r.cumRate.resize(m);
    r.step.resize(m);
    r.lower.resize(m);
    r.upper.resize(m);
    for (std::size_t j = 0; j < m; ++j) {
        const T& q = r.tq[j];
        // Bin of q, with q == T in the last (right-closed) bin.
        std::size_t idx = detail::nhpp_fit_upper(k.begin(), k.end(), q);
        idx = idx == 0 ? 0 : idx - 1;
        if (idx > n) idx = n;
        r.cumRate[j] = r.knotValues[idx] + r.rates[idx] * (q - k[idx]);
        const std::size_t s = detail::nhpp_fit_upper(k.begin() + 1, k.end() - 1, q);
        const T sT = num_traits<T>::from_int(static_cast<long>(s));
        const T half = z * sqrt(sT);
        r.step[j] = sT;
        const T lo = sT - half;
        r.lower[j] = lo > zero ? lo : zero;
        r.upper[j] = sT + half;
    }
    return r;
}

/**
 * @brief Maximum likelihood power-law NHPP fit, Lambda(t) = (a t)^b, from one
 *        sample path, with observed-information Wald intervals.
 *
 * @param times arrival epochs in (0,T]
 * @param horizon the observation horizon T
 * @param alpha significance level of the Wald intervals
 */
template <class T>
NhppPowerLawResult<T> infer_nhpp_powerlaw(const std::vector<T>& times, const T& horizon,
                                          double alpha = 0.05) {
    static_assert(num_traits<T>::has_transcendental, "infer_nhpp_powerlaw needs log and pow");
    using std::log;
    using std::pow;
    using std::sqrt;
    if (!(alpha > 0.0 && alpha < 1.0))
        throw InputError("infer_nhpp_powerlaw: alpha must lie in (0,1)");
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    if (!(horizon > zero) || !std::isfinite(num_traits<T>::to_double(horizon)))
        throw InputError("infer_nhpp_powerlaw: the horizon T must be a positive finite scalar");
    if (times.empty())
        throw InputError("infer_nhpp_powerlaw: at least one arrival is needed to fit the power law");
    const std::size_t n = times.size();
    const T nT = num_traits<T>::from_int(static_cast<long>(n));
    T sumLog = zero;
    for (const T& x : times) {
        if (!(x > zero) || x > horizon)
            throw InputError("infer_nhpp_powerlaw: the arrival times must lie in (0,T]");
        sumLog += log(x);
    }
    const T denom = nT * log(horizon) - sumLog;
    if (!(denom > zero))
        throw InputError("infer_nhpp_powerlaw: every arrival is at T, so the power-law shape is unbounded");
    const T b = nT / denom;
    const T a = pow(nT, one / b) / horizon;
    const T aT = a * horizon;
    const T L = pow(aT, b);
    const T lnaT = log(aT);
    const T two = num_traits<T>::from_int(2);

    NhppPowerLawResult<T> r;
    r.n = n;
    r.horizon = horizon;
    r.scale = a;
    r.shape = b;
    r.loglik = nT * b * log(a) + nT * log(b) + (b - one) * sumLog - L;
    // Negated second derivatives of ln L, Nelson and Leemis (2020) Section 3.2.
    const T Tb = pow(horizon, b);
    const T iaa = nT * b / (a * a) + b * (b - one) * pow(a, b - two) * Tb;
    const T iab = -nT / a + pow(a, b - one) * Tb * (one + b * lnaT);
    const T ibb = nT / (b * b) + L * lnaT * lnaT;
    const T det = iaa * ibb - iab * iab;
    r.info[0][0] = iaa;
    r.info[0][1] = iab;
    r.info[1][0] = iab;
    r.info[1][1] = ibb;
    r.cov[0][0] = ibb / det;
    r.cov[0][1] = -iab / det;
    r.cov[1][0] = -iab / det;
    r.cov[1][1] = iaa / det;
    r.se[0] = sqrt(r.cov[0][0]);
    r.se[1] = sqrt(r.cov[1][1]);
    const T z = num_traits<T>::from_double(line::sim::sim_norminv(1.0 - alpha / 2.0));
    r.scaleCI[0] = a - z * r.se[0];
    r.scaleCI[1] = a + z * r.se[0];
    r.shapeCI[0] = b - z * r.se[1];
    r.shapeCI[1] = b + z * r.se[1];
    return r;
}

}  // namespace infer
}  // namespace line

#endif  // LINE_API_INFER_NHPP_FIT_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_MMK_H
#define LINE_API_QSYS_MMK_H

/**
 * @file
 * @ingroup api_qsys
 * Exact mean response time of the M/M/k queue (Erlang-C).
 *
 * Templated port of matlab/src/api/qsys/qsys_mmk.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mmk.java. The JAR accumulates the
 * factorials incrementally and writes C = 1/(1+(1-rho)*(C*(C-1)!)/(C rho)^C*S),
 * which is the same k! as MATLAB's factorial(k); the two agree.
 *
 *   rho = lambda/(mu k)
 *   S   = sum_{j=0}^{k-1} (k rho)^j / j!
 *   C   = 1 / (1 + (1-rho) k! / (k rho)^k * S)
 *   Q   = rho/(1-rho) C + k rho,   W = Q/lambda
 *
 * Every exponent is an integer, so this stays in the field of the inputs and
 * is exact for T = Rational.
 */

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

namespace detail {

/**
 * Erlang-C: the probability that an arriving customer finds all k servers
 * busy. Argument rho is the per-server utilization lambda/(mu k).
 *
 * Computed from the Erlang B recursion B_j = A B_{j-1}/(j + A B_{j-1}),
 * A = k rho, and C = B/(1 - rho(1-B)). The textbook sum of (k rho)^j/j!
 * overflows to Inf/Inf = NaN in double from about k = 150; the recursion forms
 * neither power nor factorial and is exact at T = Rational as well.
 */
template <class T>
T erlang_c(unsigned k, const T& rho) {
    const T one = num_traits<T>::from_int(1);
    const T A = T(num_traits<T>::from_int(static_cast<long>(k)) * rho);
    T B = one;
    for (unsigned j = 1; j <= k; ++j)
        B = T(A * B / T(num_traits<T>::from_int(static_cast<long>(j)) + A * B));
    return T(B / T(one - rho * T(one - B)));
}

}  // namespace detail

/**
 * @brief Exact mean response time of the M/M/k queue (Erlang-C).
 *
 * @param lambda arrival rate
 * @param mu     service rate of a single server
 * @param k      number of servers, k >= 1
 * @return W = mean response time, rhohat = rho = lambda/(mu k)
 */
template <class T>
QsysResult<T> qsys_mmk(const T& lambda, const T& mu, unsigned k) {
    if (k == 0) throw InputError("qsys_mmk: k must be at least 1");
    const T one = num_traits<T>::from_int(1);
    const T rho = lambda / mu / num_traits<T>::from_int(static_cast<long>(k));
    if (detail::saturated(rho, "qsys_mmk")) return {detail::num_inf<T>(), rho};
    const T Q = rho / (one - rho) * detail::erlang_c(k, rho) +
                num_traits<T>::from_int(static_cast<long>(k)) * rho;
    const T W = Q / lambda;
    return {W, rho};
}

/**
 * @brief The `res` output of qsys_mmk: the full M/M/k measure set.
 *
 * Port of the `nargout > 2` branch of matlab/src/api/qsys/qsys_mmk.m: Erlang C
 * by the stable Erlang B recursion, the queue-length and waiting moments, the
 * log-space queue-length law to `nmax`, and with `tPoints`/`percentiles` the
 * waiting/sojourn CDFs and percentiles (the sojourn one by bisection on the
 * hypoexponential tail). Refuses an unstable queue with `LINE:input:Unstable`.
 */
inline QsysRes qsys_mmk_res(double lambda, double mu, unsigned k, const QsysResOptions& o = QsysResOptions()) {
    using namespace resdetail;
    const double kd = static_cast<double>(k);
    const double rho = lambda / mu / kd;
    require_stable(rho, "qsys_mmk");
    const double A = lambda / mu, a = rho;
    double B = 1.0;
    for (unsigned j = 1; j <= k; ++j) B = A * B / (j + A * B);
    const double C = kd * B / (kd - A * (1.0 - B));
    const double theta = kd * mu * (1.0 - a);
    const double EQ = C * a / (1.0 - a);
    const double VQ = a * C * (1.0 + a - a * C) / std::pow(1.0 - a, 2);
    const double EW = C / theta;
    const double VW = C * (2.0 - C) / (theta * theta);
    QsysRes res;
    res.set("meanQueueLength", EQ + A);
    res.set("varQueueLength", VQ + A * (1.0 + C));
    res.set("meanQueueLengthQ", EQ);
    res.set("varQueueLengthQ", VQ);
    res.set("meanWaitingTime", EW);
    res.set("varWaitingTime", VW);
    res.set("meanSojournTime", EW + 1.0 / mu);
    res.set("varSojournTime", VW + 1.0 / (mu * mu));
    res.set("probWait", C);
    res.set("condMeanWaitingTime", 1.0 / theta);
    res.set("throughput", lambda);
    res.set("utilization", a);
    long nmax = o.nmax;
    if (nmax < 0)
        nmax = static_cast<long>(k) +
               std::max(1L, static_cast<long>(std::ceil(std::log(1e-14 * (1.0 - a)) / std::log(a))));
    std::vector<double> logp(static_cast<std::size_t>(nmax + 1)), lognorm;
    for (long n = 0; n <= nmax; ++n) {
        const double nd = static_cast<double>(n);
        logp[static_cast<std::size_t>(n)] = nd * std::log(A) - gammaln(std::min(nd, kd) + 1.0) -
                                            std::max(nd - kd, 0.0) * std::log(kd);
    }
    for (unsigned i = 0; i < k && i < logp.size(); ++i) lognorm.push_back(logp[i]);
    lognorm.push_back(kd * std::log(A) - gammaln(kd + 1.0) - std::log(1.0 - a));
    res.set("queueLengthDist", lognormalize(logp, lognorm));
    const std::function<double(double)> Tccdf = [C, theta, mu](double t) {
        if (t < 0.0) return 1.0;
        if (std::fabs(theta - mu) > 1e-12 * mu) {
            const double G = C * mu / (mu - theta);
            return (1.0 - G) * std::exp(-mu * t) + G * std::exp(-theta * t);
        }
        return (1.0 + C * mu * t) * std::exp(-mu * t);
    };
    if (!o.tPoints.empty()) {
        std::vector<double> wc(o.tPoints.size());
        for (std::size_t i = 0; i < wc.size(); ++i) {
            const double tp = o.tPoints[i];
            wc[i] = (tp >= 0.0 ? 1.0 : 0.0) * (1.0 - C * std::exp(-theta * std::max(tp, 0.0)));
        }
        res.set("tPoints", o.tPoints);
        res.set("waitingTimeCdf", wc);
        res.set("sojournTimeCdf", cdf_of(Tccdf, o.tPoints));
    }
    if (!o.percentiles.empty()) {
        std::vector<double> wp(o.percentiles.size());
        for (std::size_t i = 0; i < wp.size(); ++i)
            wp[i] = std::max(0.0, std::log(100.0 * C / (100.0 - o.percentiles[i])) / theta);
        res.set("percentiles", o.percentiles);
        res.set("waitingTimePercentile", wp);
        res.set("sojournTimePercentile", pct_of(Tccdf, o.percentiles, 50.0 / std::min(mu, theta)));
    }
    res.analyzer = "exact:M/M/" + std::to_string(k);
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_MMK_H

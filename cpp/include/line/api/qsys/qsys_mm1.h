/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_MM1_H
#define LINE_API_QSYS_MM1_H

/**
 * @file
 * @ingroup api_qsys
 * Exact mean response time of the M/M/1 queue.
 *
 * Templated port of matlab/src/api/qsys/qsys_mm1.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mm1.java (identical).
 *
 *   rho = lambda/mu,  W = rho/(1-rho)/lambda
 *
 * Pure field arithmetic, so the function is exact for T = Rational.
 */

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"

namespace line {
namespace qsys {

/**
 * @brief Exact mean response time of the M/M/1 queue.
 *
 * @param lambda arrival rate
 * @param mu     service rate
 * @return W = mean response time, rhohat = rho (MATLAB returns the true rho here)
 */
template <class T>
QsysResult<T> qsys_mm1(const T& lambda, const T& mu) {
    const T one = num_traits<T>::from_int(1);
    const T rho = lambda / mu;
    if (detail::saturated(rho, "qsys_mm1")) return {detail::num_inf<T>(), rho};
    const T W = rho / (one - rho) / lambda;
    return {W, rho};
}

/**
 * @brief The `res` output of qsys_mm1: the full M/M/1 measure set.
 *
 * Port of the `nargout > 2` branch of matlab/src/api/qsys/qsys_mm1.m: queue
 * length and waiting/sojourn moments, the geometric queue-length law to
 * `nmax`, busy and idle periods, and with `tPoints`/`percentiles` the
 * waiting/sojourn CDFs, the busy-period density and the percentiles.
 * Refuses an unstable queue with `LINE:input:Unstable`.
 */
inline QsysRes qsys_mm1_res(double lambda, double mu, const QsysResOptions& o = QsysResOptions()) {
    using namespace resdetail;
    const double rho = lambda / mu;
    require_stable(rho, "qsys_mm1");
    const double ET = 1.0 / (mu * (1.0 - rho));
    QsysRes res;
    res.set("meanQueueLength", rho / (1.0 - rho));
    res.set("varQueueLength", rho / std::pow(1.0 - rho, 2));
    res.set("meanQueueLengthQ", rho * rho / (1.0 - rho));
    res.set("varQueueLengthQ", rho * rho * (1.0 + rho - rho * rho) / std::pow(1.0 - rho, 2));
    res.set("meanWaitingTime", rho * ET);
    res.set("varWaitingTime", rho * (2.0 - rho) / (mu * mu * std::pow(1.0 - rho, 2)));
    res.set("meanSojournTime", ET);
    res.set("varSojournTime", ET * ET);
    res.set("probWait", rho);
    res.set("condMeanWaitingTime", ET);
    res.set("throughput", lambda);
    res.set("utilization", rho);
    long nmax = o.nmax;
    if (nmax < 0) nmax = std::max(1L, static_cast<long>(std::ceil(std::log(1e-14) / std::log(rho))));
    res.set("queueLengthDist", geometric(1.0 - rho, rho, nmax));
    res.set("meanBusyPeriod", (1.0 / mu) / (1.0 - rho));
    res.set("varBusyPeriod", (1.0 + rho) / (mu * mu * std::pow(1.0 - rho, 3)));
    res.set("meanIdlePeriod", 1.0 / lambda);
    if (!o.tPoints.empty()) {
        const std::size_t n = o.tPoints.size();
        std::vector<double> wc(n), sc(n), f(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double tp = o.tPoints[i], t = std::max(tp, 0.0);
            const double ind = tp >= 0.0 ? 1.0 : 0.0;
            wc[i] = ind * (1.0 - rho * std::exp(-t / ET));
            sc[i] = ind * (1.0 - std::exp(-t / ET));
            const double x = 2.0 * t * std::sqrt(lambda * mu);
            if (tp < 0.0) f[i] = 0.0;
            else if (t == 0.0) f[i] = mu;  // lim_{t->0} f(t) = mu
            else f[i] = std::sqrt(mu / lambda) / t * besseli1_scaled(x) * std::exp(x - (lambda + mu) * t);
        }
        res.set("tPoints", o.tPoints);
        res.set("waitingTimeCdf", wc);
        res.set("sojournTimeCdf", sc);
        res.set("busyPeriodPdf", f);
    }
    if (!o.percentiles.empty()) {
        const std::size_t n = o.percentiles.size();
        std::vector<double> sp(n), wp(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double p = o.percentiles[i];
            sp[i] = ET * std::log(100.0 / (100.0 - p));
            wp[i] = std::max(0.0, ET * std::log(100.0 * rho / (100.0 - p)));
        }
        res.set("percentiles", o.percentiles);
        res.set("sojournTimePercentile", sp);
        res.set("waitingTimePercentile", wp);
    }
    res.analyzer = "exact:M/M/1";
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_MM1_H

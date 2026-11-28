/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_MG1_H
#define LINE_API_QSYS_MG1_H

/**
 * @file
 * @ingroup api_qsys
 * Exact mean response time of the M/G/1 queue (Pollaczek-Khinchine).
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mg1.java (identical).
 *
 *   rho = lambda/mu
 *   Q   = rho + rho^2/(2(1-rho)) + lambda^2 cs^2 / mu^2 / (2(1-rho))
 *   W   = Q/lambda,  rhohat = Q/(1+Q)
 *
 * Only integer powers appear, so the function is exact for T = Rational.
 * Note that cs is the coefficient of variation, squared inside the formula.
 */

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"

namespace line {
namespace qsys {

/**
 * @brief Exact mean response time of the M/G/1 queue (Pollaczek-Khinchine).
 *
 * @param lambda arrival rate
 * @param mu     service rate
 * @param cs     coefficient of variation of the service time
 * @return W = mean response time, rhohat = Q/(1+Q)
 */
template <class T>
QsysResult<T> qsys_mg1(const T& lambda, const T& mu, const T& cs) {
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T rho = lambda / mu;
    if (detail::saturated(rho, "qsys_mg1")) return {detail::num_inf<T>(), one};
    const T Q = rho + num_pow_int(rho, 2) / (two * (one - rho)) +
                num_pow_int(lambda, 2) * num_pow_int(cs, 2) / num_pow_int(mu, 2) /
                    (two * (one - rho));
    const T W = Q / lambda;
    return {W, Q / (one + Q)};
}

/**
 * @brief The `res` output of qsys_mg1 (Pollaczek-Khinchine and Takacs).
 *
 * Port of the `nargout > 2` branch of matlab/src/api/qsys/qsys_mg1.m. The
 * variances need the third service moment and are set only when `ES3` is
 * given (pass a negative value for MATLAB's []). Refuses an unstable queue with
 * `LINE:input:Unstable`.
 */
inline QsysRes qsys_mg1_res(double lambda, double mu, double cs, double ES3 = -1.0) {
    using namespace resdetail;
    const double rho = lambda / mu;
    require_stable(rho, "qsys_mg1");
    const double ES = 1.0 / mu;
    const double ES2 = (1.0 + cs * cs) / (mu * mu);
    const double EW = lambda * ES2 / (2.0 * (1.0 - rho));
    QsysRes res;
    res.set("meanQueueLength", lambda * EW + rho);
    res.set("meanQueueLengthQ", lambda * EW);
    res.set("meanWaitingTime", EW);
    res.set("meanSojournTime", EW + ES);
    res.set("probWait", rho);
    res.set("condMeanWaitingTime", EW / rho);
    res.set("throughput", lambda);
    res.set("utilization", rho);
    if (ES3 >= 0.0) {
        const double t3 = lambda * ES3 / (3.0 * (1.0 - rho));
        const double VW = t3 + lambda * lambda * ES2 * ES2 / (4.0 * std::pow(1.0 - rho, 2));
        const double h = lambda * lambda * ES2 / (2.0 * (1.0 - rho));
        res.set("varWaitingTime", VW);
        res.set("varSojournTime", VW + ES2 - ES * ES);
        res.set("varQueueLengthQ", lambda * lambda * t3 + h * h + h);
        res.set("varQueueLength", lambda * lambda * t3 + h * h +
                                      lambda * lambda * (3.0 - 2.0 * rho) * ES2 / (2.0 * (1.0 - rho)) +
                                      rho * (1.0 - rho));
    }
    res.analyzer = "exact:M/G/1";
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_MG1_H

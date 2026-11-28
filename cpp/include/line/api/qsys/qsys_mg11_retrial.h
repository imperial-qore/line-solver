/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG11_RETRIAL_H
#define LINE_API_QSYS_QSYS_MG11_RETRIAL_H

/**
 * @file
 * @ingroup api_qsys
 * Exact mean measures of the single-class M/G/1/1 retrial queue.
 *
 * Port of matlab/src/api/qsys/qsys_mg11_retrial.m. Poisson arrivals of rate
 * lambda find the single server busy with probability rho = lambda/mu and
 * then join an orbit, from which they retry after an exponential delay.
 * Under LINEAR each orbiting customer retries at rate nu; under CONSTANT the
 * orbit as a whole retries at rate nu. The service time has mean 1/mu and
 * squared coefficient of variation cs^2, so b2 = (1+cs^2)/mu^2.
 *
 *   LINEAR   (Falin and Templeton 1997, Sec. 1.3), stable iff rho < 1:
 *     Norb = lambda^2 b2 / (2(1-rho)) + lambda rho / (nu (1-rho))
 *   CONSTANT (Fayolle 1986; Choi, Shin and Ahn 1992), a = nu/(lambda+nu),
 *     stable iff rho < a:
 *     Norb = (rho(1-rho) + lambda^2 b2 / 2) / (a - rho) - rho
 *
 * N = Norb + rho, R = N/lambda (Little), U = rho. An unstable queue raises
 * LINE:input:Unstable. Every operation is rational, so the function is valid
 * for any LINE number type.
 */

#include <string>

#include "line/api/qsys/qsys_retrial_policy.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/** The optional `res` struct of qsys_mg11_retrial. */
template <class T>
struct Mg11RetrialRes {
    T meanQueueLength;
    T meanOrbitLength;
    T meanResponseTime;
    T meanOrbitTime;
    T utilization;
    T probIdle;
    T probBlock;
    bool hasMeanRetrials = false;  ///< false under CONSTANT (MATLAB NaN)
    T meanRetrials;                ///< mean retrials per customer (LINEAR only)
    bool hasProbEmpty = false;     ///< false under LINEAR (MATLAB NaN)
    T probEmpty;                   ///< P(N = 0) = 1 - rho/a (CONSTANT only)
    T throughput;
    RetrialPolicy policy = RetrialPolicy::LINEAR;
};

/** The outputs [N, Norb, R, U, res] of qsys_mg11_retrial. */
template <class T>
struct Mg11RetrialResult {
    T N;     ///< mean number in system (orbit + service)
    T Norb;  ///< mean orbit size
    T R;     ///< mean response time
    T U;     ///< server utilization
    Mg11RetrialRes<T> res;
};

/**
 * @param lambda arrival rate (> 0)
 * @param mu     service rate (> 0)
 * @param cs     coefficient of variation of the service time (>= 0)
 * @param nu     retrial rate (> 0)
 * @param policy LINEAR (default) or CONSTANT
 */
template <class T>
Mg11RetrialResult<T> qsys_mg11_retrial(const T& lambda, const T& mu, const T& cs, const T& nu,
                                       RetrialPolicy policy = RetrialPolicy::LINEAR) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    if (!(lambda > zero) || !(mu > zero) || cs < zero || !(nu > zero))
        throw InputError("qsys_mg11_retrial: Rates must be positive and the coefficient of variation non-negative.");
    const T rho = lambda / mu;
    const T b2 = T((one + cs * cs) / (mu * mu));
    Mg11RetrialResult<T> out;
    if (policy == RetrialPolicy::LINEAR) {
        if (!(rho < one))
            throw InputError(ErrorKind("Unstable"),
                             "qsys_mg11_retrial: unstable retrial queue: rho = " +
                                 std::to_string(num_traits<T>::to_double(rho)) + " >= 1");
        out.Norb = T(lambda * lambda * b2 / (two * (one - rho)) + lambda * rho / (nu * (one - rho)));
    } else {
        const T a = T(nu / (lambda + nu));
        if (!(rho < a))
            throw InputError(ErrorKind("Unstable"),
                             "qsys_mg11_retrial: unstable retrial queue: rho = " +
                                 std::to_string(num_traits<T>::to_double(rho)) + " >= nu/(lambda+nu) = " +
                                 std::to_string(num_traits<T>::to_double(a)));
        out.Norb = T((rho * (one - rho) + lambda * lambda * b2 / two) / (a - rho) - rho);
    }
    out.U = rho;
    out.N = T(out.Norb + rho);
    out.R = T(out.N / lambda);

    Mg11RetrialRes<T>& r = out.res;
    r.meanQueueLength = out.N;
    r.meanOrbitLength = out.Norb;
    r.meanResponseTime = out.R;
    r.meanOrbitTime = T(out.Norb / lambda);
    r.utilization = out.U;
    r.probIdle = T(one - rho);
    r.probBlock = rho;
    r.policy = policy;
    r.throughput = lambda;
    if (policy == RetrialPolicy::LINEAR) {
        T m = T(nu * out.Norb - lambda * rho);
        if (m < zero) m = zero;
        r.hasMeanRetrials = true;
        r.meanRetrials = T(m / lambda);
    } else {
        r.hasProbEmpty = true;
        r.probEmpty = T(one - rho * (lambda + nu) / nu);
    }
    return out;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG11_RETRIAL_H

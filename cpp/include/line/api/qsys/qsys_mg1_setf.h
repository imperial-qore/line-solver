/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG1_SETF_H
#define LINE_API_QSYS_QSYS_MG1_SETF_H

/**
 * @file
 * @ingroup api_qsys
 * M/G/1 under SETF (shortest elapsed time first), the non-preemptive
 * counterpart of FB/LAS.
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1_setf.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mg1_setf.java.
 *
 * SETF ranks waiting jobs by attained service and never interrupts service,
 * so every waiting job has attained service 0 and the FCFS tie break decides
 * the order: SETF is FCFS, and the Pollaczek-Khinchine form
 *
 *   W_k = lambda E[X^2] / (2 (1-rho)) + 1/mu_k
 *
 * is exact for any size law. The former body evaluated one job of mean size
 * x_k = 1/mu_k under FB plus a residual penalty, which read 1.6033 on M/M/1
 * (lambda = 1, mu = 2) against the exact 1.0.
 *
 * ARITHMETIC. Rational operations only; the transcendental gate is kept for
 * API stability.
 *
 * The returned rhohat is Q/(1+Q) with Q = sum_k lambda_k W_k, the qsys family
 * convention; the utilization sum_k rho_k is not part of the return value
 * because MATLAB overwrites it.
 */

#include <cstddef>
#include <vector>

#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

template <class T>
struct Mg1DisciplineResult {
    std::vector<T> W;  ///< per-class mean response time
    T rhohat;          ///< Q/(1+Q) with Q = sum_k lambda_k W_k
};

namespace detail {

/** Shared argument validation for the M/G/1 discipline family. */
template <class T>
T mg1_discipline_check(const char* fn, const std::vector<T>& lambda, const std::vector<T>& mu,
                       const std::vector<T>& cs) {
    const std::size_t K = lambda.size();
    if (mu.size() != K || cs.size() != K)
        throw InputError(std::string(fn) + ": lambda, mu and cs must have the same length");
    if (K == 0) throw InputError(std::string(fn) + ": at least one class is required");
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    T rho = zero;
    for (std::size_t i = 0; i < K; ++i) {
        if (lambda[i] <= zero || mu[i] <= zero)
            throw InputError(std::string(fn) + ": lambda and mu must be positive");
        if (cs[i] < zero) throw InputError(std::string(fn) + ": cs must be non-negative");
        rho += lambda[i] / mu[i];
    }
    if (rho >= one) throw InputError(std::string(fn) + ": system is unstable, rho >= 1");
    return rho;
}

/** rhohat = Q/(1+Q) with Q = sum_k lambda_k W_k. */
template <class T>
T mg1_discipline_rhohat(const std::vector<T>& lambda, const std::vector<T>& W) {
    T Q = num_traits<T>::from_int(0);
    for (std::size_t k = 0; k < W.size(); ++k) Q += lambda[k] * W[k];
    return Q / (num_traits<T>::from_int(1) + Q);
}

}  // namespace detail

/**
 * @brief M/G/1 under SETF (shortest elapsed time first), the non-preemptive
 *        counterpart of FB/LAS.
 *
 * @param lambda per-class arrival rates
 * @param mu     per-class service rates
 * @param cs     per-class coefficients of variation of the service time
 */
template <class T>
Mg1DisciplineResult<T> qsys_mg1_setf(const std::vector<T>& lambda, const std::vector<T>& mu,
                                     const std::vector<T>& cs) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mg1_setf requires transcendental arithmetic");
    const T rho_total = detail::mg1_discipline_check("qsys_mg1_setf", lambda, mu, cs);
    const std::size_t K = lambda.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);

    T lambda_total = zero;
    for (const T& v : lambda) lambda_total += v;

    // SETF never interrupts service, so a waiting job always has attained
    // service 0 and the FCFS tie break decides: SETF is FCFS, and the
    // Pollaczek-Khinchine form is exact for any size law. The former body
    // added a residual penalty to the FB response of one mean-size job and
    // read 1.6033 on M/M/1 (lambda = 1, mu = 2) against the exact 1.0.
    T E_X2 = zero;
    for (std::size_t i = 0; i < K; ++i)
        E_X2 += (lambda[i] / lambda_total) * (one + cs[i] * cs[i]) / (mu[i] * mu[i]);
    Mg1DisciplineResult<T> r;
    r.W.assign(K, zero);
    for (std::size_t k = 0; k < K; ++k)
        r.W[k] = lambda_total * E_X2 / (two * (one - rho_total)) + one / mu[k];
    r.rhohat = detail::mg1_discipline_rhohat(lambda, r.W);
    return r;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG1_SETF_H

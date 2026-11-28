/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG1_LRPT_H
#define LINE_API_QSYS_QSYS_MG1_LRPT_H

/**
 * @file
 * @ingroup api_qsys
 * M/G/1 under LRPT (longest remaining processing time).
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1_lrpt.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mg1_lrpt.java.
 *
 * LRPT gives the server to the job with the most work left, so the slowdown is
 * the same for every job in the system (Wierman and Harchol-Balter,
 * SIGMETRICS 2003, Sec. 3.2):
 *
 *   E[T(x)] = x/(1-rho) + lambda E[X^2] / (2 (1-rho)^2)
 *
 * with rho the total load and E[X^2] the second moment of the mixture size.
 * Only the first term depends on x, so for ANY size law the class mean is the
 * closed form E[T_k] = E[S_k]/(1-rho) + lambda E[X^2]/(2 (1-rho)^2), which is
 * never below FCFS. The former code integrated the exponential case to 20/mu_k
 * only, and answered a non-exponential input with a priority surrogate that
 * ignored cs and fell below FCFS.
 *
 * ARITHMETIC. Rational operations only; the gate is kept for API stability.
 */

#include <cstddef>
#include <vector>

#include "line/api/qsys/qsys_mg1_setf.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/**
 * @brief M/G/1 under LRPT (longest remaining processing time).
 *
 * @param lambda per-class arrival rates
 * @param mu     per-class service rates
 * @param cs     per-class coefficients of variation of the service time
 */
template <class T>
Mg1DisciplineResult<T> qsys_mg1_lrpt(const std::vector<T>& lambda, const std::vector<T>& mu,
                                     const std::vector<T>& cs) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mg1_lrpt requires transcendental arithmetic");
    const T rho_total = detail::mg1_discipline_check("qsys_mg1_lrpt", lambda, mu, cs);
    const std::size_t K = lambda.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);

    Mg1DisciplineResult<T> r;
    T lambda_total = zero;
    for (const T& v : lambda) lambda_total += v;
    T E_X2 = zero;
    for (std::size_t i = 0; i < K; ++i)
        E_X2 += (lambda[i] / lambda_total) * (one + cs[i] * cs[i]) / (mu[i] * mu[i]);
    const T flat = lambda_total * E_X2 / (two * (one - rho_total) * (one - rho_total));
    r.W.assign(K, zero);
    for (std::size_t k = 0; k < K; ++k) r.W[k] = (one / mu[k]) / (one - rho_total) + flat;
    r.rhohat = detail::mg1_discipline_rhohat(lambda, r.W);
    return r;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG1_LRPT_H

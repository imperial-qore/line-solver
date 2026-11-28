/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_GIG1_APPROX_WHITT_H
#define LINE_API_QSYS_GIG1_APPROX_WHITT_H

/**
 * @file
 * @ingroup api_qsys
 * Whitt's approximation of the G/G/1 mean response time.
 *
 * Port of `qsys_gig1_approx_whitt` in
 * python/line_solver/api/qsys/approximations.py. PYTHON-ONLY, and its own
 * docstring says so: there is no `qsys_gig1_approx_whitt.m`.
 *
 * It is the QNA single-server formula of Whitt, BSTJ 62(9), 1983, eqs.
 * (44)-(45): the Kingman diffusion form `Lq = rho^2 (ca^2 + cs^2) / (2 (1 - rho))`
 * multiplied by the correction factor
 *
 *   g = exp(-2 (1-rho) (1-ca^2)^2 / (3 rho (ca^2 + cs^2)))  if ca^2 < 1,
 *   g = 1                                                  if ca^2 >= 1.
 *
 * For ca^2 < 1 it is the Kraemer and Langenbach-Belz factor whatever cs^2 is;
 * for ca^2 >= 1 QNA drops the KLB refinement ("Performance of the QNA", BSTJ
 * 62(9), 1983, Table I: QNA is KLB when ca^2 < 1 and slightly greater when
 * ca^2 > 1). The branch depends on ca^2 alone: the former four-arm version keyed
 * it on cs^2 as well, leaving g = 1 for regular arrivals with bursty service and
 * using KLB's ca^2 > 1 factor for bursty arrivals with regular service, neither
 * of which is QNA.
 *
 * An unstable queue returns an infinite response time and a unit utilization
 * rather than dividing by a non-positive `1 - rho`.
 *
 * ARITHMETIC: transcendental (phi is an exponential).
 */

#include <cmath>
#include <limits>

#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"

namespace line {
namespace qsys {

/**
 * @brief Whitt's approximation of the G/G/1 mean response time.
 *
 * @param lambda arrival rate
 * @param mu     service rate
 * @param ca     coefficient of variation of the interarrival time
 * @param cs     coefficient of variation of the service time
 */
template <class T>
QsysResult<T> qsys_gig1_approx_whitt(const T& lambda, const T& mu, const T& ca, const T& cs) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_gig1_approx_whitt needs exp() for the correction factor");
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T three = num_traits<T>::from_int(3);
    const T rho = lambda / mu;
    if (!(num_traits<T>::to_double(one - rho) > 0.0)) {
        // Unstable: the queue has no stationary response time, and the
        // reference reports that rather than dividing.
        return {num_traits<T>::from_double(std::numeric_limits<double>::infinity()), one};
    }

    const T ca2 = ca * ca, cs2 = cs * cs;
    const double ca2d = num_traits<T>::to_double(ca2);
    T phi = one;
    if (ca2d < 1.0) {
        const T e = T(-two * (one - rho) * (one - ca2) * (one - ca2) / (three * rho * (ca2 + cs2)));
        phi = num_traits<T>::from_double(std::exp(num_traits<T>::to_double(e)));
    }
    // ca^2 >= 1: g = 1 and this is the Kingman diffusion form.

    const T Lq = T(phi * rho * rho * (ca2 + cs2) / (two * (one - rho)));
    const T L = T(Lq + rho);
    const T W = T(L / lambda);
    return {W, detail::rhohat_from_W(W, lambda)};
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_GIG1_APPROX_WHITT_H

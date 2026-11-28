/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MM11_RETRIAL_H
#define LINE_API_QSYS_QSYS_MM11_RETRIAL_H

/**
 * @file
 * @ingroup api_qsys
 * Joint stationary distribution of the M/M/1/1 retrial queue.
 *
 * Port of matlab/src/api/qsys/qsys_mm11_retrial.m. P0[n] and P1[n] are the
 * probabilities that the orbit holds n customers with the server idle and
 * busy, for n = 0..nmax.
 *
 *   LINEAR (Falin and Templeton 1997, Sec. 1.2), a = lambda/nu, rho < 1:
 *     P0[n] = (1-rho)^(a+1) rho^n (a)_n / n!,
 *     P1[n] = (1-rho)^(a+1) rho^(n+1) (a+1)_n / n!
 *     (negative-binomial marginals, computed by a stable term recursion).
 *   CONSTANT (Fayolle 1986), r = lambda(lambda+nu)/(mu nu) < 1,
 *     g = lambda/(lambda+nu): P1[n] = rho r^n p00, P0[n] = g r^n p00 for
 *     n >= 1, P0[0] = p00, p00 = 1/(1 + g r/(1-r) + rho/(1-r)).
 *
 * With nmax < 0 the distribution is truncated once the remaining tail mass
 * falls below 1e-12. N = Norb + rho. An unstable queue raises
 * LINE:input:Unstable. The function needs pow and log, so it requires a
 * transcendental number type.
 */

#include <cmath>
#include <string>
#include <vector>

#include "line/api/qsys/qsys_retrial_policy.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/** The outputs [P0, P1, N, Norb] of qsys_mm11_retrial. */
template <class T>
struct Mm11RetrialResult {
    std::vector<T> P0;  ///< P0[n] = Pr(orbit = n, server idle)
    std::vector<T> P1;  ///< P1[n] = Pr(orbit = n, server busy)
    T N;                ///< mean number in system
    T Norb;             ///< mean orbit size
};

/**
 * @param lambda arrival rate (> 0)
 * @param mu     service rate (> 0)
 * @param nu     retrial rate (> 0)
 * @param policy LINEAR (default) or CONSTANT
 * @param nmax   truncation level; negative = automatic (tail mass < 1e-12)
 */
template <class T>
Mm11RetrialResult<T> qsys_mm11_retrial(const T& lambda, const T& mu, const T& nu,
                                       RetrialPolicy policy = RetrialPolicy::LINEAR, long nmax = -1) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mm11_retrial needs pow and log; use double or real");
    using std::log;
    using std::pow;
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    if (!(lambda > zero) || !(mu > zero) || !(nu > zero))
        throw InputError("qsys_mm11_retrial: Rates must be positive.");
    const T rho = lambda / mu;
    const T tailTol = num_traits<T>::from_double(1e-12);
    Mm11RetrialResult<T> out;
    if (policy == RetrialPolicy::LINEAR) {
        if (!(rho < one))
            throw InputError(ErrorKind("Unstable"),
                             "qsys_mm11_retrial: unstable retrial queue: rho = " +
                                 std::to_string(num_traits<T>::to_double(rho)) + " >= 1");
        const T a = T(lambda / nu);
        out.Norb = T(rho * rho / (one - rho) + lambda * rho / (nu * (one - rho)));
        const T c0 = T(pow(T(one - rho), T(a + one)));
        out.P0.push_back(c0);
        out.P1.push_back(T(rho * c0));
        T t0 = one, t1 = one, mass = T(c0 + rho * c0);
        long n = 0;
        while ((nmax < 0 && T(one - mass) > tailTol) || (nmax >= 0 && n < nmax)) {
            ++n;
            const T nn = num_traits<T>::from_int(n);
            t0 = T(t0 * rho * (a + nn - one) / nn);
            t1 = T(t1 * rho * (a + nn) / nn);
            out.P0.push_back(T(c0 * t0));
            out.P1.push_back(T(rho * c0 * t1));
            mass = T(mass + out.P0.back() + out.P1.back());
            if (n > 10000000L)
                throw InputError("qsys_mm11_retrial: Orbit distribution did not reach the tail tolerance within 1e7 levels.");
        }
    } else {
        const T r = T(lambda * (lambda + nu) / (mu * nu));
        if (!(r < one))
            throw InputError(ErrorKind("Unstable"),
                             "qsys_mm11_retrial: unstable retrial queue: lambda*(lambda+nu)/(mu*nu) = " +
                                 std::to_string(num_traits<T>::to_double(r)) + " >= 1");
        const T g = T(lambda / (lambda + nu));
        const T p00 = T(one / (one + g * r / (one - r) + rho / (one - r)));
        if (nmax < 0) {
            if (r > zero) {
                const double lv = std::ceil(num_traits<T>::to_double(T(log(T(tailTol * (one - r))) / log(r))));
                nmax = lv > 0 ? static_cast<long>(lv) : 0;
            } else {
                nmax = 0;
            }
        }
        T rn = one;
        for (long n = 0; n <= nmax; ++n) {
            out.P1.push_back(T(rho * rn * p00));
            out.P0.push_back(n == 0 ? p00 : T(g * rn * p00));
            rn = T(rn * r);
        }
        out.Norb = T((g + rho) * p00 * r / ((one - r) * (one - r)));
    }
    out.N = T(out.Norb + rho);
    return out;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MM11_RETRIAL_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_POLLING_POLLING_QSYS_1LIMITED_H
#define LINE_API_POLLING_POLLING_QSYS_1LIMITED_H

/**
 * @file
 * @ingroup api_polling
 * Mean waiting times in polling systems: 1-limited and decrementing service,
 * and the pseudo-conservation law.
 *
 * Templated port of matlab/src/api/polling/polling_qsys_1limited.m,
 * polling_qsys_decrementing.m and polling_pcl.m. The MATLAB versions take MAP descriptors and
 * reduce them to the first two moments of the arrival, service and switchover
 * processes; this port takes those moments directly, so the MAP reduction stays
 * in line::mam (map_lambda, map_mean, map_moment, map_var) and the waiting-time
 * formula is a pure rational function of the moments. Callers holding MAPs
 * compose the two.
 *
 * Both formulas stay in the field, so a polling system with rational parameters
 * has an exactly representable mean waiting time. Worth having: the denominator
 * 1 - rho - lambda R vanishes at the stability boundary, and near it a rounded
 * evaluation can return a finite but meaningless number where the exact one
 * shows the pole.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace polling {

/**
 * Per-queue first two moments of the arrival, service and switchover
 * processes, the reduced form both formulas consume.
 */
template <class T>
struct PollingMoments {
    std::vector<T> lambda;  ///< arrival rate per queue
    std::vector<T> b;       ///< mean service time per queue
    std::vector<T> b2;      ///< second raw moment of the service time
    std::vector<T> r;       ///< mean switchover time per queue
    std::vector<T> delta2;  ///< variance of the switchover time per queue

    std::size_t size() const { return lambda.size(); }
    void validate(const char* who) const {
        if (lambda.empty()) throw InputError(std::string(who) + ": empty system");
        if (b.size() != lambda.size() || b2.size() != lambda.size() ||
            r.size() != lambda.size() || delta2.size() != lambda.size())
            throw InputError(std::string(who) + ": moment vectors have different lengths");
    }
};

/**
 * 1-limited polling: one job served per visit.
 *
 * W_i = (1-rho+rho_i)/(1-rho-lambda_i R) * (1-rho)/((1-rho)rho + sum rho_j^2)
 *       * (rho/(2(1-rho)) sum_j lambda_j b2_j + rho sum_j delta2_j/(2R)
 *          + R/(2(1-rho)) sum_j rho_j (1+rho_j))
 *
 * Boxma-Meister approximation, exact for symmetric systems. The last term
 * sums over ALL queues (pseudo-conservation law), not over queue i alone.
 */
template <class T>
std::vector<T> polling_qsys_1limited(const PollingMoments<T>& m) {
    m.validate("polling_qsys_1limited");
    const std::size_t n = m.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);

    std::vector<T> rho1(n);
    T rho = zero, R = zero, sumLb2 = zero, sumDelta2 = zero, sumRho2 = zero, sumRho1pRho = zero;
    for (std::size_t i = 0; i < n; ++i) {
        rho1[i] = m.lambda[i] * m.b[i];
        rho += rho1[i];
        R += m.r[i];
        sumLb2 += m.lambda[i] * m.b2[i];
        sumDelta2 += m.delta2[i];
        sumRho2 += rho1[i] * rho1[i];
        sumRho1pRho += rho1[i] * (one + rho1[i]);
    }
    if (rho >= one) throw NumericError(ErrorKind{"Instability"}, "polling_qsys_1limited: unstable system, rho >= 1");
    if (R == zero) throw InputError("polling_qsys_1limited: zero total switchover time");

    const T den2 = (one - rho) * rho + sumRho2;
    if (den2 == zero) throw NumericError(ErrorKind{"Degenerate"}, "polling_qsys_1limited: degenerate load configuration");

    std::vector<T> W(n);
    for (std::size_t i = 0; i < n; ++i) {
        const T den1 = one - rho - m.lambda[i] * R;
        // AT THE POLE THE ANSWER IS INFINITE, NOT UNAVAILABLE. Queue i is stable
        // under 1-limited service while rho + lambda_i R < 1; on the boundary its
        // mean waiting time diverges, and polling_qsys_1limited.m divides through
        // and returns Inf rather than erroring. Refusing here turned a model the
        // reference answers into a failed solve (polling_klimited, whose second
        // class sits exactly on the boundary). An exact field has no infinity, so
        // there the pole is still reported rather than misrepresented as a number.
        // PAST the boundary the formula turns negative while the wait diverges, so that side is the pole too.
        if (den1 <= zero) {
            if constexpr (num_traits<T>::is_exact) {
                throw NumericError(ErrorKind{"Instability"},
                    "polling_qsys_1limited: queue at or past the stability boundary, "
                    "rho + lambda_i R >= 1, and the exact field has no infinity");
            } else {
                W[i] = num_traits<T>::from_double(std::numeric_limits<double>::infinity());
                continue;
            }
        }
        T w = (one - rho + rho1[i]) / den1;
        w *= (one - rho) / den2;
        w *= rho / (two * (one - rho)) * sumLb2 + rho * sumDelta2 / (two * R) +
             R / (two * (one - rho)) * sumRho1pRho;
        W[i] = w;
    }
    return W;
}

/** Weights and right-hand side of the pseudo-conservation law. */
template <class T>
struct PollingPcl {
    std::vector<T> w;  ///< weight of E[W_i]
    T rhs;             ///< right-hand side
    T pcl;             ///< rhs / sum(w)
};

/**
 * Pseudo-conservation law SUM_i w_i E[W_i] = rhs of a cyclic polling system
 * with Poisson arrivals (Takagi 1988, eq (10); MATLAB polling_pcl.m). code[i]
 * is 'E' (exhaustive), 'G' (gated), 'L' (1-limited) or 'D' (decrementing).
 *
 *   w_i = rho_i (E, G);  rho_i (1 - lambda_i R/(1-rho)) (L);
 *         rho_i (1 - lambda_i (1-rho_i) R/(1-rho)) (D)
 *   rhs = rho SUM lambda_i b2_i/(2(1-rho)) + rho Delta2/(2R)
 *       + R (rho - SUM rho_i^2)/(2(1-rho)) + R/(1-rho) SUM_{G,L} rho_i^2
 *       - R/(2(1-rho)) SUM_D rho_i lambda_i^2 b2_i
 */
template <class T>
PollingPcl<T> polling_pcl(const PollingMoments<T>& m, const std::string& code) {
    m.validate("polling_pcl");
    const std::size_t n = m.size();
    if (code.size() != n) throw InputError("polling_pcl: one discipline per queue is required");
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    T rho = zero, R = zero, D2 = zero, sumsq = zero, sumlb2 = zero;
    std::vector<T> rhoi(n);
    for (std::size_t i = 0; i < n; ++i) {
        rhoi[i] = m.lambda[i] * m.b[i];
        rho = rho + rhoi[i];
        R = R + m.r[i];
        D2 = D2 + m.delta2[i];
        sumsq = sumsq + rhoi[i] * rhoi[i];
        sumlb2 = sumlb2 + m.lambda[i] * m.b2[i];
    }
    PollingPcl<T> out;
    out.w.resize(n);
    T sumGL = zero, sumD = zero, sumw = zero;
    for (std::size_t i = 0; i < n; ++i) {
        switch (std::toupper(static_cast<unsigned char>(code[i]))) {
            case 'E': out.w[i] = rhoi[i]; break;
            case 'G': out.w[i] = rhoi[i]; sumGL = sumGL + rhoi[i] * rhoi[i]; break;
            case 'L':
                out.w[i] = rhoi[i] * (one - m.lambda[i] * R / (one - rho));
                sumGL = sumGL + rhoi[i] * rhoi[i];
                break;
            case 'D':
                out.w[i] = rhoi[i] * (one - m.lambda[i] * (one - rhoi[i]) * R / (one - rho));
                sumD = sumD + rhoi[i] * m.lambda[i] * m.lambda[i] * m.b2[i];
                break;
            default:
                throw UnsupportedError(ErrorKind{"SchedStrategy_POLLING"},
                                       "polling_pcl: unsupported discipline");
        }
        sumw = sumw + out.w[i];
    }
    const T resid = (R > zero) ? rho * D2 / (two * R) : zero;
    out.rhs = rho * sumlb2 / (two * (one - rho)) + resid + R * (rho - sumsq) / (two * (one - rho)) +
              R / (one - rho) * sumGL - R / (two * (one - rho)) * sumD;
    out.pcl = out.rhs / sumw;
    return out;
}

/**
 * Decrementing service. Parameters are compared with the 1e-6 relative
 * tolerance of the MATLAB, JAR and Python versions in floating point, and
 * exactly in an exact field. A symmetric system has the exact closed form
 *
 * W = delta2/(2r) + (N lambda b2 (1 - lambda r) + (r + lambda delta2)(N - rho))
 *                   / (2 (1 - rho - lambda r (N - rho)))
 *
 * and an asymmetric one the approximation W_i = c f_i with
 * f_i = (1-rho_i)/(1-rho-lambda_i(1-rho_i)R), c fixed by the exact
 * pseudo-conservation law (polling_pcl); within about 15% of the exact CTMC
 * on two- and three-queue exponential systems.
 */
/** PCL-scaled approximation of an asymmetric decrementing system. */
template <class T>
std::vector<T> polling_qsys_decrementing_asymmetric(const PollingMoments<T>& m) {
    const std::size_t n = m.size();
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    T rho = zero, R = zero;
    for (std::size_t i = 0; i < n; ++i) {
        rho = rho + m.lambda[i] * m.b[i];
        R = R + m.r[i];
    }
    bool unstable = (one - rho <= zero);
    std::vector<T> f(n);
    for (std::size_t i = 0; i < n; ++i) {
        const T rhoi = m.lambda[i] * m.b[i];
        const T den = one - rho - m.lambda[i] * (one - rhoi) * R;
        if (den <= zero) {
            unstable = true;
            break;
        }
        f[i] = (one - rhoi) / den;
    }
    if (unstable)
        throw NumericError(ErrorKind{"Instability"},
            "polling_qsys_decrementing: unstable system, rho + lambda_i (1 - rho_i) R >= 1 for some queue");
    const PollingPcl<T> p = polling_pcl(m, std::string(n, 'D'));
    T wf = zero;
    for (std::size_t i = 0; i < n; ++i) wf = wf + p.w[i] * f[i];
    const T c = p.rhs / wf;
    for (std::size_t i = 0; i < n; ++i) f[i] = c * f[i];
    return f;
}

template <class T>
std::vector<T> polling_qsys_decrementing(const PollingMoments<T>& m) {
    m.validate("polling_qsys_decrementing");
    const std::size_t n = m.size();
    const auto differs = [](const T& a, const T& c) {
        if constexpr (num_traits<T>::is_exact) {
            return a != c;
        } else {
            const double x = num_traits<T>::to_double(a), y = num_traits<T>::to_double(c);
            const double scale = std::max(std::fabs(x), std::fabs(y));
            return scale > 0.0 && std::fabs(x - y) / scale > 1e-6;
        }
    };
    for (std::size_t i = 1; i < n; ++i)
        if (differs(m.lambda[i], m.lambda[0]) || differs(m.b[i], m.b[0]) ||
            differs(m.b2[i], m.b2[0]) || differs(m.r[i], m.r[0]) ||
            differs(m.delta2[i], m.delta2[0]))
            return polling_qsys_decrementing_asymmetric(m);

    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T N = num_traits<T>::from_int(static_cast<long>(n));
    const T lam = m.lambda[0], b2s = m.b2[0], r = m.r[0], d2 = m.delta2[0];
    const T rho = N * lam * m.b[0];

    const T denom = two * (one - rho - lam * r * (N - rho));
    if (denom <= zero)
        throw NumericError(ErrorKind{"Instability"},
            "polling_qsys_decrementing: unstable system, rho + lambda r (N - rho) >= 1");

    const T residualSwitchover = (r > zero) ? d2 / (two * r) : zero;
    const T w = residualSwitchover +
                (N * lam * b2s * (one - lam * r) + (r + lam * d2) * (N - rho)) / denom;
    return std::vector<T>(n, w);
}

}  // namespace polling
}  // namespace line

#endif  // LINE_API_POLLING_POLLING_QSYS_1LIMITED_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_LTI_ILT_WEIGHTS_H
#define LINE_API_LTI_ILT_WEIGHTS_H

/**
 * @file
 * @ingroup api_lti
 * The table-free Euler and Gaver-Stehfest node/weight generators, shared by
 * `laplace_invert.h` and `api/mam/matlab_ilt.h` (which cannot include the former
 * because that header includes it). MATLAB twins: `euler_get_alpha.m`,
 * `euler_get_omega.m`, `gaver_stehfest_get_alpha.m`, `gaver_stehfest_get_omega.m`.
 */

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

#include "line/util/error.h"

namespace line {
namespace lti {

using Cplx = std::complex<double>;

namespace ltidetail {

/** Binomial coefficient, exactly, for the small n these methods use. */
inline double binom(std::size_t n, std::size_t k) {
    if (k > n) return 0.0;
    double v = 1.0;
    for (std::size_t i = 0; i < k; ++i)
        v = v * static_cast<double>(n - i) / static_cast<double>(i + 1);
    return v;
}

}  // namespace ltidetail

/** Euler nodes: a vertical line at Re = (n-1) log(10) / 6. */
inline std::vector<Cplx> euler_get_alpha(std::size_t n) {
    std::vector<Cplx> a(n);
    for (std::size_t i = 0; i < n; ++i)
        a[i] = Cplx(static_cast<double>(n - 1) * std::log(10.0) / 6.0,
                    M_PI * static_cast<double>(i));
    return a;
}

/**
 * Euler weights before the alternating sign and the scale.
 *
 * The tail is the binomial partial sums that give the Euler acceleration; it is
 * filled BACKWARDS from the last entry, which is what makes the running sum
 * correct.
 */
inline std::vector<double> euler_get_eta(std::size_t n) {
    if (n < 3) throw InputError("euler_get_eta: at least three terms are required");
    std::vector<double> res(n, 0.0);
    res[0] = 0.5;
    for (std::size_t i = 1; i < (n + 1) / 2; ++i) res[i] = 1.0;
    res[n - 1] = 1.0 / std::pow(2.0, (static_cast<double>(n) - 1.0) / 2.0);
    for (std::size_t i = 1; i < (n - 1) / 2; ++i)
        res[n - i - 1] = res[n - i] + std::pow(2.0, (1.0 - static_cast<double>(n)) / 2.0) *
                                          ltidetail::binom((n - 1) / 2, i);
    return res;
}

/** Euler weights: eta, alternating in sign, scaled by 10^((n-1)/6). */
inline std::vector<Cplx> euler_get_omega(std::size_t n) {
    const std::vector<double> eta = euler_get_eta(n);
    std::vector<Cplx> res(n);
    const double scale = std::pow(10.0, (static_cast<double>(n) - 1.0) / 6.0);
    for (std::size_t i = 0; i < n; ++i)
        res[i] = Cplx(scale * ((i % 2 == 0) ? 1.0 : -1.0) * eta[i], 0.0);
    return res;
}

/** Gaver-Stehfest nodes: k log 2, on the REAL axis. */
inline std::vector<double> gaver_stehfest_get_alpha(std::size_t n) {
    if (n % 2 == 1) --n;  // the method is defined for even n only
    std::vector<double> a(n);
    for (std::size_t k = 1; k <= n; ++k) a[k - 1] = static_cast<double>(k) * std::log(2.0);
    return a;
}

/**
 * Gaver-Stehfest weights.
 *
 * They alternate in sign and grow rapidly with n, which is why the method needs
 * more precision than the others rather than more terms.
 */
inline std::vector<double> gaver_stehfest_get_omega(std::size_t n) {
    if (n % 2 == 1) --n;
    if (n == 0) throw InputError("gaver_stehfest_get_omega: at least two terms are required");
    const std::size_t h = n / 2;
    double fact = 1.0;
    for (std::size_t i = 2; i <= h; ++i) fact *= static_cast<double>(i);

    std::vector<double> res(n, 0.0);
    for (std::size_t k = 1; k <= n; ++k) {
        double sum = 0.0;
        for (std::size_t j = (k + 1) / 2; j <= std::min(k, h); ++j)
            sum += std::pow(static_cast<double>(j), static_cast<double>(h + 1)) / fact *
                   ltidetail::binom(h, j) * ltidetail::binom(2 * j, j) *
                   ltidetail::binom(j, k - j);
        res[k - 1] = (((h + k) % 2 == 0) ? 1.0 : -1.0) * std::log(2.0) * sum;
    }
    return res;
}

}  // namespace lti
}  // namespace line

#endif  // LINE_API_LTI_ILT_WEIGHTS_H

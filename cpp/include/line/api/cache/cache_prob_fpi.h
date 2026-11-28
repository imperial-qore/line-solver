/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_CACHE_PROB_FPI_H
#define LINE_API_CACHE_PROB_FPI_H

/**
 * @file
 * @ingroup api_cache
 * Cache hit and miss probabilities from the fixed-point multipliers.
 *
 * Templated port of matlab/src/api/cache/cache_prob_fpi.m, cross-checked
 * against jar/src/main/java/jline/api/cache/Cache_prob_fpi.java.
 *
 * With S(i) = sum_l gamma(i,l) xi(l) from cache_xi_fp,
 *
 *   prob(i,1)   = 1 / (1 + S(i))          (miss)
 *   prob(i,1+l) = gamma(i,l) xi(l) / (1 + S(i))   (item i in list l)
 *
 * ARITHMETIC: transcendental, inherited from cache_xi_fp's tolerance-stopped
 * iteration.
 *
 * Each row sums to 1, and column 1+l sums over items to m(l), which is the
 * equation cache_xi_fp solves. Until 2026-11-14 all four codebases wrote the
 * AGGREGATE hit probability S/(1+S) into every list column (a scalar broadcast
 * in MATLAB), so a row summed to 1 + (h-1) S/(1+S) whenever h > 1.
 */

#include <cstddef>
#include <vector>

#include "line/api/cache/cache_xi_fp.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace cache {

/**
 * @brief Cache hit and miss probabilities from the fixed-point multipliers.
 *
 * @param gamma (n x h) access factors
 * @param m     (h) list capacities
 * @return (n x (h+1)); column 0 miss, column 1+l the probability of list l
 */
template <class T>
Matrix<T> cache_prob_fpi(const Matrix<T>& gamma, const std::vector<int>& m) {
    static_assert(num_traits<T>::has_transcendental,
                  "cache_prob_fpi requires transcendental arithmetic");
    const std::size_t n = gamma.rows();
    const std::size_t h = gamma.cols();
    const CacheXiFpResult<T> f = cache_xi_fp(gamma, m);

    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    Matrix<T> prob(n, h + 1, zero);
    for (std::size_t i = 0; i < n; ++i) {
        T s = zero;
        for (std::size_t l = 0; l < h; ++l) s += gamma(i, l) * f.xi[l];
        const T den = one + s;
        prob(i, 0) = one / den;
        for (std::size_t l = 0; l < h; ++l) prob(i, 1 + l) = gamma(i, l) * f.xi[l] / den;
    }
    return prob;
}

}  // namespace cache
}  // namespace line

#endif  // LINE_API_CACHE_PROB_FPI_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_AOI_LST_EXP_H
#define LINE_API_AOI_LST_EXP_H

/**
 * @file
 * @ingroup api_aoi
 * Laplace-Stieltjes transform of an exponential distribution.
 *
 * Templated port of matlab/src/api/aoi/aoi_lst_exp.m, cross-checked against
 * Aoi_lst.exp in jar/src/main/java/jline/api/aoi/Aoi_lst.java (identical).
 *
 *   H*(s) = mu / (mu + s)
 *
 * A rational function of s, so it is exact in the field: an exact-arithmetic
 * caller gets the true transform value at any rational s, which is what makes
 * the AoI closed forms checkable term by term.
 */

#include "line/api/aoi/aoi_types.h"
#include "line/num/number.h"

namespace line {
namespace aoi {

/**
 * @brief Laplace-Stieltjes transform of an exponential distribution.
 *
 * @param mu rate, > 0 (mean 1/mu)
 * @return   s -> mu/(mu+s)
 */
template <class T>
Lst<T> aoi_lst_exp(const T& mu) {
    detail::require_positive(mu, "aoi_lst_exp", "the rate mu");
    Lst<T> lst = [mu](const T& s) { return T(mu / (mu + s)); };
    if constexpr (std::is_same<T, double>::value)
        lst.set_complex([mu](const std::complex<double>& s) { return mu / (mu + s); });
    return lst;
}

}  // namespace aoi
}  // namespace line

#endif  // LINE_API_AOI_LST_EXP_H

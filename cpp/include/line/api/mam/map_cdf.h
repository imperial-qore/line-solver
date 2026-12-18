/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MAM_MAP_CDF_H
#define LINE_API_MAM_MAP_CDF_H

/**
 * @file
 * @ingroup api_mam
 * Cumulative distribution of the inter-arrival time of a MAP.
 *
 * Templated port of matlab/lib/kpctoolbox/map/map_cdf.m, cross-checked against
 * jar/src/main/java/jline/api/mam/Map_cdf.java.
 *
 * Conditional on the phase pie seen by an arrival, the next inter-arrival time
 * is phase-type with representation (pie, D0), so
 *
 *   F(t) = 1 - pie exp(D0 t) e,     f(t) = pie exp(D0 t) (-D0) e.
 *
 * ARITHMETIC: exp(D0 t) is a tolerance-controlled approximation, so both
 * functions require transcendental arithmetic; pie itself is exact (a linear
 * solve, see map_moment.h).
 *
 * EVALUATION, as in MATLAB map_cdf.m: the CDF is read from the absorbing
 * column of the phase process with an absorbing state appended. With
 * d = -D0 e the exit-rate vector,
 *
 *   exp([D0 d; 0 0] t) = [exp(D0 t), (I - exp(D0 t)) e; 0 1],
 *
 * so F(t) = pie (I - exp(D0 t)) e is the inner product of pie with the first
 * n entries of the last column. This is the same value as 1 - pie exp(D0 t) e
 * but it is never formed as a difference with one, which has no correct digit
 * at small t (relative error 1 at t = 1e-12 on a PH-3, measured against
 * 50-digit arithmetic), whereas the absorbing column keeps full relative
 * accuracy (1e-15 on an MMPP-2 and an ME-3 from t = 1e-12 to the mean). It
 * uses no sign property of D0, so it is valid for an ME/RAP representation
 * as well. The JAR uniformizes a sub-generator D0 (also accurate) and clamps
 * a NaN value to the previous finite one, which is a workaround, not a
 * definition, and is not reproduced.
 */

#include <cstddef>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/expm.h"
#include "line/util/linalg.h"
#include "line/util/matrix.h"

namespace line {
namespace mam {

/**
 * Cumulative distribution of the inter-arrival time at the given points.
 *
 * @param m      the MAP (D0, D1)
 * @param points evaluation times, each >= 0
 * @return F(t) = Pr[T <= t] in the order of points
 */
template <class T>
std::vector<T> map_cdf(const Map<T>& m, const std::vector<T>& points) {
    static_assert(num_traits<T>::has_transcendental, "map_cdf requires transcendental arithmetic");
    const std::vector<T> pie = map_pie(m);
    const T zero = num_traits<T>::from_int(0);
    const std::size_t n = m.D0.rows();
    // A = [D0 d; 0 0] with d = -D0 e, the generator with an absorbing state.
    Matrix<T> A(n + 1, n + 1, zero);
    for (std::size_t i = 0; i < n; ++i) {
        T d = zero;
        for (std::size_t j = 0; j < n; ++j) {
            A(i, j) = m.D0(i, j);
            d -= m.D0(i, j);
        }
        A(i, n) = d;
    }
    std::vector<T> out;
    out.reserve(points.size());
    for (std::size_t k = 0; k < points.size(); ++k) {
        if (points[k] < zero) throw InputError("map_cdf: negative evaluation point");
        if (points[k] == zero) {
            out.push_back(zero);
            continue;
        }
        const Matrix<T> E = expm(A, points[k]);
        T s = zero;
        for (std::size_t i = 0; i < n; ++i) s += pie[i] * E(i, n);
        out.push_back(s);
    }
    return out;
}

}  // namespace mam
}  // namespace line

#endif  // LINE_API_MAM_MAP_CDF_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_IBJB_BOUNDS_H
#define LINE_API_PFQN_PFQN_IBJB_BOUNDS_H

/**
 * @file
 * @ingroup api_pfqn
 * Dallery (1987) improved balanced job bounds for single-class closed
 * networks of single-server stations and a delay station.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_ibjb_bounds.m (native Python
 * twin: python/line_solver/api/pfqn/throughput_bounds.py). Y. Dallery, "An
 * Improved Balanced Job Bound Analysis of Closed Queueing Networks", Oper.
 * Res. Lett. 6(2) (1987) 77-82. With R0 = sum L, Lb = max L,
 * Lc = sum L.^2/R0 and Ld = sum L.^2/(R0+Z):
 *
 *   Theorem 1 (Z = 0)  N/(R0+(N-1)Lb) <= X(N) <= N/(R0+(N-1)Lc)
 *   Theorem 2 (Z > 0)  N/(R0+Z+(N-1)Lb) <= X(N)
 *                      <= min(N/(R0+Z+(N-1)Ld), N/(R0+(N-1)Lc))
 *
 * The upper side is also capped by the bottleneck 1/Lb, the ABA bound the
 * paper pairs it with (Sec. 3), since the tight upper BJB tends to
 * 1/Lc >= 1/Lb.
 *
 * ARITHMETIC: field operations and comparisons only. Exact under Rational.
 */

#include <cstddef>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace pfqn {

/** Return value of pfqn_ibjb_bounds, mirroring [Xlo, Xhi]. */
template <class T>
struct IbjbBounds {
    T Xlo;
    T Xhi;
};

/**
 * @brief Dallery (1987) improved balanced job bounds.
 *
 * @param Lin (M) loadings of the single-server stations; zeros are dropped
 * @param N population, at least 1
 * @param Z total loading of the delay station
 */
template <class T>
IbjbBounds<T> pfqn_ibjb_bounds(const std::vector<T>& Lin, int N, const T& Z) {
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    std::vector<T> L;
    for (const T& x : Lin)
        if (x > zero) L.push_back(x);
    if (L.empty())
        throw InputError(ErrorKind{"Invalid"},
                         "pfqn_ibjb_bounds needs at least one station with positive loading.");
    if (N < 1) throw InputError(ErrorKind{"Invalid"}, "pfqn_ibjb_bounds needs N >= 1.");
    const T NT = num_traits<T>::from_int(N), N1 = num_traits<T>::from_int(N - 1);
    T R0 = zero, Lb = L[0], S2 = zero;
    for (const T& x : L) {
        R0 += x;
        S2 += x * x;
        if (x > Lb) Lb = x;
    }
    const T Lc = T(S2 / R0);
    IbjbBounds<T> out;
    out.Xlo = T(NT / T(R0 + Z + N1 * Lb));
    out.Xhi = T(NT / T(R0 + N1 * Lc));
    if (Z > zero) {
        const T Ld = T(S2 / T(R0 + Z));
        const T x2 = T(NT / T(R0 + Z + N1 * Ld));
        if (x2 < out.Xhi) out.Xhi = x2;
    }
    const T cap = T(one / Lb);
    if (cap < out.Xhi) out.Xhi = cap;
    return out;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_IBJB_BOUNDS_H

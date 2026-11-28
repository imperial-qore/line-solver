/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_KRIZ_BOUNDS_H
#define LINE_API_PFQN_PFQN_KRIZ_BOUNDS_H

/**
 * @file
 * @ingroup api_pfqn
 * Kriz (1984) closed-form throughput bounds for single-class closed networks
 * of single-server stations and delay servers.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_kriz_bounds.m (native Python
 * twin: python/line_solver/api/pfqn/throughput_bounds.py). J. Kriz,
 * "Throughput Bounds for Closed Queueing Networks", Perform. Eval. 4 (1984)
 * 1-10. With loadings t_m (= L), T = sum t_m, r = Z + T, t' = max t_m and
 * t'' = T/w (w stations):
 *
 *   bottleneck (6)   X <= min(N/r, 1/t')
 *   Thm 5.1 (26a)    X >= 2N/(b1+sqrt(b1^2-4 a1 N)),
 *                    a1 = ((N-1)/N) Z t', b1 = r + (N-1) t'
 *   Thm 5.1 (26b)    X <= min(2N/(b2+sqrt(b2^2-4 a2 N)), 1/t'),
 *                    a2 = Z t'', b2 = r + (N-1) t''
 *   Thm 4.2 (21)     X <= N/(Z + (N-1-Z y(N-1) + B(N)) t'),
 *                    y(N-1) = min((N-1)/r, 1/t') as in Sec. 6
 *   Thm 5.2 (28)     X <= 2N/(b+sqrt(b^2-4 a N)), a = Z t', b = Z + (N-1+B(N)) t'
 *   B(N) = w1 + w2 (t2/t')^N (eq. 22), w1 stations at t', w2 at the second
 *   largest loading t2.
 *
 * For level i >= 1 the Theorem-3.2 balanced hierarchy (eq. 16) is added:
 * Y_0 = 0, Y_i(N) = N/(r + (N-1-Z Y_{i-1}(N-1)) t') below and
 * Ybar_0 = min(N/r,1/t'), Ybar_i(N) = min(N/(r + (N-1-Z Ybar_{i-1}(N-1)) t''),
 * 1/t') above; levels above N are capped at N. Xlo is the larger of the valid
 * lower bounds and Xhi the smallest valid upper bound.
 *
 * ARITHMETIC. The square-root bounds need sqrt, so the routine is gated on
 * num_traits<T>::has_transcendental, as pfqn_sib is.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace pfqn {

/** Every individual bound of pfqn_kriz_bounds, MATLAB's info struct. */
template <class T>
struct KrizBoundsInfo {
    T Ys_lo, Ys_hi, Ye, Yes, Xab;
    T Ylo_i, Yhi_i;      ///< the Theorem-3.2 pair; meaningful only when has_level
    bool has_level = false;  ///< false where MATLAB reports NaN (level 0)
    int level = 0;       ///< the level used, min(level, N)
    T B;                 ///< B(N) of eq. (22)
};

/** Return value of pfqn_kriz_bounds, mirroring [Xlo, Xhi, info]. */
template <class T>
struct KrizBounds {
    T Xlo;
    T Xhi;
    KrizBoundsInfo<T> info;
};

/**
 * @brief Kriz (1984) throughput bounds.
 *
 * @param L     (M) loadings of the single-server stations; zeros are dropped
 * @param N     population, at least 1
 * @param Z     total loading of the delay servers
 * @param level Theorem-3.2 hierarchy level (0: closed forms only)
 */
template <class T>
KrizBounds<T> pfqn_kriz_bounds(const std::vector<T>& Lin, int N, const T& Z, int level = 0) {
    static_assert(num_traits<T>::has_transcendental,
                  "pfqn_kriz_bounds requires transcendental arithmetic (the square-root bounds)");
    using std::sqrt;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    std::vector<T> L;
    for (const T& x : Lin)
        if (x > zero) L.push_back(x);
    if (L.empty())
        throw InputError(ErrorKind{"Invalid"},
                         "pfqn_kriz_bounds needs at least one station with positive loading.");
    if (N < 1) throw InputError(ErrorKind{"Invalid"}, "pfqn_kriz_bounds needs N >= 1.");
    level = std::max(0, level);
    const T NT = num_traits<T>::from_int(N), N1 = num_traits<T>::from_int(N - 1);
    const T w = num_traits<T>::from_int(static_cast<long>(L.size()));
    T Ts = zero, tp = L[0];
    for (const T& x : L) {
        Ts += x;
        if (x > tp) tp = x;
    }
    const T r = T(Z + Ts);
    const T tpp = T(Ts / w);
    const T eps12 = num_traits<T>::from_double(1e-12);
    long w1 = 0;
    std::vector<T> rest;
    for (const T& x : L) {
        const T d = x > tp ? T(x - tp) : T(tp - x);
        if (d <= T(eps12 * tp))
            ++w1;
        else
            rest.push_back(x);
    }
    T B = num_traits<T>::from_int(w1);
    if (!rest.empty()) {
        T t2 = rest[0];
        for (const T& x : rest)
            if (x > t2) t2 = x;
        long w2 = 0;
        for (const T& x : rest) {
            const T d = x > t2 ? T(x - t2) : T(t2 - x);
            if (d <= T(eps12 * t2)) ++w2;
        }
        B = T(B + num_traits<T>::from_int(w2) * num_pow_int(T(t2 / tp), static_cast<unsigned>(N)));
    }
    const auto tmin = [](const T& a, const T& b) -> T { return a < b ? a : b; };
    const auto tmax0 = [&zero](const T& a) -> T { return a > zero ? a : zero; };
    const T inv_tp = T(one / tp);
    const T four = num_traits<T>::from_int(4), two = num_traits<T>::from_int(2);

    KrizBounds<T> out;
    KrizBoundsInfo<T>& info = out.info;
    info.B = B;
    info.Xab = tmin(T(NT / r), inv_tp);                                       // eq. (6)
    const T a1 = T(T(N1 / NT) * Z * tp);
    const T b1 = T(r + N1 * tp);
    info.Ys_lo = T(two * NT / T(b1 + sqrt(tmax0(T(b1 * b1 - four * a1 * NT)))));  // eq. (26a)
    const T a2 = T(Z * tpp);
    const T b2 = T(r + N1 * tpp);
    info.Ys_hi = tmin(T(two * NT / T(b2 + sqrt(tmax0(T(b2 * b2 - four * a2 * NT))))), inv_tp);  // eq. (26b)
    const T y = tmin(T(N1 / r), inv_tp);
    info.Ye = T(NT / T(Z + T(N1 - Z * y + B) * tp));                          // eq. (21)
    const T a = T(Z * tp);
    const T b = T(Z + T(N1 + B) * tp);
    info.Yes = T(two * NT / T(b + sqrt(tmax0(T(b * b - four * a * NT)))));      // eq. (28)

    info.Ylo_i = zero;
    info.Yhi_i = zero;
    const int lev = std::min(level, N);
    info.level = lev;
    if (lev >= 1) {
        // Theorem 3.2: level lev at N, from level 0 at N-lev upwards.
        info.has_level = true;
        const int n0 = N - lev;
        T Ylo = zero;
        T Yhi = n0 > 0 ? tmin(T(num_traits<T>::from_int(n0) / r), inv_tp) : zero;
        for (int j = 1; j <= lev; ++j) {
            const int n = n0 + j;
            const T nT = num_traits<T>::from_int(n), nm1 = num_traits<T>::from_int(n - 1);
            Ylo = T(nT / T(r + T(nm1 - Z * Ylo) * tp));
            Yhi = tmin(T(nT / T(r + T(nm1 - Z * Yhi) * tpp)), inv_tp);
        }
        info.Ylo_i = Ylo;
        info.Yhi_i = Yhi;
    }

    out.Xlo = info.Ys_lo;
    if (info.has_level && info.Ylo_i > out.Xlo) out.Xlo = info.Ylo_i;
    out.Xhi = tmin(tmin(info.Xab, info.Ys_hi), tmin(info.Ye, info.Yes));
    if (info.has_level) out.Xhi = tmin(out.Xhi, info.Yhi_i);
    return out;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_KRIZ_BOUNDS_H

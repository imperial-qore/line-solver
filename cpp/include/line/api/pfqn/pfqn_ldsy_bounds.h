/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_LDSY_BOUNDS_H
#define LINE_API_PFQN_PFQN_LDSY_BOUNDS_H

/**
 * @file
 * @ingroup api_pfqn
 * Shanthikumar-Yao (1988) throughput bounds for single-class closed networks
 * with arbitrary queue-dependent service rates.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_ldsy_bounds.m (native Python
 * twin: python/line_solver/api/pfqn/throughput_bounds.py). J. G. Shanthikumar
 * and D. D. Yao, "Throughput Bounds for Closed Queueing Networks with
 * Queue-Dependent Service Rates", Perform. Eval. 9 (1988) 69-78. Station i at
 * population n has demand L(i)/mu(i,n). A station whose scaling is
 * mu(i,1)*n for every n <= N is an infinite server on the reachable range and
 * is moved into Z exactly. Then:
 *
 *   Thm 3.1, both sides: the fixed-rate networks at the per-station minimum
 *     and maximum rate over n = 1..N, solved exactly by MVA.
 *   Thm 3.2, lower, when every rate function is nondecreasing: the
 *     maximum-rate network with N-|a| jobs, a_i = n_i - 1, n_i the first
 *     population at which station i reaches its maximum rate.
 *   Thm 3.3, both sides (closed form): mu*_i = max_n N mu_i(n)/n (upper) and
 *     min_n N mu_i(n)/n (lower), X <= or >= 1/(sum_i L_i/mu*_i + Z/N).
 *   Thm 4.2, lower, at a c-server station (mu = mu1*min(n,c), 1 < c < N): a
 *     single server of rate c*mu1 plus an infinite server of rate
 *     c*mu1/(c-1); every other load-dependent station is first set to its
 *     minimum rate.
 *   Sec. 4.2, upper: each load-dependent station becomes K single servers of
 *     rate max_n (n+K-1) mu(n)/n; the balanced-load upper bound of the result,
 *     capped by its bottleneck, is minimized over the common K by the paper's
 *     stop-when-it-stops-improving scan.
 *
 * Xlo is the largest applicable lower bound, Xhi the smallest upper.
 *
 * ARITHMETIC: field operations and comparisons only (the integer server
 * count c of Thm 4.2 is read by rounding, as MATLAB does). Exact under
 * Rational.
 */

#include <cmath>
#include <cstddef>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace pfqn {

/** Each bound of pfqn_ldsy_bounds, MATLAB's info struct; has_* false where MATLAB has NaN. */
template <class T>
struct LdsyBoundsInfo {
    T thm31_lo, thm31_hi, thm32_lo, thm33_lo, thm33_hi, thm42_lo, sec42_bjb, sec42_hi;
    bool has_thm31_lo = false, has_thm31_hi = false, has_thm32_lo = false, has_thm33_lo = false,
         has_thm33_hi = false, has_thm42_lo = false, has_sec42_bjb = false, has_sec42_hi = false;
    int Kopt = 0;  ///< 0 where MATLAB has NaN
};

/** Return value of pfqn_ldsy_bounds, mirroring [Xlo, Xhi, info]. */
template <class T>
struct LdsyBounds {
    T Xlo;
    T Xhi;
    LdsyBoundsInfo<T> info;
};

namespace detail {

/** Exact single-class MVA throughput, fixed-rate single servers D, think time Z. */
template <class T>
T ldsy_mva_x(const std::vector<T>& D, int N, const T& Z) {
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    std::vector<T> Q(D.size(), zero), R(D.size(), zero);
    T X = zero;
    for (int n = 1; n <= N; ++n) {
        T s = Z;
        for (std::size_t i = 0; i < D.size(); ++i) {
            R[i] = T(D[i] * T(one + Q[i]));
            s += R[i];
        }
        X = T(num_traits<T>::from_int(n) / s);
        for (std::size_t i = 0; i < D.size(); ++i) Q[i] = T(X * R[i]);
    }
    return X;
}

}  // namespace detail

/**
 * @brief Shanthikumar-Yao (1988) throughput bounds for queue-dependent rates.
 *
 * @param Lin  (M) base demands
 * @param N    population, at least 1
 * @param Zin  total think time of the infinite-server stations
 * @param muIn (M x Nmu) rate scaling, the pfqn_mvald convention; columns beyond
 *             Nmu repeat the last one (limited load dependence). Empty for ones.
 */
template <class T>
LdsyBounds<T> pfqn_ldsy_bounds(const std::vector<T>& Lin, int N, const T& Zin, const Matrix<T>& muIn) {
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const std::size_t M = Lin.size();
    if (N < 1) throw InputError(ErrorKind{"Invalid"}, "pfqn_ldsy_bounds needs N >= 1.");
    const std::size_t NN = static_cast<std::size_t>(N);
    Matrix<T> mu0(M, NN, one);
    if (!muIn.empty()) {
        if (muIn.rows() != M)
            throw InputError(ErrorKind{"Invalid"}, "pfqn_ldsy_bounds: mu must have one row per station.");
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t n = 0; n < NN; ++n)
                mu0(i, n) = muIn(i, n < muIn.cols() ? n : muIn.cols() - 1);
    }
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t n = 0; n < NN; ++n)
            if (!std::isfinite(num_traits<T>::to_double(mu0(i, n))) || !(mu0(i, n) > zero))
                throw InputError(ErrorKind{"Invalid"},
                                 "pfqn_ldsy_bounds: rate scalings must be finite and positive.");
    const T tol = num_traits<T>::from_double(1e-12);
    const auto tabs = [](const T& x) -> T { return x < T(0) ? T(-x) : x; };
    T Z = Zin;
    std::vector<T> L;
    std::vector<std::vector<T> > mu;
    for (std::size_t i = 0; i < M; ++i) {
        if (!(Lin[i] > zero)) continue;
        // Exact reduction: an infinite server on 1..N is a delay.
        bool isinfst = true;
        for (std::size_t n = 0; n < NN && isinfst; ++n) {
            const T lin = T(mu0(i, 0) * num_traits<T>::from_int(static_cast<long>(n + 1)));
            if (tabs(T(mu0(i, n) - lin)) > T(tol * lin)) isinfst = false;
        }
        if (isinfst) {
            Z += T(Lin[i] / mu0(i, 0));
            continue;
        }
        L.push_back(Lin[i]);
        std::vector<T> row(NN);
        for (std::size_t n = 0; n < NN; ++n) row[n] = mu0(i, n);
        mu.push_back(row);
    }
    LdsyBounds<T> out;
    LdsyBoundsInfo<T>& info = out.info;
    const T NT = num_traits<T>::from_int(N);
    if (L.empty()) {
        if (!(Z > zero))
            throw InputError(ErrorKind{"Invalid"},
                             "pfqn_ldsy_bounds needs a station with positive demand or a positive think time.");
        const T X = T(NT / Z);
        info.thm31_lo = info.thm31_hi = info.thm33_lo = info.thm33_hi = X;
        info.has_thm31_lo = info.has_thm31_hi = info.has_thm33_lo = info.has_thm33_hi = true;
        out.Xlo = X;
        out.Xhi = X;
        return out;
    }
    const std::size_t Ms = L.size();
    std::vector<T> muL(Ms), muU(Ms);
    std::vector<bool> isld(Ms);
    for (std::size_t i = 0; i < Ms; ++i) {
        muL[i] = mu[i][0];
        muU[i] = mu[i][0];
        for (std::size_t n = 1; n < NN; ++n) {
            if (mu[i][n] < muL[i]) muL[i] = mu[i][n];
            if (mu[i][n] > muU[i]) muU[i] = mu[i][n];
        }
        isld[i] = T(muU[i] - muL[i]) > T(tol * muU[i]);
    }
    std::vector<T> lows, highs;

    // Theorem 3.1
    {
        std::vector<T> Dlo(Ms), Dhi(Ms);
        for (std::size_t i = 0; i < Ms; ++i) {
            Dlo[i] = T(L[i] / muL[i]);
            Dhi[i] = T(L[i] / muU[i]);
        }
        info.thm31_lo = detail::ldsy_mva_x(Dlo, N, Z);
        info.thm31_hi = detail::ldsy_mva_x(Dhi, N, Z);
        info.has_thm31_lo = info.has_thm31_hi = true;
        lows.push_back(info.thm31_lo);
        highs.push_back(info.thm31_hi);
    }

    // Theorem 3.2 (nondecreasing rates)
    bool nondecr = true;
    if (N != 1)
        for (std::size_t i = 0; i < Ms && nondecr; ++i)
            for (std::size_t n = 1; n < NN; ++n)
                if (T(mu[i][n] - mu[i][n - 1]) < T(-(tol * mu[i][n]))) {
                    nondecr = false;
                    break;
                }
    if (nondecr) {
        long A = 0;
        for (std::size_t i = 0; i < Ms; ++i) {
            const T thr = T(muU[i] * T(one - tol));
            std::size_t a = 0;
            while (a < NN && mu[i][a] < thr) ++a;
            A += static_cast<long>(a);
        }
        if (A < N) {
            std::vector<T> D(Ms);
            for (std::size_t i = 0; i < Ms; ++i) D[i] = T(L[i] / muU[i]);
            info.thm32_lo = detail::ldsy_mva_x(D, static_cast<int>(N - A), Z);
            info.has_thm32_lo = true;
            lows.push_back(info.thm32_lo);
        }
    }

    // Theorem 3.3 (closed form)
    {
        T shi = T(Z / NT), slo = T(Z / NT);
        for (std::size_t i = 0; i < Ms; ++i) {
            T rmax = T(NT * mu[i][0]), rmin = rmax;
            for (std::size_t n = 1; n < NN; ++n) {
                const T rr = T(NT * mu[i][n] / num_traits<T>::from_int(static_cast<long>(n + 1)));
                if (rr > rmax) rmax = rr;
                if (rr < rmin) rmin = rr;
            }
            shi += T(L[i] / rmax);
            slo += T(L[i] / rmin);
        }
        info.thm33_hi = T(one / shi);
        info.thm33_lo = T(one / slo);
        info.has_thm33_hi = info.has_thm33_lo = true;
        lows.push_back(info.thm33_lo);
        highs.push_back(info.thm33_hi);
    }

    // Theorem 4.2 (c-server stations)
    {
        std::vector<bool> isms(Ms, false);
        std::vector<long> cvec(Ms, 0);
        bool any = false;
        for (std::size_t i = 0; i < Ms; ++i) {
            const long c = std::lround(num_traits<T>::to_double(T(mu[i][NN - 1] / mu[i][0])));
            if (!(c > 1 && c < N)) continue;
            bool ok = true;
            for (std::size_t n = 0; n < NN && ok; ++n) {
                const T cap = num_traits<T>::from_int(static_cast<long>(n + 1) < c ? static_cast<long>(n + 1) : c);
                const T shape = T(mu[i][n] / mu[i][0]);
                if (tabs(T(shape - cap)) > T(tol * cap)) ok = false;
            }
            if (ok) {
                isms[i] = true;
                cvec[i] = c;
                any = true;
            }
        }
        if (any) {
            std::vector<T> Dq(Ms);
            for (std::size_t i = 0; i < Ms; ++i) Dq[i] = T(L[i] / muL[i]);  // Thm 3.1 step at the other LD stations
            T Zq = Z;
            for (std::size_t i = 0; i < Ms; ++i) {
                if (!isms[i]) continue;
                const T m1 = mu[i][0];
                const T cT = num_traits<T>::from_int(cvec[i]);
                Dq[i] = T(L[i] / T(cT * m1));
                Zq += T(L[i] * T(cT - one) / T(cT * m1));
            }
            info.thm42_lo = detail::ldsy_mva_x(Dq, N, Zq);
            info.has_thm42_lo = true;
            lows.push_back(info.thm42_lo);
        }
    }

    // Section 4.2 upper bound over a common K, scanned from K = 1 until the
    // balanced-load bound UB(K) stops improving; every scanned K gives a valid
    // bound, further capped by the bottleneck of its network.
    bool anyld = false;
    for (std::size_t i = 0; i < Ms; ++i) anyld = anyld || isld[i];
    if (anyld) {
        bool havePrev = false, haveBest = false;
        T prevUb = zero, best = zero;
        int Kopt = 1;
        for (int K = 1; K <= N; ++K) {
            const T KT = num_traits<T>::from_int(K);
            T Dtot = zero, Dmax = zero;
            long Mtot = 0;
            bool firstD = true;
            for (std::size_t i = 0; i < Ms; ++i) {
                T Di;
                if (!isld[i]) {
                    // a station whose rate is constant on 1..N serves at that rate, not at 1
                    Di = T(L[i] / mu[i][0]);
                    Dtot += Di;
                    Mtot += 1;
                } else {
                    T muStar = zero;
                    for (std::size_t n = 0; n < NN; ++n) {
                        const T nT = num_traits<T>::from_int(static_cast<long>(n + 1));
                        const T v = T(T(nT + KT - one) * mu[i][n] / nT);
                        if (n == 0 || v > muStar) muStar = v;
                    }
                    Di = T(L[i] / muStar);  // demand of each of the K replicas
                    Dtot += T(KT * Di);
                    Mtot += K;
                }
                if (firstD || Di > Dmax) Dmax = Di;
                firstD = false;
            }
            const T ubK = T(NT / T(Dtot + T(NT - one) * Dtot / num_traits<T>::from_int(Mtot)));
            const T capK = T(one / Dmax);
            const T m = ubK < capK ? ubK : capK;
            if (!haveBest || m < best) best = m;
            haveBest = true;
            if (havePrev && !(ubK < prevUb)) break;
            prevUb = ubK;
            havePrev = true;
            Kopt = K;
        }
        info.sec42_bjb = prevUb;
        info.sec42_hi = best;
        info.has_sec42_bjb = info.has_sec42_hi = true;
        info.Kopt = Kopt;
        highs.push_back(best);
    }

    out.Xlo = lows[0];
    for (const T& v : lows)
        if (v > out.Xlo) out.Xlo = v;
    out.Xhi = highs[0];
    for (const T& v : highs)
        if (v < out.Xhi) out.Xhi = v;
    return out;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_LDSY_BOUNDS_H

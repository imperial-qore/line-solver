/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MAPG1_H
#define LINE_API_QSYS_QSYS_MAPG1_H

/**
 * @file
 * @ingroup api_qsys
 * The MAP/G/1 FCFS queue, by moment-matching the general service time to a
 * phase-type distribution.
 *
 * Templated port of matlab/src/api/qsys/qsys_mapg1.m. The reference has two
 * parts: a service fit, written in the .m file itself, and the queue solution,
 * delegated to BUTools' MMAPPH1FCFS. This port transcribes the first and
 * replaces the second with the port's own QBD route, exactly as
 * qsys_mapph1.h already does -- MAP/PH/1 is a MAP/MAP/1 queue with a renewal
 * service process, and qsys_mapph1 reproduces MMAPPH1FCFS to 1e-15 on that
 * family (see the measured agreement table in qsys_mapph1.h).
 *
 * THE SERVICE FIT, branch by branch, is the reference's own fitServiceToPH:
 *
 *   3 or more moments : an acyclic PH matching (m1, m2, m3)
 *   exactly 2 moments : cv2 = m2/m1^2 - 1, and then
 *                       cv2 <  1  -> the Tijms mixture: k = ceil(1/cv2),
 *                                    Erlang(k-1, a) w.p. p, Erlang(k, a)
 *                                    otherwise, p = (k cv2 - sqrt(k(1+cv2)
 *                                    - k^2 cv2))/(1+cv2), a = (k-p)/m1
 *                       cv2 == 1  -> exponential
 *                       cv2 >  1  -> balanced-means 2-phase hyperexponential,
 *                                    p = (1 + sqrt((cv2-1)/(cv2+1)))/2,
 *                                    rates 2p/m1 and 2(1-p)/m1
 *   1 moment          : exponential
 *
 * The mixture and the hyperexponential branches match both m1 and cv2
 * exactly, and they meet the exponential continuously at cv2 = 1 (p -> 1 puts
 * all the mass on Erlang(1)), so the `cv2 == 1` test is no longer a branch
 * decision that changes the answer. Until 2026-11 every codebase took a
 * ROUNDED Erlang-k, k = max(2, round(1/cv2)), there: it matched only m1, so
 * cv2 = 0.99 became an Erlang-2 (L = 1.667 against the P-K 1.993 at
 * rho = 2/3), and a cv2 one ulp below 1 at 50 digits moved L from 2 to 5/3.
 *
 * ADMISSIBILITY AND DETERMINISTIC SERVICE (ruled 2026-12-05, all four
 * codebases). Before any fit, with DET_TOL = 1e-12 on the scale-free cv2:
 *   cv2 < -DET_TOL                      -> InputError LINE:input:Argument
 *   |cv2| <= DET_TOL                    -> deterministic service: m3, when
 *                                          given, must be m1^3 to DET_TOL
 *                                          (else LINE:input:Argument), and the
 *                                          queue is solved EXACTLY by
 *                                          qsys_mapd1 (M/D/1 at lambda = 2,
 *                                          s = 1/3 gives L = 4/3)
 *   m1 m3 - m2^2 < -DET_TOL m2^2        -> LINE:input:Argument (the Stieltjes
 *                                          condition: no law on [0, inf) has
 *                                          these moments)
 * "cv2 = 0" is a tolerance because a caller writing [m1, m1^2] leaves cv2 a few
 * ulps off zero ([0.1, 0.01] gives -2.2e-16 in double). Until 2026-12-05 every
 * codebase turned cv2 <= 0 into an Erlang-100 (k = max(1, round(1/max(cv2,
 * 0.01)))), so M/D/1 gave 1.34, and an infeasible m3 fell silently through the
 * fit chain to an exponential.
 *
 * In the deterministic case queueLengthMoments are those of the whole
 * qsys_mapd1 distribution, queueLengthDist keeps its first dist_size entries,
 * sojournTimeMoments has length numSTMoms, the exact mean followed by NaN
 * (MAP/D/1 has no closed form for the higher sojourn moments under a
 * non-Poisson arrival), serviceFit is empty,
 * servicePhases is 0 and fitKind is Deterministic.
 *
 * THE 3-MOMENT BRANCH is BUTools' APHFrom3Moments, transcribed
 * (`detail::mapg1_aph_from_3moments`). The one residual difference is the order
 * in which the quartic's roots are tried (MATLAB: companion eigenvalues,
 * here Durand-Kerner), which matters only when several roots are admissible;
 * every admissible root matches the three moments. The reference's fallback
 * chain is reproduced: when the APH fit throws, BUTools' PH2From3Moments
 * (transcribed below, with its feasibility bounds) is tried, and when that
 * throws too the service is an exponential of mean m1.
 *
 * MOMENTS. MMAPPH1FCFS also returns higher queue-length and sojourn-time
 * moments (ncMoms, stMoms). qsys_mapmap1 now provides both -- the queue-length
 * moments in closed form from pi_0 and R, the sojourn-time moments from the
 * phase-type sojourn law of the age process -- and they are passed through
 * here as queueLengthMoments and sojournTimeMoments under the reference's
 * numQLMoms / numSTMoms options (default 3 each).
 *
 * UTILIZATION. rho is lambda times the INPUT mean m1, and that IS the fitted
 * law's mean on every admitted input: the mixture, hyperexponential and
 * exponential constructions match m1 by construction, APHFrom3Moments clamps
 * only m2 and m3 to its bounds (never m1), PH2From3Moments matches m1, and the
 * deterministic case serves exactly s = m1.
 *
 * ARITHMETIC. Gated on num_traits<T>::has_transcendental, inherited from
 * qsys_mapmap1 (the cyclic reduction behind R) and from the APH transcription.
 */

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/qsys/qsys_mg1_ps.h"
#include "line/api/mam/map_moment.h"
#include "line/api/qsys/qsys_mapd1.h"
#include "line/api/qsys/qsys_mapmap1.h"
#include "line/api/qsys/qsys_mapph1.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

/** Which branch of fitServiceToPH was taken, for the caller and for tests. */
enum class MapG1ServiceFit {
    Exponential,       ///< one moment, or cv2 exactly 1
    ErlangMixture,     ///< 0 < cv2 < 1, the moment-exact Tijms mixture
    Hyperexponential,  ///< cv2 > 1
    Acyclic,           ///< three or more moments
    Deterministic      ///< |cv2| <= 1e-12: no PH fit, solved by qsys_mapd1
};

/** Result of qsys_mapg1. */
template <class T>
struct MapG1Result {
    T meanQueueLength;               ///< E[N], number in system
    T meanWaitingTime;               ///< max(0, E[W] - m1), as in the reference
    T meanSojournTime;               ///< E[W]
    T utilization;                   ///< lambda m1
    std::vector<T> queueLengthDist;  ///< P(N = n), n = 0, 1, ...
    std::vector<T> queueLengthMoments;   ///< raw moments E[N^k], k = 1..numQLMoms
    std::vector<T> sojournTimeMoments;   ///< raw moments E[W^k], k = 1..numSTMoms
    mam::Map<T> serviceFit;          ///< the fitted PH as its renewal MAP
    MapG1ServiceFit fitKind;         ///< which branch produced it
    std::size_t servicePhases;       ///< order of the fitted PH
    /** The reference's analyzer label ('BUTools:MMAPPH1FCFS'), kept for parity; the port computes the same quantities by the QBD route. */
    std::string analyzer;
};

namespace detail {

/** Exponential PH of the given mean, as its renewal MAP. */
template <class T>
mam::Map<T> mapg1_exponential(const T& mean) {
    if (!(mean > num_traits<T>::from_int(0)))
        throw InputError("qsys_mapg1: the mean service time must be positive");
    mam::Map<T> m;
    m.D0 = Matrix<T>(1, 1, T(-num_traits<T>::from_int(1) / mean));
    m.D1 = Matrix<T>(1, 1, T(num_traits<T>::from_int(1) / mean));
    return m;
}

/**
 * Moment-exact PH for 0 < cv2 < 1 (Tijms, A First Course in Stochastic
 * Models, 2003, Sec. 2.4), as its renewal MAP: k phases in series at a common
 * rate a, entered in phase 2 with probability p (Erlang(k-1, a)) and in phase
 * 1 otherwise (Erlang(k, a)). k is the least integer with k cv2 >= 1, decided
 * in T so that a cv2 a hair below 1 at high precision gives k = 2, p -> 1.
 */
template <class T>
mam::Map<T> mapg1_erlang_mixture(const T& mean, const T& cv2) {
    using std::sqrt;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    double kd = std::ceil(1.0 / num_traits<T>::to_double(cv2));
    std::size_t k = kd < 2.0 ? 2u : static_cast<std::size_t>(kd);
    auto kT = [](std::size_t n) { return num_traits<T>::from_int(static_cast<long>(n)); };
    while (T(kT(k) * cv2) < one) ++k;
    while (k > 2 && !(T(kT(k - 1) * cv2) < one)) --k;
    const T K = kT(k);
    T p = T(T(K * cv2 - sqrt(T(K * T(one + cv2) - T(K * K) * cv2))) / T(one + cv2));
    if (p < zero) p = zero;
    if (p > one) p = one;
    const T a = T(T(K - p) / mean);
    mam::Map<T> m;
    m.D0 = Matrix<T>(k, k, zero);
    m.D1 = Matrix<T>(k, k, zero);
    for (std::size_t i = 0; i < k; ++i) {
        m.D0(i, i) = -a;
        if (i + 1 < k) m.D0(i, i + 1) = a;
    }
    m.D1(k - 1, 0) = T(a * T(one - p));  // restart in phase 1 -> Erlang-k
    m.D1(k - 1, 1) = T(a * p);           // restart in phase 2 -> Erlang-(k-1)
    return m;
}

/**
 * Balanced-means two-phase hyperexponential with the given mean and squared
 * coefficient of variation, as its renewal MAP.
 */
template <class T>
mam::Map<T> mapg1_hyperexp2(const T& mean, const T& cv2) {
    using std::sqrt;
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T p = T(T(one + sqrt(T(T(cv2 - one) / T(cv2 + one)))) / two);
    const T l1 = T(two * p / mean), l2 = T(two * T(one - p) / mean);
    mam::Map<T> m;
    m.D0 = Matrix<T>(2, 2, zero);
    m.D1 = Matrix<T>(2, 2, zero);
    m.D0(0, 0) = -l1;
    m.D0(1, 1) = -l2;
    m.D1(0, 0) = l1 * p;
    m.D1(0, 1) = l1 * T(one - p);
    m.D1(1, 0) = l2 * p;
    m.D1(1, 1) = l2 * T(one - p);
    return m;
}

/** BUTools APH2ndMomentLowerBound(m1, n). */
inline double mapg1_aph_m2_lower(double m1, double n) { return m1 * m1 * (n + 1.0) / n; }

/** BUTools APH3rdMomentLowerBound(m1, m2, n). */
inline double mapg1_aph_m3_lower(double m1, double m2, double n) {
    const double n2 = m2 / m1 / m1;
    if (n2 < (n + 1.0) / n) return std::numeric_limits<double>::infinity();
    if (n2 < (n + 4.0) / (n + 1.0)) {
        const double p = ((n + 1.0) * (n2 - 2.0)) / (3.0 * n2 * (n - 1.0)) *
                         ((-2.0 * std::sqrt(n + 1.0)) / std::sqrt(-3.0 * n * n2 + 4.0 * n + 4.0) - 1.0);
        const double a = (n2 - 2.0) / (p * (1.0 - n2) + std::sqrt(p * p + p * n * (n2 - 2.0) / (n - 1.0)));
        const double l = ((3.0 + a) * (n - 1.0) + 2.0 * a) / ((n - 1.0) * (1.0 + a * p)) -
                         (2.0 * a * (n + 1.0)) / (2.0 * (n - 1.0) + a * p * (n * a + 2.0 * n - 2.0));
        return l * m1 * m2;
    }
    return (n + 1.0) / n * n2 * m1 * m2;
}

/** BUTools APH3rdMomentUpperBound(m1, m2, n). */
inline double mapg1_aph_m3_upper(double m1, double m2, double n) {
    const double n2 = m2 / m1 / m1;
    if (n2 < (n + 1.0) / n) return -std::numeric_limits<double>::infinity();
    if (n2 <= n / (n - 1.0))
        return m1 * m2 *
               (2.0 * (n - 2.0) * (n * n2 - n - 1.0) * std::sqrt(1.0 + (n * (n2 - 2.0)) / (n - 1.0)) +
                (n + 2.0) * (3.0 * n * n2 - 2.0 * n - 2.0)) /
               (n * n * n2);
    return std::numeric_limits<double>::infinity();
}

/**
 * BUTools APHFrom3Moments(moms, maxSize = 100, prec = 1e-14): the minimal-order
 * acyclic PH matching three moments (Bobbio, Horvath, Telek, Stochastic Models
 * 21(2-3), 2005), as its renewal MAP (D0 = A, D1 = (-A e) alpha).
 *
 * Transcribed branch by branch: the order n is the first with the three bound
 * tests satisfied (or maxSize, where the moments are clamped to the bounds), the
 * n2 > 2 / n3 < 2 n2 - 1 case is the closed-form hyper-Erlang-like structure, and
 * the other case takes the first admissible root of the quartic in f. MATLAB's
 * `roots` returns companion-matrix eigenvalues in an unspecified order and this
 * port's Durand-Kerner roots come in another, so when several roots of the quartic
 * are admissible the representation picked may differ; all of them match the
 * three moments. Throws NumericError where BUTools errors.
 */
template <class T>
mam::Map<T> mapg1_aph_from_3moments(const T& m1T, const T& m2T, const T& m3T, int maxSize = 100) {
    const double prec = 1e-14;
    const double m1 = num_traits<T>::to_double(m1T);
    double m2 = num_traits<T>::to_double(m2T);
    double m3 = num_traits<T>::to_double(m3T);

    double n = 2.0;
    while (n < maxSize && (mapg1_aph_m2_lower(m1, n) > m2 || mapg1_aph_m3_lower(m1, m2, n) >= m3 ||
                           mapg1_aph_m3_upper(m1, m2, n) <= m3))
        n += 1.0;
    if (mapg1_aph_m2_lower(m1, n) > m2) m2 = mapg1_aph_m2_lower(m1, n);
    if (mapg1_aph_m3_lower(m1, m2, n) > m3) m3 = mapg1_aph_m3_lower(m1, m2, n);
    if (mapg1_aph_m3_upper(m1, m2, n) < m3) m3 = mapg1_aph_m3_upper(m1, m2, n);

    const double n1 = m1, n2 = m2 / m1 / m1, n3 = m3 / m2 / m1;
    const std::size_t k = static_cast<std::size_t>(n);
    const T zero = num_traits<T>::from_int(0);
    std::vector<double> alpha(k, 0.0);
    std::vector<std::vector<double> > A(k, std::vector<double>(k, 0.0));
    bool found = false;

    if (n2 > 2.0 || n3 < 2.0 * n2 - 1.0) {
        // BUTools takes real() of this expression: the inner radicand may be
        // negative, in which case MATLAB's sqrt goes complex and the real part
        // of the complex quotient is kept. A real std::sqrt would give NaN there
        // and a NaN rate matrix; the complex root reproduces the reference.
        const std::complex<double> rad(12.0 * n2 * n2 * (n + 1.0) + 16.0 * n3 * (n + 1.0) +
                                           n2 * (n * (n3 - 15.0) * (n3 + 1.0) - 8.0 * (n3 + 3.0)),
                                       0.0);
        const std::complex<double> den =
            n2 * (4.0 + n - n * n3) + std::sqrt(std::complex<double>(n * n2, 0.0)) * std::sqrt(rad);
        const double b = (std::complex<double>(2.0 * (4.0 - n * (3.0 * n2 - 4.0)), 0.0) / den).real();
        const double a = (b * n2 - 2.0) * (n - 1.0) * b / (b - 1.0) / n;
        const double p = (b - 1.0) / a;
        const double lambda = (p * a + 1.0) / n1;
        const double mu = (n - 1.0) * lambda / a;
        alpha[0] = p;
        alpha[k - 1] = 1.0 - p;
        A[k - 1][k - 1] = -lambda;
        for (std::size_t i = 0; i + 1 < k; ++i) {
            A[i][i] = -mu;
            A[i][i + 1] = mu;
        }
        found = true;
    } else {
        std::vector<double> c(5);
        c[0] = n2 * (3.0 * n2 - 2.0 * n3) * (n - 1.0) * (n - 1.0);
        c[1] = 2.0 * n2 * (n3 - 3.0) * (n - 1.0) * (n - 1.0);
        c[2] = 6.0 * (n - 1.0) * (n - n2);
        c[3] = 4.0 * n * (2.0 - n);
        c[4] = n * (n - 2.0);
        const std::vector<std::complex<double> > fs = mg1psdetail::poly_roots(c);
        for (std::size_t i = 0; i < fs.size() && !found; ++i) {
            if (std::fabs(fs[i].imag()) > 1e-9 * (1.0 + std::fabs(fs[i].real()))) continue;
            const double f = fs[i].real();
            if (std::fabs((n - 1.0) * (n2 * f * f - 2.0 * f + 2.0) - n) < prec) continue;
            const double a = 2.0 * (f - 1.0) * (n - 1.0) / ((n - 1.0) * (n2 * f * f - 2.0 * f + 2.0) - n);
            const double p = (f - 1.0) * a;
            const double lambda = (a + p) / n1;
            const double mu = (n - 1.0) / (n1 - p / lambda);
            if (p >= 0.0 && p <= 1.0 && lambda > 0.0 && mu > 0.0) {
                alpha[0] = p;
                alpha[1] = 1.0 - p;
                A[0][0] = -lambda;
                A[0][1] = lambda;
                for (std::size_t j = 1; j < k; ++j) {
                    A[j][j] = -mu;
                    if (j + 1 < k) A[j][j + 1] = mu;
                }
                found = true;
            }
        }
    }
    if (!found) throw NumericError(ErrorKind{"Infeasible"}, "APHFrom3Moments: No APH found for the given 3 moments!");

    mam::Map<T> m;
    m.D0 = Matrix<T>(k, k, zero);
    m.D1 = Matrix<T>(k, k, zero);
    for (std::size_t i = 0; i < k; ++i) {
        double exitrate = 0.0;
        for (std::size_t j = 0; j < k; ++j) {
            m.D0(i, j) = num_traits<T>::from_double(A[i][j]);
            exitrate -= A[i][j];
        }
        for (std::size_t j = 0; j < k; ++j) m.D1(i, j) = num_traits<T>::from_double(exitrate * alpha[j]);
    }
    return m;
}

/**
 * BUTools PH2From3Moments(moms, prec = 1e-14): the two-phase PH matching three
 * moments, as its renewal MAP. Throws NumericError where BUTools errors (an
 * infeasible moment set), which is what the reference's fallback chain catches.
 */
template <class T>
mam::Map<T> mapg1_ph2_from_3moments(const T& m1T, const T& m2T, const T& m3T) {
    using std::sqrt;
    const double prec = 1e-14;
    const double m1 = num_traits<T>::to_double(m1T), m2 = num_traits<T>::to_double(m2T),
                 m3 = num_traits<T>::to_double(m3T);
    if (m2 < mapg1_aph_m2_lower(m1, 2.0))
        throw NumericError(ErrorKind{"Infeasible"}, "PH2From3Moments: The given second moment is not feasible!");
    if (m3 < mapg1_aph_m3_lower(m1, m2, 2.0))
        throw NumericError(ErrorKind{"Infeasible"}, "PH2From3Moments: The given third moment is not feasible (too small)!");
    if (m3 > mapg1_aph_m3_upper(m1, m2, 2.0))
        throw NumericError(ErrorKind{"Infeasible"}, "PH2From3Moments: The given third moment is not feasible (too large)!");
    if (std::fabs(m2 / m1 / m1 - 2.0) < prec) return mapg1_exponential(m1T);

    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2), three = num_traits<T>::from_int(3), six = num_traits<T>::from_int(6);
    const T b = T(three * m1T * m2T - m3T);
    const T c = T(three * m2T * m2T - two * m1T * m3T);
    const T e = T(m2T - two * m1T * m1T);
    T a = T(b * b + six * c * e);
    if (a < zero) a = zero;
    a = sqrt(a);
    T lambda1, lambda2, p;
    if (c > zero) {
        lambda1 = T(T(b - a) / c);
        lambda2 = T(T(b + a) / c);
        p = T(T(-b - six * m1T * e + a) / T(b + a));
    } else if (c < zero) {
        lambda1 = T(T(b + a) / c);
        lambda2 = T(T(b - a) / c);
        p = T(T(b + six * m1T * e + a) / T(-b + a));
    } else {
        lambda1 = zero;
        lambda2 = T(one / m1T);
        p = zero;
    }
    // alpha = [p, 1-p], A = [-l1 l1; 0 -l2]; as a renewal MAP D1 = (-A e) alpha
    mam::Map<T> m;
    m.D0 = Matrix<T>(2, 2, zero);
    m.D1 = Matrix<T>(2, 2, zero);
    m.D0(0, 0) = -lambda1;
    m.D0(0, 1) = lambda1;
    m.D0(1, 1) = -lambda2;
    m.D1(1, 0) = lambda2 * p;
    m.D1(1, 1) = lambda2 * T(one - p);
    return m;
}

/**
 * The admissibility test of qsys_mapg1.m, before any fit: throws InputError
 * LINE:input:Argument on cv2 < -1e-12, on a deterministic pair (|cv2| <= 1e-12)
 * whose m3 is not m1^3, and on m1 m3 < m2^2 (each to the scaled 1e-12), and
 * returns whether the service is deterministic. One moment is never refused.
 */
template <class T>
bool mapg1_check_moments(const std::vector<T>& moments) {
    if (moments.size() < 2) return false;
    using std::abs;
    const T one = num_traits<T>::from_int(1);
    const T tol = num_traits<T>::from_double(1e-12);
    const T m1 = moments[0], m2 = moments[1];
    const T cv2 = T(T(m2 / T(m1 * m1)) - one);
    if (cv2 < T(-tol))
        throw InputError(ErrorKind{"Argument"},
                         "qsys_mapg1: the second service moment is below m1^2 (cv2 = " +
                             std::to_string(num_traits<T>::to_double(cv2)) +
                             " < 0): no distribution has these moments");
    const bool det = T(abs(cv2)) <= tol;
    if (moments.size() >= 3) {
        const T m3 = moments[2];
        if (det) {
            if (T(abs(T(T(m3 / T(T(m1 * m1) * m1)) - one))) > tol)
                throw InputError(ErrorKind{"Argument"},
                                 "qsys_mapg1: m2 = m1^2 makes the service deterministic, so m3 must be m1^3");
        } else if (T(T(m1 * m3) - T(m2 * m2)) < T(-T(tol * T(m2 * m2)))) {
            throw InputError(ErrorKind{"Argument"},
                             "qsys_mapg1: the third service moment is below m2^2/m1: no distribution on "
                             "[0, inf) has these moments");
        }
    }
    return det;
}

}  // namespace detail

/**
 * Fit a general service time to a PH, following qsys_mapg1.m's
 * fitServiceToPH. Exposed separately because the branch selection is the part
 * of the reference that is transcribed verbatim, and a caller may want the
 * fitted process without solving a queue.
 *
 * A deterministic moment set (|cv2| <= 1e-12) has no PH: it returns an EMPTY
 * map with kind Deterministic. Inadmissible moments throw InputError
 * LINE:input:Argument (see detail::mapg1_check_moments).
 *
 * @param moments the first one, two or three raw moments of the service time
 * @param kind    out: which branch was taken
 */
template <class T>
mam::Map<T> qsys_mapg1_service_fit(const std::vector<T>& moments, MapG1ServiceFit& kind) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mapg1_service_fit requires transcendental arithmetic");
    if (moments.empty()) throw InputError("qsys_mapg1: no service moments given");
    const T one = num_traits<T>::from_int(1);
    const T m1 = moments[0];
    if (detail::mapg1_check_moments(moments)) {
        if (!(m1 > num_traits<T>::from_int(0)))
            throw InputError("qsys_mapg1: the mean service time must be positive");
        kind = MapG1ServiceFit::Deterministic;
        return mam::Map<T>();
    }

    if (moments.size() >= 3) {
        // APHFrom3Moments, then PH2From3Moments, then an exponential: the
        // reference's try/catch chain.
        try {
            kind = MapG1ServiceFit::Acyclic;
            return detail::mapg1_aph_from_3moments(moments[0], moments[1], moments[2]);
        } catch (const Error&) {
        }
        try {
            kind = MapG1ServiceFit::Acyclic;
            return detail::mapg1_ph2_from_3moments(moments[0], moments[1], moments[2]);
        } catch (const Error&) {
        }
        kind = MapG1ServiceFit::Exponential;
        return detail::mapg1_exponential(m1);
    }
    if (moments.size() == 2) {
        const T cv2 = T(T(moments[1] / T(m1 * m1)) - one);
        // cv2 <= 1e-12 never reaches here: mapg1_check_moments refused cv2 < 0
        // and the deterministic case returned above
        if (cv2 < one) {
            kind = MapG1ServiceFit::ErlangMixture;
            return detail::mapg1_erlang_mixture(m1, cv2);
        }
        if (cv2 == one) {
            kind = MapG1ServiceFit::Exponential;
            return detail::mapg1_exponential(m1);
        }
        kind = MapG1ServiceFit::Hyperexponential;
        return detail::mapg1_hyperexp2(m1, cv2);
    }
    kind = MapG1ServiceFit::Exponential;
    return detail::mapg1_exponential(m1);
}

/**
 * The MAP/G/1 FCFS queue.
 *
 * @param arrival   arrival MAP (D0, D1)
 * @param moments   the first one, two or three raw moments of the service time
 * @param dist_size how many entries of queueLengthDist to materialize
 *                  (the reference's numQLProbs, default 100)
 * @param numQLMoms how many raw queue-length moments to return (numQLMoms)
 * @param numSTMoms how many raw sojourn-time moments to return (numSTMoms)
 */
template <class T>
MapG1Result<T> qsys_mapg1(const mam::Map<T>& arrival, const std::vector<T>& moments,
                          std::size_t dist_size, std::size_t numQLMoms, std::size_t numSTMoms) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mapg1 requires transcendental arithmetic");
    MapG1Result<T> r;
    r.serviceFit = qsys_mapg1_service_fit(moments, r.fitKind);
    r.servicePhases = r.serviceFit.order();
    const T zero = num_traits<T>::from_int(0);

    if (r.fitKind == MapG1ServiceFit::Deterministic) {
        // Exact MAP/D/1. qsys_mapd1's own caps (4096 arrivals per service, 20000
        // embedded levels) bound the support of its distribution by
        // 20000 + 4096 + 1 levels, so asking for that many materializes the
        // whole distribution, from which the queue-length moments are summed.
        const std::size_t full = static_cast<std::size_t>(20000 + 4096 + 1);
        const MapD1Result<T> d =
            qsys_mapd1(arrival, moments[0], std::max(dist_size, full), 4096u,
                       static_cast<std::size_t>(20000), T(num_traits<T>::from_double(1e-14)));
        r.meanQueueLength = d.meanQueueLength;
        r.meanSojournTime = d.meanSojournTime;
        r.utilization = d.utilization;
        r.meanWaitingTime = d.meanWaitingTime < zero ? zero : d.meanWaitingTime;
        const std::size_t keep = std::min(dist_size, d.queueLengthDist.size());
        r.queueLengthDist.assign(d.queueLengthDist.begin(),
                                 d.queueLengthDist.begin() + static_cast<std::ptrdiff_t>(keep));
        r.queueLengthMoments.assign(numQLMoms, zero);
        for (std::size_t k = 1; k <= numQLMoms; ++k) {
            T acc = zero;
            for (std::size_t lvl = 1; lvl < d.queueLengthDist.size(); ++lvl) {
                const T nl = num_traits<T>::from_int(static_cast<long>(lvl));
                T pw = num_traits<T>::from_int(1);
                for (std::size_t j = 0; j < k; ++j) pw = T(pw * nl);
                acc = T(acc + T(pw * d.queueLengthDist[lvl]));
            }
            r.queueLengthMoments[k - 1] = acc;
        }
        // the exact mean, then NaN up to numSTMoms (MATLAB mapg1Deterministic)
        r.sojournTimeMoments.assign(
            numSTMoms, num_traits<T>::from_double(std::numeric_limits<double>::quiet_NaN()));
        if (numSTMoms >= 1) r.sojournTimeMoments[0] = d.meanSojournTime;
        r.analyzer = d.analyzer;
        return r;
    }

    const MapMap1Result<T> q = qsys_mapmap1(arrival, r.serviceFit, dist_size, numQLMoms, numSTMoms);
    r.meanQueueLength = q.meanQueueLength;
    r.meanSojournTime = q.meanSojournTime;
    r.queueLengthDist = q.queueLengthDist;
    r.queueLengthMoments = q.queueLengthMoments;
    r.sojournTimeMoments = q.sojournTimeMoments;
    r.analyzer = "BUTools:MMAPPH1FCFS";

    // The INPUT mean is the fitted law's mean on every branch (see UTILIZATION).
    const T lambda = mam::map_lambda(arrival);
    r.utilization = T(lambda * moments[0]);
    const T wait = T(q.meanSojournTime - moments[0]);
    r.meanWaitingTime = wait < zero ? zero : wait;
    return r;
}

/** qsys_mapg1 with the reference's defaults numQLMoms = 3, numSTMoms = 3. */
template <class T>
MapG1Result<T> qsys_mapg1(const mam::Map<T>& arrival, const std::vector<T>& moments,
                          std::size_t dist_size) {
    return qsys_mapg1(arrival, moments, dist_size, static_cast<std::size_t>(3),
                      static_cast<std::size_t>(3));
}

/** qsys_mapg1 with the reference's default of 100 materialized levels. */
template <class T>
MapG1Result<T> qsys_mapg1(const mam::Map<T>& arrival, const std::vector<T>& moments) {
    return qsys_mapg1(arrival, moments, static_cast<std::size_t>(100));
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MAPG1_H

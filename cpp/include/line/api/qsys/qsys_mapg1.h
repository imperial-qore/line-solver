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
 *                       cv2 <= 0  -> Erlang-k, k = max(1, round(1/max(cv2, 0.01)))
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
 * The cv2 <= 0 branch still matches only m1 (defect 1 below).
 *
 * THE 3-MOMENT BRANCH IS THE ONE SUBSTITUTION. The reference calls BUTools'
 * APHFrom3Moments, which this port does not transcribe (the same position
 * qsys_mapph1.h takes on MMAPPH1FCFS). It uses line::mam::aph_fit instead, the
 * m3a implementation of
 * the same Bobbio-Horvath-Telek canonical APH. MEASURED: on
 * (m1, m2, m3) = (1/3, 1/6, 1/9), the moments of Erlang(2) with mean 1/3, the
 * two agree on the order (3), on the sub-generator
 * ([-12 12 0; 0 -12 12; 0 0 -5]) and on the entry vector ([0.8 0 0.2]) to
 * 1e-14, so the queue results agree as well. They are not guaranteed to pick
 * the same representation everywhere -- the order search and the branch
 * conditions are written differently -- and where they differ the queue
 * results will differ too, because a queue depends on the whole service
 * distribution and not on its first three moments. A caller who needs the
 * reference's exact PH can pass it to qsys_mapph1 directly. The reference's
 * fallback chain is reproduced: when the APH fit throws, BUTools'
 * PH2From3Moments (transcribed below, with its feasibility bounds) is tried,
 * and when that throws too the service is an exponential of mean m1.
 *
 * MOMENTS. MMAPPH1FCFS also returns higher queue-length and sojourn-time
 * moments (ncMoms, stMoms). qsys_mapmap1 now provides both -- the queue-length
 * moments in closed form from pi_0 and R, the sojourn-time moments from the
 * phase-type sojourn law of the age process -- and they are passed through
 * here as queueLengthMoments and sojournTimeMoments under the reference's
 * numQLMoms / numSTMoms options (default 3 each).
 *
 * REFERENCE DEFECTS in qsys_mapg1.m:
 *
 *  1. THE cv2 <= 0 BRANCH SILENTLY BUILDS AN ERLANG-100. Line 128 computes
 *     k = max(1, round(1/max(cv2, 0.01))), and for any cv2 <= 0 the max pins
 *     the denominator at 0.01, so k = 100 whatever the moments were. Nothing
 *     warns. Deterministic service therefore enters the QBD with a 100-phase
 *     service process (cv2 = 0.01, not 0), which is both expensive and a
 *     silent modelling decision. MATLAB reproduction, from matlab/:
 *         r = qsys_mapg1(-2, 2, [1/3, (1/3)^2])   % cv2 = 0 exactly
 *         r.meanQueueLength -> 1.33999999999909
 *     against the exact M/D/1 value 4/3 + ... (the Erlang-100 answer is
 *     1.3399999999 rather than the M/D/1 1.3333...). Reproduced here, since
 *     it is the reference's model choice, and pinned by a test that asserts
 *     the phase count is 100.
 *  2. m2 and m3 are read without any feasibility check: a moment set that is
 *     not PH-representable reaches the fit and fails there.
 *  3. The reference computes rho from the INPUT mean 1/serviceMoments(1) and
 *     not from the fitted PH, so a branch whose fit does not preserve m1 would
 *     report a utilization inconsistent with its own service process. Every
 *     branch does preserve m1, so this is latent rather than active; the port
 *     reproduces the reference's formula.
 *
 * ARITHMETIC. Gated on num_traits<T>::has_transcendental, inherited from
 * qsys_mapmap1 (the cyclic reduction behind R) and from aph_fit.
 */

#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/mam/aph_fit.h"
#include "line/api/mam/map_moment.h"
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
    Erlang,            ///< the cv2 <= 0 branch (Erlang-100)
    ErlangMixture,     ///< 0 < cv2 < 1, the moment-exact Tijms mixture
    Hyperexponential,  ///< cv2 > 1
    Acyclic            ///< three or more moments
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

/** Erlang-k PH of the given mean, as its renewal MAP (entry in phase 1). */
template <class T>
mam::Map<T> mapg1_erlang(const T& mean, std::size_t k) {
    if (k == 0) throw InputError("qsys_mapg1: an Erlang fit needs at least one phase");
    const T zero = num_traits<T>::from_int(0);
    const T mu = T(num_traits<T>::from_int(static_cast<long>(k)) / mean);
    mam::Map<T> m;
    m.D0 = Matrix<T>(k, k, zero);
    m.D1 = Matrix<T>(k, k, zero);
    for (std::size_t i = 0; i < k; ++i) {
        m.D0(i, i) = -mu;
        if (i + 1 < k) m.D0(i, i + 1) = mu;
    }
    m.D1(k - 1, 0) = mu;  // completion restarts in phase 1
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

}  // namespace detail

/**
 * Fit a general service time to a PH, following qsys_mapg1.m's
 * fitServiceToPH. Exposed separately because the branch selection is the part
 * of the reference that is transcribed verbatim, and a caller may want the
 * fitted process without solving a queue.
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

    if (moments.size() >= 3) {
        // APHFrom3Moments, then PH2From3Moments, then an exponential: the
        // reference's try/catch chain.
        try {
            kind = MapG1ServiceFit::Acyclic;
            return mam::aph_fit(moments[0], moments[1], moments[2]).aph;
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
        const T zero = num_traits<T>::from_int(0);
        if (cv2 <= zero) {
            // REFERENCE DEFECT 1: the floor at 0.01 makes this Erlang-100.
            const T floored = num_traits<T>::from_double(0.01);
            const T den = cv2 > floored ? cv2 : floored;  // max(cv2, 0.01)
            const double kd = std::round(1.0 / num_traits<T>::to_double(den));
            const std::size_t k = kd < 1.0 ? 1u : static_cast<std::size_t>(kd);
            kind = MapG1ServiceFit::Erlang;
            return detail::mapg1_erlang(m1, k);
        }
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

    const MapMap1Result<T> q = qsys_mapmap1(arrival, r.serviceFit, dist_size, numQLMoms, numSTMoms);
    r.meanQueueLength = q.meanQueueLength;
    r.meanSojournTime = q.meanSojournTime;
    r.queueLengthDist = q.queueLengthDist;
    r.queueLengthMoments = q.queueLengthMoments;
    r.sojournTimeMoments = q.sojournTimeMoments;
    r.analyzer = "BUTools:MMAPPH1FCFS";

    // The reference recomputes both of these from the INPUT mean rather than
    // from the fitted process; see reference defect 3.
    const T zero = num_traits<T>::from_int(0);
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

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MAPMAP1_H
#define LINE_API_QSYS_QSYS_MAPMAP1_H

/**
 * @file
 * @ingroup api_qsys
 * The MAP/MAP/1 FCFS queue: mean number in system, waiting time, sojourn time,
 * utilization and the queue-length distribution.
 *
 * ALGORITHM. matlab/src/api/qsys/qsys_mapmap1.m calls BUTools' MAPMAP1, which
 * solves the level-independent QBD whose level is the number in system and
 * whose phase is the pair (arrival phase, service phase), with the service
 * phase frozen while the server is idle. This port solves the same QBD with
 * its own machinery (line/api/mam/qbd_mapmap1.h) and takes the queue-length
 * moments in closed form from pi_0 and R (qbd_qlen_moment). The sojourn-time
 * moments come from BUTools' matrix-exponential law of the age at departure,
 *     U = L + R B,  Rh = (-U)^-1 F,  T = I_na (x) D0 + Rh B,
 *     eta = pi_0 F (I - Rh)^-1 / (pi_0 F (I - Rh)^-1 e),
 *     E[W^k] = k! eta (-T)^-k e.
 *
 * THE SERVICE MAP IS USED AS A MAP. Until 2026-11 every codebase replaced the
 * service MAP (D0,D1) by its stationary marginal PH, sigma = theta D1 /
 * (theta D1 e), S = D0 (the old mapToPh), and solved MAP/PH/1 through
 * MMAPPH1FCFS. That keeps the service-time marginal but discards the serial
 * correlation between consecutive service times, so the function named
 * MAP/MAP/1 answered a different queue: on the correlated case below it gave
 * 2.0305355320573 against the true 2.5475575. A renewal service (any PH, as
 * used by qsys_mapph1, qsys_phph1 and qsys_mapg1) is unaffected, since its
 * MAP and its marginal PH are the same process.
 *
 * MEASURED AGREEMENT (T = double). Metric order is meanQueueLength /
 * meanWaitingTime / meanSojournTime / utilization. Arrival MAPs used below:
 *   P(2) = Poisson, D0 = [-2], D1 = [2]
 *   C    = correlated MMPP2, D0 = [-2.5 0.2; 0.1 -0.7], D1 = diag(2.3, 0.6),
 *          lambda = 7/6
 *
 * 1. M/M/1, qsys_mapmap1(P(2), service D0 = [-3], D1 = [3]): 2 / 2/3 / 1 / 2/3,
 *    the textbook values.
 *
 * 2. Renewal service. Arrival C, service the Erlang-2 renewal MAP
 *    D0 = [-6 6; 0 -6], D1 = [0 0; 6 0]: 0.836463752964917 /
 *    0.383635597779453 / 0.716968931112786 / 0.388888888888889, unchanged
 *    from the MAP/PH/1 route.
 *
 * 3. Correlated service. Arrival C, service MAP D0 = [-5 0.4; 0.2 -1.4],
 *    D1 = diag(4.6, 1.2) (lambda_s = 7/3, rho = 1/2). meanQueueLength
 *    2.5475575348, meanSojournTime 2.1836207441 (= QN / lambda by Little),
 *    the values of BUTools MAPMAP1 and of a truncated CTMC of the queue
 *    (3000 levels, 2.5475575).
 * meanWaitingTime is meanSojournTime minus the mean service time 1/lambda_s,
 * and utilization is lambda_a/lambda_s.
 *
 * ARITHMETIC. The function is gated on num_traits<T>::has_transcendental
 * because qbd_mapmap1 reaches R by cyclic reduction, a fixed-point iteration
 * driven to a tolerance that does not terminate in a finite number of field
 * operations; running it at exact rational arithmetic would produce a rational
 * with a denominator doubling every step and still not the exact R. See
 * qbd_r.h. Everything downstream of R here -- the mean, the level
 * probabilities, the Little's-law conversions -- is finite exact matrix
 * algebra and carries no additional error.
 */

#include <cstddef>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/api/mam/mmap_lambda.h"
#include "line/api/mam/mmapph1fcfs.h"
#include "line/api/mam/qbd_mapmap1.h"
#include "line/api/mam/qbd_r.h"
#include "line/api/mc/ctmc_solve.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

/**
 * Return value of the MAP/MAP/1 family (qsys_mapmap1, qsys_mapph1, qsys_phph1),
 * carrying the same quantities as the MATLAB result struct.
 */
template <class T>
struct MapMap1Result {
    T meanQueueLength;                ///< E[N], number in system
    T meanWaitingTime;                ///< E[Wq], time in queue
    T meanSojournTime;                ///< E[W] = E[Wq] + E[S]
    T utilization;                    ///< rho = lambda_a / lambda_s
    std::vector<T> queueLengthDist;   ///< P(N = n), n = 0, 1, ...
    std::vector<T> queueLengthMoments;   ///< raw moments E[N^k], k = 1..numQLMoms
    std::vector<T> sojournTimeMoments;   ///< raw moments E[W^k], k = 1..numSTMoms
};

namespace detail {

/** Raw moments k! alpha (-A)^-k e, k = 1..n, of the PH (alpha, A). */
template <class T>
std::vector<T> mapmap1_ph_moments(const std::vector<T>& alpha, const Matrix<T>& A, std::size_t n) {
    std::vector<T> out;
    if (n == 0) return out;
    const std::size_t m = A.rows();
    Matrix<T> negA(m, m);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) negA(i, j) = -A(i, j);
    const Matrix<T> iA = inverse(negA);
    std::vector<T> v = alpha;
    for (std::size_t k = 1; k <= n; ++k) {
        v = vecmul(v, iA);
        T s = num_traits<T>::from_int(0);
        for (std::size_t j = 0; j < m; ++j) s += v[j];
        out.push_back(T(num_factorial<T>(static_cast<unsigned>(k)) * s));
    }
    return out;
}

}  // namespace detail

/**
 * MAP/MAP/1 FCFS queue with the service MAP honoured, correlation included.
 * @param arrival    arrival MAP (C0, C1)
 * @param service    service MAP (D0, D1)
 * @param dist_size  how many entries of queueLengthDist to materialize
 *                   (the reference's numQLProbs)
 * @param numQLMoms  how many raw queue-length moments to return
 * @param numSTMoms  how many raw sojourn-time moments to return
 */
template <class T>
MapMap1Result<T> qsys_mapmap1(const mam::Map<T>& arrival, const mam::Map<T>& service,
                              std::size_t dist_size, std::size_t numQLMoms,
                              std::size_t numSTMoms) {
    static_assert(num_traits<T>::has_transcendental,
                  "qsys_mapmap1 requires transcendental arithmetic");
    if (dist_size == 0) throw InputError("qsys_mapmap1: dist_size must be positive");
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);

    const mam::QbdMapMap1Result<T> q = mam::qbd_mapmap1(arrival, service, T(zero), dist_size);

    // utilization from the arrival and service rates, rho = lambda / mu
    const T lambda_a = mam::map_lambda(arrival);
    const T mu = mam::map_lambda(service);
    const T mean_service = one / mu;

    MapMap1Result<T> r;
    r.queueLengthMoments.clear();
    for (std::size_t k = 1; k <= numQLMoms; ++k)
        r.queueLengthMoments.push_back(mam::qbd_qlen_moment(q.pi0, q.R, static_cast<unsigned>(k)));
    r.sojournTimeMoments.clear();
    if (numSTMoms > 0) {
        // BUTools MAPMAP1: matrix-exponential law (eta, Tst) of the sojourn time
        const std::size_t N = q.R.rows();
        const std::size_t na = arrival.order();
        Matrix<T> negU(N, N);
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j) negU(i, j) = -q.U(i, j);
        const Matrix<T> Rh = matmul(inverse(negU), q.F);
        const Matrix<T> RhB = matmul(Rh, q.B);
        const Matrix<T> K = mam::kron(eye<T>(na), service.D0);
        Matrix<T> Tst(N, N);
        Matrix<T> ImRh(N, N);
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j) {
                Tst(i, j) = K(i, j) + RhB(i, j);
                ImRh(i, j) = (i == j ? one : zero) - Rh(i, j);
            }
        std::vector<T> eta = vecmul(vecmul(q.pi0, q.F), inverse(ImRh));
        T etaSum = zero;
        for (std::size_t j = 0; j < N; ++j) etaSum += eta[j];
        for (std::size_t j = 0; j < N; ++j) eta[j] = eta[j] / etaSum;
        r.sojournTimeMoments = detail::mapmap1_ph_moments(eta, Tst, numSTMoms);
    }

    // meanQL = ncMoms(1), meanST = stMoms(1), each 0 when not requested
    r.meanQueueLength = r.queueLengthMoments.empty() ? zero : r.queueLengthMoments[0];
    r.meanSojournTime = r.sojournTimeMoments.empty() ? zero : r.sojournTimeMoments[0];
    const T wait = T(r.meanSojournTime - mean_service);
    r.meanWaitingTime = wait < zero ? zero : wait;
    r.utilization = lambda_a / mu;
    r.queueLengthDist.assign(q.pqueue.rows(), zero);
    for (std::size_t k = 0; k < q.pqueue.rows(); ++k) {
        T s = zero;
        for (std::size_t j = 0; j < q.pqueue.cols(); ++j) s += q.pqueue(k, j);
        r.queueLengthDist[k] = s;
    }
    return r;
}

/** qsys_mapmap1 with the reference's defaults numQLMoms = 3, numSTMoms = 3. */
template <class T>
MapMap1Result<T> qsys_mapmap1(const mam::Map<T>& arrival, const mam::Map<T>& service,
                              std::size_t dist_size) {
    return qsys_mapmap1(arrival, service, dist_size, static_cast<std::size_t>(3),
                        static_cast<std::size_t>(3));
}

/** qsys_mapmap1 with 100 materialized levels, the reference's numQLProbs. */
template <class T>
MapMap1Result<T> qsys_mapmap1(const mam::Map<T>& arrival, const mam::Map<T>& service) {
    return qsys_mapmap1(arrival, service, static_cast<std::size_t>(100));
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MAPMAP1_H

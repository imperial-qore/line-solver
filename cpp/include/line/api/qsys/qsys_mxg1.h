/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MXG1_H
#define LINE_API_QSYS_QSYS_MXG1_H

/**
 * @file
 * @ingroup api_qsys
 * M^X/G/1: the FCFS batch-Poisson queue with general service.
 *
 * Templated port of matlab/src/api/qsys/qsys_mxg1.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mxg1.java.
 *
 * With E[S] = 1/mu, E[S^2] = (1+cs^2)/mu^2, lambda = lambda_batch E[X] and
 * rho = lambda E[S] (Haverkort 1998, eq. 5.31):
 *
 *   Wq = lambda E[S^2] / (2(1-rho)) + (E[X^2]-E[X]) E[S] / (2 E[X] (1-rho))
 *   W  = Wq + E[S],   U = rho,   Q = lambda W
 *
 * cs = 1 gives qsys_mxm1 and a batch size of 1 gives qsys_mg1. Every term is
 * rational in the inputs, so this is exact for T = Rational. As for qsys_mxm1
 * the three MATLAB batch-law forms are the entry points qsys_mxg1,
 * qsys_mxg1_variance and qsys_mxg1_pmf.
 */

#include <cstddef>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/** The four outputs [W, Wq, U, Q] of qsys_mxg1, qsys_mg1_vacation and qsys_mg1_breakdown. */
template <class T>
struct MeanValueResult {
    T W;   ///< mean response (sojourn) time of an arbitrary job
    T Wq;  ///< mean time in the system and not in service
    T U;   ///< server utilization (fraction of time doing work)
    T Q;   ///< mean number of jobs in the system
};

/**
 * @brief M^X/G/1 from the first two raw moments of the batch size.
 *
 * @param lambda_batch batch arrival rate
 * @param mu           service rate of a job
 * @param cs           coefficient of variation of the service time
 * @param E_X          mean batch size (>= 1)
 * @param E_X2         second raw moment of the batch size
 */
template <class T>
MeanValueResult<T> qsys_mxg1(const T& lambda_batch, const T& mu, const T& cs, const T& E_X,
                             const T& E_X2) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T tol = num_traits<T>::from_rational(1, 1000000000000L);
    if (!(lambda_batch > zero) || !(mu > zero) || cs < zero)
        throw InputError(ErrorKind("Argument"), "qsys_mxg1 needs lambda_batch > 0, 0 < mu < Inf and cs >= 0");
    if (E_X < one || E_X2 < E_X * E_X * (one - tol))
        throw InputError(ErrorKind("Argument"),
                         "qsys_mxg1 needs a batch size of mean >= 1 with E[X^2] >= E[X]^2");
    const T ES = one / mu;
    const T ES2 = (one + cs * cs) / (mu * mu);
    const T lambda = lambda_batch * E_X;
    const T rho = lambda * ES;
    if (rho >= one) throw NumericError(ErrorKind("Instability"), "qsys_mxg1: system is unstable, rho >= 1");
    MeanValueResult<T> r;
    r.Wq = lambda * ES2 / (two * (one - rho)) + (E_X2 - E_X) * ES / (two * E_X * (one - rho));
    r.W = r.Wq + ES;
    r.U = rho;
    r.Q = lambda * r.W;
    return r;
}

/** Variance form: MATLAB's qsys_mxg1(..., Var_X, 'variance'). */
template <class T>
MeanValueResult<T> qsys_mxg1_variance(const T& lambda_batch, const T& mu, const T& cs, const T& E_X,
                                      const T& Var_X) {
    return qsys_mxg1(lambda_batch, mu, cs, E_X, T(Var_X + E_X * E_X));
}

/** Support-and-pmf form: MATLAB's qsys_mxg1(..., batch_sizes, pmf); the pmf is renormalized. */
template <class T>
MeanValueResult<T> qsys_mxg1_pmf(const T& lambda_batch, const T& mu, const T& cs,
                                 const std::vector<T>& batch_sizes, const std::vector<T>& pmf) {
    if (batch_sizes.size() != pmf.size())
        throw InputError(ErrorKind("Argument"), "qsys_mxg1: batch sizes and pmf must have the same length");
    if (batch_sizes.empty()) throw InputError(ErrorKind("Argument"), "qsys_mxg1: empty batch-size support");
    const T zero = num_traits<T>::from_int(0);
    T tot = zero;
    for (const T& v : pmf) {
        if (v < zero)
            throw InputError(ErrorKind("Argument"),
                             "qsys_mxg1: the batch-size pmf must be nonnegative with a positive sum");
        tot += v;
    }
    if (!(tot > zero))
        throw InputError(ErrorKind("Argument"),
                         "qsys_mxg1: the batch-size pmf must be nonnegative with a positive sum");
    T E_X = zero, E_X2 = zero;
    for (std::size_t i = 0; i < pmf.size(); ++i) {
        const T w = pmf[i] / tot;
        E_X += batch_sizes[i] * w;
        E_X2 += batch_sizes[i] * batch_sizes[i] * w;
    }
    return qsys_mxg1(lambda_batch, mu, cs, E_X, E_X2);
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MXG1_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG1_PRIO_H
#define LINE_API_QSYS_QSYS_MG1_PRIO_H

/**
 * @file
 * @ingroup api_qsys
 * M/G/1 with non-preemptive head-of-line priorities: per-class mean response
 * times from the Cobham/Kleinrock formula.
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1_prio.m, cross-checked against
 * jar/src/main/java/jline/api/qsys/Qsys_mg1_prio.java (identical, including
 * the rhohat convention below).
 *
 *   rho_i = lambda_i/mu_i
 *   B_0   = (1/2) sum_i lambda_i (1 + cs_i^2)/mu_i^2      the mean work left
 *   Wq_k  = B_0 / [ (1 - sum_{i<k} rho_i)(1 - sum_{i<=k} rho_i) ]
 *   W_k   = Wq_k + 1/mu_k
 *
 * Class 1 is the highest priority. The returned rhohat is Q/(1+Q) with
 * Q = sum_k lambda_k W_k, the qsys family convention, not the utilization:
 * MATLAB computes the utilization into the same output variable and then
 * overwrites it, so the utilization is not observable from the return value.
 *
 * Only squares of the coefficients of variation appear, so the whole
 * computation is a rational function of the inputs and exact for
 * T = Rational.
 */

#include <cstddef>
#include <vector>

#include "line/api/qsys/qsys_res.h"
#include "line/api/qsys/qsys_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

template <class T>
struct Mg1PrioResult {
    std::vector<T> W;  ///< per-class mean response time, class 1 first
    std::vector<T> Wq; ///< per-class mean waiting time W - 1/mu (MATLAB res.meanWaitingTime)
    T rhohat;          ///< Q/(1+Q) with Q = sum_k lambda_k W_k
};

/**
 * @brief M/G/1 with non-preemptive head-of-line priorities: per-class mean
 *        response times from the Cobham/Kleinrock formula.
 *
 * @param lambda per-class arrival rates, highest priority first
 * @param mu     per-class service rates
 * @param cs     per-class coefficients of variation of the service time
 */
template <class T>
Mg1PrioResult<T> qsys_mg1_prio(const std::vector<T>& lambda, const std::vector<T>& mu,
                               const std::vector<T>& cs) {
    const std::size_t K = lambda.size();
    if (mu.size() != K || cs.size() != K)
        throw InputError("qsys_mg1_prio: lambda, mu and cs must have the same length");
    if (K == 0) throw InputError("qsys_mg1_prio: at least one class is required");
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    for (std::size_t i = 0; i < K; ++i)
        if (lambda[i] <= zero || mu[i] <= zero || cs[i] <= zero)
            throw InputError("qsys_mg1_prio: lambda, mu and cs must all be positive");

    std::vector<T> rho_i(K);
    T rho = zero;
    for (std::size_t i = 0; i < K; ++i) {
        rho_i[i] = lambda[i] / mu[i];
        rho += rho_i[i];
    }
    if (rho >= one) throw InputError("qsys_mg1_prio: system is unstable, rho >= 1");

    T B_0 = zero;
    for (std::size_t i = 0; i < K; ++i)
        B_0 += lambda[i] * (one + cs[i] * cs[i]) / (mu[i] * mu[i]);
    B_0 /= two;

    Mg1PrioResult<T> r;
    r.W.resize(K);
    r.Wq.resize(K);
    T rho_prev = zero;
    for (std::size_t k = 0; k < K; ++k) {
        const T rho_curr = rho_prev + rho_i[k];
        r.Wq[k] = B_0 / ((one - rho_prev) * (one - rho_curr));
        r.W[k] = r.Wq[k] + one / mu[k];
        rho_prev = rho_curr;
    }
    T Q = zero;
    for (std::size_t k = 0; k < K; ++k) Q += lambda[k] * r.W[k];
    r.rhohat = Q / (one + Q);
    return r;
}

/**
 * @brief The `res` output of qsys_mg1_prio (Cobham's HOL priority M/G/1).
 *
 * Port of the `nargout > 2` branch of matlab/src/api/qsys/qsys_mg1_prio.m:
 * per-class sojourn, waiting and queue length, the total utilization, and with
 * `ES3` (one third service moment per class; empty for MATLAB's []) the
 * per-class sojourn-time variance (Takacs 1964).
 */
inline QsysRes qsys_mg1_prio_res(const std::vector<double>& lambda, const std::vector<double>& mu,
                                 const std::vector<double>& cs,
                                 const std::vector<double>& ES3 = std::vector<double>()) {
    const Mg1PrioResult<double> base = qsys_mg1_prio(lambda, mu, cs);
    const std::size_t K = lambda.size();
    std::vector<double> rho_i(K), Q(K);
    double rhoTot = 0.0;
    for (std::size_t k = 0; k < K; ++k) {
        rho_i[k] = lambda[k] / mu[k];
        rhoTot += rho_i[k];
        Q[k] = lambda[k] * base.W[k];
    }
    QsysRes res;
    res.set("meanSojournTime", base.W);
    res.set("meanWaitingTime", base.Wq);
    res.set("meanQueueLength", Q);
    res.set("utilization", rhoTot);
    if (!ES3.empty()) {
        if (ES3.size() != K) throw Error("qsys_mg1_prio: ES3 must have one entry per class");
        std::vector<double> ES2(K), sig(K + 1, 0.0), M2(K + 1, 0.0), V(K);
        double lES2 = 0.0, lES3 = 0.0;
        for (std::size_t k = 0; k < K; ++k) {
            ES2[k] = (1.0 + cs[k] * cs[k]) / (mu[k] * mu[k]);
            lES2 += lambda[k] * ES2[k];
            lES3 += lambda[k] * ES3[k];
            sig[k + 1] = sig[k] + rho_i[k];
            M2[k + 1] = M2[k] + lambda[k] * ES2[k];
        }
        for (std::size_t k = 0; k < K; ++k) {
            const double a = 1.0 - sig[k], b = 1.0 - sig[k + 1];
            V[k] = (ES2[k] - 1.0 / (mu[k] * mu[k])) + lES3 / (3.0 * a * a * b) +
                   lES2 * (2.0 * M2[k + 1] - lES2) / (4.0 * a * a * b * b) + lES2 * M2[k] / (2.0 * a * a * a * b);
        }
        res.set("varSojournTime", V);
    }
    res.analyzer = "exact:M/G/1-prio-hol";
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG1_PRIO_H

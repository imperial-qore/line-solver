/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG11_RETRIAL_HT_H
#define LINE_API_QSYS_QSYS_MG11_RETRIAL_HT_H

/**
 * @file
 * @ingroup api_qsys
 * Heavy-traffic gamma approximation of the M/G/1/1 retrial orbit size.
 *
 * Port of matlab/src/api/qsys/qsys_mg11_retrial_ht.m. As rho -> 1 the
 * scaled orbit size of the LINEAR M/G/1/1 retrial queue converges to a gamma
 * law (Falin and Templeton 1997, Sec. 3.7) with
 *   scale = lambda^2 b2 / (2(1-rho)),  shape = 1 + 2 rho / (nu lambda b2),
 * where b2 = (1+cs^2)/mu^2. Under CONSTANT retrial the orbit is approximately
 * geometric, returned as a gamma with shape 1 and the exact mean of
 * qsys_mg11_retrial as scale. meanOrb = shape*scale, varOrb = shape*scale^2.
 * The function first calls qsys_mg11_retrial, which validates the input and
 * refuses an unstable queue (LINE:input:Unstable).
 */

#include "line/api/qsys/qsys_mg11_retrial.h"
#include "line/api/qsys/qsys_retrial_policy.h"
#include "line/num/number.h"

namespace line {
namespace qsys {

/** The outputs [shape, scale, meanOrb, varOrb] of qsys_mg11_retrial_ht. */
template <class T>
struct Mg11RetrialHtResult {
    T shape;    ///< gamma shape
    T scale;    ///< gamma scale
    T meanOrb;  ///< shape*scale
    T varOrb;   ///< shape*scale^2
};

/** See the file comment; the arguments are those of qsys_mg11_retrial. */
template <class T>
Mg11RetrialHtResult<T> qsys_mg11_retrial_ht(const T& lambda, const T& mu, const T& cs, const T& nu,
                                            RetrialPolicy policy = RetrialPolicy::LINEAR) {
    const Mg11RetrialResult<T> base = qsys_mg11_retrial(lambda, mu, cs, nu, policy);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T rho = lambda / mu;
    const T b2 = T((one + cs * cs) / (mu * mu));
    Mg11RetrialHtResult<T> out;
    if (policy == RetrialPolicy::LINEAR) {
        out.scale = T(lambda * lambda * b2 / (two * (one - rho)));
        out.shape = T(one + two * rho / (nu * lambda * b2));
    } else {
        out.shape = one;
        out.scale = base.Norb;
    }
    out.meanOrb = T(out.shape * out.scale);
    out.varOrb = T(out.shape * out.scale * out.scale);
    return out;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG11_RETRIAL_HT_H

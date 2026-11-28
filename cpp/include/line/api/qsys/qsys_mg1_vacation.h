/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG1_VACATION_H
#define LINE_API_QSYS_QSYS_MG1_VACATION_H

/**
 * @file
 * @ingroup api_qsys
 * M/G/1 and M^X/G/1 exhaustive service with server vacations.
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1_vacation.m, cross-checked
 * against jar/src/main/java/jline/api/qsys/Qsys_mg1_vacation.java.
 *
 *   multiple vacations (Haverkort 1998, eq. 5.38, 5.41):
 *     Wq = E[V^2]/(2E[V]) + Wq(M^X/G/1)
 *   single vacation (Haverkort 1998, eq. 5.39):
 *     Wq = lambda E[V^2] / (2 (V*(lambda) + lambda E[V])) + Wq(M^X/G/1)
 *
 * with lambda the batch rate, V*(lambda) the vacation LST at lambda, and
 * Wq(M^X/G/1) the arbitrary-job wait of qsys_mxg1. W = Wq + 1/mu,
 * U = lambda E[X]/mu, Q = lambda E[X] W. Rational in the inputs (the LST
 * enters as a number), so exact for T = Rational.
 */

#include "line/api/qsys/qsys_mxg1.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/** Vacation policy: MATLAB's 'policy' option. */
enum class VacationPolicy { Multiple, Single };

/** The MATLAB name-value options of qsys_mg1_vacation. */
template <class T>
struct Mg1VacationOptions {
    VacationPolicy policy = VacationPolicy::Multiple;
    T lst = num_traits<T>::from_int(0);  ///< V*(lambda); read only by the single policy
    bool has_lst = false;                 ///< the single policy needs lst
    T E_X = num_traits<T>::from_int(1);   ///< mean batch size
    T E_X2 = num_traits<T>::from_int(1);  ///< second raw moment of the batch size
};

/**
 * @brief Exhaustive-service M/G/1 (or M^X/G/1) with vacations.
 *
 * @param lambda (batch) arrival rate
 * @param mu     service rate of a job
 * @param cs     coefficient of variation of the service time
 * @param EV     mean vacation time (> 0)
 * @param EV2    second raw moment of the vacation time
 * @param opt    policy, vacation LST and batch moments
 */
template <class T>
MeanValueResult<T> qsys_mg1_vacation(const T& lambda, const T& mu, const T& cs, const T& EV,
                                     const T& EV2,
                                     const Mg1VacationOptions<T>& opt = Mg1VacationOptions<T>()) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T tol = num_traits<T>::from_rational(1, 1000000000000L);
    if (!(EV > zero) || EV2 < EV * EV * (one - tol))
        throw InputError(ErrorKind("Argument"),
                         "qsys_mg1_vacation needs a vacation with 0 < E[V] < Inf and E[V]^2 <= E[V^2] < Inf");
    const MeanValueResult<T> base = qsys_mxg1(lambda, mu, cs, opt.E_X, opt.E_X2);
    T Wvac;
    if (opt.policy == VacationPolicy::Multiple) {
        Wvac = EV2 / (two * EV);
    } else {
        if (!opt.has_lst)
            throw InputError(ErrorKind("Argument"),
                             "qsys_mg1_vacation: the single-vacation policy needs the vacation LST at the "
                             "arrival rate, V*(lambda) = E[exp(-lambda V)]");
        if (opt.lst < zero || !(opt.lst < one))
            throw InputError(ErrorKind("Argument"),
                             "qsys_mg1_vacation: the vacation LST at lambda must lie in [0,1) for a vacation "
                             "with E[V] > 0");
        Wvac = lambda * EV2 / (two * (opt.lst + lambda * EV));
    }
    MeanValueResult<T> r;
    r.Wq = base.Wq + Wvac;
    r.W = r.Wq + one / mu;
    r.U = lambda * opt.E_X / mu;
    r.Q = lambda * opt.E_X * r.W;
    return r;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG1_VACATION_H

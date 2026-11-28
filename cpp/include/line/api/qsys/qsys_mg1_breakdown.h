/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MG1_BREAKDOWN_H
#define LINE_API_QSYS_QSYS_MG1_BREAKDOWN_H

/**
 * @file
 * @ingroup api_qsys
 * M/G/1 FCFS with server breakdowns: Queue.setBreakdown with no down service.
 *
 * Templated port of matlab/src/api/qsys/qsys_mg1_breakdown.m, cross-checked
 * against jar/src/main/java/jline/api/qsys/Qsys_mg1_breakdown.java.
 *
 * An up server fails after an exponential time of rate alpha WHETHER BUSY OR
 * IDLE; repair R is general; arrivals continue while down and an interrupted
 * job resumes. With p = alpha/(lambda+alpha) and r = R*(lambda), the residual
 * repair D met by a job arriving to an empty system has
 *   E[D]   = p (E[R] - (1-r)/lambda) / (1 - p r)
 *   E[D^2] = p (E[R^2] - 2E[R]/lambda + 2(1-r)/lambda^2) / (1 - p r)
 * and each job holds the server for C = S + repairs during S (Gaver 1962):
 *   E[C] = E[S](1 + alpha E[R]),  E[C^2] = E[S^2](1 + alpha E[R])^2 + alpha E[S] E[R^2].
 * The queue is an M/G/1 with exceptional first service C0 = D + C (Welch
 * 1964; Avi-Itzhak and Naor 1963): with a = lambda E[C], a0 = lambda E[C0],
 * a2 = lambda^2 E[C^2], a02 = lambda^2 E[C0^2],
 *   E[N] = ((2 a0 + a02)(1 - a) + a0 a2) / (2 (1 - a)(1 - a + a0)).
 * W = E[N]/lambda, Wq = W - 1/mu, U = lambda/mu, Q = E[N]. Rational in the
 * inputs (the repair LST enters as a number), so exact for T = Rational.
 */

#include "line/api/qsys/qsys_mxg1.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/**
 * @brief M/G/1 FCFS with exponential failures (busy or idle) and general repair.
 *
 * @param lambda Poisson arrival rate
 * @param mu     service rate, E[S] = 1/mu
 * @param cs     coefficient of variation of the service time
 * @param alpha  failure rate of an up server (0: the M/G/1)
 * @param ER     mean repair time
 * @param ER2    second raw moment of the repair time
 * @param RLST   repair LST at the arrival rate, R*(lambda), in (0,1)
 */
template <class T>
MeanValueResult<T> qsys_mg1_breakdown(const T& lambda, const T& mu, const T& cs, const T& alpha,
                                      const T& ER, const T& ER2, const T& RLST) {
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    const T two = num_traits<T>::from_int(2);
    const T tol = num_traits<T>::from_rational(1, 1000000000000L);
    if (!(lambda > zero) || !(mu > zero) || cs < zero)
        throw InputError(ErrorKind("Argument"), "qsys_mg1_breakdown needs lambda > 0, 0 < mu < Inf and cs >= 0");
    if (alpha < zero)
        throw InputError(ErrorKind("Argument"), "qsys_mg1_breakdown needs a finite failure rate alpha >= 0");
    if (!(ER > zero) || ER2 < ER * ER * (one - tol))
        throw InputError(ErrorKind("Argument"),
                         "qsys_mg1_breakdown needs a repair time with 0 < E[R] < Inf and E[R]^2 <= E[R^2] < Inf");
    if (!(RLST > zero) || !(RLST < one))
        throw InputError(ErrorKind("Argument"),
                         "qsys_mg1_breakdown: the repair LST at lambda, R*(lambda), must lie in (0,1)");
    const T ES = one / mu;
    const T ES2 = (one + cs * cs) / (mu * mu);
    const T avail = one + alpha * ER;
    const T EC = ES * avail;
    const T EC2 = ES2 * avail * avail + alpha * ES * ER2;
    const T a = lambda * EC;
    if (a >= one)
        throw NumericError(ErrorKind("Instability"),
                           "qsys_mg1_breakdown: system is unstable, lambda E[S] (1 + alpha E[R]) >= 1");
    const T p = alpha / (lambda + alpha);
    const T ED = p * (ER - (one - RLST) / lambda) / (one - p * RLST);
    const T ED2 = p * (ER2 - two * ER / lambda + two * (one - RLST) / (lambda * lambda)) / (one - p * RLST);
    const T EC0 = ED + EC;
    const T EC02 = ED2 + two * ED * EC + EC2;
    const T a0 = lambda * EC0;
    const T a2 = lambda * lambda * EC2;
    const T a02 = lambda * lambda * EC02;
    MeanValueResult<T> r;
    r.Q = ((two * a0 + a02) * (one - a) + a0 * a2) / (two * (one - a) * (one - a + a0));
    r.W = r.Q / lambda;
    r.Wq = r.W - ES;
    r.U = lambda * ES;
    return r;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MG1_BREAKDOWN_H

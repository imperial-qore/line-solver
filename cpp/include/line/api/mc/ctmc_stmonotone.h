/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_MC_CTMC_STMONOTONE_H
#define LINE_API_MC_CTMC_STMONOTONE_H

/**
 * @file
 * @ingroup api_mc
 * Stochastically monotone upper bound of a Markov chain.
 *
 * Templated port of matlab/src/api/mc/dtmc_stmonotone.m and
 * matlab/src/api/mc/ctmc_stmonotone.m (JAR twin
 * jline/api/mc/Ctmc_stmonotone.java). For a row-stochastic P on a totally
 * ordered state space the algorithm of Abu-Amsha and Vincent (1998), as
 * restated in Busic and Fourneau (SAINT-W 2005, Algorithm 1), returns the
 * row-stochastic Q whose row tails are
 *
 *   sum_{k>=l} Q(0,k) = sum_{k>=l} P(0,k)
 *   sum_{k>=l} Q(i,k) = max( sum_{k>=l} Q(i-1,k), sum_{k>=l} P(i,k) ),  i >= 1,
 *
 * the least st-monotone matrix dominating P row-wise in the strong stochastic
 * order. The first row of Q is the first row of P and every other entry is
 * the difference of two consecutive tails, which are nonincreasing in the
 * column index, so the entries are nonnegative. O(n^2), as MATLAB.
 *
 * The CTMC entry uniformizes Q at q = max|Q| (q = 1 when Q is all zero),
 * repairs the chain I + Q/q through dtmc_makestochastic, bounds it, and maps
 * the bound back to the generator q*(Pub - I) through ctmc_makeinfgen, so the
 * bound runs on the time scale of Q itself and equals Q when I + Q/q is
 * already st-monotone (user decision 2026-11-21; this port returned Pub - I, the
 * bound divided by q, before).
 *
 * ARITHMETIC: field plus comparisons. Exact under Rational.
 */

#include <cstddef>

#include "line/api/mc/ctmc_randomization.h"
#include "line/api/mc/ctmc_solve.h"
#include "line/api/mc/dtmc_makestochastic.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace mc {

/**
 * @param P (n x n) row-stochastic transition matrix
 * @return the st-monotone upper bound of P, itself row-stochastic
 */
template <class T>
Matrix<T> dtmc_stmonotone(const Matrix<T>& P) {
    const std::size_t n = P.rows();
    if (n == 0) throw InputError("dtmc_stmonotone: the matrix is empty");
    if (P.cols() != n) throw InputError("dtmc_stmonotone: the matrix is not square");
    const T zero = num_traits<T>::from_int(0);
    // tail sums TP(i,l) = sum_{k>=l} P(i,k), with a zero column at l = n
    Matrix<T> TQ(n, n + 1, zero);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t l = n; l-- > 0;) TQ(i, l) = T(TQ(i, l + 1) + P(i, l));
    for (std::size_t i = 1; i < n; ++i)
        for (std::size_t l = 0; l <= n; ++l)
            if (TQ(i - 1, l) > TQ(i, l)) TQ(i, l) = TQ(i - 1, l);
    Matrix<T> Q(n, n, zero);
    for (std::size_t j = 0; j < n; ++j) Q(0, j) = P(0, j);
    for (std::size_t i = 1; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) Q(i, j) = T(TQ(i, j) - TQ(i, j + 1));
    return Q;
}

/**
 * @brief Stochastically monotone upper bound of a Markov chain.
 *
 * @param Q (n x n) generator
 * @return the generator q*(Pub - I) of the st-monotone upper bound of Q,
 *         q = max|Q| (1 for an all-zero Q)
 */
template <class T>
Matrix<T> ctmc_stmonotone(const Matrix<T>& Q) {
    const std::size_t n = Q.rows();
    if (n == 0) throw InputError("ctmc_stmonotone: the matrix is empty");
    if (Q.cols() != n) throw InputError("ctmc_stmonotone: the matrix is not square");
    const T m = ctmc_maxabs(Q);
    // An all-zero generator has no rate to uniformize at; q = 1 gives P = Id.
    const T q = (m == num_traits<T>::from_int(0)) ? num_traits<T>::from_int(1) : m;
    const Matrix<T> Pub = dtmc_stmonotone(ctmc_randomization(Q, q).P);
    Matrix<T> R(n, n, num_traits<T>::from_int(0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) R(i, j) = T(q * Pub(i, j));
    return ctmc_makeinfgen(R);
}

}  // namespace mc
}  // namespace line

#endif  // LINE_API_MC_CTMC_STMONOTONE_H

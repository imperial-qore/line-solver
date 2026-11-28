/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_OI_LOSS_H
#define LINE_API_QSYS_QSYS_OI_LOSS_H

/**
 * @file
 * @ingroup api_qsys
 * Exact steady state of an order-independent (OI) LOSS queue.
 *
 * Templated port of matlab/src/api/qsys/qsys_oi_loss.m. Poisson arrivals of R
 * classes at rates LAMBDA, a permutation-invariant total service rate mu(n) of
 * the per-class count vector, at most K jobs in total and at most Kr(r) of class
 * r; an arrival that would breach a limit is lost.
 *
 * Truncating an OI queue destroys quasi-reversibility but not the product form
 * of the truncated chain: the stationary law is the unrestricted OI law
 * renormalized over the admissible set A = {n : sum(n) <= K, n <= Kr}
 * (Berezner, Kriel, Krzesinski 1995, Sec. 6, total limit; Berezner and
 * Krzesinski 1996, per-type limits). With g(n) = Phi(n) prod_r lambda_r^{n_r},
 *
 *   g(0) = 1,  g(n) = (1/mu(n)) sum_{r: n_r>0} lambda_r g(n - e_r),  n in A,
 *
 * and by PASTA the class-r blocking probability is the mass of the states in
 * which a class-r arrival is refused, B_r = P(sum(n) = K or n_r = Kr(r)). The
 * in-service means use the weight Xi_r of pfqn_oi_insvc on the same set. The
 * queue is exact only IN ISOLATION: a loss OI queue is not quasi-reversible.
 *
 * ARITHMETIC. Field arithmetic; exact under Rational. The in-service indicator
 * mu(n) > mu(n - e_r) is a tolerance test taken in double, as the reference's.
 */

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <sstream>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace qsys {

/** Return value of qsys_oi_loss, mirroring [Q, Usir, B, Xadm, P0]. */
template <class T>
struct OiLossResult {
    std::vector<T> Q;     ///< (R) mean number of class-r jobs
    std::vector<T> Usir;  ///< (R) mean number of class-r jobs in service
    std::vector<T> B;     ///< (R) blocking (loss) probability seen by a class-r arrival
    std::vector<T> Xadm;  ///< (R) admitted throughput lambda_r (1 - B_r)
    T P0;                 ///< probability of the empty station
};

/**
 * @brief Exact OI loss queue.
 *
 * @param lambda (R) arrival rates (>= 0)
 * @param mu     total service rate mu(n) on the per-class count vector
 * @param K      total limit (+Inf for none)
 * @param Kr     (R) per-class limits (+Inf for none); empty means none
 */
template <class T>
OiLossResult<T> qsys_oi_loss(const std::vector<T>& lambda,
                             const std::function<T(const std::vector<int>&)>& mu, double K,
                             std::vector<double> Kr = std::vector<double>()) {
    const std::size_t R = lambda.size();
    const double inf = std::numeric_limits<double>::infinity();
    if (Kr.empty()) Kr.assign(R, inf);
    if (Kr.size() != R)
        throw InputError(ErrorKind{"Argument"}, "qsys_oi_loss: Kr must have one entry per class.");
    if (!mu)
        throw InputError(ErrorKind{"Argument"},
                         "qsys_oi_loss: mu must be a function mu(n) on the per-class count vector.");
    const T zero = num_traits<T>::from_int(0);
    std::vector<int> ext(R, 0);
    for (std::size_t r = 0; r < R; ++r) {
        const double l = num_traits<T>::to_double(lambda[r]);
        if (!std::isfinite(l) || l < 0.0)
            throw InputError(ErrorKind{"Argument"}, "qsys_oi_loss: lambda must be finite and nonnegative.");
        double e = std::min(Kr[r], K);
        if (!(lambda[r] > zero)) e = 0.0;
        if (!std::isfinite(e))
            throw InputError(ErrorKind{"Argument"},
                "qsys_oi_loss: the admissible set is infinite: give a finite total limit K or a "
                "finite limit for every class with traffic.");
        ext[r] = static_cast<int>(std::llround(e));
    }
    std::vector<std::size_t> dims(R), strides(R, 1);
    for (std::size_t r = 0; r < R; ++r) dims[r] = static_cast<std::size_t>(ext[r]) + 1;
    for (std::size_t r = 1; r < R; ++r) strides[r] = strides[r - 1] * dims[r - 1];
    std::size_t ngrid = 1;
    for (std::size_t d : dims) ngrid *= d;
    std::vector<std::vector<int>> counts(ngrid, std::vector<int>(R, 0));
    std::vector<int> tot(ngrid, 0);
    std::vector<bool> adm(ngrid, false);
    for (std::size_t k = 0; k < ngrid; ++k) {
        std::size_t li = k;
        for (std::size_t r = 0; r < R; ++r) {
            counts[k][r] = static_cast<int>(li % dims[r]);
            li /= dims[r];
            tot[k] += counts[k][r];
        }
        adm[k] = static_cast<double>(tot[k]) <= K;
    }
    std::vector<std::size_t> ord(ngrid);
    for (std::size_t k = 0; k < ngrid; ++k) ord[k] = k;
    std::stable_sort(ord.begin(), ord.end(),
                     [&tot](std::size_t a, std::size_t b) { return tot[a] < tot[b]; });

    std::vector<T> g(ngrid, zero), muv(ngrid, zero);
    std::vector<std::vector<T>> xi(ngrid, std::vector<T>(R, zero));
    g[0] = num_traits<T>::from_int(1);
    for (std::size_t kk = 1; kk < ngrid; ++kk) {
        const std::size_t k = ord[kk];
        if (!adm[k]) continue;
        const std::vector<int>& n = counts[k];
        muv[k] = mu(n);
        const double dmu = num_traits<T>::to_double(muv[k]);
        if (!(dmu > 0.0) || !std::isfinite(dmu)) {
            std::ostringstream os;
            os << "qsys_oi_loss: mu(n) must be positive and finite on every admissible nonempty "
                  "state (got "
               << dmu << " at n = [";
            for (std::size_t r = 0; r < R; ++r) os << (r ? " " : "") << n[r];
            os << "]).";
            throw InputError(ErrorKind{"Argument"}, os.str());
        }
        T s = zero;
        for (std::size_t r = 0; r < R; ++r)
            if (n[r] > 0) s += T(lambda[r] * g[k - strides[r]]);
        g[k] = T(s / muv[k]);
        for (std::size_t j = 0; j < R; ++j) {
            T t = zero;
            for (std::size_t r = 0; r < R; ++r)
                if (n[r] > 0) t += T(lambda[r] * xi[k - strides[r]][j]);
            if (n[j] > 0) {
                const std::size_t kj = k - strides[j];
                if (dmu - num_traits<T>::to_double(muv[kj]) > 1e-12 * std::max(1.0, dmu))
                    t += T(lambda[j] * g[kj]);
            }
            xi[k][j] = T(t / muv[k]);
        }
    }
    T Gt = zero;
    for (std::size_t k = 0; k < ngrid; ++k) Gt += g[k];
    OiLossResult<T> out;
    out.Q.assign(R, zero);
    out.Usir.assign(R, zero);
    out.B.assign(R, zero);
    out.Xadm.assign(R, zero);
    out.P0 = T(g[0] / Gt);
    for (std::size_t k = 0; k < ngrid; ++k) {
        if (g[k] == zero && !adm[k]) continue;
        const T p = T(g[k] / Gt);
        for (std::size_t r = 0; r < R; ++r) {
            out.Q[r] += T(num_traits<T>::from_int(counts[k][r]) * p);
            out.Usir[r] += T(xi[k][r] / Gt);
            if (adm[k] && (static_cast<double>(tot[k]) >= K || static_cast<double>(counts[k][r]) >= Kr[r]))
                out.B[r] += p;
        }
    }
    const T one = num_traits<T>::from_int(1);
    for (std::size_t r = 0; r < R; ++r) out.Xadm[r] = T(lambda[r] * (one - out.B[r]));
    return out;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_OI_LOSS_H

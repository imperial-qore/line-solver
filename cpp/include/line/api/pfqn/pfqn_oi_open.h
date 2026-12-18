/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_OI_OPEN_H
#define LINE_API_PFQN_PFQN_OI_OPEN_H

/**
 * @file
 * @ingroup api_pfqn
 * Exact steady-state means of an OPEN order-independent (OI) station fed by
 * Poisson traffic.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_oi_open.m. An OI queue is
 * quasi-reversible (Berezner, Kriel and Krzesinski 1995, Thm 1), so in an open
 * network of OI and BCMP stations each OI station has the isolated product-form
 * marginal
 *
 *   pi(n) = P0 * Phi(n) * prod_r lambda_r^{n_r},
 *   Phi(0) = 1,  Phi(n) = (1/mu(n)) sum_{r: n_r>0} Phi(n - e_r),
 *
 * with lambda_r the class-r traffic offered to the station. P0 is an INFINITE
 * sum, evaluated exactly by the saturation recursion of pfqn_oi_mixed whenever
 * the rate saturates (the open station is the mixed table with no closed class,
 * a one-point lattice), and by the 'oi.trunc' doubling-cutoff branch when it
 * does not.
 *
 * References: Berezner, Kriel, Krzesinski (1995), Queueing Systems 19:345-359;
 * Bonald, Comte, Mathieu (2017), POMACS 1(2), Art. 41.
 *
 * ARITHMETIC. Field arithmetic, as pfqn_oi_mixed. An UNSTABLE station reports
 * Q = Usir = Inf for the classes with traffic, which exists only in floating
 * point: under exact arithmetic that case raises instead.
 */

#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "line/api/pfqn/pfqn_oi_mixed.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace pfqn {

/** Return value of pfqn_oi_open, mirroring [Q, Usir, P0, stable, tau, method]. */
template <class T>
struct OiOpenResult {
    std::vector<T> Q;        ///< (R) mean number of class-r jobs E[n_r] (Inf when unstable)
    std::vector<T> Usir;     ///< (R) mean number of class-r jobs in service (Inf when unstable)
    T P0;                    ///< probability that the station is empty (0 when unstable)
    bool stable = true;      ///< false when some reachable macrostate has den(m) <= 0
    std::vector<int> tau;    ///< (R) cutoffs used (frozen T for 'oi.trunc')
    std::string method = "oi";  ///< "oi" (exact) or "oi.trunc"
};

/**
 * @brief Exact means of an open OI station.
 *
 * @param lambda (R) class traffic offered to the station (>= 0)
 * @param mu     permutation-invariant total service rate mu(n) on the count vector
 * @param opt    tol, taumax, maxstates of the cutoff search and 'oi.trunc'
 * @param admissible optional admissible(n) on the per-class count vector. When
 *               set, the station holds only the states with admissible(n) true
 *               and an arrival that would leave the set is lost (an OI loss
 *               queue). The set must contain 0 and be closed under removing a
 *               job; the law is the unrestricted one renormalized over it.
 *               Example: the FCFM non-bipartite matching model (Comte 2022) is
 *               mu(n) = lambda(N(supp n)) with admissible(n) true when supp n is
 *               an independent set of the compatibility graph.
 */
template <class T>
OiOpenResult<T> pfqn_oi_open(const std::vector<T>& lambda,
                             const std::function<T(const std::vector<int>&)>& mu,
                             const OiMixedOptions& opt = OiMixedOptions(),
                             const std::function<bool(const std::vector<int>&)>& admissible = nullptr) {
    const std::size_t R = lambda.size();
    const T zero = num_traits<T>::from_int(0);
    const OiMixedResult<T> m = pfqn_oi_mixed<T>(
        lambda, std::vector<double>(R, std::numeric_limits<double>::infinity()), mu, opt, admissible);
    OiOpenResult<T> out;
    out.stable = m.stable;
    out.tau = m.tau;
    out.method = m.method;
    out.Q.assign(R, zero);
    out.Usir.assign(R, zero);
    out.P0 = zero;
    if (!m.stable) {
        if constexpr (!num_traits<T>::has_transcendental) {
            throw NumericError(ErrorKind{"Instability"},
                "pfqn_oi_open: the station is unstable (a saturated macrostate has a nonpositive "
                "net rate) and its mean queue length is infinite, which exact arithmetic cannot "
                "represent");
        } else {
            const T inf = num_traits<T>::from_double(std::numeric_limits<double>::infinity());
            for (std::size_t r = 0; r < R; ++r)
                if (lambda[r] > zero) {
                    out.Q[r] = inf;
                    out.Usir[r] = inf;
                }
            return out;
        }
    }
    out.P0 = T(num_traits<T>::from_int(1) / m.W[0]);
    for (std::size_t r = 0; r < R; ++r) {
        out.Q[r] = T(m.H(0, r) / m.W[0]);
        out.Usir[r] = T(m.S(0, r) / m.W[0]);
    }
    return out;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_OI_OPEN_H

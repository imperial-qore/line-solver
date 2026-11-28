/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_OI_RESPT_H
#define LINE_API_PFQN_PFQN_OI_RESPT_H

/**
 * @file
 * @ingroup api_pfqn
 * Exact per-class sojourn-time distribution at an OPEN order-independent (OI)
 * station whose rate is that of a NESTED collaborative server pool, as a
 * phase-type law.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_oi_respt.m. A collaborative pool
 * (sn_compat_rate) has a rate that depends only on which classes are present,
 * mu(n) = mu(S(supp n)) with S(A) the servers compatible with some class of A.
 * It is NESTED when any two classes have server sets that are disjoint or
 * contained one in the other. For such a station fed by Poisson traffic (in
 * isolation, or anywhere in an open product-form network, since an OI queue is
 * quasi-reversible), Gardner and Righter (2020, Thm 4.5) give, for every class i,
 *
 *   T_i ~ Exp(mu(S_i) - lambda(R(S_i)))
 *         + sum_{g : S_i strictly in S_g} Bernoulli(lambda_g / muh_g) * Exp(muh_g - lambda_g),
 *
 * muh_g = mu(S_g) - lambda(R(S_g)) + lambda_g, all terms independent, where
 * R(S) are the classes whose server set lies in S and classes with equal server
 * sets are merged into one group g (they are served FCFS among themselves).
 *
 * Everything is read off the rate function on CLASS SETS, m(A) = mu(1_A):
 *   S_j in S_i  iff  m({i,j}) = m({i}),
 *   S_i, S_j disjoint  iff  m({i,j}) = m({i}) + m({j}),
 * and the structure is then CHECKED on every class subset: m(A) must equal the
 * sum of m over the most flexible classes of A.
 *
 * REFUSALS, with the reference's reason strings verbatim: "unstable",
 * "not support-only" (the rate depends on how many jobs of a class are present),
 * "not nested" (two classes share some but not all servers), "not a pool" (the
 * subset check failed), "too many classes" (more than 16 classes with traffic).
 *
 * Reference: Gardner, Righter (2020), Queueing Systems 96:3-51, Sec. 4.1 (Thm 4.5).
 *
 * ARITHMETIC. Field arithmetic; the structural tests are tolerance tests taken
 * in double, as the reference takes them. Stability and the saturation cutoffs
 * come from pfqn_oi_mixed (the open station is its one-point closed lattice),
 * which reports an unstable station as stable = false in every arithmetic, so
 * "unstable" is returned rather than raised even under Rational.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "line/api/mam/map_moment.h"
#include "line/api/pfqn/pfqn_oi_mixed.h"
#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace pfqn {

/** Return value of pfqn_oi_respt, mirroring [PH, ok, why]. */
template <class T>
struct OiResptResult {
    /**
     * (R) PH[i] is the sojourn time of class i as a renewal MAP
     * (D1 = -D0 * 1 * alpha), for every class with lambda_i > 0; an empty MAP
     * (order 0) otherwise, and for every class when ok is false.
     */
    std::vector<mam::Map<T> > PH;
    bool ok = false;  ///< false when the theorem does not apply
    std::string why;  ///< the reason when ok is false
};

namespace detail {

/**
 * Independent sum of Bernoulli(probs[k]) * Exp(rates[k]), with probs.back() = 1,
 * as a phase-type law in renewal MAP form {D0, D1}; `series_ph` in the reference.
 */
template <class T>
mam::Map<T> oi_respt_series_ph(const std::vector<T>& rates, const std::vector<T>& probs) {
    const std::size_t k = rates.size();
    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    // law of the next phase that is actually visited, starting at position from
    const auto reach = [&](std::size_t from) -> std::vector<T> {
        std::vector<T> v(k, zero);
        T rem = one;
        for (std::size_t q = from; q < k; ++q) {
            v[q] = T(rem * probs[q]);
            rem = T(rem * T(one - probs[q]));
        }
        return v;
    };
    const std::vector<T> alpha = reach(0);
    Matrix<T> D0(k, k, zero);
    for (std::size_t l = 0; l + 1 < k; ++l) {
        const std::vector<T> nx = reach(l + 1);
        for (std::size_t q = 0; q < k; ++q) D0(l, q) = T(rates[l] * nx[q]);
        D0(l, l) = T(-rates[l]);
    }
    D0(k - 1, k - 1) = T(-rates[k - 1]);
    Matrix<T> D1(k, k, zero);
    for (std::size_t l = 0; l < k; ++l) {
        T ex = zero;
        for (std::size_t q = 0; q < k; ++q) ex -= D0(l, q);
        for (std::size_t q = 0; q < k; ++q) D1(l, q) = T(ex * alpha[q]);
    }
    mam::Map<T> m;
    m.D0 = D0;
    m.D1 = D1;
    return m;
}

}  // namespace detail

/**
 * @brief Per-class phase-type sojourn laws of an open nested-pool OI station.
 *
 * @param lambda (R) class traffic offered to the station (>= 0)
 * @param mu     total service rate mu(n) on the per-class count vector
 * @param opt    passed to the stability and saturation search (pfqn_oi_mixed)
 */
template <class T>
OiResptResult<T> pfqn_oi_respt(const std::vector<T>& lambda,
                               const std::function<T(const std::vector<int>&)>& mu,
                               const OiMixedOptions& opt = OiMixedOptions()) {
    const std::size_t R = lambda.size();
    const T zero = num_traits<T>::from_int(0);
    OiResptResult<T> out;
    out.PH.assign(R, mam::Map<T>());
    std::vector<std::size_t> act;
    for (std::size_t r = 0; r < R; ++r)
        if (lambda[r] > zero) act.push_back(r);
    if (act.empty()) {
        out.ok = true;
        return out;
    }
    if (act.size() > 16) {
        out.why = "too many classes";
        return out;
    }
    if (!mu)
        throw InputError(ErrorKind{"Argument"},
                         "pfqn_oi_respt: mu must be a function mu(n) on the per-class count vector.");
    {
        // pfqn_oi_open's stable and tau, read off the one-point mixed table so
        // that an unstable station is reported, not raised, in every arithmetic
        const OiMixedResult<T> mx = pfqn_oi_mixed<T>(
            lambda, std::vector<double>(R, std::numeric_limits<double>::infinity()), mu, opt);
        if (!mx.stable) {
            out.why = "unstable";
            return out;
        }
        for (std::size_t r : act)
            if (r < mx.tau.size() && mx.tau[r] > 1) {
                out.why = "not support-only";
                return out;
            }
    }
    const std::size_t Ra = act.size();
    // set function on the active classes (mask over 0..Ra-1)
    const auto m = [&](unsigned long mask) -> T {
        std::vector<int> n(R, 0);
        for (std::size_t i = 0; i < Ra; ++i)
            if (mask & (1UL << i)) n[act[i]] = 1;
        return mu(n);
    };
    std::vector<T> mi(Ra, zero);
    std::vector<double> mid(Ra, 0.0);
    for (std::size_t i = 0; i < Ra; ++i) {
        mi[i] = m(1UL << i);
        mid[i] = num_traits<T>::to_double(mi[i]);
    }
    const double tol = 1e-10;
    // D[i][j]: S_j is contained in S_i
    std::vector<std::vector<bool> > D(Ra, std::vector<bool>(Ra, false));
    for (std::size_t i = 0; i < Ra; ++i) {
        D[i][i] = true;
        for (std::size_t j = i + 1; j < Ra; ++j) {
            const double mij = num_traits<T>::to_double(m((1UL << i) | (1UL << j)));
            const double sc = tol * std::max(1.0, mij);
            if (std::fabs(mij - mid[i]) <= sc) D[i][j] = true;
            if (std::fabs(mij - mid[j]) <= sc) D[j][i] = true;
            if (!D[i][j] && !D[j][i] && std::fabs(mij - mid[i] - mid[j]) > sc) {
                out.why = "not nested";
                return out;
            }
        }
    }
    // containment must be a partial order compatible with the rates
    for (std::size_t i = 0; i < Ra; ++i)
        for (std::size_t j = 0; j < Ra; ++j) {
            if (!D[i][j]) continue;
            for (std::size_t k = 0; k < Ra; ++k)
                if (!D[i][k] && D[j][k]) {
                    out.why = "not nested";
                    return out;
                }
        }
    // subset check: m(A) = sum of m over the maximal (most flexible) classes of A
    for (unsigned long mask = 1; mask < (1UL << Ra); ++mask) {
        std::vector<std::size_t> set, top;
        for (std::size_t i = 0; i < Ra; ++i)
            if (mask & (1UL << i)) set.push_back(i);
        for (std::size_t i : set) {
            bool dom = false;  // some class of A strictly contains i
            for (std::size_t j : set)
                if (D[j][i] && !D[i][j]) dom = true;
            bool covered = false;  // first of an equal-set group only
            for (std::size_t t : top)
                if (D[t][i]) covered = true;
            if (!dom && !covered) top.push_back(i);
        }
        const double v = num_traits<T>::to_double(m(mask));
        double s = 0.0;
        for (std::size_t t : top) s += mid[t];
        if (std::fabs(v - s) > tol * std::max(1.0, v)) {
            out.why = "not a pool";
            return out;
        }
    }
    std::vector<T> la(Ra, zero), lamR(Ra, zero);
    for (std::size_t i = 0; i < Ra; ++i) la[i] = lambda[act[i]];
    for (std::size_t i = 0; i < Ra; ++i)
        for (std::size_t j = 0; j < Ra; ++j)
            if (D[i][j]) lamR[i] += la[j];  // lambda(R(S_i))
    for (std::size_t i = 0; i < Ra; ++i) {
        std::vector<T> rates, probs;
        std::vector<bool> done(Ra, false);
        for (std::size_t g = 0; g < Ra; ++g) {
            const bool strict = D[g][i] && !D[i][g];
            if (!strict || done[g]) continue;
            T lg = zero;  // classes with the same server set as g
            for (std::size_t j = 0; j < Ra; ++j)
                if (D[g][j] && D[j][g]) {
                    done[j] = true;
                    lg += la[j];
                }
            const T muh = T(mi[g] - lamR[g] + lg);
            rates.push_back(T(muh - lg));
            probs.push_back(T(lg / muh));
        }
        rates.push_back(T(mi[i] - lamR[i]));
        probs.push_back(num_traits<T>::from_int(1));
        out.PH[act[i]] = detail::oi_respt_series_ph(rates, probs);
    }
    out.ok = true;
    return out;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_OI_RESPT_H

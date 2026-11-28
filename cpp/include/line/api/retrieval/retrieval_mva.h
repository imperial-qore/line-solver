/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_RETRIEVAL_RETRIEVAL_MVA_H
#define LINE_API_RETRIEVAL_RETRIEVAL_MVA_H

/**
 * @file
 * @ingroup api_retrieval
 * Exact MVA-style recursion for delayed-hit (list-based) cache metrics.
 *
 * Templated port of matlab/src/api/retrieval/retrieval_mva.m. There is no JAR
 * counterpart: jline/api/retrieval/ ships nc, metrics, fpi and fpi_latency
 * only, so MATLAB is the sole reference for this function.
 *
 * This is the exact recursion that retrieval_fpi approximates. Writing
 * phi^{(k)} for the delayed-hit probability in the system WITHOUT item k,
 *
 *   theta_ij(m) = gamma_ij / (1 + lambda_i eta_{0,i}
 *                   + sum_s lambda_i eta_{s,i}(1 + sum_{k!=i} phi^{(i)}_{s,k}(m-1_j)))
 *   xi_j(m)     = m_j / sum_i theta_ij(m)(1 - pihit_i(m-1_j))
 *   pi_ij(m)    = theta_ij(m) xi_j(m) (1 - pihit_i(m-1_j))
 *   pi_i0(m)    = (1 - pihit_i(m)) / (1 + lambda_i eta_{0,i}
 *                   + sum_s lambda_i eta_{s,i}(1 + sum_{k!=i} phi^{(i)}_{s,k}(m)))
 *   phi_{s,k}(m)= lambda_k pi_k0(m) eta_{s,k}(1 + sum_{i!=k} phi^{(k)}_{s,i}(m))
 *   phi_{0,k}(m)= lambda_k eta_{0,k} pi_k0(m)
 *
 * memoized over (item subset, capacity vector). The recursion bottoms out at
 * the empty item set and at any capacity able to hold every remaining item,
 * where the items are permanently cached (pihit = 1, no fetching at all).
 * The recursion never assigns pi_ij at that boundary, so when sum(m) == n the
 * hit ratios come from the gamma-only product form (saturated_phit below), and
 * sum(m) > n is refused: every list is full in such a model, which admits no
 * placement (retrieval_nc returns 0).
 * Cost is O(2^n n^2 h r prod_j (1+m_j)) time and memory, so it is a small-case
 * oracle: use retrieval_fpi beyond that.
 *
 * ARITHMETIC: additions, multiplications and divisions of the inputs only, so
 * a finite field computation, exact in the exact instantiation. It then agrees
 * with retrieval_metrics as an identity between rationals, which is the
 * strongest available check on either implementation.
 */

#include <cstddef>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace retrieval {

/** Mirrors the [pmiss, phit, pdh] return list of the MATLAB function. */
template <class T>
struct RetrievalMvaResult {
    std::vector<T> pmiss;  ///< (n) miss ratios pi_{i,0}
    Matrix<T> phit;        ///< (h x n) hit ratios pi_{i,j}
    Matrix<T> pdh;         ///< ((r+1) x n) delayed-hit probabilities phi_{s,i}, s = 0..r
};

namespace detail {

/**
 * Memo tables and the recursion itself. Held in an object rather than in
 * statics so the function is reentrant and leaves no state behind.
 */
template <class T>
class RetrievalMvaSolver {
public:
    RetrievalMvaSolver(const std::vector<int>& m, const std::vector<T>& lambda,
                       const Matrix<T>& eta, const Matrix<T>& gamma)
        : m_(m), lambda_(lambda), eta_(eta), gamma_(gamma), n_(lambda.size()), h_(m.size()),
          r_(eta.cols() - 1) {
        radix_.resize(h_);
        ncap_ = 1;
        for (std::size_t j = 0; j < h_; ++j) {
            radix_[j] = static_cast<std::size_t>(m_[j]) + 1;
            ncap_ *= radix_[j];
        }
        nmask_ = static_cast<std::size_t>(1) << n_;
        const std::size_t cells = nmask_ * ncap_;
        done_.assign(cells, false);
        const T zero = num_traits<T>::from_int(0);
        pi0_.assign(cells * n_, zero);
        pihit_.assign(cells * n_, zero);
        pij_.assign(cells * n_ * h_, zero);
        phi_.assign(cells * n_ * (r_ + 1), zero);
    }

    RetrievalMvaResult<T> run() {
        const std::size_t full = nmask_ - 1;
        solve(full, m_);
        const std::size_t ci = capidx(m_);
        RetrievalMvaResult<T> out;
        out.pmiss.assign(n_, num_traits<T>::from_int(0));
        out.phit = Matrix<T>(h_, n_, num_traits<T>::from_int(0));
        out.pdh = Matrix<T>(r_ + 1, n_, num_traits<T>::from_int(0));
        long msum = 0;
        for (int x : m_) msum += x;
        const bool saturated = msum == static_cast<long>(n_);
        for (std::size_t i = 0; i < n_; ++i) {
            out.pmiss[i] = pi0_[(full * ncap_ + ci) * n_ + i];
            if (!saturated)
                for (std::size_t j = 0; j < h_; ++j)
                    out.phit(j, i) = pij_[((full * ncap_ + ci) * n_ + i) * h_ + j];
            for (std::size_t s = 0; s <= r_; ++s)
                out.pdh(s, i) = phi_[((full * ncap_ + ci) * n_ + i) * (r_ + 1) + s];
        }
        if (saturated) out.phit = saturated_phit();
        return out;
    }

private:
    /**
     * Hit ratios pi_{i,j} when the lists hold exactly every item (sum(m) == n).
     * No item is ever outside the cache, so the retrieval system is idle and
     * the state is a placement of the n items with exactly m_j of them in list
     * j. Its stationary law is the product form prod_i gamma(i, j_i), which is
     * what retrieval_nc reduces to at sum(m) == n. With
     * E(S, c) = sum_j c_j gamma(k, j) E(S minus k, c - 1_j) and E(empty) = 1,
     *   pi_{i,j} = m_j gamma(i, j) E(items minus i, m - 1_j) / E(items, m),
     * exactly as retrieval_metrics; sum_j pi_{i,j} = 1 by expanding E(items, m)
     * on item i.
     */
    Matrix<T> saturated_phit() const {
        Matrix<T> phit(h_, n_, num_traits<T>::from_int(0));
        std::vector<std::size_t> all(n_);
        for (std::size_t i = 0; i < n_; ++i) all[i] = i;
        const T E = saturated_const(all, m_);
        for (std::size_t i = 0; i < n_; ++i) {
            std::vector<std::size_t> others;
            for (std::size_t k = 0; k < n_; ++k)
                if (k != i) others.push_back(k);
            for (std::size_t j = 0; j < h_; ++j) {
                if (m_[j] == 0) continue;
                std::vector<int> mp = m_;
                mp[j] -= 1;
                phit(j, i) = num_traits<T>::from_int(static_cast<long>(m_[j])) * gamma_(i, j) *
                             saturated_const(others, mp) / E;
            }
        }
        return phit;
    }

    /** E(items, c) by a recursion over the item prefix, memoized on (k, c). */
    T saturated_const(const std::vector<std::size_t>& items, const std::vector<int>& c) const {
        const std::size_t K = items.size();
        std::vector<T> memo((K + 1) * ncap_, num_traits<T>::from_int(0));
        std::vector<bool> have((K + 1) * ncap_, false);
        return saturated_rec(items, K, c, memo, have);
    }

    T saturated_rec(const std::vector<std::size_t>& items, std::size_t k, const std::vector<int>& cc,
                    std::vector<T>& memo, std::vector<bool>& have) const {
        if (k == 0) return num_traits<T>::from_int(1);
        const std::size_t key = k * ncap_ + capidx(cc);
        if (have[key]) return memo[key];
        const std::size_t it = items[k - 1];
        T acc = num_traits<T>::from_int(0);
        for (std::size_t j = 0; j < h_; ++j) {
            if (cc[j] > 0) {
                std::vector<int> nc = cc;
                nc[j] -= 1;
                acc += num_traits<T>::from_int(static_cast<long>(cc[j])) * gamma_(it, j) *
                       saturated_rec(items, k - 1, nc, memo, have);
            }
        }
        memo[key] = acc;
        have[key] = true;
        return acc;
    }

    std::size_t capidx(const std::vector<int>& c) const {
        std::size_t idx = 0, mul = 1;
        for (std::size_t j = 0; j < h_; ++j) {
            idx += static_cast<std::size_t>(c[j]) * mul;
            mul *= radix_[j];
        }
        return idx;
    }

    T& PI0(std::size_t mask, std::size_t ci, std::size_t i) {
        return pi0_[(mask * ncap_ + ci) * n_ + i];
    }
    T& PIHIT(std::size_t mask, std::size_t ci, std::size_t i) {
        return pihit_[(mask * ncap_ + ci) * n_ + i];
    }
    T& PIJ(std::size_t mask, std::size_t ci, std::size_t i, std::size_t j) {
        return pij_[((mask * ncap_ + ci) * n_ + i) * h_ + j];
    }
    T& PHI(std::size_t mask, std::size_t ci, std::size_t i, std::size_t s) {
        return phi_[((mask * ncap_ + ci) * n_ + i) * (r_ + 1) + s];
    }

    void solve(std::size_t mask, const std::vector<int>& c) {
        const std::size_t ci = capidx(c);
        if (done_[mask * ncap_ + ci]) return;
        if (mask == 0) {
            done_[mask * ncap_ + ci] = true;
            return;
        }
        std::vector<std::size_t> active;
        for (std::size_t i = 0; i < n_; ++i)
            if (mask & (static_cast<std::size_t>(1) << i)) active.push_back(i);

        long csum = 0;
        for (int x : c) csum += x;
        if (csum >= static_cast<long>(active.size())) {
            // The cache holds every active item, so all of them are cached
            // permanently: no miss, no fetch, hit probability one. Only PIHIT
            // and PHI are read here, never PIJ, so the split of that hit across
            // the lists is left to saturated_phit, called by run() at sum(m) == n.
            for (std::size_t i : active) PIHIT(mask, ci, i) = num_traits<T>::from_int(1);
            done_[mask * ncap_ + ci] = true;
            return;
        }

        const T one = num_traits<T>::from_int(1);

        // dependencies at m - 1_j, with and without each active item
        for (std::size_t j = 0; j < h_; ++j) {
            if (c[j] > 0) {
                std::vector<int> cj = c;
                cj[j] -= 1;
                solve(mask, cj);
                for (std::size_t i : active) solve(mask & ~(static_cast<std::size_t>(1) << i), cj);
            }
        }
        for (std::size_t k : active) solve(mask & ~(static_cast<std::size_t>(1) << k), c);

        // theta, xi and pi_ij, all evaluated on the cache recursion m - 1_j
        for (std::size_t j = 0; j < h_; ++j) {
            if (c[j] == 0) continue;
            std::vector<int> cj = c;
            cj[j] -= 1;
            const std::size_t cjx = capidx(cj);
            std::vector<T> theta(n_, num_traits<T>::from_int(0));
            for (std::size_t i : active) {
                const std::size_t maski = mask & ~(static_cast<std::size_t>(1) << i);
                T acc = num_traits<T>::from_int(0);
                for (std::size_t s = 0; s < r_; ++s) {
                    T sphi = num_traits<T>::from_int(0);
                    for (std::size_t k : active)
                        if (k != i) sphi += PHI(maski, cjx, k, s + 1);
                    acc += lambda_[i] * eta_(i, s + 1) * (one + sphi);
                }
                theta[i] = gamma_(i, j) / (one + lambda_[i] * eta_(i, 0) + acc);
            }
            T sden = num_traits<T>::from_int(0);
            for (std::size_t i : active) sden += theta[i] * (one - PIHIT(mask, cjx, i));
            if (sden == num_traits<T>::from_int(0))
                throw NumericError(ErrorKind{"Degenerate"}, "retrieval_mva: degenerate list occupancy (zero denominator)");
            const T xi_j = num_traits<T>::from_int(static_cast<long>(c[j])) / sden;
            for (std::size_t i : active)
                PIJ(mask, ci, i, j) = theta[i] * xi_j * (one - PIHIT(mask, cjx, i));
        }

        for (std::size_t i : active) {
            T ph = num_traits<T>::from_int(0);
            for (std::size_t j = 0; j < h_; ++j) ph += PIJ(mask, ci, i, j);
            PIHIT(mask, ci, i) = ph;
        }

        for (std::size_t i : active) {
            const std::size_t maski = mask & ~(static_cast<std::size_t>(1) << i);
            T acc = num_traits<T>::from_int(0);
            for (std::size_t s = 0; s < r_; ++s) {
                T sphi = num_traits<T>::from_int(0);
                for (std::size_t k : active)
                    if (k != i) sphi += PHI(maski, ci, k, s + 1);
                acc += lambda_[i] * eta_(i, s + 1) * (one + sphi);
            }
            PI0(mask, ci, i) =
                (one - PIHIT(mask, ci, i)) / (one + lambda_[i] * eta_(i, 0) + acc);
        }

        for (std::size_t k : active) {
            const std::size_t maskk = mask & ~(static_cast<std::size_t>(1) << k);
            const T pi0k = PI0(mask, ci, k);
            PHI(mask, ci, k, 0) = lambda_[k] * eta_(k, 0) * pi0k;
            for (std::size_t s = 0; s < r_; ++s) {
                T sphi = num_traits<T>::from_int(0);
                for (std::size_t i : active)
                    if (i != k) sphi += PHI(maskk, ci, i, s + 1);
                PHI(mask, ci, k, s + 1) = lambda_[k] * pi0k * eta_(k, s + 1) * (one + sphi);
            }
        }

        done_[mask * ncap_ + ci] = true;
    }

    const std::vector<int>& m_;
    const std::vector<T>& lambda_;
    const Matrix<T>& eta_;
    const Matrix<T>& gamma_;
    std::size_t n_, h_, r_;
    std::vector<std::size_t> radix_;
    std::size_t ncap_ = 1, nmask_ = 1;
    std::vector<bool> done_;
    std::vector<T> pi0_, pihit_, pij_, phi_;
};

}  // namespace detail

/**
 * @brief Exact MVA-style recursion for delayed-hit (list-based) cache
 *        metrics.
 *
 * @param m      (h) cache list capacities
 * @param lambda (n) per-item arrival rates
 * @param eta    (n x (r+1)) fetching demands, column 0 = IS station, columns 1..r = PS
 * @param gamma  (n x h) access factors
 */
template <class T>
RetrievalMvaResult<T> retrieval_mva(const std::vector<int>& m, const std::vector<T>& lambda,
                                    const Matrix<T>& eta, const Matrix<T>& gamma) {
    const std::size_t n = lambda.size();
    if (eta.rows() != n || gamma.rows() != n)
        throw InputError("retrieval_mva: eta/gamma and lambda disagree on the item count");
    if (gamma.cols() != m.size())
        throw InputError("retrieval_mva: gamma and m disagree on the number of lists");
    if (eta.cols() == 0) throw InputError("retrieval_mva: eta has no columns");
    for (int x : m)
        if (x < 0) throw InputError("retrieval_mva: negative list capacity");
    long msum = 0;
    for (int x : m) msum += x;
    if (msum > static_cast<long>(n))
        throw InputError("retrieval_mva: the lists hold more slots than there are items. Every list is "
                         "full in this model, so it admits no placement (retrieval_nc returns 0).");
    if (n > 8 * sizeof(std::size_t) - 1)
        throw UnsupportedError(ErrorKind{"StateSpace"}, "retrieval_mva: too many items for a bitmask subset enumeration");
    detail::RetrievalMvaSolver<T> solver(m, lambda, eta, gamma);
    return solver.run();
}

}  // namespace retrieval
}  // namespace line

#endif  // LINE_API_RETRIEVAL_RETRIEVAL_MVA_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_CACHE_CACHE_SPM_SIZE_H
#define LINE_API_CACHE_CACHE_SPM_SIZE_H

/**
 * @file
 * @ingroup api_cache
 * Ray (WKB) asymptotic expansion of the cost-capped cache normalizing constant.
 *
 * Templated port of matlab/src/api/cache/cache_spm_size.m, cross-checked
 * against jar/src/main/java/jline/api/cache/Cache_spm_size.java and
 * python/line_solver/api/cache/spm_size.py.
 *
 * Approximates what cache_erec(gamma, m, sigma, k) computes exactly, in the SAME
 * normalization, so the two are interchangeable. This is the item-size extension
 * of retrieval_rayint, which carries the size-free expansion; call that one when
 * there are no storage costs.
 *
 * Writing E = prod_j m_j! * H, the size-free recursion
 *
 *   E(m,n) = E(m,n-1) + sum_j gamma_{n,j} m_j E(m-1_j,n-1),  E(0,0)=1
 *
 * relaxes to H ~ exp(phi/eps) with n = y/eps, m_j = x_j/eps, whose eikonal
 * e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_j} carries the ray constants
 * xi_j = e^{-phi_j}. With per-item storage costs sigma_i and per-list cost caps
 * k_j the recursion gains the cost coordinate,
 *
 *   E(m,k) = E_i(m,k) + sum_j m_j gamma_ij E_i(m-1_j, k-sigma_i 1_j),
 *
 * so the shift 1_j becomes e_j(y) = (1_j, s(y) 1_j) in the enlarged space
 * X = (x,kappa) and the eikonal picks up the size tilt
 *
 *   e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_{x_j} - s(y) phi_{kappa_j}},
 *
 * with the second family of ray constants zeta_j = e^{-phi_{kappa_j}}. The rays
 * integrate to the discrete saddle point of the product generating function
 *
 *   sum_{m,k} H(m,k) prod_j z_j^{m_j} w_j^{k_j}
 *       = prod_i ( 1 + sum_j gamma_ij z_j w_j^{sigma_i} ),
 *
 * namely, with D_i = 1 + sum_j gamma_ij xi_j zeta_j^{sigma_i} and
 * Psi = sum_i log D_i,
 *
 *   m_j = sum_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 *   k_j = sum_i sigma_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 *   log H(m,k) ~ Psi - sum_j m_j log xi_j - sum_j k_j log zeta_j
 *                - (d/2) log(2 pi) - (1/2) log det grad^2 Psi,
 *
 * where d is the number of saddle coordinates and, with
 * pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i and
 * Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il,
 *
 *   grad^2 Psi = sum_i [1; sigma_i] [1; sigma_i]' (x) Q^i .
 *
 * Setting zeta_j = 1 recovers the size-free expansion exactly.
 *
 * CAPS ARE CUMULATIVE. cache_erec sums over the states of cost AT MOST k_j, so
 * this function does the same by default (CacheCostMode::AtMost). The shadow
 * price eta_j = log zeta_j <= 0 obeys complementary slackness: a list whose
 * unconstrained mean cost already meets its cap is SLACK, keeps zeta_j = 1, and
 * drops out of the saddle, which then degenerates continuously to the size-free
 * expansion; a list whose cap BINDS sits at eta_j < 0, and the attainable costs
 * below the cap decay geometrically, contributing the amplitude factor
 * 1/(1-zeta_j^d_j), with d_j the span of the cost lattice described below.
 * CacheCostMode::Exact gives instead the constant resolving the cost exactly at
 * k_j, the raw Laplace formula above with no such factor.
 *
 * THE TRANSITION IS RESOLVED UNIFORMLY. Neither factor holds for a cap within a
 * few standard deviations of the mean cost: 1/(1-zeta_j^d_j) diverges from the
 * binding side and the slack factor 1 misses a probability near 1/2. With the
 * other binding costs held at their caps, the sum over the costs of list j below
 * k_j is a conditional tail probability, and it is evaluated by the saddle-point
 * tail formula (Lugannani-Rice, in Daniels' lattice form and Skovgaard's
 * conditional form)
 *
 *   P_j = Phi(-w) + phi(w) (1/u - 1/w),   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
 *   u = (1 - zeta_j^d_j)/d_j * sqrt(det H1 / det H0),
 *
 * where f1, H1 and eta_j belong to the saddle resolving the cost of list j at k_j
 * and f0, H0 to the one leaving it free. P_j tends to the geometric factor far on
 * the binding side and to 1 far on the slack side. The lists are corrected one at
 * a time, so the correlation between two costs is neglected when two caps sit in
 * their transitions at once.
 *
 * THE COST LIVES ON A LATTICE. The cost of list j is a sum of m_j sizes, so it
 * takes the values lo_j + d_j*Z, with lo_j the cost of its m_j cheapest items and
 * d_j the gcd of the DIFFERENCES between the sizes the list can hold. This is not
 * the gcd of the sizes: {1,3} has gcd 1 and reaches only the costs of the parity
 * of m_j. A cap between two attainable costs is the attainable cost below it, the
 * exact-cost constant is zero off the lattice, and the density of the Laplace
 * formula is multiplied by d_j. A divisor common to all the sizes is divided out
 * first, which is an exact reduction.
 *
 * SIZE DIVERSITY IS REQUIRED. The Hessian integrand
 * [1;sigma_i][1;sigma_i]' (x) Q^i has rank h, not 2h, so grad^2 Psi is
 * nonsingular only if the sizes actually vary. This is not an artefact: a list
 * that can hold a single size has cost sigma*m_j identically and its cap carries
 * no information. Such a list is answered exactly (slack, or zero when the cap
 * cannot be met) and gets no cost coordinate; when that holds for every list the
 * size-free expansion is returned.
 *
 * A CAP AT THE LEAST COST PINS THE LIST. At k_j = lo_j, and in Exact mode also at
 * the greatest cost, the saddle escapes to infinity but the list is fixed by hand:
 * it holds every item cheaper than its m_j-th cheapest size s and fills up from
 * the items of size s alone. The items so fixed leave the problem with their
 * weight (occupancy 1), the list is left with a single size, and the result's
 * zeta is 0 for it. An item that no remaining list can hold drops out too, and
 * the reduced problem has the boundaries of the original one: no state when the
 * lists need more items than are left, and the same refusal as sum(m) = n when
 * they need all of them. A list with exactly as many items within reach as slots
 * holds them all, whatever its cap, and leaves the problem the same way.
 *
 * THE LISTS SHARE THE ITEMS. Caps that each list can meet alone need not be met
 * together. A list confined to one size claims m_j items of it, and the lists
 * whose cost varies draw on what is left: a set S of them needs sum_S m_j items
 * costing at most sum_S k_j, against the cheapest items left (and at least that
 * much against the dearest, when the cost is resolved exactly). The least cost is
 * convex in the number of items, so it is enough to take the lists in order of cap
 * per slot k_j/m_j and test the leading sets. Where a test fails there is no state
 * and the constant is zero. Where one holds with equality some items are held in
 * every state by lists that share them, a full cache within the cache: the saddle
 * is at infinity as at sum(m) = n, and the call is refused the same way. The same
 * test guards the auxiliary saddles of the transition correction. It is exact when
 * every list can hold every item that can be cached; where gamma has other zeros
 * the items within reach of each set are counted, which keeps both verdicts right
 * but can miss a case.
 *
 * OCCUPANCY. The result's pij is the saddle occupancy
 * pi_il = gamma_il xi_l zeta_l^{sigma_i} / D_i and k_mean its per-list cost.
 * These are EXACT-COST quantities: the saddle conditions are sum_i pi_ij = m_j
 * and sum_i sigma_i pi_ij = k_j, so k_mean equals the cap exactly on every
 * binding list. Under cumulative caps the true mean cost is strictly below the
 * cap; use cache_cost and cache_prob_erec for that.
 *
 * ACCURACY. The expansion is O(1/n) at fixed occupancy, uniformly in the cap of
 * any one list: the observed error in log E is around 5e-3 at n = 200, binding,
 * slack or in between, and halves at each doubling of n. Two regions are outside
 * that statement. A cap one or two attainable costs above the least cost leaves
 * few states and an error near 0.1 in log E whatever n is. Two caps in their
 * transitions at once leave a relative error of the order of the correlation
 * between the two costs, a few per cent. The result's zeta and binding report
 * where the saddle sits, and relerr_est is the size-free O(1/n) baseline.
 *
 * ARITHMETIC: the expansion is a Laplace approximation built out of logs, exps
 * and a square root, so it is meaningless at exact arithmetic and is gated on
 * has_transcendental. It is also an APPROXIMATION whatever the arithmetic --
 * widening the type sharpens the saddle solve, never the O(1/n) model error.
 * The uniform transition factor is evaluated in double for the same reason.
 * Use cache_erec when the exact constant is wanted.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace cache {

/** Whether the caps bound the cost from above (matching cache_erec) or resolve it exactly. */
enum class CacheCostMode { AtMost, Exact };

/** Outcome of the expansion. */
template <class T>
struct CacheSpmSizeResult {
    /** Normalizing constant, same normalization as cache_erec (may overflow; use log_e). */
    T e;
    /** Natural logarithm of e, safe for large n. */
    T log_e;
    /** Saddle point xi_j, one entry per list (0 for a list of zero capacity). */
    std::vector<T> xi;
    /** Cost tilt zeta_j on the original size lattice (1 for a slack or absent list, 0 for a pinned one). */
    std::vector<T> zeta;
    /** Whether each list's cost cap binds. */
    std::vector<bool> binding;
    /** Occupancy pi, n x (h+1), column 0 the miss probability. */
    Matrix<T> pij;
    /** Mean storage cost held by each list. */
    std::vector<T> k_mean;
    /** The exponent Psi - m.log xi - k.log zeta. */
    T phi;
    /** log det of the Hessian in (log xi, log zeta), restricted to the free coordinates. */
    T logdet_sigma;
    /** Span of the cost lattice: the gcd of the differences between item sizes (of the sizes, when they are all equal). */
    int span = 1;
    /** "spm-size", "spm", "uniform-size", "lattice" or "boundary". */
    std::string method;
    /** Size-free error baseline 0.14*(1/min_j m_j + 1/(n - sum_j m_j)); see ACCURACY. */
    double relerr_est = 0.0;
    /** Newton iterations used. */
    std::size_t iterations = 0;
};

namespace detail {

/**
 * pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i, D_i = 1 + sum_j (that numerator).
 * `d_out`, when non-null, receives the D_i so the caller need not recompute them.
 */
template <class T>
Matrix<T> spm_size_occupancy(const Matrix<T>& g, const std::vector<T>& sg,
                                const std::vector<T>& th, const std::vector<T>& et,
                                std::vector<T>* d_out = nullptr) {
    using std::exp;
    const std::size_t n = g.rows();
    const std::size_t h = th.size();
    const T one = num_traits<T>::from_int(1);
    Matrix<T> p(n, h, num_traits<T>::from_int(0));
    for (std::size_t a = 0; a < n; ++a) {
        T s = one;
        for (std::size_t b = 0; b < h; ++b) {
            p(a, b) = g(a, b) * exp(th[b] + sg[a] * et[b]);
            s += p(a, b);
        }
        if (d_out != nullptr) (*d_out)[a] = s;
        for (std::size_t b = 0; b < h; ++b) p(a, b) = p(a, b) / s;
    }
    return p;
}

/**
 * grad^2 Psi in (theta, eta), restricted to the free eta coordinates `ix`. Coordinate
 * u < h is theta_u with weight 1; coordinate h+b is eta_{ix[b]} with weight sigma_i.
 * The block is sum_i w_u(i) w_v(i) Q^i_{ju,jv} with Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il.
 */
template <class T>
Matrix<T> spm_size_hessian(const Matrix<T>& p, const std::vector<T>& sg,
                              const std::vector<std::size_t>& ix) {
    const std::size_t n = p.rows();
    const std::size_t h = p.cols();
    const std::size_t nb = ix.size();
    const std::size_t dim = h + nb;
    std::vector<std::size_t> coord(dim);
    for (std::size_t u = 0; u < h; ++u) coord[u] = u;
    for (std::size_t b = 0; b < nb; ++b) coord[h + b] = ix[b];
    Matrix<T> hess(dim, dim, num_traits<T>::from_int(0));
    std::vector<T> w(dim, num_traits<T>::from_int(1));
    const T zero = num_traits<T>::from_int(0);
    for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = 0; b < nb; ++b) w[h + b] = sg[a];
        for (std::size_t u = 0; u < dim; ++u) {
            const std::size_t ju = coord[u];
            for (std::size_t v = 0; v < dim; ++v) {
                const std::size_t jv = coord[v];
                const T q = (ju == jv ? p(a, ju) : zero) - p(a, ju) * p(a, jv);
                hess(u, v) += w[u] * w[v] * q;
            }
        }
    }
    return hess;
}

/** Gaussian elimination with partial pivoting; the order is at most 2h, so tiny. */
template <class T>
std::vector<T> spm_size_solve(const Matrix<T>& a, const std::vector<T>& b) {
    using std::abs;
    const std::size_t dim = b.size();
    Matrix<T> m(dim, dim + 1);
    for (std::size_t i = 0; i < dim; ++i) {
        for (std::size_t j = 0; j < dim; ++j) m(i, j) = a(i, j);
        m(i, dim) = b[i];
    }
    for (std::size_t c = 0; c < dim; ++c) {
        std::size_t piv = c;
        for (std::size_t i = c + 1; i < dim; ++i)
            if (abs(m(i, c)) > abs(m(piv, c))) piv = i;
        if (num_traits<T>::to_double(abs(m(piv, c))) == 0.0)
            throw NumericError(ErrorKind{"Singular"}, "cache_spm_size: the saddle-point Newton step is not finite. With "
                               "item sizes this is the rank-h degeneracy of the size-tilted Hessian: "
                               "the sizes must genuinely vary for the cost coordinate to carry "
                               "information");
        if (piv != c)
            for (std::size_t j = 0; j <= dim; ++j) {
                const T tmp = m(c, j);
                m(c, j) = m(piv, j);
                m(piv, j) = tmp;
            }
        for (std::size_t i = c + 1; i < dim; ++i) {
            const T f = m(i, c) / m(c, c);
            for (std::size_t j = c; j <= dim; ++j) m(i, j) -= f * m(c, j);
        }
    }
    std::vector<T> x(dim);
    for (std::size_t ii = dim; ii-- > 0;) {
        T s = m(ii, dim);
        for (std::size_t j = ii + 1; j < dim; ++j) s -= m(ii, j) * x[j];
        x[ii] = s / m(ii, ii);
    }
    return x;
}

/** log det via Cholesky; the Hessian of a strictly convex objective is positive definite. */
template <class T>
T spm_size_logdet(const Matrix<T>& a) {
    using std::log;
    using std::sqrt;
    const std::size_t dim = a.rows();
    const T half = num_traits<T>::from_rational(1, 2);
    const T two = num_traits<T>::from_int(2);
    Matrix<T> l(dim, dim, num_traits<T>::from_int(0));
    T ld = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < dim; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            T s = half * (a(i, j) + a(j, i));
            for (std::size_t c = 0; c < j; ++c) s -= l(i, c) * l(j, c);
            if (i == j) {
                if (num_traits<T>::to_double(s) <= 0.0)
                    throw NumericError(ErrorKind{"Singular"}, "cache_spm_size: the saddle-point Hessian is not positive "
                                       "definite; the ray map is singular here. With item sizes this "
                                       "happens when the sizes do not vary over the items the cache "
                                       "can hold, in which case the cost cap carries no information");
                l(i, j) = sqrt(s);
                ld += two * log(l(i, j));
            } else {
                l(i, j) = s / l(j, j);
            }
        }
    }
    return ld;
}

/** Keeps the tilts within a factor e^2 per iteration. */
template <class T>
double spm_size_damp(const std::vector<T>& d) {
    double dmax = 0.0;
    for (std::size_t i = 0; i < d.size(); ++i)
        dmax = std::max(dmax, std::abs(num_traits<T>::to_double(d[i])));
    double step = 1.0;
    while (step * dmax > 2.0) step /= 2.0;
    return step;
}

template <class T>
std::vector<T> spm_size_theta0(const Matrix<T>& g, const std::vector<T>& tgt) {
    using std::log;
    const std::size_t n = g.rows();
    const std::size_t h = tgt.size();
    double tsum = 0.0;
    for (std::size_t b = 0; b < h; ++b) tsum += num_traits<T>::to_double(tgt[b]);
    const double slack = std::max(1.0 - tsum / static_cast<double>(n), 1e-9);
    const T slackT = num_traits<T>::from_double(slack);
    const T tiny = num_traits<T>::from_double(1e-12);
    std::vector<T> th(h);
    for (std::size_t b = 0; b < h; ++b) {
        T gb = num_traits<T>::from_int(0);
        for (std::size_t a = 0; a < n; ++a) gb += g(a, b);
        T den = gb * slackT;
        if (num_traits<T>::to_double(den) < 1e-12) den = tiny;
        T num = tgt[b];
        if (num_traits<T>::to_double(num) < 1e-12) num = tiny;
        th[b] = log(num / den);
    }
    return th;
}

/** The convex dual f = sum_i log D_i - m.theta - k.eta, over the binding eta only. */
template <class T>
T spm_size_obj(const Matrix<T>& g, const std::vector<T>& sg, const std::vector<T>& th,
                  const std::vector<T>& et, const std::vector<T>& tgtm, const std::vector<T>& tgtk,
                  const std::vector<bool>& bind) {
    using std::log;
    std::vector<T> d(g.rows());
    spm_size_occupancy(g, sg, th, et, &d);
    T f = num_traits<T>::from_int(0);
    for (std::size_t a = 0; a < g.rows(); ++a) f += log(d[a]);
    for (std::size_t b = 0; b < th.size(); ++b) {
        f -= tgtm[b] * th[b];
        if (bind[b]) f -= tgtk[b] * et[b];
    }
    return f;
}

/** Size-free saddle: Newton on theta = log xi for sum_i gamma_ij xi_j / D_i = m_j. */
template <class T>
std::vector<T> spm_size_saddle_free(const Matrix<T>& g, const std::vector<T>& tgt,
                                       std::size_t& iterations) {
    const std::size_t n = g.rows();
    const std::size_t h = tgt.size();
    const std::vector<T> zeros_n(n, num_traits<T>::from_int(0));
    const std::vector<T> zeros_h(h, num_traits<T>::from_int(0));
    const std::vector<std::size_t> noix;
    std::vector<T> th = spm_size_theta0(g, tgt);
    double tmax = 1.0;
    for (std::size_t b = 0; b < h; ++b)
        tmax = std::max(tmax, std::abs(num_traits<T>::to_double(tgt[b])));
    std::size_t it = 0;
    for (it = 1; it <= 200; ++it) {
        const Matrix<T> p = spm_size_occupancy(g, zeros_n, th, zeros_h);
        std::vector<T> grad(h);
        double gmax = 0.0;
        for (std::size_t b = 0; b < h; ++b) {
            T s = num_traits<T>::from_int(0);
            for (std::size_t a = 0; a < n; ++a) s += p(a, b);
            grad[b] = s - tgt[b];
            gmax = std::max(gmax, std::abs(num_traits<T>::to_double(grad[b])));
        }
        if (gmax <= 1e-12 * tmax) break;
        std::vector<T> d = spm_size_solve(spm_size_hessian(p, zeros_n, noix), grad);
        for (std::size_t b = 0; b < h; ++b) d[b] = -d[b];
        const T step = num_traits<T>::from_double(spm_size_damp(d));
        for (std::size_t b = 0; b < h; ++b) th[b] += step * d[b];
    }
    iterations = it;
    return th;
}

/**
 * Cost-constrained saddle. Minimises the convex dual
 * f(theta,eta) = sum_i log D_i - m.theta - k.eta over eta <= 0 when the caps are
 * cumulative, so that complementary slackness selects the binding lists; over all
 * of R^{2h} when the cost is resolved exactly. Only the lists in `varies` carry a
 * cost coordinate: eta_j stays 0 on the others.
 */
template <class T>
void spm_size_saddle(const Matrix<T>& g, const std::vector<T>& tgtm, const std::vector<T>& sg,
                        const std::vector<T>& tgtk, bool cumulative, const std::vector<bool>& varies,
                        std::vector<T>& th, std::vector<T>& et, std::vector<bool>& bind,
                        std::size_t& iterations) {
    const std::size_t n = g.rows();
    const std::size_t h = tgtm.size();
    const T zero = num_traits<T>::from_int(0);
    th = spm_size_theta0(g, tgtm);
    et.assign(h, zero);
    bind = varies;
    double tol = 1.0;
    for (std::size_t b = 0; b < h; ++b) {
        tol = std::max(tol, std::abs(num_traits<T>::to_double(tgtm[b])));
        tol = std::max(tol, std::abs(num_traits<T>::to_double(tgtk[b])));
    }
    tol *= 1e-12;
    std::vector<T> thn(h), etn(h);
    std::size_t it = 0;
    for (it = 1; it <= 200; ++it) {
        const Matrix<T> p = spm_size_occupancy(g, sg, th, et);
        std::vector<T> gth(h), get(h);
        for (std::size_t b = 0; b < h; ++b) {
            T s1 = zero;
            T s2 = zero;
            for (std::size_t a = 0; a < n; ++a) {
                s1 += p(a, b);
                s2 += sg[a] * p(a, b);
            }
            gth[b] = s1 - tgtm[b];
            get[b] = s2 - tgtk[b];
        }
        if (cumulative)
            for (std::size_t b = 0; b < h; ++b)   // at eta_j = 0 the cap binds when the cost exceeds it
                bind[b] = varies[b] && (num_traits<T>::to_double(et[b]) < 0.0 ||
                                      num_traits<T>::to_double(get[b]) > 0.0);
        std::vector<std::size_t> ix;
        for (std::size_t b = 0; b < h; ++b)
            if (bind[b]) ix.push_back(b);
        const std::size_t nb = ix.size();
        std::vector<T> grad(h + nb);
        double gmax = 0.0;
        for (std::size_t b = 0; b < h; ++b) {
            grad[b] = gth[b];
            gmax = std::max(gmax, std::abs(num_traits<T>::to_double(grad[b])));
        }
        for (std::size_t b = 0; b < nb; ++b) {
            grad[h + b] = get[ix[b]];
            gmax = std::max(gmax, std::abs(num_traits<T>::to_double(grad[h + b])));
        }
        if (gmax <= tol) break;
        std::vector<T> d = spm_size_solve(spm_size_hessian(p, sg, ix), grad);
        for (std::size_t b = 0; b < d.size(); ++b) d[b] = -d[b];
        double step = spm_size_damp(d);
        const T fcur = spm_size_obj(g, sg, th, et, tgtm, tgtk, bind);
        // Backtrack until the dual decreases. The slack is essential, not cosmetic:
        // Newton reaches the floating-point floor of f in a handful of steps, and a
        // strict test then rejects every step and halves to zero without converging.
        const double ftol = 1e-12 * (1.0 + std::abs(num_traits<T>::to_double(fcur)));
        for (int ls = 0; ls < 40; ++ls) {
            const T stepT = num_traits<T>::from_double(step);
            for (std::size_t b = 0; b < h; ++b) {
                thn[b] = th[b] + stepT * d[b];
                etn[b] = et[b];
            }
            for (std::size_t b = 0; b < nb; ++b) etn[ix[b]] = et[ix[b]] + stepT * d[h + b];
            if (cumulative)
                for (std::size_t b = 0; b < h; ++b)
                    if (num_traits<T>::to_double(etn[b]) > 0.0) etn[b] = zero;
            const T fn = spm_size_obj(g, sg, thn, etn, tgtm, tgtk, bind);
            if (num_traits<T>::to_double(fn) <= num_traits<T>::to_double(fcur) + ftol) break;
            step /= 2.0;
        }
        double moved = 0.0;
        for (std::size_t b = 0; b < h; ++b) {
            moved = std::max(moved, std::abs(num_traits<T>::to_double(thn[b] - th[b])));
            moved = std::max(moved, std::abs(num_traits<T>::to_double(etn[b] - et[b])));
        }
        th = thn;
        et = etn;
        if (moved <= 1e-13) break;   // the iterate can no longer move: at the floor
    }
    iterations = it;
    if (cumulative)
        for (std::size_t b = 0; b < h; ++b) bind[b] = num_traits<T>::to_double(et[b]) < 0.0;
}

/** log(x!) for a non-negative integer x, by summing logs; the counts here are small. */
template <class T>
T spm_size_logfact(int x) {
    using std::log;
    T s = num_traits<T>::from_int(0);
    for (int i = 2; i <= x; ++i) s += log(num_traits<T>::from_int(i));
    return s;
}

inline long spm_size_gcd(long a, long b) {
    long x = a < 0 ? -a : a;
    long y = b < 0 ? -b : b;
    while (y != 0) {
        const long r = x % y;
        x = y;
        y = r;
    }
    return x;
}

/**
 * Below this |w| the two saddles of the uniform correction nearly coincide and
 * 1/u - 1/w is a difference of two large numbers; it is then taken from the same
 * formula at the cap moved two such widths either way, where it is smooth.
 */
constexpr double spm_size_wtie = 0.02;
/**
 * A slack cap further than this many standard deviations above the mean cost
 * leaves a tail below 1e-15, so the list contributes a factor 1.
 */
constexpr double spm_size_zfar = 8.0;

inline double spm_size_npdf(double a) {
    return std::exp(-0.5 * a * a) / std::sqrt(2.0 * M_PI);
}

inline double spm_size_mills_excess(double a);

/** Mills ratio Phi(-a)/phi(a) for a >= 0. */
inline double spm_size_mills(double a) {
    if (a > 25.0) return spm_size_mills_excess(a) + 1.0 / a;
    return 0.5 * std::erfc(a / std::sqrt(2.0)) / spm_size_npdf(a);
}

/** Phi(-a)/phi(a) - 1/a for a > 0, by its asymptotic series once a is large. */
inline double spm_size_mills_excess(double a) {
    if (a > 25.0) {
        const double a2 = a * a;
        return (-1.0 + (3.0 - 15.0 / a2) / a2) / (a2 * a);
    }
    return spm_size_mills(a) - 1.0 / a;
}

/** A saddle resolving the cost exactly on a set of lists. */
template <class T>
struct SpmSizeSaddle {
    T f;                  ///< dual value
    T ld;                 ///< log-determinant of its Hessian
    std::vector<T> et;    ///< eta
    bool ok = false;      ///< whether the Newton iteration met the saddle conditions
};

/** Saddle resolving the cost exactly on the lists `coords`, free elsewhere. */
template <class T>
SpmSizeSaddle<T> spm_size_saddle_exact(const Matrix<T>& g, const std::vector<T>& tgtm,
                                       const std::vector<T>& sg, const std::vector<T>& tgtk,
                                       const std::vector<bool>& coords) {
    using std::log;
    const std::size_t n = g.rows();
    const std::size_t h = tgtm.size();
    const T zero = num_traits<T>::from_int(0);
    std::vector<T> th;
    std::vector<bool> bind;
    std::size_t iters = 0;
    SpmSizeSaddle<T> out;
    spm_size_saddle(g, tgtm, sg, tgtk, false, coords, th, out.et, bind, iters);
    std::vector<T> dvec(n);
    const Matrix<T> p = spm_size_occupancy(g, sg, th, out.et, &dvec);
    std::vector<std::size_t> ix;
    for (std::size_t b = 0; b < h; ++b)
        if (coords[b]) ix.push_back(b);
    T f = zero;
    for (std::size_t a = 0; a < n; ++a) f += log(dvec[a]);
    double res = 0.0;
    double scale = 1.0;
    for (std::size_t b = 0; b < h; ++b) {
        T s1 = zero;
        T s2 = zero;
        for (std::size_t a = 0; a < n; ++a) {
            s1 += p(a, b);
            s2 += sg[a] * p(a, b);
        }
        f -= tgtm[b] * th[b];
        res = std::max(res, std::abs(num_traits<T>::to_double(s1 - tgtm[b])));
        if (coords[b]) {
            f -= tgtk[b] * out.et[b];
            res = std::max(res, std::abs(num_traits<T>::to_double(s2 - tgtk[b])));
        }
        scale = std::max(scale, std::abs(num_traits<T>::to_double(tgtm[b])));
        scale = std::max(scale, std::abs(num_traits<T>::to_double(tgtk[b])));
    }
    out.f = f;
    out.ld = spm_size_logdet(spm_size_hessian(p, sg, ix));
    out.ok = res <= 1e-8 * scale;
    return out;
}

/**
 * Whether the costs can be met TOGETHER by lists that share the items.
 *
 * List j is to hold mk[j] items at a cost between kmin[j] and kmax[j] (equal when
 * the cost is resolved exactly, infinite where there is no bound). Each list
 * passes its own test on entry, against the items within its reach. That is not
 * enough once two lists draw on the same items. A list confined to one size
 * (dl == 0: pinned by its cap, or holding a single size from the start) claims mk
 * items of that size; the claims on a size cannot exceed its items, and exhaust
 * them only if those lists are a full cache of their own. What the claims leave is
 * shared by the lists whose cost varies, and a set S of those needs sum_S mk items
 * costing at most sum_S kmax. The least such cost is that of the cheapest items
 * left, a convex function of their number, so over all the sets S the slack
 * sum_S kmax minus that cost is least on a set of the form {j: kmax_j/mk_j < s}:
 * the lists are taken in order of cap per slot and only the leading sets are
 * examined. The lower bounds are tested the same way from above, with the dearest
 * items and the lists in decreasing order of kmin_j/mk_j.
 *
 * Returns 0 when the saddle point is finite, 1 when no state is admissible, and 2
 * when the costs are met only with some items held in every admissible state by
 * lists that share them: a full cache within the cache, whose saddle point is at
 * infinity. The test is exact when every list can hold every item of the sizes it
 * is not excluded from by its cap; where gamma has other zeros the items within
 * reach of the set are counted instead, which keeps both verdicts right but can
 * miss a case. The counts and costs are integers, held exactly in double.
 */
template <class T>
int spm_size_joint(const Matrix<T>& g, const std::vector<double>& sg,
                   const std::vector<double>& mk, const std::vector<double>& kmax,
                   const std::vector<double>& kmin, const std::vector<long>& dl) {
    const std::size_t n = g.rows();
    const std::size_t h = mk.size();
    std::vector<double> sizes(sg);   // the distinct sizes, in increasing order
    std::sort(sizes.begin(), sizes.end());
    sizes.erase(std::unique(sizes.begin(), sizes.end()), sizes.end());
    const std::size_t nc = sizes.size();
    std::vector<std::size_t> cls(n);
    for (std::size_t a = 0; a < n; ++a)
        cls[a] = static_cast<std::size_t>(
            std::lower_bound(sizes.begin(), sizes.end(), sg[a]) - sizes.begin());
    bool tight = false;
    // claims of the lists confined to one size
    std::vector<double> claim(nc, 0.0), room(nc, 0.0);
    std::vector<bool> held(n, false);   // items within reach of a confined list
    for (std::size_t b = 0; b < h; ++b) {
        if (dl[b] != 0) continue;
        bool first = true;
        for (std::size_t a = 0; a < n; ++a)
            if (num_traits<T>::to_double(g(a, b)) > 0.0) {
                if (first) {
                    claim[cls[a]] += mk[b];
                    first = false;
                }
                held[a] = true;
            }
    }
    for (std::size_t a = 0; a < n; ++a)
        if (held[a]) room[cls[a]] += 1.0;
    for (std::size_t c = 0; c < nc; ++c) {
        if (claim[c] > room[c]) return 1;
        if (claim[c] == room[c] && claim[c] > 0.0) tight = true;
    }
    // the lists whose cost varies, in order of cap per slot
    std::vector<double> avail(nc), both(nc);
    for (int pass = 0; pass < 2; ++pass) {
        const bool dearest = (pass == 1);
        const std::vector<double>& kk = dearest ? kmin : kmax;
        std::vector<std::size_t> seq;
        for (std::size_t b = 0; b < h; ++b)
            if (dl[b] > 0 && std::isfinite(kk[b])) seq.push_back(b);
        std::stable_sort(seq.begin(), seq.end(), [&](std::size_t x, std::size_t y) {
            const double rx = kk[x] / mk[x];
            const double ry = kk[y] / mk[y];
            return dearest ? rx > ry : rx < ry;
        });
        std::vector<bool> within(n, false);   // items within reach of the leading lists
        double need = 0.0;
        double cap = 0.0;
        for (std::size_t q = 0; q < seq.size(); ++q) {
            const std::size_t b = seq[q];
            need += mk[b];
            cap += kk[b];
            std::fill(avail.begin(), avail.end(), 0.0);
            std::fill(both.begin(), both.end(), 0.0);
            for (std::size_t a = 0; a < n; ++a) {
                if (num_traits<T>::to_double(g(a, b)) > 0.0) within[a] = true;
                if (within[a]) avail[cls[a]] += 1.0;
                if (within[a] || held[a]) both[cls[a]] += 1.0;
            }
            double total = 0.0;
            double cost = 0.0;
            for (std::size_t t = 0; t < nc; ++t) {
                const std::size_t c = dearest ? nc - 1 - t : t;
                const double av = std::min(avail[c], both[c] - claim[c]);
                cost += sizes[c] * std::min(std::max(need - total, 0.0), av);
                total += av;
            }
            if (total < need) return 1;
            if (total == need) tight = true;
            if (dearest ? cost < cap : cost > cap) return 1;
            if (cost == cap) tight = true;
        }
    }
    return tight ? 2 : 0;
}

/** Whether the saddle resolving the cost exactly on the lists coords only is finite. */
template <class T>
bool spm_size_resolvable(const Matrix<T>& g, const std::vector<T>& tgtm, const std::vector<T>& sg,
                         const std::vector<T>& tgtk, const std::vector<bool>& coords,
                         const std::vector<long>& dl) {
    const double inf = std::numeric_limits<double>::infinity();
    const std::size_t h = tgtm.size();
    std::vector<double> sgd(sg.size()), mkd(h), kmax(h, inf), kmin(h, -inf);
    for (std::size_t a = 0; a < sg.size(); ++a) sgd[a] = num_traits<T>::to_double(sg[a]);
    for (std::size_t b = 0; b < h; ++b) {
        mkd[b] = num_traits<T>::to_double(tgtm[b]);
        if (coords[b]) kmax[b] = kmin[b] = num_traits<T>::to_double(tgtk[b]);
    }
    return spm_size_joint(g, sgd, mkd, kmax, kmin, dl) == 0;
}

/**
 * Log of the uniform correction to the cumulative amplitude.
 *
 * The plain expansion treats a list as either binding (the costs below the cap
 * resummed geometrically, a factor 1/(1-zeta_j^{d_j})) or slack (a factor 1).
 * Neither holds when the cap sits within a few standard deviations of the mean
 * cost: the factor blows up from the binding side and misses a probability near
 * 1/2 from the slack side. With every other binding cost held at its cap, the sum
 * over the costs of list j below k_j is a conditional tail probability, and its
 * saddle-point form valid through the transition (Lugannani-Rice in the lattice
 * form of Daniels, conditional form of Skovgaard) is
 *
 *   P_j = Phi(-w) + phi(w) (1/u - 1/w),
 *   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
 *   u = (1 - zeta_j^{d_j}) / d_j * sqrt(det H1 / det H0),
 *
 * where f1, H1, eta_j belong to the saddle resolving the cost of list j at k_j and
 * f0, H0 to the one that leaves it free. Far on the binding side P_j -> phi(w)/u,
 * which is the geometric factor already applied, so the correction there is
 * P_j u / phi(w) = 1 + u (Phi(-w)/phi(w) - 1/w); on the slack side it is P_j
 * itself. The lists are corrected one at a time. The factor is a double whatever
 * T is: it corrects an O(1/n) model, so wider arithmetic would buy nothing.
 */
template <class T>
double spm_size_uniform(const Matrix<T>& g, const std::vector<T>& tgtm, const std::vector<T>& sg,
                        const std::vector<T>& tgtk, const std::vector<long>& dl,
                        const std::vector<long>& hi, const std::vector<bool>& varies,
                        const std::vector<T>& et, const std::vector<bool>& bind,
                        const Matrix<T>& p, const T& phi, const T& logdet) {
    const std::size_t n = g.rows();
    const std::size_t h = tgtm.size();
    double corr = 0.0;
    for (std::size_t j = 0; j < h; ++j) {
        if (!varies[j]) continue;
        std::vector<bool> withj = bind;
        withj[j] = true;
        const double dj = static_cast<double>(dl[j]);
        double f01 = 0.0;    // f0 - f1
        double ld10 = 0.0;   // log det H1 - log det H0
        double ej = 0.0;
        bool ok = true;
        T f0 = phi;
        T ld0 = logdet;
        if (bind[j]) {
            std::vector<bool> without = bind;
            without[j] = false;
            const SpmSizeSaddle<T> s0 = spm_size_saddle_exact(g, tgtm, sg, tgtk, without);
            f0 = s0.f;
            ld0 = s0.ld;
            ok = s0.ok;
            f01 = num_traits<T>::to_double(f0 - phi);
            ld10 = num_traits<T>::to_double(logdet - ld0);
            ej = num_traits<T>::to_double(et[j]);
        } else {
            const double cap = num_traits<T>::to_double(tgtk[j]);
            if (cap >= static_cast<double>(hi[j])) continue;   // every load the list can hold fits
            // Gaussian screen: conditional variance of the cost of list j, as the
            // Schur complement of its coordinate in the Hessian at this saddle
            std::vector<std::size_t> ix;
            for (std::size_t b = 0; b < h; ++b)
                if (withj[b]) ix.push_back(b);
            const double var = std::exp(num_traits<T>::to_double(
                spm_size_logdet(spm_size_hessian(p, sg, ix)) - logdet));
            double mean = 0.0;
            for (std::size_t a = 0; a < n; ++a) mean += num_traits<T>::to_double(sg[a] * p(a, j));
            if (cap - mean > spm_size_zfar * std::sqrt(var)) continue;
            // jointly with the binding lists, likewise
            if (!spm_size_resolvable(g, tgtm, sg, tgtk, withj, dl)) continue;
            const SpmSizeSaddle<T> s1 = spm_size_saddle_exact(g, tgtm, sg, tgtk, withj);
            ok = s1.ok;
            f01 = num_traits<T>::to_double(phi - s1.f);
            ld10 = num_traits<T>::to_double(s1.ld - logdet);
            ej = num_traits<T>::to_double(s1.et[j]);
        }
        if (!ok) continue;
        const double a = std::sqrt(std::max(2.0 * f01, 0.0));
        const double ua = std::abs(std::expm1(dj * ej)) / dj * std::exp(0.5 * ld10);
        double val = 0.0;
        if (a >= spm_size_wtie) {
            if (bind[j])
                val = 1.0 + ua * spm_size_mills_excess(a);
            else
                val = 1.0 - spm_size_npdf(a) * (spm_size_mills_excess(a) + 1.0 / ua);
        } else {
            const double dk = 2.0 * spm_size_wtie * std::exp(0.5 * ld10);
            double lam = 0.0;
            for (int sgn = 1; sgn >= -1; sgn -= 2) {
                std::vector<T> kn = tgtk;
                kn[j] += num_traits<T>::from_double(sgn * dk);
                if (!spm_size_resolvable(g, tgtm, sg, kn, withj, dl)) {
                    ok = false;   // the displaced cost is not attainable
                    break;
                }
                const SpmSizeSaddle<T> sn = spm_size_saddle_exact(g, tgtm, sg, kn, withj);
                const double an =
                    std::sqrt(std::max(2.0 * num_traits<T>::to_double(f0 - sn.f), 0.0));
                const double ejn = num_traits<T>::to_double(sn.et[j]);
                const double uan = std::abs(std::expm1(dj * ejn)) / dj *
                                   std::exp(0.5 * num_traits<T>::to_double(sn.ld - ld0));
                ok = ok && sn.ok && an > 0.0;
                if (ok) lam += (ejn < 0.0 ? 0.5 : -0.5) * (1.0 / uan - 1.0 / an);
            }
            if (!ok) continue;
            if (bind[j])
                val = ua * (spm_size_mills(a) + lam);
            else
                val = 1.0 - spm_size_npdf(a) * (spm_size_mills(a) - lam);
        }
        // the saddle-point tail formula is not confined to (0,1] on very small
        // problems; outside it the uniform term is dropped for this list
        if (std::isfinite(val) && val > 0.0 && (bind[j] || val <= 1.0)) corr += std::log(val);
    }
    return corr;
}

}  // namespace detail

/**
 * @brief Ray (WKB) asymptotic expansion of the cost-capped cache normalizing
 *        constant.
 *
 * @param gamma (n x h) access factors
 * @param m     (h) list capacities, non-negative
 * @param sigma (n) per-item storage costs, positive
 * @param k     (h) per-list storage cost caps
 * @param mode  AtMost (matches cache_erec) or Exact
 */
template <class T>
CacheSpmSizeResult<T> cache_spm_size(const Matrix<T>& gamma, const std::vector<int>& m,
                                           const std::vector<int>& sigma, const std::vector<int>& k,
                                           CacheCostMode mode = CacheCostMode::AtMost) {
    static_assert(num_traits<T>::has_transcendental,
                  "cache_spm_size is a Laplace approximation built out of logs, exps and a "
                  "square root: it is meaningless at exact arithmetic, and widening the type "
                  "sharpens the saddle solve but never the O(1/n) model error. Use cache_erec "
                  "for the exact constant");
    using std::exp;
    using std::expm1;
    using std::log;

    if (gamma.rows() == 0 || gamma.cols() == 0)
        throw InputError("cache_spm_size: gamma must be a non-empty n x h matrix");
    const std::size_t n0 = gamma.rows();
    const std::size_t h0 = gamma.cols();
    if (m.size() != h0)
        throw InputError("cache_spm_size: the capacity vector must have one entry per cache list");
    for (std::size_t j = 0; j < h0; ++j)
        if (m[j] < 0) throw InputError("cache_spm_size: list capacities must be non-negative");
    if (sigma.empty() || k.empty())
        throw InputError("cache_spm_size: the item sizes and the cost caps are both required; use "
                         "retrieval_rayint for the size-free expansion");
    if (sigma.size() != n0)
        throw InputError("cache_spm_size: the item size vector must have one entry per item");
    if (k.size() != h0)
        throw InputError("cache_spm_size: the cost cap vector must have one entry per cache list");
    for (std::size_t i = 0; i < n0; ++i)
        if (sigma[i] <= 0) throw InputError("cache_spm_size: item sizes must be positive integers");
    const bool exact_mode = (mode == CacheCostMode::Exact);
    bool capped = true;   // cleared below when a single item size makes the cap uninformative

    const T zero = num_traits<T>::from_int(0);
    const T one = num_traits<T>::from_int(1);
    CacheSpmSizeResult<T> out;
    out.e = zero;
    out.log_e = num_traits<T>::from_double(-std::numeric_limits<double>::infinity());
    out.xi.assign(h0, zero);
    out.zeta.assign(h0, one);
    out.binding.assign(h0, false);
    out.k_mean.assign(h0, zero);
    out.phi = zero;
    out.logdet_sigma = zero;
    out.pij = Matrix<T>(n0, h0 + 1, zero);
    for (std::size_t i = 0; i < n0; ++i) out.pij(i, 0) = one;

    // --- boundaries, matching cache_erec ---
    long msum = 0;
    for (std::size_t j = 0; j < h0; ++j) msum += m[j];
    bool negcap = false;
    for (std::size_t j = 0; j < h0; ++j)
        if (k[j] < 0) negcap = true;
    if (msum > static_cast<long>(n0) || negcap) {
        out.method = "boundary";
        return out;
    }
    if (msum == 0) {
        bool poscap = false;
        for (std::size_t j = 0; j < h0; ++j)
            if (k[j] > 0) poscap = true;
        out.method = "boundary";
        if (!(exact_mode && poscap)) {
            out.e = one;
            out.log_e = zero;
        }
        return out;
    }

    // --- items that can never be cached and lists of zero capacity drop out ---
    std::vector<std::size_t> alive;
    for (std::size_t i = 0; i < n0; ++i) {
        T s = zero;
        for (std::size_t j = 0; j < h0; ++j) s += gamma(i, j);
        if (num_traits<T>::to_double(s) > 0.0) alive.push_back(i);
    }
    std::vector<std::size_t> keep;
    for (std::size_t j = 0; j < h0; ++j)
        if (m[j] > 0) keep.push_back(j);
    std::size_t n = alive.size();
    std::size_t hk = keep.size();
    long mksum = 0;
    for (std::size_t b = 0; b < hk; ++b) mksum += m[keep[b]];
    if (mksum > static_cast<long>(n)) {
        out.method = "boundary";
        return out;
    }
    if (mksum == static_cast<long>(n))
        throw InputError("cache_spm_size: the expansion requires sum(m) < n; at sum(m) = n the "
                         "saddle point escapes to infinity, use cache_erec for a full cache");

    Matrix<T> g(n, hk);
    std::vector<long> sgi(n);
    for (std::size_t a = 0; a < n; ++a) {
        sgi[a] = sigma[alive[a]];
        for (std::size_t b = 0; b < hk; ++b) g(a, b) = gamma(alive[a], keep[b]);
    }
    std::vector<long> kki(hk);
    std::vector<long> mki(hk);
    for (std::size_t b = 0; b < hk; ++b) {
        mki[b] = m[keep[b]];
        kki[b] = k[keep[b]];
    }

    // --- exact reductions on the cost lattice ---
    long unit = 0;
    for (std::size_t a = 0; a < n; ++a) unit = detail::spm_size_gcd(unit, sgi[a]);
    out.span = static_cast<int>(unit);
    if (exact_mode)
        for (std::size_t b = 0; b < hk; ++b)
            if (kki[b] % unit != 0) {   // unreachable off the sublattice
                out.method = "lattice";
                return out;
            }
    for (std::size_t a = 0; a < n; ++a) sgi[a] /= unit;
    for (std::size_t b = 0; b < hk; ++b) kki[b] = kki[b] / unit;
    // Per list: feasibility (the m_j cheapest and dearest reachable items bound the
    // cost), the lattice its cost lives on, and the caps that pin it. The cost of
    // list j is a sum of m_j sizes, so it lives on lo_j + d_j*Z with d_j the gcd of
    // the DIFFERENCES between the sizes the list can hold: sizes {1,3} have gcd 1
    // and yet reach only the costs of the parity of m_j. A cap between two
    // attainable costs is the same cap as the attainable cost below it. A cap AT
    // the least cost (or, resolved exactly, at the greatest) leaves the saddle at
    // infinity, but fixes the list by hand: it must hold every item cheaper than
    // its m_j-th cheapest size s, and fills up from the items of size s alone. The
    // items so fixed leave the problem with their weight, and the list keeps a
    // single size, hence no cost coordinate. Fixing items changes what the other
    // lists can reach, so the pass repeats until nothing moves.
    std::vector<long> fix(n, -1);        // fix[a] = b: every admissible state holds item a in list b
    std::vector<bool> pin(hk, false);    // lists capped at an extreme of their cost
    T logfix = zero;                     // weight of the items a pinning cap fixes
    std::vector<long> dl(hk, 0);         // span of the cost lattice of list b (0: a single size)
    std::vector<long> hi(hk, 0);         // dearest load list b can hold
    bool changed = true;
    while (changed) {
        changed = false;
        for (std::size_t b = 0; b < hk; ++b) {
            const long mj = mki[b];
            if (mj == 0) continue;
            std::vector<long> srt;
            for (std::size_t a = 0; a < n; ++a)
                if (num_traits<T>::to_double(g(a, b)) > 0.0 && fix[a] < 0) srt.push_back(sgi[a]);
            if (static_cast<long>(srt.size()) < mj) {
                out.method = "boundary";
                return out;
            }
            std::sort(srt.begin(), srt.end());
            const std::size_t cnt = srt.size();
            const std::size_t mju = static_cast<std::size_t>(mj);
            long lo = 0;
            for (std::size_t a = 0; a < mju; ++a) lo += srt[a];
            long top = 0;
            for (std::size_t a = cnt - mju; a < cnt; ++a) top += srt[a];
            if (lo > kki[b]) {
                out.method = "boundary";
                return out;
            }
            if (exact_mode && top < kki[b]) {
                out.method = "boundary";
                return out;
            }
            long dj = 0;
            for (std::size_t a = 1; a < cnt; ++a) dj = detail::spm_size_gcd(dj, srt[a] - srt[0]);
            dl[b] = dj;
            hi[b] = top;
            long spin = 0;
            bool low = true;
            bool at_extreme = false;
            if (dj > 0) {   // a single size leaves no cost to resolve: m_j times it
                const long off = (kki[b] - lo) % dj;
                if (off != 0) {
                    if (exact_mode) {    // unreachable off the sublattice
                        out.span = static_cast<int>(unit * dj);
                        out.method = "lattice";
                        return out;
                    }
                    kki[b] -= off;
                }
                if (kki[b] == lo) {
                    spin = srt[mju - 1];
                    at_extreme = true;
                } else if (exact_mode && kki[b] == top) {
                    spin = srt[cnt - mju];
                    low = false;
                    at_extreme = true;
                }
            }
            if (!at_extreme) {
                if (cnt == mju) {
                    // as many items within reach as slots: the list holds them all,
                    // whatever its cap
                    for (std::size_t a = 0; a < n; ++a)
                        if (num_traits<T>::to_double(g(a, b)) > 0.0 && fix[a] < 0) {
                            logfix += log(g(a, b));
                            fix[a] = static_cast<long>(b);
                        }
                    mki[b] = 0;
                    changed = true;
                }
                continue;
            }
            long nmust = 0;
            long nsame = 0;
            for (std::size_t a = 0; a < n; ++a)
                if (num_traits<T>::to_double(g(a, b)) > 0.0 && fix[a] < 0) {
                    if (low ? sgi[a] < spin : sgi[a] > spin) ++nmust;
                    else if (sgi[a] == spin) ++nsame;
                }
            const bool all = (nsame == mj - nmust);   // the list is fully determined
            long taken = 0;
            long cost = 0;
            for (std::size_t a = 0; a < n; ++a)
                if (num_traits<T>::to_double(g(a, b)) > 0.0 && fix[a] < 0) {
                    const bool must = low ? sgi[a] < spin : sgi[a] > spin;
                    if (must || (all && sgi[a] == spin)) {
                        logfix += log(g(a, b));
                        fix[a] = static_cast<long>(b);
                        ++taken;
                        cost += sgi[a];
                    }
                }
            for (std::size_t a = 0; a < n; ++a)
                if (sgi[a] != spin) g(a, b) = zero;
            mki[b] -= taken;
            kki[b] -= cost;
            pin[b] = true;
            changed = true;
        }
    }
    std::vector<std::size_t> fixitem, fixlist;
    for (std::size_t a = 0; a < n; ++a)
        if (fix[a] >= 0) {
            fixitem.push_back(alive[a]);
            fixlist.push_back(keep[static_cast<std::size_t>(fix[a])]);
        }
    std::vector<bool> pinned(h0, false);
    bool any_pin = false;
    for (std::size_t b = 0; b < hk; ++b)
        if (pin[b]) {
            pinned[keep[b]] = true;
            any_pin = true;
        }
    {
        // a pinning cap confines its list to one size, which can leave an item with no
        // list to go to: such an item drops out like one that could never be cached
        std::vector<std::size_t> row_of, col_of;
        for (std::size_t b = 0; b < hk; ++b)
            if (mki[b] > 0) col_of.push_back(b);
        for (std::size_t a = 0; a < n; ++a) {
            if (fix[a] >= 0) continue;
            bool stays = false;
            for (std::size_t c = 0; c < col_of.size(); ++c)
                if (num_traits<T>::to_double(g(a, col_of[c])) > 0.0) stays = true;
            if (stays) row_of.push_back(a);
        }
        if (row_of.size() < n || col_of.size() < hk) {
            const std::size_t nr = row_of.size();
            const std::size_t hr = col_of.size();
            Matrix<T> gr(nr, hr);
            std::vector<long> sgr(nr), mkr(hr), kkr(hr), dlr(hr), hir(hr);
            std::vector<std::size_t> aliver(nr), keepr(hr);
            for (std::size_t a = 0; a < nr; ++a) {
                sgr[a] = sgi[row_of[a]];
                aliver[a] = alive[row_of[a]];
                for (std::size_t b = 0; b < hr; ++b) gr(a, b) = g(row_of[a], col_of[b]);
            }
            for (std::size_t b = 0; b < hr; ++b) {
                keepr[b] = keep[col_of[b]];
                mkr[b] = mki[col_of[b]];
                kkr[b] = kki[col_of[b]];
                dlr[b] = dl[col_of[b]];
                hir[b] = hi[col_of[b]];
            }
            g = gr;
            sgi = sgr;
            alive = aliver;
            keep = keepr;
            mki = mkr;
            kki = kkr;
            dl = dlr;
            hi = hir;
            n = nr;
            hk = hr;
            mksum = 0;
            for (std::size_t b = 0; b < hk; ++b) mksum += mki[b];
        }
    }
    std::vector<bool> varies(hk, false);   // lists whose cost is not fixed by their occupancy
    long lat = 0;
    for (std::size_t b = 0; b < hk; ++b) {
        varies[b] = dl[b] > 0;
        lat = detail::spm_size_gcd(lat, dl[b]);
    }
    out.span = static_cast<int>(unit * std::max(lat, 1L));
    T logfact = zero;
    for (std::size_t j = 0; j < h0; ++j) logfact += detail::spm_size_logfact<T>(m[j]);
    for (std::size_t c = 0; c < fixitem.size(); ++c) {
        out.pij(fixitem[c], 0) = zero;
        out.pij(fixitem[c], 1 + fixlist[c]) = one;
    }
    if (hk == 0) {
        // every list is fully determined: the constant is the weight of that one state
        out.log_e = logfix + logfact;
        out.e = exp(out.log_e);
        for (std::size_t j = 0; j < h0; ++j) {
            if (pinned[j]) {
                out.zeta[j] = zero;
                out.binding[j] = true;
            }
            T cs = zero;
            for (std::size_t i = 0; i < n0; ++i)
                cs += num_traits<T>::from_int(sigma[i]) * out.pij(i, 1 + j);
            out.k_mean[j] = cs;
        }
        out.phi = logfix;
        out.relerr_est = 0.0;
        out.method = "boundary";
        return out;
    }
    // the boundaries of the reduced problem are those of the original one
    if (mksum > static_cast<long>(n)) {
        out.method = "boundary";
        return out;
    }
    if (mksum == static_cast<long>(n))
        throw InputError("cache_spm_size: the expansion requires sum(m) < n; at sum(m) = n the "
                         "saddle point escapes to infinity. Here the cost caps leave the lists "
                         "exactly as many items as they hold, use cache_erec for a full cache");
    {
        // the lists share the items, so the caps can be met one by one and not together
        const double inf = std::numeric_limits<double>::infinity();
        std::vector<double> sgd(n), mkd(hk), kmax(hk), kmin(hk);
        for (std::size_t a = 0; a < n; ++a) sgd[a] = static_cast<double>(sgi[a]);
        for (std::size_t b = 0; b < hk; ++b) {
            mkd[b] = static_cast<double>(mki[b]);
            kmax[b] = static_cast<double>(kki[b]);
            kmin[b] = exact_mode ? kmax[b] : -inf;
        }
        const int joint = detail::spm_size_joint(g, sgd, mkd, kmax, kmin, dl);
        if (joint == 1) {
            out.method = "boundary";
            return out;
        }
        if (joint == 2)
            throw InputError("cache_spm_size: the cost caps are tight jointly across the lists; "
                             "some lists can only be filled by holding between them every item "
                             "of the sizes they share, so that part of the cache is full and the "
                             "saddle point escapes to infinity, use cache_erec, which is exact");
    }
    // a single item size makes the cost of list j equal to sigma*m_j identically,
    // so the cap carries no information and the 2h saddle is singular (rank h)
    bool uniform = true;
    for (std::size_t a = 1; a < n; ++a)
        if (sgi[a] != sgi[0]) uniform = false;
    if (uniform) {
        bool feasible = true;
        for (std::size_t b = 0; b < hk; ++b) {
            const long cost = sgi[0] * mki[b];
            if (exact_mode ? (cost != kki[b]) : (cost > kki[b])) feasible = false;
        }
        if (!feasible) {
            out.method = "uniform-size";
            return out;
        }
        capped = false;                 // fall through to the size-free expansion
        // "uniform-size" says that the items GIVEN share one size; a pinning cap that
        // leaves a single size is still the size-tilted problem
        out.method = any_pin ? "spm-size" : "uniform-size";
    }

    std::vector<T> sg(n);
    std::vector<T> mk(hk), kk(hk);
    for (std::size_t a = 0; a < n; ++a) sg[a] = num_traits<T>::from_int(sgi[a]);
    for (std::size_t b = 0; b < hk; ++b) {
        mk[b] = num_traits<T>::from_int(mki[b]);
        kk[b] = num_traits<T>::from_int(kki[b]);
    }

    // --- saddle point ---
    std::vector<T> th, et;
    std::vector<bool> bind;
    std::size_t iters = 0;
    std::vector<T> dvec(n);
    Matrix<T> p;
    T phi = zero;
    T logdet = zero;
    T log_h = zero;
    const T half = num_traits<T>::from_rational(1, 2);
    const T log2pi = num_traits<T>::from_double(std::log(2.0 * M_PI));
    if (capped) {
        detail::spm_size_saddle(g, mk, sg, kk, !exact_mode, varies, th, et, bind, iters);
        p = detail::spm_size_occupancy(g, sg, th, et, &dvec);
        std::vector<std::size_t> ix;
        for (std::size_t b = 0; b < hk; ++b)
            if (bind[b]) ix.push_back(b);
        for (std::size_t a = 0; a < n; ++a) phi += log(dvec[a]);
        for (std::size_t b = 0; b < hk; ++b) phi -= mk[b] * th[b];
        for (std::size_t b = 0; b < ix.size(); ++b) phi -= kk[ix[b]] * et[ix[b]];
        logdet = detail::spm_size_logdet(detail::spm_size_hessian(p, sg, ix));
        const T dof = num_traits<T>::from_int(static_cast<long>(hk + ix.size()));
        log_h = phi - half * dof * log2pi - half * logdet;
        for (std::size_t b = 0; b < ix.size(); ++b)       // one attainable cost every d_j units
            log_h += log(num_traits<T>::from_int(dl[ix[b]]));
        if (!exact_mode) {
            for (std::size_t b = 0; b < ix.size(); ++b)   // the attainable costs below the cap
                // -expm1, not 1 - exp: at a tie eta_j is at rounding level, and the
                // tail factor of spm_size_uniform divides by this same quantity
                log_h -= log(T(-expm1(T(num_traits<T>::from_int(dl[ix[b]]) * et[ix[b]]))));
            log_h += num_traits<T>::from_double(
                detail::spm_size_uniform(g, mk, sg, kk, dl, hi, varies, et, bind, p, phi, logdet));
        }
        if (out.method.empty()) out.method = "spm-size";
    } else {
        const std::vector<T> zeros_n(n, zero);
        th = detail::spm_size_saddle_free(g, mk, iters);
        et.assign(hk, zero);
        bind.assign(hk, false);
        p = detail::spm_size_occupancy(g, zeros_n, th, et, &dvec);
        for (std::size_t a = 0; a < n; ++a) phi += log(dvec[a]);
        for (std::size_t b = 0; b < hk; ++b) phi -= mk[b] * th[b];
        const std::vector<std::size_t> noix;
        logdet = detail::spm_size_logdet(detail::spm_size_hessian(p, zeros_n, noix));
        const T dof = num_traits<T>::from_int(static_cast<long>(hk));
        log_h = phi - half * dof * log2pi - half * logdet;
        if (out.method.empty()) out.method = "spm";
    }

    log_h += logfix;                     // weight of the items fixed by a pinning cap
    out.log_e = log_h + logfact;         // back to the cache_erec normalization
    out.e = exp(out.log_e);

    // --- ray quantities, reported on the original item and list indexing ---
    const T unitT = num_traits<T>::from_int(unit);
    for (std::size_t b = 0; b < hk; ++b) {
        out.xi[keep[b]] = exp(th[b]);
        out.zeta[keep[b]] = exp(et[b] / unitT);
        out.binding[keep[b]] = bind[b];
    }
    for (std::size_t j = 0; j < h0; ++j)   // a pinning cap is the limit zeta_j -> 0
        if (pinned[j]) {
            out.zeta[j] = zero;
            out.binding[j] = true;
        }
    for (std::size_t a = 0; a < n; ++a) {
        T hit = zero;
        for (std::size_t b = 0; b < hk; ++b) {
            out.pij(alive[a], 1 + keep[b]) = p(a, b);
            hit += p(a, b);
        }
        out.pij(alive[a], 0) = one - hit;
    }
    for (std::size_t j = 0; j < h0; ++j) {
        T s = zero;
        for (std::size_t i = 0; i < n0; ++i) s += num_traits<T>::from_int(sigma[i]) * out.pij(i, 1 + j);
        out.k_mean[j] = s;
    }
    out.phi = phi + logfix;
    out.logdet_sigma = logdet;
    out.iterations = iters;
    long mmin = mki[0];
    for (std::size_t b = 1; b < hk; ++b) mmin = std::min(mmin, mki[b]);
    out.relerr_est = 0.14 * (1.0 / static_cast<double>(mmin) +
                             1.0 / static_cast<double>(n - static_cast<std::size_t>(mksum)));
    return out;
}

}  // namespace cache
}  // namespace line

#endif  // LINE_API_CACHE_CACHE_SPM_SIZE_H

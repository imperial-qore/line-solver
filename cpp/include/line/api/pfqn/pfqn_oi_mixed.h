/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_PFQN_PFQN_OI_MIXED_H
#define LINE_API_PFQN_PFQN_OI_MIXED_H

/**
 * @file
 * @ingroup api_pfqn
 * Closed-lattice station tables of an order-independent (OI) station visited by
 * CLOSED and OPEN classes, with the open classes summed out exactly.
 *
 * Templated port of matlab/src/api/pfqn/pfqn_oi_mixed.m. Class r is closed when
 * N(r) is finite and open when N(r) = Inf. For each closed count vector c
 * (0 <= c <= N on the closed classes) the routine returns
 *
 *   W(c)   = sum_o Phi(c, o) * prod_r lambda_r^{n_r},
 *   H_r(c) = sum_o n_r Phi(c, o) * prod_r lambda_r^{n_r},
 *   S_r(c) = sum_o Xi_r(c, o) * prod_r lambda_r^{n_r},
 *
 * where o runs over ALL open count vectors, n = (c, o), Phi is the OI balance
 * function (pfqn_ncoi) and Xi_r its in-service weight (pfqn_oi_insvc). LAMBDA is
 * the visit ratio of a closed class and the offered traffic lambda_r * V_ir of
 * an open class. W is the station's factor in the closed-chain convolution of a
 * MIXED product-form network (OI queues are quasi-reversible, Berezner, Kriel,
 * Krzesinski 1995); H and S give the per-class mean and in-service weights. With
 * no closed class the lattice is the single point c = 0 and E[n_r] = H_r/W,
 * E[sir_r] = S_r/W are the open station's means (pfqn_oi_open).
 *
 * SATURATION RECURSION. With tau_r the per-class cutoffs of the OPEN classes,
 * mu(c, o) = mu(c, min(o, tau)) for every closed c <= N, the open coordinates
 * collapse into macrostates (m_r = tau_r stands for every o_r >= tau_r) while
 * the closed coordinates stay exact. With den(m) = mu(m) - sum_{r open, m_r =
 * tau_r} lambda_r,
 *
 *   G(m)   den(m) = sum_{r: m_r>0} lambda_r G(m - e_r)
 *   H_j(m) den(m) = sum_{r: m_r>0} lambda_r H_j(m - e_r)
 *                   + lambda_j 1{m_j>0} (1{j open, m_j = tau_j} G(m) + G(m - e_j))
 *   S_j(m) den(m) = sum_{r: m_r>0} lambda_r S_j(m - e_r)
 *                   + lambda_j 1{m_j>0} 1{mu(m) > mu(m - e_j)} G(m - e_j)
 *
 * and W, H, S are the sums of G, H, S over the open macrostates at each c. A
 * reachable macrostate with den(m) <= 0 makes its open series diverge: the
 * station is unstable (stable = false). With every cutoff 1 and no closed class
 * this is the Bonald-Comte-Mathieu (2017) class-subset recursion.
 *
 * NON-SATURATING RATES. When the open coordinates do not saturate within
 * `taumax`, the rate is frozen at a uniform open cutoff T and T is doubled until
 * the tables move by less than `tol` (relative); `method` is then "oi.trunc",
 * and the run fails by name past `maxstates` macrostates.
 *
 * ADMISSIBLE SET. With an `admissible` predicate the station holds only the
 * count vectors n with admissible(n) true, and an arrival that would leave the
 * set is lost. The law is the unrestricted OI law renormalized over the set
 * (Berezner, Krzesinski 1996), valid when the set contains 0 and is closed
 * under removing a job; a mask that is not is refused by name. The cutoff
 * search treats the mask as part of the rate, then probes it `taumax` beyond
 * each saturated coordinate and grows the cutoffs until it is constant on each
 * macrostate; a mask that does not saturate is frozen with the rate in
 * 'oi.trunc'. A loss station is not quasi-reversible, so these tables describe
 * the station in isolation only.
 *
 * UNSTABLE STATION. The reference fills W, H and S with Inf; this port leaves
 * them at zero and reports stable = false, because infinity has no
 * representation under exact arithmetic. Every caller tests `stable` first.
 *
 * ARITHMETIC. The recursion is additions, multiplications and divisions, so it
 * runs in any field; the saturation and convergence tests are tolerance tests
 * and are taken in double, as the reference takes them.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace pfqn {

/** The tuning fields of pfqn_oi_mixed / pfqn_oi_open (OPTIONS in the reference). */
struct OiMixedOptions {
    double tol = 1e-8;        ///< relative tolerance of the 'oi.trunc' branch
    int taumax = 64;          ///< per-class cutoff search limit
    double maxstates = 2e6;   ///< macrostate budget of the cutoff search and 'oi.trunc'
};

/** Return value of pfqn_oi_mixed, mirroring [W, H, S, stable, tau, method]. */
template <class T>
struct OiMixedResult {
    std::vector<T> W;        ///< (prod(Nc+1)) column-major table over the closed lattice
    Matrix<T> H;             ///< (prod(Nc+1) x R) per-class mean weights
    Matrix<T> S;             ///< (prod(Nc+1) x R) per-class in-service weights
    bool stable = true;      ///< false when some reachable macrostate has den(m) <= 0
    std::vector<int> tau;    ///< (R) open cutoffs used (0 for closed and idle classes)
    std::string method = "oi";  ///< "oi" (exact) or "oi.trunc"
};

namespace detail {

/** The per-class count vector of a 0-based linear index over `dims` (column-major). */
inline std::vector<int> oi_mixed_sub(std::size_t li, const std::vector<std::size_t>& dims) {
    std::vector<int> m(dims.size(), 0);
    for (std::size_t j = 0; j < dims.size(); ++j) {
        m[j] = static_cast<int>(li % dims[j]);
        li /= dims[j];
    }
    return m;
}

/** prod(dims) in double, so an oversize box is detected before it overflows. */
inline double oi_mixed_box(const std::vector<std::size_t>& dims) {
    double p = 1.0;
    for (std::size_t d : dims) p *= static_cast<double>(d);
    return p;
}

/**
 * The cutoff search, as `oi_cutoffs`: smallest open cutoffs tau (>= *tau0 when given) with
 * f(m + e_r) == f(m) whenever m_r = tau_r, over the box (open 0..tau, closed
 * 0..cap). Closed classes are never searched. `bounded` is false when a cutoff
 * would exceed `taumax` or the box `maxstates`; tau is then the last admissible
 * value.
 */
template <class T>
std::vector<int> oi_mixed_cutoffs(const std::function<T(const std::vector<int>&)>& fAt,
                                  const std::vector<bool>& openA, const std::vector<int>& capA,
                                  int taumax, double maxstates, bool& bounded,
                                  const std::vector<int>* tau0 = nullptr) {
    const std::size_t K = openA.size();
    const double tolr = 1e-9;
    std::vector<int> tau(K, 0);
    bool any_open = false;
    for (std::size_t j = 0; j < K; ++j)
        if (openA[j]) {
            tau[j] = tau0 ? std::max(1, (*tau0)[j]) : 1;
            any_open = true;
        }
    bounded = true;
    const auto box_of = [&](const std::vector<int>& t) {
        double p = 1.0;
        for (std::size_t j = 0; j < K; ++j)
            p *= openA[j] ? static_cast<double>(t[j] + 1) : static_cast<double>(capA[j] + 1);
        return p;
    };
    bool changed = any_open;
    while (changed) {
        changed = false;
        for (std::size_t r = 0; r < K; ++r) {
            if (!openA[r]) continue;
            std::vector<std::size_t> lim(K, 1);
            for (std::size_t j = 0; j < K; ++j)
                lim[j] = openA[j] ? static_cast<std::size_t>(tau[j] + 1)
                                  : static_cast<std::size_t>(capA[j] + 1);
            lim[r] = 1;
            std::size_t total = 1;
            for (std::size_t j = 0; j < K; ++j) total *= lim[j];
            bool sat = true;
            for (std::size_t li = 0; li < total && sat; ++li) {
                std::vector<int> m(K, 0);
                std::size_t rem = li;
                for (std::size_t j = 0; j < K; ++j) {
                    if (j == r) {
                        m[j] = tau[r];
                    } else {
                        m[j] = static_cast<int>(rem % lim[j]);
                        rem /= lim[j];
                    }
                }
                std::vector<int> mp = m;
                ++mp[r];
                const double a = num_traits<T>::to_double(fAt(m));
                const double b = num_traits<T>::to_double(fAt(mp));
                if (std::fabs(b - a) > tolr * std::max(1.0, std::fabs(a))) sat = false;
            }
            if (!sat) {
                ++tau[r];
                changed = true;
                if (tau[r] > taumax || box_of(tau) > maxstates) {
                    bounded = false;
                    --tau[r];
                    return tau;
                }
            }
        }
    }
    return tau;
}

/**
 * The mask probe, as `oi_mask_check`: the first count vector n with adm(n)
 * false although adm(min(n, tau)) is true, probing each admissible macrostate m
 * with every nonempty subset of its saturated open coordinates pushed `far`
 * further out. Returns false when there is none. For a set closed under
 * removing a job, admissibility at the far point covers every state in between.
 */
inline bool oi_mixed_mask_check(const std::function<bool(const std::vector<int>&)>& adm,
                                const std::vector<int>& tau, const std::vector<bool>& openA,
                                const std::vector<int>& capA, int far, std::vector<int>& bad) {
    const std::size_t K = openA.size();
    std::vector<std::size_t> dims(K);
    std::size_t total = 1;
    for (std::size_t j = 0; j < K; ++j) {
        dims[j] = openA[j] ? static_cast<std::size_t>(tau[j] + 1) : static_cast<std::size_t>(capA[j] + 1);
        total *= dims[j];
    }
    for (std::size_t li = 0; li < total; ++li) {
        const std::vector<int> m = oi_mixed_sub(li, dims);
        std::vector<std::size_t> satIdx;
        for (std::size_t j = 0; j < K; ++j)
            if (openA[j] && m[j] == tau[j]) satIdx.push_back(j);
        if (satIdx.empty() || !adm(m)) continue;
        for (std::size_t sbits = 1; sbits < (std::size_t(1) << satIdx.size()); ++sbits) {
            std::vector<int> n = m;
            for (std::size_t b = 0; b < satIdx.size(); ++b)
                if ((sbits >> b) & 1u) n[satIdx[b]] += far;
            if (!adm(n)) {
                bad = n;
                return true;
            }
        }
    }
    return false;
}

/** Macro tables of the saturation recursion over one box, as `oi_macro`. */
template <class T>
struct OiMacroTables {
    std::vector<T> G;
    Matrix<T> H, S;
    bool stable = true;
};

/**
 * The saturation recursion over the box (open 0..tau, closed 0..cap), as
 * `oi_macro`. States are visited in increasing total count; within one total
 * the order is the column-major one, as MATLAB's stable sort leaves it. With
 * `adm` set, only the macrostates with adm(m) true carry weight.
 */
template <class T>
OiMacroTables<T> oi_mixed_macro(const std::vector<T>& lam,
                                const std::function<T(const std::vector<int>&)>& mu,
                                const std::vector<int>& tau, const std::vector<bool>& openA,
                                const std::vector<int>& capA,
                                const std::function<bool(const std::vector<int>&)>& adm = nullptr) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t R = lam.size();
    std::vector<std::size_t> dims(R), strides(R, 1);
    for (std::size_t r = 0; r < R; ++r)
        dims[r] = openA[r] ? static_cast<std::size_t>(tau[r] + 1)
                           : static_cast<std::size_t>(capA[r] + 1);
    for (std::size_t r = 1; r < R; ++r) strides[r] = strides[r - 1] * dims[r - 1];
    std::size_t ngrid = 1;
    for (std::size_t d : dims) ngrid *= d;
    std::vector<std::vector<int>> counts(ngrid);
    std::vector<int> tot(ngrid, 0);
    for (std::size_t k = 0; k < ngrid; ++k) {
        counts[k] = oi_mixed_sub(k, dims);
        for (int v : counts[k]) tot[k] += v;
    }
    std::vector<std::size_t> ord(ngrid);
    for (std::size_t k = 0; k < ngrid; ++k) ord[k] = k;
    std::stable_sort(ord.begin(), ord.end(),
                     [&tot](std::size_t a, std::size_t b) { return tot[a] < tot[b]; });

    OiMacroTables<T> out;
    out.G.assign(ngrid, zero);
    out.H = Matrix<T>(ngrid, R, zero);
    out.S = Matrix<T>(ngrid, R, zero);
    std::vector<T> muv(ngrid, zero);
    out.G[0] = num_traits<T>::from_int(1);
    std::vector<bool> admv(ngrid, true);
    for (std::size_t kk = 1; kk < ngrid; ++kk) {
        const std::size_t k = ord[kk];
        const std::vector<int>& m = counts[k];
        if (adm) {
            admv[k] = adm(m);
            if (!admv[k]) continue;  // outside the admissible set: weightless
            for (std::size_t r = 0; r < R; ++r) {
                if (m[r] > 0 && !admv[k - strides[r]]) {
                    std::ostringstream os;
                    os << "pfqn_oi_mixed: the admissible set is not closed under removing a job: macrostate [";
                    for (std::size_t q = 0; q < R; ++q) os << (q ? " " : "") << m[q];
                    os << "] is admissible but one of its predecessors is not.";
                    throw InputError(ErrorKind{"Argument"}, os.str());
                }
            }
        }
        muv[k] = mu(m);
        std::vector<bool> satm(R, false);
        T lamsat = zero;
        T numG = zero;
        for (std::size_t r = 0; r < R; ++r) {
            if (m[r] <= 0) continue;
            satm[r] = openA[r] && (m[r] == tau[r]);
            if (satm[r]) lamsat += lam[r];
            numG += T(lam[r] * out.G[k - strides[r]]);
        }
        const T den = T(muv[k] - lamsat);
        if (!(numG > zero)) continue;  // unreachable macrostate (all predecessors weightless)
        const double dden = num_traits<T>::to_double(den);
        if (dden <= 0.0 || !std::isfinite(dden)) {
            bool anysat = false;
            for (std::size_t r = 0; r < R; ++r)
                if (satm[r]) anysat = true;
            if (anysat) {
                out.stable = false;  // an open series diverges
                return out;
            }
            continue;  // zero rate at a finite closed state: weightless
        }
        out.G[k] = T(numG / den);
        const double dmuk = num_traits<T>::to_double(muv[k]);
        for (std::size_t j = 0; j < R; ++j) {
            T hj = zero, sj = zero;
            for (std::size_t r = 0; r < R; ++r) {
                if (m[r] <= 0) continue;
                hj += T(lam[r] * out.H(k - strides[r], j));
                sj += T(lam[r] * out.S(k - strides[r], j));
            }
            if (m[j] > 0) {
                const std::size_t kj = k - strides[j];
                if (satm[j]) hj += T(lam[j] * out.G[k]);
                hj += T(lam[j] * out.G[kj]);
                if (dmuk - num_traits<T>::to_double(muv[kj]) > 1e-12 * std::max(1.0, std::fabs(dmuk)))
                    sj += T(lam[j] * out.G[kj]);
            }
            out.H(k, j) = T(hj / den);
            out.S(k, j) = T(sj / den);
        }
    }
    return out;
}

/**
 * Sum the macro tables over the open coordinates, indexed by the closed counts in
 * the closed-lattice order of the caller, as `oi_marginalize`.
 */
template <class T>
void oi_mixed_marginalize(const OiMacroTables<T>& mt, const std::vector<int>& tau,
                          const std::vector<bool>& openA, const std::vector<int>& capA,
                          const std::vector<std::size_t>& act,
                          const std::vector<std::size_t>& closedIdx,
                          const std::vector<std::size_t>& dimsC, std::size_t R,
                          OiMixedResult<T>& res) {
    const T zero = num_traits<T>::from_int(0);
    const std::size_t Ra = tau.size();
    std::vector<std::size_t> dims(Ra);
    for (std::size_t a = 0; a < Ra; ++a)
        dims[a] = openA[a] ? static_cast<std::size_t>(tau[a] + 1)
                           : static_cast<std::size_t>(capA[a] + 1);
    std::size_t ngrid = 1;
    for (std::size_t d : dims) ngrid *= d;
    std::size_t ncl = 1;
    for (std::size_t d : dimsC) ncl *= d;
    std::vector<std::size_t> stridesC(dimsC.size(), 1);
    for (std::size_t a = 1; a < dimsC.size(); ++a) stridesC[a] = stridesC[a - 1] * dimsC[a - 1];
    res.W.assign(ncl, zero);
    res.H = Matrix<T>(ncl, R, zero);
    res.S = Matrix<T>(ncl, R, zero);
    std::vector<std::size_t> posC(Ra, 0);
    for (std::size_t a = 0; a < Ra; ++a)
        if (!openA[a])
            for (std::size_t q = 0; q < closedIdx.size(); ++q)
                if (closedIdx[q] == act[a]) posC[a] = q;
    for (std::size_t k = 0; k < ngrid; ++k) {
        bool any = !(mt.G[k] == zero);
        for (std::size_t a = 0; a < Ra && !any; ++a)
            if (!(mt.H(k, a) == zero) || !(mt.S(k, a) == zero)) any = true;
        if (!any) continue;
        std::size_t li = k, lc = 0;
        for (std::size_t a = 0; a < Ra; ++a) {
            const std::size_t ma = li % dims[a];
            li /= dims[a];
            if (!openA[a]) lc += ma * stridesC[posC[a]];
        }
        res.W[lc] += mt.G[k];
        for (std::size_t a = 0; a < Ra; ++a) {
            res.H(lc, act[a]) += mt.H(k, a);
            res.S(lc, act[a]) += mt.S(k, a);
        }
    }
}

}  // namespace detail

/**
 * @brief Closed-lattice station tables of an OI station with open classes summed out.
 *
 * @param lambda (R) closed visit ratios / open offered traffic (>= 0)
 * @param N      (R) closed populations, +Inf for an open class
 * @param mu     total service rate mu(n) on the per-class count vector (R)
 * @param opt    tol, taumax, maxstates
 * @param admissible optional admissible(n) on the per-class count vector (R),
 *               true for an admissible state; empty for no restriction (see
 *               ADMISSIBLE SET in the file comment)
 */
template <class T>
OiMixedResult<T> pfqn_oi_mixed(const std::vector<T>& lambda, const std::vector<double>& N,
                               const std::function<T(const std::vector<int>&)>& mu,
                               const OiMixedOptions& opt = OiMixedOptions(),
                               const std::function<bool(const std::vector<int>&)>& admissible = nullptr) {
    if (!mu)
        throw InputError(ErrorKind{"Argument"},
                         "pfqn_oi_mixed: mu must be a function mu(n) on the per-class count vector.");
    const std::size_t R = lambda.size();
    if (N.size() != R)
        throw InputError(ErrorKind{"Argument"},
                         "pfqn_oi_mixed: lambda and N must have the same number of classes.");
    for (std::size_t r = 0; r < R; ++r) {
        const double l = num_traits<T>::to_double(lambda[r]);
        if (!std::isfinite(l) || l < 0.0)
            throw InputError(ErrorKind{"Argument"},
                             "pfqn_oi_mixed: lambda must be finite and nonnegative.");
    }
    const T zero = num_traits<T>::from_int(0);
    std::vector<bool> isOpen(R, false);
    std::vector<int> Nc(R, 0);
    std::vector<std::size_t> closedIdx, dimsC;
    for (std::size_t r = 0; r < R; ++r) {
        isOpen[r] = std::isinf(N[r]);
        if (!isOpen[r]) {
            Nc[r] = static_cast<int>(std::llround(N[r]));
            closedIdx.push_back(r);
            dimsC.push_back(static_cast<std::size_t>(Nc[r]) + 1);
        }
    }
    std::size_t ncl = 1;
    for (std::size_t d : dimsC) ncl *= d;

    // classes that ever hold a job: closed with N>0 and lambda>0, open with lambda>0
    std::vector<std::size_t> act;
    for (std::size_t r = 0; r < R; ++r)
        if (lambda[r] > zero && (isOpen[r] || Nc[r] > 0)) act.push_back(r);

    OiMixedResult<T> res;
    res.W.assign(ncl, zero);
    res.H = Matrix<T>(ncl, R, zero);
    res.S = Matrix<T>(ncl, R, zero);
    res.tau.assign(R, 0);
    if (act.empty()) {
        res.W[0] = num_traits<T>::from_int(1);  // only the empty station is reachable
        return res;
    }
    const std::size_t Ra = act.size();
    std::vector<T> lamA(Ra);
    std::vector<bool> openA(Ra);
    std::vector<int> capA(Ra);
    for (std::size_t a = 0; a < Ra; ++a) {
        lamA[a] = lambda[act[a]];
        openA[a] = isOpen[act[a]];
        capA[a] = Nc[act[a]];
    }
    // the rate on the active coordinates, sanitized: a non-finite or negative
    // rate reads as zero, the reference's `oi_rate_san`
    const std::function<T(const std::vector<int>&)> muA = [mu, act, R](const std::vector<int>& na) {
        std::vector<int> n(R, 0);
        for (std::size_t a = 0; a < act.size(); ++a) n[act[a]] = na[a];
        const T v = mu(n);
        const double d = num_traits<T>::to_double(v);
        if (!std::isfinite(d) || d < 0.0) return num_traits<T>::from_int(0);
        return v;
    };

    std::function<bool(const std::vector<int>&)> admA;
    std::function<T(const std::vector<int>&)> fCut = muA;
    if (admissible) {
        admA = [admissible, act, R](const std::vector<int>& na) {
            std::vector<int> n(R, 0);
            for (std::size_t a = 0; a < act.size(); ++a) n[act[a]] = na[a];
            return admissible(n);
        };
        if (!admA(std::vector<int>(Ra, 0)))
            throw InputError(ErrorKind{"Argument"},
                             "pfqn_oi_mixed: the admissible set must contain the empty state.");
        fCut = [muA, admA](const std::vector<int>& na) {
            return admA(na) ? muA(na) : num_traits<T>::from_int(-1);  // -1 marks an inadmissible state
        };
    }

    bool bounded = true;
    std::vector<int> tauA = detail::oi_mixed_cutoffs<T>(fCut, openA, capA, opt.taumax,
                                                        opt.maxstates, bounded);
    // The cutoff search compares neighbours inside the current box only, which a
    // joint constraint such as sum(n) <= K passes long before it binds: verify the
    // mask far beyond each saturated coordinate and grow the cutoffs until it holds.
    while (bounded && admA) {
        std::vector<int> bad;
        if (!detail::oi_mixed_mask_check(admA, tauA, openA, capA, opt.taumax, bad)) break;
        std::vector<bool> grow(Ra, false);
        bool over = false;
        double box = 1.0;
        for (std::size_t a = 0; a < Ra; ++a) {
            grow[a] = openA[a] && bad[a] > tauA[a];
            if (grow[a]) ++tauA[a];
            if (openA[a] && tauA[a] > opt.taumax) over = true;
            box *= openA[a] ? static_cast<double>(tauA[a] + 1) : static_cast<double>(capA[a] + 1);
        }
        if (over || box > opt.maxstates) {
            for (std::size_t a = 0; a < Ra; ++a)
                if (grow[a]) --tauA[a];
            bounded = false;
            break;
        }
        const std::vector<int> tau0 = tauA;
        tauA = detail::oi_mixed_cutoffs<T>(fCut, openA, capA, opt.taumax, opt.maxstates, bounded, &tau0);
    }
    if (!bounded) {
        res.method = "oi.trunc";
        int Tc = 2;
        for (std::size_t a = 0; a < Ra; ++a)
            if (openA[a]) Tc = std::max(Tc, tauA[a]);
        bool havePrev = false;
        std::vector<T> prevW;
        Matrix<T> prevH;
        std::vector<int> tauT;
        while (true) {
            tauT = tauA;
            std::vector<std::size_t> dimsT(Ra);
            for (std::size_t a = 0; a < Ra; ++a) {
                if (openA[a]) tauT[a] = Tc;
                dimsT[a] = openA[a] ? static_cast<std::size_t>(Tc + 1)
                                    : static_cast<std::size_t>(capA[a] + 1);
            }
            if (detail::oi_mixed_box(dimsT) > opt.maxstates) {
                std::ostringstream os;
                os << "pfqn_oi_mixed: the order-independent rate does not saturate in the open "
                      "classes and the truncated macrostate box (cutoff "
                   << Tc << ") exceeds maxstates = " << opt.maxstates
                   << " before the tables settled to tol = " << opt.tol
                   << "; give the station a saturating rate.";
                throw NumericError(ErrorKind{"NonConvergence"}, os.str());
            }
            const std::vector<int> tauF = tauT;
            const std::vector<bool> openF = openA;
            const std::function<T(const std::vector<int>&)> muT =
                [muA, tauF, openF](const std::vector<int>& na) {
                    std::vector<int> n = na;
                    for (std::size_t a = 0; a < n.size(); ++a)
                        if (openF[a]) n[a] = std::min(n[a], tauF[a]);
                    return muA(n);
                };
            std::function<bool(const std::vector<int>&)> admT;
            if (admA)
                admT = [admA, tauF, openF](const std::vector<int>& na) {
                    std::vector<int> n = na;
                    for (std::size_t a = 0; a < n.size(); ++a)
                        if (openF[a]) n[a] = std::min(n[a], tauF[a]);
                    return admA(n);
                };
            const detail::OiMacroTables<T> mt = detail::oi_mixed_macro<T>(lamA, muT, tauT, openA, capA, admT);
            res.stable = mt.stable;
            if (mt.stable) {
                OiMixedResult<T> cur;
                detail::oi_mixed_marginalize<T>(mt, tauT, openA, capA, act, closedIdx, dimsC, R, cur);
                if (havePrev) {
                    double dW = 0.0, dH = 0.0;
                    for (std::size_t i = 0; i < ncl; ++i) {
                        const double wn = num_traits<T>::to_double(cur.W[i]);
                        const double wp = num_traits<T>::to_double(prevW[i]);
                        dW = std::max(dW, std::fabs(wn - wp) / std::max(std::fabs(wn), 1e-300));
                        for (std::size_t r = 0; r < R; ++r) {
                            const double hn = num_traits<T>::to_double(cur.H(i, r));
                            const double hp = num_traits<T>::to_double(prevH(i, r));
                            dH = std::max(dH, std::fabs(hn - hp) / std::max(std::fabs(hn), 1e-300));
                        }
                    }
                    if (dW < opt.tol && dH < opt.tol) {
                        res.W = cur.W;
                        res.H = cur.H;
                        res.S = cur.S;
                        break;
                    }
                }
                prevW = cur.W;
                prevH = cur.H;
                havePrev = true;
            }
            Tc *= 2;
        }
        tauA = tauT;
    } else {
        const detail::OiMacroTables<T> mt = detail::oi_mixed_macro<T>(lamA, muA, tauA, openA, capA, admA);
        res.stable = mt.stable;
        if (mt.stable) detail::oi_mixed_marginalize<T>(mt, tauA, openA, capA, act, closedIdx, dimsC, R, res);
    }
    if (!res.stable) {
        res.W.assign(ncl, zero);
        res.H = Matrix<T>(ncl, R, zero);
        res.S = Matrix<T>(ncl, R, zero);
    }
    for (std::size_t a = 0; a < Ra; ++a)
        if (openA[a]) res.tau[act[a]] = tauA[a];
    return res;
}

}  // namespace pfqn
}  // namespace line

#endif  // LINE_API_PFQN_PFQN_OI_MIXED_H

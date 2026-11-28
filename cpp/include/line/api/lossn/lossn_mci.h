/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_LOSSN_LOSSN_MCI_H
#define LINE_API_LOSSN_LOSSN_MCI_H

/**
 * @file
 * @ingroup api_lossn
 * Monte Carlo importance-sampling summation for product-form loss networks.
 *
 * Templated port of matlab/src/api/lossn/lossn_mci.m, implementing Ross and
 * Wang, "Monte Carlo Summation Applied to Product-Form Loss Networks",
 * Probability in the Engineering and Informational Sciences 6 (1992), 323-348.
 *
 * Links j = 1..J carry capacity C(j), routes r = 1..R carry offered load nu(r)
 * and need A(j, r) circuits on link j. The state n is feasible iff A n <= C,
 * the equilibrium law is product form with normalizing constant
 * g(C) = sum_{n feasible} prod_r nu_r^{n_r} / n_r!, and the class-r acceptance
 * probability is g(C - A(:, r)) / g(C). States are drawn from the truncated
 * Poisson importance law (Eq. 6) over {0..N_1} x ... x {0..N_R} with
 * N_r = min_j floor(C_j / A_jr), and the ratio estimators (Eq. 8) give g and
 * the blocking probabilities with delta-method confidence intervals.
 *
 * RANDOMNESS. There is no global generator here and no hidden seeding. The
 * caller passes its own engine by reference, or a seed, and the uniforms are
 * drawn as (gen() >> 11) * 2^-53 rather than through a distribution object, so
 * a given engine and seed reproduce the same estimate on every standard
 * library. The draw order mirrors the reference (all S samples of route 1,
 * then of route 2, and so on) so that the two implementations traverse the
 * same importance law in the same order, though their engines differ and their
 * sample paths therefore cannot be compared point by point. What CAN be
 * compared, and is, is convergence to a closed form: a single link with unit
 * circuit requirements is an Erlang loss system and its blocking probability
 * is Erlang B.
 *
 * ARITHMETIC. The importance weights are formed in log space, exactly as in
 * the reference, so log, exp, lgamma and the inverse error function are all
 * unavoidable; the header is gated on num_traits<T>::has_transcendental and is
 * instantiated at double and Real only. An exact instantiation would be
 * meaningless in any case: the estimate is a random variable.
 *
 * PER-LINK BLOCKING AND REVENUE. The same samples also give the blocking of
 * route r by link j alone, E(j,r) = 1 - g(C - A(j,r) e_j)/g(C), in
 * linkLossPoint. When opt.revenue holds a revenue rate w per route, the
 * estimator also returns W = sum_k w_k E[X_k], the revenue sensitivities
 * dW/dnu_l = Cov(X_l, r(X))/nu_l with r(n) = sum_k w_k n_k (Ross 1995, Sec.
 * 6.3) and their delta-method intervals over the four ratio means, and the
 * route and link implied costs W(C) - W(C - a), each a ratio estimator over
 * the same weighted samples.
 *
 * REFERENCE NOTE. MATLAB's var normalizes by S - 1 and so does the port, and
 * the covariance is likewise the S - 1 form; with S below 2 the estimator is
 * undefined and the port rejects it rather than dividing by zero, which the
 * reference does silently.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "line/num/number.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace lossn {

/** Options of lossn_mci, MATLAB's options struct. */
template <class T>
struct LossnMciOptions {
    std::size_t samples = 100000;                          ///< S
    double alpha = 0.05;                                   ///< 1 - confidence level
    std::vector<T> gamma;                                  ///< importance parameters, empty = heuristic
    std::vector<T> revenue;                                ///< revenue rate w per route, empty = no revenue sensitivity
};

/** Result of lossn_mci. */
template <class T>
struct LossnMciResult {
    std::vector<T> QLen;      ///< mean carried load per route
    std::vector<T> Loss;      ///< blocking probability per route
    double lG = 0.0;          ///< log of the estimated normalizing constant
    Matrix<T> acceptCI;       ///< (R x 2) acceptance confidence interval
    Matrix<T> lossCI;         ///< (R x 2) blocking confidence interval
    std::vector<T> acceptPoint;
    std::vector<T> lossPoint;
    T level = num_traits<T>::from_int(0);  ///< 1 - alpha
    std::size_t nsamples = 0;
    /// (J x R) blocking of route r by link j alone, 1 - g(C - A(j,r) e_j)/g(C);
    /// zero where A(j,r) = 0
    Matrix<T> linkLossPoint;
    // Filled only when options.revenue is set (hasRevenue):
    bool hasRevenue = false;
    T revenue = num_traits<T>::from_int(0);  ///< revenue rate W = sum_k w_k E[X_k]
    std::vector<T> revsens;                  ///< dW/dnu_l (R)
    Matrix<T> revsensCI;                     ///< (R x 2) delta-method interval of revsens
    std::vector<T> impliedCost;              ///< route implied cost W(C) - W(C - A e_k), NaN if undefined (R)
    Matrix<T> linkImpliedCost;               ///< (J x R) link implied cost W(C) - W(C - A(j,r) e_j)
};

namespace detail {

/** log(sum exp(x)), shifted by the maximum. */
template <class T>
T logsumexp(const std::vector<T>& x) {
    using std::exp;
    using std::log;
    if (x.empty()) throw InputError("logsumexp: empty argument");
    T m = x[0];
    for (std::size_t i = 1; i < x.size(); ++i)
        if (x[i] > m) m = x[i];
    T s = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < x.size(); ++i) s += exp(T(x[i] - m));
    return T(m + log(s));
}

/**
 * log(l!) accumulated term by term, which is what MATLAB's gammaln(l + 1)
 * evaluates to at the integer arguments this algorithm uses. Summing the logs
 * rather than taking the log of a factorial keeps the working precision and
 * cannot overflow, and it removes any dependency on a special-function
 * library: Boost.Math's lgamma promotes through __float128 for its precision
 * policy, which drags libquadmath into every binary that links this header.
 */
template <class T>
std::vector<T> log_factorials(std::size_t upTo) {
    using std::log;
    std::vector<T> lf(upTo + 1, num_traits<T>::from_int(0));
    for (std::size_t l = 1; l <= upTo; ++l)
        lf[l] = T(lf[l - 1] + log(num_traits<T>::from_int(static_cast<long>(l))));
    return lf;
}

/**
 * The standard-normal 1 - alpha/2 quantile, MATLAB's sqrt(2) erfinv(1 - alpha).
 *
 * Computed in double by bisection on std::erf, and only then converted to T.
 * That is not a precision compromise in disguise: alpha reaches this function
 * as a double, so the quantile it determines carries double information and no
 * more, whatever the working type of the estimator is. It is also a random
 * estimator's confidence half width, whose own statistical error dwarfs any
 * arithmetic one.
 */
inline double normal_quantile(double alpha) {
    if (!(alpha > 0.0) || !(alpha < 1.0))
        throw InputError("lossn_mci: the confidence level alpha must lie in (0, 1)");
    const double target = 1.0 - alpha;
    double lo = 0.0, hi = 10.0;
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (std::erf(mid) < target)
            lo = mid;
        else
            hi = mid;
    }
    return std::sqrt(2.0) * 0.5 * (lo + hi);
}

/** A uniform on [0, 1) built from the engine directly, for reproducibility. */
template <class Rng>
double uniform01(Rng& gen) {
    return static_cast<double>(gen() >> 11) * (1.0 / 9007199254740992.0);
}

}  // namespace detail

/**
 * Estimate the normalizing constant and the blocking probabilities.
 *
 * @param nu  (R) offered load per route
 * @param A   (J x R) circuit requirement of link j for route r
 * @param C   (J) link capacity
 * @param opt options
 * @param gen the caller's random engine, advanced in place
 */
template <class T, class Rng>
LossnMciResult<T> lossn_mci(const std::vector<T>& nu, const Matrix<T>& A, const std::vector<T>& C,
                            const LossnMciOptions<T>& opt, Rng& gen) {
    static_assert(num_traits<T>::has_transcendental,
                  "lossn_mci requires transcendental arithmetic (log-space importance weights)");
    using std::exp;
    using std::log;
    using std::pow;
    using std::sqrt;

    const std::size_t R = nu.size(), J = C.size();
    if (R == 0 || J == 0) throw InputError("lossn_mci: empty loss network");
    if (A.rows() != J || A.cols() != R) throw InputError("lossn_mci: A must be J x R");
    const std::size_t S = opt.samples;
    if (S < 2) throw InputError("lossn_mci: at least two samples are required");
    const T zero = num_traits<T>::from_int(0), one = num_traits<T>::from_int(1);
    const bool withRevenue = !opt.revenue.empty();
    if (withRevenue && opt.revenue.size() != R)
        throw InputError("lossn_mci: options.revenue must have " + std::to_string(R) + " entries.");

    // per-route maximum feasible occupancy
    std::vector<std::size_t> N(R, 0);
    for (std::size_t k = 0; k < R; ++k) {
        bool any = false;
        T best = zero;
        for (std::size_t j = 0; j < J; ++j) {
            if (!(A(j, k) > zero)) continue;
            const T ratio = C[j] / A(j, k);
            if (!any || ratio < best) best = ratio;
            any = true;
        }
        if (!any) continue;
        const double bd = num_traits<T>::to_double(best);
        N[k] = bd <= 0.0 ? 0 : static_cast<std::size_t>(std::floor(bd));
    }

    // importance parameters, Section 3.4 heuristic
    std::vector<T> gamma(opt.gamma);
    if (gamma.empty()) {
        T delta = zero;
        for (std::size_t j = 0; j < J; ++j) {
            if (C[j] == zero) throw InputError("lossn_mci: a link has zero capacity");
            T load = zero;
            for (std::size_t k = 0; k < R; ++k) load += A(j, k) * nu[k];
            load = T(load / C[j]);
            if (j == 0 || load > delta) delta = load;
        }
        T base = T(one - num_traits<T>::from_double(0.15) * T(one - delta));
        const T floorBase = num_traits<T>::from_double(1e-6);
        if (base < floorBase) base = floorBase;
        gamma.assign(R, zero);
        for (std::size_t k = 0; k < R; ++k) {
            T b = zero;
            for (std::size_t j = 0; j < J; ++j)
                if (A(j, k) > b) b = A(j, k);
            gamma[k] = nu[k] * pow(base, b);
        }
    }
    if (gamma.size() != R) throw InputError("lossn_mci: gamma must have one entry per route");
    const T gammaFloor = num_traits<T>::from_double(1e-300);
    for (std::size_t k = 0; k < R; ++k)
        if (gamma[k] < gammaFloor) gamma[k] = gammaFloor;

    // normalization constant of the importance law, and its per-route cdfs
    T log_c = zero;
    std::vector<std::vector<T>> cdf(R);
    for (std::size_t k = 0; k < R; ++k) {
        std::vector<T> logterms(N[k] + 1);
        const std::vector<T> lf = detail::log_factorials<T>(N[k]);
        for (std::size_t l = 0; l <= N[k]; ++l)
            logterms[l] =
                T(num_traits<T>::from_int(static_cast<long>(l)) * log(gamma[k]) - lf[l]);
        const T lse = detail::logsumexp(logterms);
        log_c += lse;
        cdf[k].assign(N[k] + 1, zero);
        T acc = zero;
        for (std::size_t l = 0; l <= N[k]; ++l) {
            acc += exp(T(logterms[l] - lse));
            cdf[k][l] = acc;
        }
        cdf[k][N[k]] = one;  // guard rounding, as in the reference
    }

    // S i.i.d. draws, column by column
    std::vector<std::size_t> V(S * R, 0);
    for (std::size_t k = 0; k < R; ++k)
        for (std::size_t s = 0; s < S; ++s) {
            const T u = num_traits<T>::from_double(detail::uniform01(gen));
            std::size_t v = 0;
            for (std::size_t l = 0; l <= N[k]; ++l)
                if (u > cdf[k][l]) ++v;
            V[s * R + k] = v;
        }

    // feasibility indicators and log likelihood ratios
    std::vector<T> logratio(R);
    for (std::size_t k = 0; k < R; ++k) {
        if (!(nu[k] > zero)) throw InputError("lossn_mci: a route has non-positive offered load");
        logratio[k] = T(log(nu[k]) - log(gamma[k]));
    }
    std::vector<T> log_alpha(S, zero);
    std::vector<char> inOmega(S, 0);
    std::vector<char> inOmegaK(S * R, 0);
    std::vector<T> AVall(S * J, zero);  // AVall[s*J+j] = (A n_s)_j, kept for the link indicators
    for (std::size_t s = 0; s < S; ++s) {
        T* AV = &AVall[s * J];
        for (std::size_t j = 0; j < J; ++j) {
            T t = zero;
            for (std::size_t k = 0; k < R; ++k)
                t += A(j, k) * num_traits<T>::from_int(static_cast<long>(V[s * R + k]));
            AV[j] = t;
        }
        bool ok = true;
        for (std::size_t j = 0; j < J && ok; ++j)
            if (AV[j] > C[j]) ok = false;
        inOmega[s] = ok ? 1 : 0;
        for (std::size_t k = 0; k < R; ++k) {
            bool okk = true;
            for (std::size_t j = 0; j < J && okk; ++j)
                if (AV[j] > T(C[j] - A(j, k))) okk = false;
            inOmegaK[s * R + k] = okk ? 1 : 0;
        }
        T la = zero;
        for (std::size_t k = 0; k < R; ++k)
            la += num_traits<T>::from_int(static_cast<long>(V[s * R + k])) * logratio[k];
        log_alpha[s] = la;
    }

    LossnMciResult<T> res;
    res.nsamples = S;
    res.level = T(one - num_traits<T>::from_double(opt.alpha));

    // normalizing constant
    std::vector<T> laO;
    for (std::size_t s = 0; s < S; ++s)
        if (inOmega[s]) laO.push_back(log_alpha[s]);
    if (laO.empty()) {
        res.lG = -std::numeric_limits<double>::infinity();
    } else {
        const T lse = detail::logsumexp(laO);
        res.lG = num_traits<T>::to_double(T(log_c + lse)) -
                 std::log(static_cast<double>(S));
    }

    // ratio estimators with shifted weights
    T M = zero;
    bool anyOmega = false;
    for (std::size_t s = 0; s < S; ++s)
        if (inOmega[s]) {
            if (!anyOmega || log_alpha[s] > M) M = log_alpha[s];
            anyOmega = true;
        }
    std::vector<T> w(S), Z(S);
    T meanZ = zero;
    for (std::size_t s = 0; s < S; ++s) {
        w[s] = exp(T(log_alpha[s] - M));
        Z[s] = inOmega[s] ? w[s] : zero;
        meanZ += Z[s];
    }
    meanZ = T(meanZ / num_traits<T>::from_int(static_cast<long>(S)));

    const T crit = num_traits<T>::from_double(detail::normal_quantile(opt.alpha));
    res.acceptPoint.assign(R, zero);
    res.acceptCI = Matrix<T>(R, 2, zero);
    res.lossCI = Matrix<T>(R, 2, zero);
    res.Loss.assign(R, zero);
    res.QLen.assign(R, zero);
    if (!(meanZ > zero))
        throw NumericError(ErrorKind{"Infeasible"}, "lossn_mci: no sampled state was feasible, the estimator is undefined");

    T varZ = zero;
    for (std::size_t s = 0; s < S; ++s) varZ += T(Z[s] - meanZ) * T(Z[s] - meanZ);
    varZ = T(varZ / num_traits<T>::from_int(static_cast<long>(S - 1)));

    for (std::size_t k = 0; k < R; ++k) {
        std::vector<T> Y(S);
        T meanY = zero;
        for (std::size_t s = 0; s < S; ++s) {
            Y[s] = inOmegaK[s * R + k] ? w[s] : zero;
            meanY += Y[s];
        }
        meanY = T(meanY / num_traits<T>::from_int(static_cast<long>(S)));
        const T phi = T(meanY / meanZ);
        T varY = zero, covYZ = zero;
        for (std::size_t s = 0; s < S; ++s) {
            varY += T(Y[s] - meanY) * T(Y[s] - meanY);
            covYZ += T(Y[s] - meanY) * T(Z[s] - meanZ);
        }
        const T denom = num_traits<T>::from_int(static_cast<long>(S - 1));
        varY = T(varY / denom);
        covYZ = T(covYZ / denom);
        T sig2 = T((varY - num_traits<T>::from_int(2) * phi * covYZ + phi * phi * varZ) /
                   (num_traits<T>::from_int(static_cast<long>(S)) * meanZ * meanZ));
        if (sig2 < zero) sig2 = zero;
        const T half = T(crit * sqrt(sig2));
        res.acceptPoint[k] = phi;
        res.acceptCI(k, 0) = T(phi - half);
        res.acceptCI(k, 1) = T(phi + half);
        res.Loss[k] = T(one - phi);
        res.QLen[k] = nu[k] * phi;
        res.lossCI(k, 0) = T(one - res.acceptCI(k, 1));
        res.lossCI(k, 1) = T(one - res.acceptCI(k, 0));
    }
    res.lossPoint = res.Loss;

    // Per-link blocking from the same samples: link j alone blocks a route-r
    // call when fewer than A(j,r) of its units are free,
    // E(j,r) = 1 - g(C - A(j,r) e_j)/g(C). Omega(C - a e_j) is a subset of
    // Omega(C), so its indicator is the in-Omega samples with room on link j.
    // linkInd[j][m] is the indicator for the m-th distinct positive A(j,:).
    const T Sd = num_traits<T>::from_int(static_cast<long>(S));
    std::vector<std::vector<T>> avals(J);
    std::vector<std::vector<std::vector<char>>> linkInd(J);
    res.linkLossPoint = Matrix<T>(J, R, zero);
    for (std::size_t j = 0; j < J; ++j) {
        for (std::size_t k = 0; k < R; ++k) {
            const T a = A(j, k);
            if (!(a > zero)) continue;
            bool seen = false;
            for (const T& v : avals[j])
                if (v == a) seen = true;
            if (!seen) avals[j].push_back(a);
        }
        std::sort(avals[j].begin(), avals[j].end());
        linkInd[j].resize(avals[j].size());
        for (std::size_t m = 0; m < avals[j].size(); ++m) {
            const T room = T(C[j] - avals[j][m]);
            std::vector<char>& ind = linkInd[j][m];
            ind.assign(S, 0);
            T acc = zero;
            for (std::size_t s = 0; s < S; ++s)
                if (inOmega[s] && !(AVall[s * J + j] > room)) {
                    ind[s] = 1;
                    acc += w[s];
                }
            T e = T(one - T(acc / Sd) / meanZ);
            if (e < zero) e = zero;
            if (e > one) e = one;
            for (std::size_t k = 0; k < R; ++k)
                if (A(j, k) == avals[j][m]) res.linkLossPoint(j, k) = e;
        }
    }

    // Revenue sensitivity (Ross 1995, Sec. 6.3): with revenue rate
    // W = sum_k w_k E[X_k], the product form gives dW/dnu_l = Cov(X_l, r(X))/nu_l,
    // r(n) = sum_k w_k n_k. Each moment is a ratio estimator over the same
    // weighted samples; the interval is the delta method over the four means.
    if (withRevenue) {
        const T nan = num_traits<T>::from_double(std::numeric_limits<double>::quiet_NaN());
        std::vector<T> rv(S, zero), Mv(S, zero);
        T mM = zero;
        for (std::size_t s = 0; s < S; ++s) {
            T r = zero;
            for (std::size_t k = 0; k < R; ++k)
                r += num_traits<T>::from_int(static_cast<long>(V[s * R + k])) * opt.revenue[k];
            rv[s] = r;
            Mv[s] = T(Z[s] * r);
            mM += Mv[s];
        }
        mM = T(mM / Sd);
        const T Wpt = T(mM / meanZ);
        res.hasRevenue = true;
        res.revenue = Wpt;
        res.revsens.assign(R, zero);
        res.revsensCI = Matrix<T>(R, 2, zero);
        const T denom = num_traits<T>::from_int(static_cast<long>(S - 1));
        std::vector<T> Av(S), Bv(S);
        for (std::size_t l = 0; l < R; ++l) {
            T mA = zero, mB = zero;
            for (std::size_t s = 0; s < S; ++s) {
                Bv[s] = T(Z[s] * num_traits<T>::from_int(static_cast<long>(V[s * R + l])));
                Av[s] = T(Bv[s] * rv[s]);
                mA += Av[s];
                mB += Bv[s];
            }
            mA = T(mA / Sd);
            mB = T(mB / Sd);
            if (!(nu[l] > zero)) {
                res.revsens[l] = nan;
                res.revsensCI(l, 0) = nan;
                res.revsensCI(l, 1) = nan;
                continue;
            }
            const T dW = T(T(mA / meanZ - T(mB / meanZ) * T(mM / meanZ)) / nu[l]);
            const T mZ2 = T(meanZ * meanZ), mZ3 = T(mZ2 * meanZ);
            const T grad[4] = {T(T(one / meanZ) / nu[l]), T(T(-mM / mZ2) / nu[l]),
                               T(T(-mB / mZ2) / nu[l]),
                               T(T(-mA / mZ2 + num_traits<T>::from_int(2) * mB * mM / mZ3) / nu[l])};
            // sample covariance of [Av Bv Mv Z], S - 1 normalization
            const T mean4[4] = {mA, mB, mM, meanZ};
            T Sig[4][4];
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b) Sig[a][b] = zero;
            for (std::size_t s = 0; s < S; ++s) {
                const T d4[4] = {T(Av[s] - mean4[0]), T(Bv[s] - mean4[1]), T(Mv[s] - mean4[2]),
                                 T(Z[s] - mean4[3])};
                for (int a = 0; a < 4; ++a)
                    for (int b = a; b < 4; ++b) Sig[a][b] += T(d4[a] * d4[b]);
            }
            T q = zero;
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b) {
                    const T sab = a <= b ? Sig[a][b] : Sig[b][a];
                    q += T(grad[a] * T(sab / denom) * grad[b]);
                }
            if (q < zero) q = zero;
            const T half = T(crit * sqrt(T(q / Sd)));
            res.revsens[l] = dW;
            res.revsensCI(l, 0) = T(dW - half);
            res.revsensCI(l, 1) = T(dW + half);
        }
        // Implied costs: revenue lost by removing a call's units, W(C) - W(C - a)
        res.impliedCost.assign(R, nan);
        for (std::size_t k = 0; k < R; ++k) {
            T den = zero, num = zero;
            for (std::size_t s = 0; s < S; ++s)
                if (inOmegaK[s * R + k]) {
                    den += w[s];
                    num += T(w[s] * rv[s]);
                }
            if (den > zero) res.impliedCost[k] = T(Wpt - num / den);
        }
        res.linkImpliedCost = Matrix<T>(J, R, zero);
        for (std::size_t j = 0; j < J; ++j)
            for (std::size_t m = 0; m < avals[j].size(); ++m) {
                const std::vector<char>& ind = linkInd[j][m];
                T den = zero, num = zero;
                for (std::size_t s = 0; s < S; ++s)
                    if (ind[s]) {
                        den += w[s];
                        num += T(w[s] * rv[s]);
                    }
                const T val = den > zero ? T(Wpt - num / den) : nan;
                for (std::size_t k = 0; k < R; ++k)
                    if (A(j, k) == avals[j][m]) res.linkImpliedCost(j, k) = val;
            }
    }
    return res;
}

/**
 * Overload seeding a local engine. Deterministic in the seed and independent
 * of any global state; the engine is created and destroyed here.
 */
template <class T>
LossnMciResult<T> lossn_mci(const std::vector<T>& nu, const Matrix<T>& A, const std::vector<T>& C,
                            const LossnMciOptions<T>& opt, std::uint64_t seed) {
    std::mt19937_64 gen(seed);
    return lossn_mci(nu, A, C, opt, gen);
}

}  // namespace lossn
}  // namespace line

#endif  // LINE_API_LOSSN_LOSSN_MCI_H

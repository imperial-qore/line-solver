/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_TRACE_TRACE_GAMMA_H
#define LINE_API_TRACE_TRACE_GAMMA_H

/**
 * @file
 * @ingroup api_trace
 * Autocorrelation decay rate of a trace: the gamma of the geometric model
 * rho(k) = rho0 * gamma^k, with rho0 = (1 - 1/scv)/2 fixed by the second
 * moment and gamma fitted by least squares on the empirical acf.
 *
 * Port of matlab/lib/kpctoolbox/trace/trace_gamma.m and of the JAR
 * `jar/src/main/java/jline/api/trace/Trace_var.java#trace_gamma`.
 *
 * THE FIT IS MATLAB'S: `nlinfit(lag, rho, @geometric, 0.99)` with
 * RobustWgtFun 'fair' (tune 1.4) and MaxIter 1e5, reproduced step by step: a
 * preliminary unweighted Levenberg-Marquardt fit (initial lambda 0.01,
 * TolX = TolFun = 1e-8, forward-difference Jacobian with step eps^(1/3)*gamma)
 * supplies the leverages h = J.^2/(J'J), then the fair weights 1/(1+|u|) are
 * recomputed from the leverage-adjusted residuals scaled by 1.4*MAD/0.6745
 * until gamma stops changing. When a trial point makes the model or its
 * Jacobian non-finite (nlinfit's FunValCheck error), the unweighted fit is
 * redone on [-1, 1], as trace_gamma.m falls back to lsqcurvefit there; the
 * fallback is a projected Levenberg-Marquardt run to the local minimum from
 * 0.99 inside the box (relative step or change below 1e-14, 400 iterations),
 * not lsqcurvefit's trust-region iteration. Where it is taken the sum of
 * squares is flat in gamma: on five 1200-1500 sample MMPP traces the two
 * minimisers differ by 1e-4 to 1.3e-2 in gamma at sums of squares equal to
 * 1e-9 relative.
 * Because nlinfit stops at a relative step of 1e-8, a port agrees with MATLAB
 * to about 1e-8 relative, not to the last bit (0.28738504439 against MATLAB's
 * 0.28738504152 on the JAR's ten-sample test trace). Until 2026-12-11 this
 * header and the JAR searched the ten grid points 0.990..0.999 instead, so they
 * could never report a rate outside that window, and the grid was a public
 * parameter; both are gone.
 *
 * The JAR runs the same operations in the same order (sequential sums, the
 * same binary integer power), so on the same double acf the two agree bit for
 * bit.
 *
 * LAGS: the fit uses the lags 1..min(limit, n-2), the ones trace_acf
 * actually returns (it drops every lag above n-2). The JAR Trace_var.trace_gamma
 * builds the same range since 2026-12-03; it used 1..min(limit, n-1) before and
 * threw ArrayIndexOutOfBoundsException on any trace of at most limit+1 samples.
 *
 * ARITHMETIC: rho, rho0 and the residual sum of squares are computed in T
 * (rational in the samples); the fit itself is an iterative floating-point
 * algorithm (square roots, a median, convergence tolerances) and runs in
 * double on the rounded acf. The fitted gamma is then carried back into T
 * exactly (a double is a dyadic rational) and RESIDUALS is formed in T at
 * that gamma; instantiated for double, Rational and Real50.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "line/api/trace/trace_acf.h"
#include "line/api/trace/trace_mean.h"
#include "line/api/trace/trace_scv.h"
#include "line/api/trace/trace_types.h"
#include "line/num/number.h"
#include "line/util/error.h"

namespace line {
namespace trace {

/** Return value of trace_gamma, mirroring [GAMMA, RHO0, RESIDUALS]. */
template <class T>
struct TraceGammaResult {
    T gamma;      ///< fitted decay rate
    T rho0;       ///< (1 - 1/scv)/2, the GE-type lag-0 amplitude
    T residuals;  ///< sum of squared deviations from the fitted model
};

namespace detail {

/** nlinfit's DerivStep eps^(1/3), sqrt(eps) = 2^-26 and eps. */
constexpr double kGammaFdStep = 6.055454452393343e-06;
constexpr double kGammaSqrtEps = 1.4901161193847656e-08;
constexpr double kGammaEps = 2.220446049250313e-16;

/** b^k for an integer lag k >= 0, by binary exponentiation (as the JAR). */
inline double gamma_pow(double b, int k) {
    double r = 1.0;
    double base = b;
    int e = k;
    while (e > 0) {
        if ((e & 1) != 0) r *= base;
        e >>= 1;
        if (e > 0) base *= base;
    }
    return r;
}

/** f = rho0*b.^k and r = sw.*(y - f); returns r'r. */
inline double gamma_residuals(const std::vector<int>& k, const std::vector<double>& y, double rho0,
                              double b, const std::vector<double>& sw, std::vector<double>& f,
                              std::vector<double>& r) {
    double sse = 0.0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        f[i] = rho0 * gamma_pow(b, k[i]);
        r[i] = sw[i] * (y[i] - f[i]);
    }
    for (std::size_t i = 0; i < y.size(); ++i) sse += r[i] * r[i];
    return sse;
}

/** nlinfit's FunValCheck: false when the sum and one of its terms are not finite. */
inline bool gamma_funval_ok(const std::vector<double>& v, double sum) {
    if (std::isfinite(sum)) return true;
    for (double x : v)
        if (!std::isfinite(x)) return false;
    return true;
}

/**
 * nlinfit's LMfit on y = rho0*b^k with weights w. Updates b and iters, leaves
 * the Jacobian of the last iteration in J; returns false where nlinfit's
 * FunValCheck raises.
 */
inline bool gamma_lmfit(const std::vector<int>& k, const std::vector<double>& y, double rho0,
                        double& b, const std::vector<double>& w, long maxiter, long& iters,
                        std::vector<double>& J) {
    const std::size_t n = y.size();
    std::vector<double> sw(n), f(n, 0.0), fp(n, 0.0), r(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) sw[i] = std::sqrt(w[i]);
    double lam = 0.01;
    double sse = gamma_residuals(k, y, rho0, b, sw, f, r);
    long it = 0;
    while (it < maxiter) {
        ++it;
        const double bold = b;
        const double sseold = sse;
        double d = kGammaFdStep * b;
        if (d == 0.0) d = kGammaFdStep * (std::fabs(b) + (b == 0.0 ? 1.0 : 0.0));
        const double bd = b + d;
        for (std::size_t i = 0; i < n; ++i) fp[i] = rho0 * gamma_pow(bd, k[i]);
        for (std::size_t i = 0; i < n; ++i) J[i] = sw[i] * ((fp[i] - f[i]) / d);
        double jtj = 0.0;
        for (std::size_t i = 0; i < n; ++i) jtj += J[i] * J[i];
        if (!gamma_funval_ok(J, jtj)) return false;
        double jr = 0.0;
        for (std::size_t i = 0; i < n; ++i) jr += J[i] * r[i];
        double step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
        b = bold + step;
        sse = gamma_residuals(k, y, rho0, b, sw, f, r);
        if (!gamma_funval_ok(r, sse)) return false;
        bool stall = false;
        if (sse < sseold) {
            lam = std::max(0.1 * lam, kGammaEps);
        } else {
            // the retries reuse J'r at bold, as MATLAB's rplus does
            while (sse > sseold) {
                lam = 10.0 * lam;
                if (lam > 1e16) {
                    stall = true;
                    break;
                }
                step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
                b = bold + step;
                sse = gamma_residuals(k, y, rho0, b, sw, f, r);
                if (!gamma_funval_ok(r, sse)) return false;
            }
        }
        if (std::fabs(step) < 1e-8 * (kGammaSqrtEps + std::fabs(b))) break;
        if (std::fabs(sse - sseold) <= 1e-8 * sse) break;
        if (stall) break;
    }
    iters = it;
    return true;
}

/** nlinfit(k, y, @(g,k) rho0*g.^k, beta0) with RobustWgtFun 'fair'; false on FunValCheck. */
inline bool gamma_nlinfit_fair(const std::vector<int>& k, const std::vector<double>& y, double rho0,
                               double beta0, double& gamma) {
    const std::size_t n = y.size();
    long maxiter = 100000;
    std::vector<double> J(n, 0.0);
    // preliminary unweighted fit: only its Jacobian (the leverages) is used
    double bls = beta0;
    long it = 0;
    if (!gamma_lmfit(k, y, rho0, bls, std::vector<double>(n, 1.0), maxiter, it, J)) return false;
    double jj = 0.0;
    for (std::size_t i = 0; i < n; ++i) jj += J[i] * J[i];
    std::vector<double> adj(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double h = jj > 0.0 ? std::min(0.9999, J[i] * J[i] / jj) : 0.0;
        adj[i] = 1.0 / std::sqrt(1.0 - h);
    }
    double tiny = 0.0;
    if (n > 1) {
        double mu = 0.0;
        for (double v : y) mu += v;
        mu /= static_cast<double>(n);
        double ss = 0.0;
        for (double v : y) ss += (v - mu) * (v - mu);
        tiny = 1e-6 * std::sqrt(ss / static_cast<double>(n - 1));
    }
    if (tiny == 0.0) tiny = 1.0;
    double b = beta0;
    std::vector<double> radj(n), w(n), a(n);
    for (std::size_t i = 0; i < n; ++i) radj[i] = (y[i] - rho0 * gamma_pow(b, k[i])) * adj[i];
    while (maxiter > 0) {
        const double b0 = b;
        for (std::size_t i = 0; i < n; ++i) a[i] = std::fabs(radj[i]);
        std::sort(a.begin(), a.end());
        double med;
        if (n % 2 == 1) {
            med = a[n / 2];
        } else {
            const double lo = a[n / 2 - 1];
            const double hi = a[n / 2];
            med = lo + (hi - lo) / 2.0;
        }
        const double s = med / 0.6745;
        const double den = std::max(s, tiny) * 1.4;
        for (std::size_t i = 0; i < n; ++i) w[i] = 1.0 / (1.0 + std::fabs(radj[i] / den));
        long used = 0;
        if (!gamma_lmfit(k, y, rho0, b, w, maxiter, used, J)) return false;
        maxiter -= used;
        for (std::size_t i = 0; i < n; ++i) radj[i] = (y[i] - rho0 * gamma_pow(b, k[i])) * adj[i];
        if (std::fabs(b - b0) < kGammaSqrtEps * std::max(std::fabs(b), std::fabs(b0))) break;
    }
    gamma = b;
    return true;
}

/**
 * The lsqcurvefit fallback of trace_gamma.m: the unweighted fit of rho0*b^k on
 * [-1, 1] from beta0, by Levenberg-Marquardt steps projected onto the box,
 * run to the local minimum (relative step or change below 1e-14, at most 400
 * iterations). Inside the box |b^k| <= 1.
 */
inline double gamma_boxed_fit(const std::vector<int>& k, const std::vector<double>& y, double rho0,
                              double beta0) {
    const std::size_t n = y.size();
    const std::vector<double> sw(n, 1.0);
    std::vector<double> f(n, 0.0), fp(n, 0.0), r(n, 0.0), rold(n, 0.0), J(n, 0.0);
    double lam = 0.01;
    double b = beta0;
    double sse = gamma_residuals(k, y, rho0, b, sw, f, r);
    long it = 0;
    while (it < 400) {
        ++it;
        const double bold = b;
        const double sseold = sse;
        rold = r;
        double d = kGammaFdStep * b;
        if (d == 0.0) d = kGammaFdStep * (std::fabs(b) + (b == 0.0 ? 1.0 : 0.0));
        if (bold + d > 1.0) d = -d;
        const double bd = b + d;
        for (std::size_t i = 0; i < n; ++i) fp[i] = rho0 * gamma_pow(bd, k[i]);
        for (std::size_t i = 0; i < n; ++i) J[i] = (fp[i] - f[i]) / d;
        double jtj = 0.0;
        for (std::size_t i = 0; i < n; ++i) jtj += J[i] * J[i];
        double jr = 0.0;
        for (std::size_t i = 0; i < n; ++i) jr += J[i] * rold[i];
        bool stall = false;
        double step = 0.0;
        while (true) {
            step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
            b = std::min(1.0, std::max(-1.0, bold + step));
            step = b - bold;
            sse = gamma_residuals(k, y, rho0, b, sw, f, r);
            if (sse <= sseold) break;
            lam = 10.0 * lam;
            if (lam > 1e16) {
                stall = true;
                b = bold;
                step = 0.0;
                sse = gamma_residuals(k, y, rho0, b, sw, f, r);
                break;
            }
        }
        if (sse < sseold) lam = std::max(0.1 * lam, kGammaEps);
        if (std::fabs(step) < 1e-14 * (kGammaSqrtEps + std::fabs(b))) break;
        if (std::fabs(sse - sseold) <= 1e-14 * sse) break;
        if (stall) break;
    }
    return b;
}

}  // namespace detail

/**
 * @brief Autocorrelation decay rate of a trace: the gamma of the geometric
 *        model rho(k) = rho0 * gamma^k, with rho0 = (1 - 1/scv)/2 fixed by
 *        the second moment and gamma fitted as MATLAB's nlinfit does (robust
 *        'fair' weights, lsqcurvefit-style fallback on [-1, 1]).
 *
 * @param S     the trace
 * @param limit largest lag considered (default 1000, as trace_gamma.m)
 */
template <class T>
TraceGammaResult<T> trace_gamma(const std::vector<T>& S, long limit = 1000) {
    detail::require_nonempty(S, "trace_gamma");
    const long n = static_cast<long>(S.size());
    if (n < 4) throw InputError("trace_gamma: the fit needs at least four samples");

    const long maxlag = std::min<long>(limit, n - 2);
    std::vector<int> lags;
    for (long l = 1; l <= maxlag; ++l) lags.push_back(static_cast<int>(l));
    const std::vector<T> rho = trace_acf(S, lags);

    // rho0 uses the POPULATION scv, as both references do (they form
    // M2 - M1^2 explicitly rather than calling var).
    const T scv = trace_scv(S, false);
    if (scv == num_traits<T>::from_int(0))
        throw NumericError(ErrorKind{"Degenerate"}, "trace_gamma: the trace has zero scv, rho0 is undefined");
    TraceGammaResult<T> out;
    out.rho0 = num_traits<T>::from_rational(1, 2) *
               (num_traits<T>::from_int(1) - num_traits<T>::from_int(1) / scv);

    std::vector<double> rhod(rho.size());
    for (std::size_t i = 0; i < rho.size(); ++i) rhod[i] = num_traits<T>::to_double(rho[i]);
    const double rho0d = num_traits<T>::to_double(out.rho0);
    double g = 0.99;
    if (!detail::gamma_nlinfit_fair(lags, rhod, rho0d, 0.99, g))
        g = detail::gamma_boxed_fit(lags, rhod, rho0d, 0.99);
    out.gamma = num_traits<T>::from_double(g);

    out.residuals = num_traits<T>::from_int(0);
    for (std::size_t i = 0; i < rho.size(); ++i) {
        const T expected = out.rho0 * num_pow_int(out.gamma, static_cast<unsigned>(lags[i]));
        const T d = rho[i] - expected;
        out.residuals += d * d;
    }
    return out;
}

}  // namespace trace
}  // namespace line

#endif  // LINE_API_TRACE_TRACE_GAMMA_H

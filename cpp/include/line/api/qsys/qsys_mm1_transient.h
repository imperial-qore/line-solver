/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MM1_TRANSIENT_H
#define LINE_API_QSYS_QSYS_MM1_TRANSIENT_H

/**
 * @file
 * @ingroup api_qsys
 * Transient queue-length distribution of the M/M/1 queue.
 *
 * Port of matlab/src/api/qsys/qsys_mm1_transient.m together with its private
 * helpers matlab/src/api/qsys/private/qsys_transient_poiswin.m and
 * qsys_transient_lpois.m (native Python twin:
 * python/line_solver/api/qsys/transient.py). The M/M/1 queue started with N0
 * jobs: P(r, j) = P(N(t_r) = j | N(0) = N0), j = 0..nmax, the mean
 * EN(r) = E[N(t_r)] over ALL states and P0(r) = P(N(t_r) = 0), for any load.
 *
 * Methods:
 *  'uniformization'  Jensen's uniformization at rate lambda+mu with the closed
 *       form of the n-step probabilities of the uniformized chain (Rubino 2020,
 *       eqs. (4.1)-(4.6)), every term a product of two Poisson pmfs summed in
 *       the log domain with Loader's saddle-point pmf, over a Poisson window
 *       whose left-out mass is bounded rigorously, so every probability has
 *       absolute truncation error <= errBound (<= tol) and the mean
 *       <= errBoundMean (Rubino 2020 Secs. 2.2 and 4.1).
 *  'bessel'  the modified-Bessel form (Rubino 2020 eq. (3.3), the exponent of
 *       I_{j+1} corrected to (j-1)/2, for any N0), with exponentially scaled
 *       Bessel functions. errBound is the Chernoff bound on P(N(t) > J) plus
 *       the computed mass defect.
 *  'auto'  'uniformization' when (lambda+mu) t <= 1000, else 'bessel', per time.
 *
 * THE SCALED BESSEL FUNCTIONS. MATLAB reads besseli(k, z, 1) where it does not
 * underflow and continues it past that point with the ratios
 * r_k = I_{k+1}(z)/I_k(z) of the stable backward recurrence
 * r_{k-1} = 1/(2k/z + r_k). C++ has no exponentially scaled modified Bessel
 * function, so the port takes the ratios for every k, from the same recurrence
 * and the same starting value, and fixes the level by Neumann's identity
 * e^{-z} (I_0(z) + 2 sum_{k>=1} I_k(z)) = 1, a sum of positive terms (Miller's
 * normalization). That is the same function evaluated by a different
 * algorithm; it agrees with besseli to rounding and never overflows.
 *
 * ARITHMETIC: double only (log-gamma, log1p, expm1 and the Bessel ratios).
 *
 * References: G. Rubino, "Transient analysis of Markovian queueing systems: a
 * survey with focus on closed-forms and uniformization", Advanced Trends in
 * Queueing Theory 2, ISTE/Wiley, 2020; C. Loader, "Fast and accurate
 * computation of binomial probabilities", 2000.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

namespace detail {

constexpr double kTransientEps = 2.220446049250313e-16;  // MATLAB eps
constexpr double kTransientPi = 3.14159265358979323846;

/** log(n!) - log(sqrt(2 pi n) (n/e)^n) for an integer n >= 1. */
inline double transient_stirlerr(double n) {
    if (n <= 15.0) return std::lgamma(n + 1.0) - (n + 0.5) * std::log(n) + n - 0.5 * std::log(2.0 * kTransientPi);
    const double nn = n * n;
    const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260, S3 = 1.0 / 1680, S4 = 1.0 / 1188;
    return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}

/** Deviance k log(k/x) + x - k without cancellation. */
inline double transient_bd0(double k, double x) {
    if (std::fabs(k - x) < 0.1 * (k + x)) {
        double v = (k - x) / (k + x);
        double s = (k - x) * v;
        double ej = 2.0 * k * v;
        const double v2 = v * v;
        for (int jj = 1; jj <= 13; ++jj) {
            ej *= v2;
            s += ej / (2 * jj + 1);
        }
        return s;
    }
    return k * std::log(k / x) + x - k;
}

/**
 * Logarithm of the Poisson(x) pmf at the nonnegative integer k, by Loader's
 * saddle-point form (qsys_transient_lpois.m).
 */
inline double transient_lpois(double k, double x) {
    if (k <= 0.0) return -x;
    return -transient_stirlerr(k) - transient_bd0(k, x) - 0.5 * std::log(2.0 * kTransientPi * k);
}

/** Chernoff bound on P(X >= m) for m > x, or on P(X <= m) for m < x (poiswin_chernoff). */
inline double transient_poiswin_chernoff(double x, double m) {
    const double u = (m - x) / x;
    if (u <= -1.0) return std::exp(-x);
    return std::exp(-x * ((1.0 + u) * std::log1p(u) - u));
}

/** Poisson window of qsys_transient_poiswin.m. */
struct PoissonWindow {
    long nL = 0, nR = 0;
    std::vector<double> w;  ///< P(Poisson(x) = nL..nR)
    double bound = 0.0, left = 0.0, right = 0.0;
};

inline PoissonWindow transient_poiswin(double x, double tol) {
    PoissonWindow pw;
    if (x == 0.0) {
        pw.w.assign(1, 1.0);
        return pw;
    }
    const double a = 12.0 * std::sqrt(x) + 40.0;
    const long lo = static_cast<long>(std::max(0.0, std::floor(x - a)));
    const long hi = static_cast<long>(std::ceil(x + a));
    const std::size_t nw = static_cast<std::size_t>(hi - lo + 1);
    std::vector<double> w(nw);
    for (std::size_t k = 0; k < nw; ++k) {
        const double n = static_cast<double>(lo + static_cast<long>(k));
        w[k] = std::exp(-x + n * std::log(x) - std::lgamma(n + 1.0));
    }
    double left = lo > 0 ? transient_poiswin_chernoff(x, static_cast<double>(lo - 1)) : 0.0;
    double right = transient_poiswin_chernoff(x, static_cast<double>(hi + 1));
    std::vector<double> cl(nw), cr(nw);
    double acc = 0.0;
    for (std::size_t k = 0; k < nw; ++k) cl[k] = (acc += w[k]);
    acc = 0.0;
    for (std::size_t k = 0; k < nw; ++k) cr[k] = (acc += w[nw - 1 - k]);
    std::size_t kL = 0, kR = 0;
    for (std::size_t k = 0; k < nw; ++k)
        if (cl[k] <= tol / 4) ++kL;
    for (std::size_t k = 0; k < nw; ++k)
        if (cr[k] <= tol / 4) ++kR;
    kL = std::min(kL, nw - 1);
    kR = std::min(kR, nw - 1 - kL);
    if (kL > 0) left += cl[kL - 1];
    if (kR > 0) right += cr[kR - 1];
    pw.w.assign(w.begin() + static_cast<std::ptrdiff_t>(kL), w.end() - static_cast<std::ptrdiff_t>(kR));
    pw.nL = lo + static_cast<long>(kL);
    pw.nR = hi - static_cast<long>(kR);
    pw.left = left;
    pw.right = right;
    pw.bound = left + right;
    return pw;
}

/** Running log-sum-exp, s[k] = log sum_{m<=k} exp(a[m]). */
inline std::vector<double> transient_logcumsumexp(const std::vector<double>& a) {
    std::vector<double> s = a;
    for (std::size_t k = 1; k < a.size(); ++k) {
        const double hi = std::max(s[k - 1], a[k]);
        if (hi == -std::numeric_limits<double>::infinity())
            s[k] = hi;
        else
            s[k] = hi + std::log1p(std::exp(-std::fabs(s[k - 1] - a[k])));
    }
    return s;
}

/** Chernoff upper-tail bound exp(-x h((m-x)/x)) (mm1t_chernoff_upper). */
inline double transient_chernoff_upper(double x, double m) {
    const double u = (m - x) / x;
    return std::exp(-x * ((1.0 + u) * std::log1p(u) - u));
}

/**
 * log(exp(-z) I_k(z)), k = 0..kmax: ratios r_k = I_{k+1}/I_k from the backward
 * recurrence r_{k-1} = 1/(2k/z + r_k), started as mm1t_log_ive starts it, and
 * the level from e^{-z}(I_0 + 2 sum_{k>=1} I_k) = 1 (see the file header).
 */
inline std::vector<double> transient_log_ive(std::size_t kmax, double z) {
    const double ksd = std::max(static_cast<double>(kmax), std::ceil(z + 40.0 * std::sqrt(z))) + 60.0;
    const std::size_t ks = static_cast<std::size_t>(ksd);
    std::vector<double> rr(ks + 1);  // rr[k] = r_k
    const double k1 = static_cast<double>(ks + 1);
    rr[ks] = z / (k1 + std::sqrt(k1 * k1 + z * z));
    for (std::size_t kk = ks; kk >= 1; --kk) rr[kk - 1] = 1.0 / (2.0 * static_cast<double>(kk) / z + rr[kk]);
    // cumulative log ratios c[k] = log(I_k/I_0), and the Neumann sum. The
    // running sum reaches magnitudes of k^2/(2z), so it is compensated (Kahan):
    // a plain sum loses ~1e-12 relative on the bulk of a z ~ 4000 window, which
    // shows in the mean at the 1e-9 level.
    std::vector<double> c(ks + 1, 0.0);
    double acc = 0.0, comp = 0.0;
    for (std::size_t k = 1; k <= ks; ++k) {
        const double y = std::log(rr[k - 1]) - comp;
        const double tt = acc + y;
        comp = (tt - acc) - y;
        acc = tt;
        c[k] = acc;
    }
    double s = 0.0;
    for (std::size_t k = ks; k >= 1; --k) s += std::exp(c[k]);  // smallest first
    const double l0 = -std::log1p(2.0 * s);
    std::vector<double> out(kmax + 1);
    for (std::size_t k = 0; k <= kmax; ++k) out[k] = l0 + c[k];
    return out;
}

/** Per-time result of one method: the full row, its bounds and its window. */
struct Mm1TransientRow {
    std::vector<double> full;
    double bound = 0.0, errmean = 0.0;
    double nL = std::numeric_limits<double>::quiet_NaN(), nR = std::numeric_limits<double>::quiet_NaN();
};

/** Poisson-weighted n-step row w_n (U^n)(i, 0..i+n) of the uniformized chain (mm1t_row). */
inline std::vector<double> mm1t_row(long n, long i, double a, double b, double logrho) {
    std::vector<double> row(static_cast<std::size_t>(i + n + 1), 0.0);
    const long vmax = std::min(n, (n + i) / 2);
    const std::size_t nvv = static_cast<std::size_t>(vmax + 1);
    std::vector<double> keep(nvv, 1.0);
    // index q <-> v = vmax - q (decreasing number of down steps)
    if (vmax >= i + 1) {
        double logr0 = 0.0;
        for (long l = 0; l <= i; ++l)
            logr0 += std::log1p(static_cast<double>(2 * vmax - n - 1 - 2 * l) /
                                static_cast<double>(n - vmax + 1 + l));
        const long nv = vmax - i;  // entries v = vmax..i+1
        double logr = logr0;
        keep[0] = -std::expm1(std::min(logr, 0.0));
        for (long q = 1; q < nv; ++q) {
            const double vv = static_cast<double>(vmax - (q - 1));
            logr += std::log1p(-static_cast<double>(i + 1) / vv) +
                    std::log1p(-static_cast<double>(i + 1) / (static_cast<double>(n) - vv + static_cast<double>(i) + 2.0));
            keep[static_cast<std::size_t>(q)] = -std::expm1(std::min(logr, 0.0));
        }
    }
    for (std::size_t q = 0; q < nvv; ++q) {
        const long v = vmax - static_cast<long>(q);
        const long u = n - v;
        const long j = i + n - 2 * v;
        const double kval = std::exp(transient_lpois(static_cast<double>(u), a) +
                                     transient_lpois(static_cast<double>(v), b)) * keep[q];
        row[static_cast<std::size_t>(j)] += kval;
    }
    if (n >= i + 1) {
        const long kmax = (n - i - 1) / 2;
        std::vector<double> logphi(static_cast<std::size_t>(kmax + 1));
        for (long k = 0; k <= kmax; ++k)
            logphi[static_cast<std::size_t>(k)] = std::log(static_cast<double>(n + 1 - 2 * k)) +
                                                  transient_lpois(static_cast<double>(k), a) +
                                                  transient_lpois(static_cast<double>(n + 1 - k), b) - std::log(b);
        const std::vector<double> logS = transient_logcumsumexp(logphi);
        for (long jj = 0; jj <= n - i - 1; ++jj) {
            const long kk = (n - i - 1 - jj) / 2;
            row[static_cast<std::size_t>(jj)] +=
                std::exp(static_cast<double>(jj) * logrho + logS[static_cast<std::size_t>(kk)]);
        }
    }
    return row;
}

inline Mm1TransientRow mm1t_uniformization(double lam, double mu, long i, double t, double tol) {
    const double x = (lam + mu) * t;
    const PoissonWindow pw = transient_poiswin(x, tol);
    Mm1TransientRow out;
    out.full.assign(static_cast<std::size_t>(i + pw.nR + 1), 0.0);
    const double a = lam * t, b = mu * t, logrho = std::log(lam / mu);
    for (long n = pw.nL; n <= pw.nR; ++n) {
        const std::vector<double> row = mm1t_row(n, i, a, b, logrho);
        for (std::size_t k = 0; k < row.size(); ++k) out.full[k] += row[k];
    }
    out.bound = pw.bound;
    out.errmean = static_cast<double>(i + pw.nL) * pw.left + static_cast<double>(i) * pw.right +
                  x * (pw.w.back() + pw.right);
    out.nL = static_cast<double>(pw.nL);
    out.nR = static_cast<double>(pw.nR);
    return out;
}

inline Mm1TransientRow mm1t_bessel(double lam, double mu, long i, double t) {
    const double rho = lam / mu, logrho = std::log(rho);
    const double z = 2.0 * t * std::sqrt(lam * mu);
    const double delta = (std::sqrt(mu) - std::sqrt(lam)) * (std::sqrt(mu) - std::sqrt(lam));
    // N(t) <= N(0) + A(t), A(t) ~ Poisson(lam t): truncate the states at J
    const long J = i + static_cast<long>(std::ceil(lam * t + 12.0 * std::sqrt(lam * t) + 40.0));
    double bound = transient_chernoff_upper(lam * t, static_cast<double>(J - i + 1));
    std::size_t kmax = static_cast<std::size_t>(J + i + 2) +
                       static_cast<std::size_t>(std::ceil(12.0 * std::sqrt(z) + 40.0));
    std::vector<double> logI, logterm;
    while (true) {
        logI = transient_log_ive(kmax, z);
        logterm.assign(kmax + 1, 0.0);
        double mx = -std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k <= kmax; ++k) {
            logterm[k] = -0.5 * static_cast<double>(k) * logrho + logI[k] - delta * t;
            mx = std::max(mx, logterm[k]);
        }
        const bool tailok = logterm[kmax] < mx + std::log(kTransientEps) - 60.0 && logterm[kmax] <= logterm[kmax - 1];
        if (tailok || !std::isfinite(logterm[kmax])) break;
        kmax *= 2;
    }
    // logT[m] = log sum_{k >= m} exp(logterm[k])
    std::vector<double> rev(logterm.rbegin(), logterm.rend());
    const std::vector<double> cs = transient_logcumsumexp(rev);
    std::vector<double> logT(cs.rbegin(), cs.rend());
    Mm1TransientRow out;
    out.full.assign(static_cast<std::size_t>(J + 1), 0.0);
    double sum = 0.0;
    for (long j = 0; j <= J; ++j) {
        const long d = j > i ? j - i : i - j;
        const double t1 = std::exp(0.5 * static_cast<double>(j - i) * logrho + logI[static_cast<std::size_t>(d)] - delta * t);
        const double t2 = std::exp(0.5 * static_cast<double>(j - i - 1) * logrho +
                                   logI[static_cast<std::size_t>(j + i + 1)] - delta * t);
        const double t3 = (1.0 - rho) * std::exp(static_cast<double>(j) * logrho + logT[static_cast<std::size_t>(j + i + 2)]);
        out.full[static_cast<std::size_t>(j)] = std::max(t1 + t2 + t3, 0.0);
        sum += out.full[static_cast<std::size_t>(j)];
    }
    const double defect = std::fabs(1.0 - sum);
    out.errmean = static_cast<double>(J) * defect + lam * t * bound;
    out.bound = std::max(bound, defect);
    return out;
}

inline void transient_arg_error(const char* fn, const std::string& msg) {
    throw InputError(ErrorKind{"Argument"}, std::string(fn) + ": " + msg);
}

inline bool transient_is_int(double v) { return std::isfinite(v) && v == std::round(v); }

}  // namespace detail

/** Return value of qsys_mm1_transient: [P, EN, P0, res]. */
struct Mm1TransientResult {
    Matrix<double> P;                ///< (nt x nmax+1) probabilities
    std::vector<double> EN;          ///< (nt) mean over all states
    std::vector<double> P0;          ///< (nt) empty probability
    double rho = 0.0;
    long nmax = 0;
    double tol = 0.0;
    std::vector<std::string> method; ///< per time: 'uniformization', 'bessel' or 'exact'
    std::vector<double> errBound, errBoundMean, tailMass;
    Matrix<double> window;           ///< (nt x 2) [nL nR], NaN for 'bessel'
};

/**
 * @brief Transient distribution of the M/M/1 queue (Rubino 2020).
 *
 * @param lambda arrival rate, finite and positive
 * @param mu     service rate, finite and positive
 * @param n0     initial number in system, integer >= 0
 * @param t      times, finite and >= 0 (t = 0 returns the initial condition)
 * @param nmax   last state reported; NaN for the smallest index beyond which the
 *               mass is <= tol at every requested time
 * @param tol    truncation tolerance in (0, 1)
 * @param method_in 'auto', 'uniformization' or 'bessel'
 */
inline Mm1TransientResult qsys_mm1_transient(double lambda, double mu, double n0, const std::vector<double>& t,
                                             double nmax = std::numeric_limits<double>::quiet_NaN(),
                                             double tol = 1e-14, const std::string& method_in = "auto") {
    using namespace detail;
    const char* fn = "qsys_mm1_transient";
    if (!std::isfinite(lambda) || lambda <= 0) transient_arg_error(fn, "lambda must be finite and positive");
    if (!std::isfinite(mu) || mu <= 0) transient_arg_error(fn, "mu must be finite and positive");
    if (!transient_is_int(n0) || n0 < 0) transient_arg_error(fn, "n0 must be an integer >= 0");
    if (t.empty()) transient_arg_error(fn, "t must be a nonempty vector of finite nonnegative times");
    for (double tv : t)
        if (!std::isfinite(tv) || tv < 0)
            transient_arg_error(fn, "t must be a nonempty vector of finite nonnegative times");
    if (!std::isfinite(tol) || tol <= 0 || tol >= 1) transient_arg_error(fn, "tol must lie in (0, 1)");
    std::string method = method_in;
    std::transform(method.begin(), method.end(), method.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (method != "auto" && method != "uniformization" && method != "bessel")
        transient_arg_error(fn, "method must be 'auto', 'uniformization' or 'bessel'");
    const long i = static_cast<long>(n0);
    const std::size_t nt = t.size();

    Mm1TransientResult res;
    res.rho = lambda / mu;
    res.tol = tol;
    res.method.assign(nt, "");
    res.errBound.assign(nt, 0.0);
    res.errBoundMean.assign(nt, 0.0);
    res.window = Matrix<double>(nt, 2, std::numeric_limits<double>::quiet_NaN());
    std::vector<std::vector<double> > fulls(nt);
    for (std::size_t r = 0; r < nt; ++r) {
        if (t[r] == 0.0) {
            fulls[r].assign(static_cast<std::size_t>(i + 1), 0.0);
            fulls[r][static_cast<std::size_t>(i)] = 1.0;
            res.method[r] = "exact";
            res.window(r, 0) = 0.0;
            res.window(r, 1) = 0.0;
            continue;
        }
        const double x = (lambda + mu) * t[r];
        std::string m = method;
        if (m == "auto") m = x <= 1000.0 ? "uniformization" : "bessel";
        const Mm1TransientRow row = m == "uniformization" ? mm1t_uniformization(lambda, mu, i, t[r], tol)
                                                          : mm1t_bessel(lambda, mu, i, t[r]);
        fulls[r] = row.full;
        res.errBound[r] = row.bound;
        res.errBoundMean[r] = row.errmean;
        res.window(r, 0) = row.nL;
        res.window(r, 1) = row.nR;
        res.method[r] = m;
    }
    // assemble, compute the mean over all states, then cut at nmax
    std::size_t width = 0;
    for (const auto& f : fulls) width = std::max(width, f.size());
    const std::size_t Jall = width - 1;
    Matrix<double> F(nt, Jall + 1, 0.0);
    for (std::size_t r = 0; r < nt; ++r)
        for (std::size_t j = 0; j < fulls[r].size(); ++j) F(r, j) = fulls[r][j];
    res.EN.assign(nt, 0.0);
    for (std::size_t r = 0; r < nt; ++r)
        for (std::size_t j = 0; j <= Jall; ++j) res.EN[r] += F(r, j) * static_cast<double>(j);
    Matrix<double> tails(nt, Jall + 1, 0.0);  // tails(r, m) = sum_{j >= m}
    for (std::size_t r = 0; r < nt; ++r) {
        double acc = 0.0;
        for (std::size_t j = Jall + 1; j-- > 0;) tails(r, j) = (acc += F(r, j));
    }
    std::size_t nm = 0;
    if (std::isnan(nmax)) {
        bool found = false;
        for (std::size_t j = Jall + 1; j-- > 0 && !found;) {
            double mx = 0.0;
            for (std::size_t r = 0; r < nt; ++r) mx = std::max(mx, tails(r, j));
            if (mx > tol) {
                nm = j;
                found = true;
            }
        }
        if (!found) nm = 0;
    } else {
        if (!transient_is_int(nmax) || nmax < 0) transient_arg_error(fn, "nmax must be an integer >= 0");
        nm = static_cast<std::size_t>(nmax);
    }
    res.tailMass.assign(nt, 0.0);
    res.P = Matrix<double>(nt, nm + 1, 0.0);
    for (std::size_t r = 0; r < nt; ++r)
        for (std::size_t j = 0; j <= std::min(nm, Jall); ++j) res.P(r, j) = F(r, j);
    if (nm + 1 <= Jall)
        for (std::size_t r = 0; r < nt; ++r) res.tailMass[r] = tails(r, nm + 1);
    res.P0.assign(nt, 0.0);
    for (std::size_t r = 0; r < nt; ++r) res.P0[r] = res.P(r, 0);
    res.nmax = static_cast<long>(nm);
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MM1_TRANSIENT_H

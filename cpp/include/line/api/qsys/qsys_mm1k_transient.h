/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_QSYS_QSYS_MM1K_TRANSIENT_H
#define LINE_API_QSYS_QSYS_MM1K_TRANSIENT_H

/**
 * @file
 * @ingroup api_qsys
 * Transient queue-length distribution of the M/M/1/K queue.
 *
 * Port of matlab/src/api/qsys/qsys_mm1k_transient.m (native Python twin:
 * python/line_solver/api/qsys/transient.py). K counts the job in service; the
 * queue starts with N0 jobs and P(r, j) = P(N(t_r) = j | N(0) = N0),
 * j = 0..K, for any load rho = lambda/mu. P(:, K) is the time-t blocking
 * probability seen by a Poisson arrival and tends to the stationary loss
 * probability of qsys_mm1k_loss; res.pi is the stationary law.
 *
 * Methods:
 *  'spectral'  the eigen-expansion of Takacs, as given in Rubino 2020 eqs.
 *       (3.5)-(3.6), for any N0 = i:
 *         P_ij(t) = pi_j + 2/(K+1) rho^{(j-i)/2} sum_{h=1}^{K}
 *                   e^{g_h t} w_h(i) w_h(j)/(1 + rho - 2 sqrt(rho) cos th_h),
 *         th_h = h pi/(K+1), g_h = -(lambda+mu) + 2 sqrt(lambda mu) cos th_h,
 *         w_h(j) = sqrt(rho) sin((j+1) th_h) - sin(j th_h),
 *       valid for rho = 1 as well. kappa bounds the amplification of the
 *       rho^{(j-i)/2} prefactors; the absolute error is about kappa*eps.
 *  'uniformization'  Jensen's method on the K+1 states at rate lambda+mu
 *       (Rubino 2020 Sec. 2.2; Rubino-Krinik 2021 Sec. 2) with a rigorously
 *       bounded Poisson window: absolute error <= errBound (<= tol).
 *  'auto'  'spectral' when kappa*eps <= tol, else 'uniformization'.
 *
 * ARITHMETIC: double only.
 *
 * References: G. Rubino, "Transient analysis of Markovian queueing systems: a
 * survey with focus on closed-forms and uniformization", Advanced Trends in
 * Queueing Theory 2, ISTE/Wiley, 2020; L. Takacs, Introduction to the Theory
 * of Queues, Oxford University Press, 1962.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "line/api/qsys/qsys_mm1_transient.h"
#include "line/util/error.h"
#include "line/util/matrix.h"

namespace line {
namespace qsys {

/** Return value of qsys_mm1k_transient: [P, EN, P0, res]. */
struct Mm1kTransientResult {
    Matrix<double> P;          ///< (nt x K+1) probabilities
    std::vector<double> EN;    ///< (nt) mean number in system
    std::vector<double> P0;    ///< (nt) empty probability
    double rho = 0.0;
    std::string method;        ///< 'spectral' or 'uniformization'
    double kappa = 0.0;
    std::vector<double> errBound;  ///< per time
    std::vector<double> pi;    ///< (K+1) stationary law
    double tol = 0.0;
};

/**
 * @brief Transient distribution of the M/M/1/K queue (Takacs; Rubino 2020).
 *
 * @param lambda arrival rate, finite and positive
 * @param mu     service rate, finite and positive
 * @param K      capacity, integer >= 1
 * @param n0     initial number in system, integer in [0, K]
 * @param t      times, finite and >= 0
 * @param tol    tolerance in (0, 1)
 * @param method_in 'auto', 'spectral' or 'uniformization'
 */
inline Mm1kTransientResult qsys_mm1k_transient(double lambda, double mu, double K, double n0,
                                               const std::vector<double>& t, double tol = 1e-14,
                                               const std::string& method_in = "auto") {
    using namespace detail;
    const char* fn = "qsys_mm1k_transient";
    if (!std::isfinite(lambda) || lambda <= 0) transient_arg_error(fn, "lambda must be finite and positive");
    if (!std::isfinite(mu) || mu <= 0) transient_arg_error(fn, "mu must be finite and positive");
    if (!transient_is_int(K) || K < 1) transient_arg_error(fn, "K must be an integer >= 1");
    if (!transient_is_int(n0) || n0 < 0) transient_arg_error(fn, "n0 must be an integer >= 0");
    if (n0 > K) transient_arg_error(fn, "n0 must not exceed K");
    if (t.empty()) transient_arg_error(fn, "t must be a nonempty vector of finite nonnegative times");
    for (double tv : t)
        if (!std::isfinite(tv) || tv < 0)
            transient_arg_error(fn, "t must be a nonempty vector of finite nonnegative times");
    if (!std::isfinite(tol) || tol <= 0 || tol >= 1) transient_arg_error(fn, "tol must lie in (0, 1)");
    std::string method = method_in;
    std::transform(method.begin(), method.end(), method.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (method != "auto" && method != "spectral" && method != "uniformization")
        transient_arg_error(fn, "method must be 'auto', 'spectral' or 'uniformization'");
    const std::size_t Kn = static_cast<std::size_t>(K);
    const std::size_t i = static_cast<std::size_t>(n0);
    const std::size_t nt = t.size();
    const double rho = lambda / mu, sr = std::sqrt(rho), logrho = std::log(rho);

    Mm1kTransientResult res;
    res.rho = rho;
    res.tol = tol;
    // stationary law (the t -> inf limit), in the log domain
    res.pi.assign(Kn + 1, 0.0);
    if (rho == 1.0) {
        for (double& v : res.pi) v = 1.0 / static_cast<double>(Kn + 1);
    } else {
        double emax = -std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j <= Kn; ++j) emax = std::max(emax, static_cast<double>(j) * logrho);
        double s = 0.0;
        for (std::size_t j = 0; j <= Kn; ++j) s += (res.pi[j] = std::exp(static_cast<double>(j) * logrho - emax));
        for (double& v : res.pi) v /= s;
    }
    std::vector<double> th(Kn), den(Kn);
    for (std::size_t h = 0; h < Kn; ++h) {
        th[h] = static_cast<double>(h + 1) * kTransientPi / static_cast<double>(Kn + 1);
        den[h] = 1.0 + rho - 2.0 * sr * std::cos(th[h]);
    }
    double A = 0.0;
    for (std::size_t j = 0; j <= Kn; ++j)
        A = std::max(A, std::exp(0.5 * (static_cast<double>(j) - static_cast<double>(i)) * logrho));
    double ksum = 0.0;
    for (std::size_t h = 0; h < Kn; ++h)
        ksum += 2.0 * (1.0 + sr) * (1.0 + sr) / (static_cast<double>(Kn + 1) * den[h]);
    res.kappa = A * ksum + 1.0;
    if (method == "auto") method = res.kappa * kTransientEps <= tol ? "spectral" : "uniformization";
    res.method = method;
    res.P = Matrix<double>(nt, Kn + 1, 0.0);
    res.errBound.assign(nt, 0.0);
    if (method == "spectral") {
        std::vector<double> g(Kn);
        for (std::size_t h = 0; h < Kn; ++h) g[h] = -(lambda + mu) + 2.0 * std::sqrt(lambda * mu) * std::cos(th[h]);
        Matrix<double> W(Kn + 1, Kn, 0.0);
        for (std::size_t j = 0; j <= Kn; ++j)
            for (std::size_t h = 0; h < Kn; ++h)
                W(j, h) = sr * std::sin(static_cast<double>(j + 1) * th[h]) - std::sin(static_cast<double>(j) * th[h]);
        std::vector<double> pref(Kn + 1), coef(Kn);
        for (std::size_t j = 0; j <= Kn; ++j)
            pref[j] = std::exp(0.5 * (static_cast<double>(j) - static_cast<double>(i)) * logrho);
        for (std::size_t h = 0; h < Kn; ++h) coef[h] = W(i, h) / den[h];
        for (std::size_t r = 0; r < nt; ++r) {
            std::vector<double> e(Kn);
            for (std::size_t h = 0; h < Kn; ++h) e[h] = std::exp(g[h] * t[r]) * coef[h];
            for (std::size_t j = 0; j <= Kn; ++j) {
                double s = 0.0;
                for (std::size_t h = 0; h < Kn; ++h) s += W(j, h) * e[h];
                res.P(r, j) = res.pi[j] + 2.0 / static_cast<double>(Kn + 1) * pref[j] * s;
            }
            res.errBound[r] = res.kappa * kTransientEps;
        }
    } else {
        const double Lam = lambda + mu, p = lambda / Lam, q = mu / Lam;
        std::vector<PoissonWindow> ws(nt);
        long nRmax = 0;
        for (std::size_t r = 0; r < nt; ++r) {
            ws[r] = transient_poiswin(Lam * t[r], tol);
            res.errBound[r] = ws[r].bound;
            nRmax = std::max(nRmax, ws[r].nR);
        }
        std::vector<double> v(Kn + 1, 0.0), vn(Kn + 1, 0.0);
        v[i] = 1.0;
        for (long n = 0; n <= nRmax; ++n) {
            for (std::size_t r = 0; r < nt; ++r)
                if (n >= ws[r].nL && n <= ws[r].nR) {
                    const double wn = ws[r].w[static_cast<std::size_t>(n - ws[r].nL)];
                    for (std::size_t j = 0; j <= Kn; ++j) res.P(r, j) += wn * v[j];
                }
            if (n < nRmax) {
                vn[0] = q * v[0] + q * v[1];
                for (std::size_t j = 1; j < Kn; ++j) vn[j] = p * v[j - 1] + q * v[j + 1];
                vn[Kn] = p * v[Kn - 1] + p * v[Kn];
                v.swap(vn);
            }
        }
    }
    res.EN.assign(nt, 0.0);
    res.P0.assign(nt, 0.0);
    for (std::size_t r = 0; r < nt; ++r) {
        for (std::size_t j = 0; j <= Kn; ++j) res.EN[r] += res.P(r, j) * static_cast<double>(j);
        res.P0[r] = res.P(r, 0);
    }
    return res;
}

}  // namespace qsys
}  // namespace line

#endif  // LINE_API_QSYS_QSYS_MM1K_TRANSIENT_H

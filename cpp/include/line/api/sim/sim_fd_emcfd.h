/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
#ifndef LINE_API_SIM_SIM_FD_EMCFD_H
#define LINE_API_SIM_SIM_FD_EMCFD_H

/**
 * @file
 * @ingroup api_sim
 * Gradient of a noisy function by central differences with a tuned step.
 *
 * Port of matlab/src/api/sim/sim_fd_emcfd.m and sim_fd_emcfd_pilot_deltas.m
 * (JAR jline.api.sim.SimFdEmcfd, Python line_solver.api.sim.fdtune): the
 * Estimation-Minimization Central Finite-Difference (EM-CFD) scheme of Li and
 * Lam (2020).
 *
 * THE STEP IS NOT GUESSED, IT IS ESTIMATED. The MSE of the central difference
 * averaged over n2 pairs at step d is B^2 d^4 + sigma^2/(2 n2 d^2), with
 * B = f'''(x0)/6 and sigma^2 = Var fhat(x0), minimized at
 * d* = (sigma^2/(4 n2 B^2))^(1/6). The E-stage spends n1 = max(3, floor(lambda n))
 * pairs at varied pilot steps and regresses the differences on 2d and 2d^3
 * (Li and Lam, eq. (2)) to estimate B; sigma^2 comes from the regression
 * residuals. The M-stage runs the remaining n2 = n - n1 pairs at d* and returns
 * their average quotient. A vector output shares one step,
 * d*^6 = sum_j w_j sigma_j^2 / (4 n2 sum_j w_j B_j^2), with default weights
 * 1/fbar_j^2 (zero where the pilot mean fbar_j vanishes).
 *
 * The pilot steps are the stratified half-normal quantiles
 * s n1^(-1/10) Phi^{-1}(1/2 + (i - 1/2)/(2 n1)) rather than the paper's i.i.d.
 * normal draw: the same moments, and the same steps in all four codebases.
 *
 * Reference: H. Li, H. Lam (2020). Optimally tuning finite-difference
 * estimators. Proceedings of the 2020 Winter Simulation Conference, 457-468.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "line/api/sim/sim_dist.h"
#include "line/util/error.h"

namespace line {
namespace sim {

/** Options of sim_fd_emcfd, with the reference defaults. */
struct SimFdEmcfdOptions {
    double lambda = 0.2;        ///< E-stage allocation ratio in (0,1)
    double pilot_scale = 0.1;   ///< standard deviation of the pilot step law
    double min_step = 0.0;      ///< lower bound on every step used
    double max_step = std::numeric_limits<double>::infinity();  ///< upper bound
    std::vector<double> weights;  ///< per-component weights; empty = default
};

/** Result of sim_fd_emcfd. */
struct SimFdEmcfdResult {
    std::vector<double> grad;         ///< gradient estimate per component
    std::vector<double> stderr_;      ///< standard error of grad
    double delta = 0.0;               ///< M-stage step
    std::vector<double> B;            ///< E-stage estimate of f'''/6
    std::vector<double> sigma2;       ///< E-stage noise variance estimate
    std::vector<double> pilot_grad;   ///< E-stage regression slope
    std::vector<double> pilot_deltas; ///< E-stage steps
    std::vector<double> weights;      ///< weights of the step criterion
    std::size_t n1 = 0, n2 = 0, nevals = 0;
};

/**
 * The E-stage perturbation sizes, clipped to `max_step`.
 *
 * @param n1          number of pilot pairs
 * @param pilot_scale standard deviation of the pilot step law
 * @param max_step    upper bound on the steps
 */
inline std::vector<double> sim_fd_emcfd_pilot_deltas(
        std::size_t n1, double pilot_scale,
        double max_step = std::numeric_limits<double>::infinity()) {
    std::vector<double> d(n1);
    const double scale = pilot_scale * std::pow(static_cast<double>(n1), -0.1);
    for (std::size_t i = 1; i <= n1; ++i) {
        const double q = sim_norminv(0.5 + 0.5 * (static_cast<double>(i) - 0.5) / static_cast<double>(n1));
        d[i - 1] = std::min(scale * q, max_step);
    }
    return d;
}

/**
 * EM-CFD gradient estimate.
 *
 * `fhat(x, k)` returns a noisy, unbiased estimate of f(x), one entry per
 * component; k in 1..n is the replication index, which a simulation caller maps
 * to a seed. Both evaluations of pair k receive the same k, so a caller may pair
 * them with common random numbers; distinct pairs must be independent.
 *
 * @param fhat noisy evaluator
 * @param x0   point at which the derivative is wanted
 * @param n    total number of differencing pairs (2n calls), at least 4
 * @param o    options
 */
inline SimFdEmcfdResult sim_fd_emcfd(
        const std::function<std::vector<double>(double, std::size_t)>& fhat,
        double x0, std::size_t n, const SimFdEmcfdOptions& o = SimFdEmcfdOptions()) {
    if (n < 4)
        throw InputError("sim_fd_emcfd needs at least 4 differencing pairs, got " + std::to_string(n) + ".");
    if (!(o.lambda > 0.0 && o.lambda < 1.0))
        throw InputError("sim_fd_emcfd: the allocation ratio lambda must lie in (0,1).");
    if (!(o.pilot_scale > 0.0) || !std::isfinite(o.pilot_scale))
        throw InputError("sim_fd_emcfd: the pilot scale must be a positive finite number.");
    if (!(o.min_step >= 0.0) || !(o.max_step > 0.0) || o.min_step > o.max_step)
        throw InputError("sim_fd_emcfd: the step bounds must satisfy 0 <= min_step <= max_step, max_step > 0.");
    const std::size_t n1 = std::max<std::size_t>(
        3, static_cast<std::size_t>(std::floor(o.lambda * static_cast<double>(n))));
    if (n1 >= n)
        throw InputError("sim_fd_emcfd: the E-stage (" + std::to_string(n1) +
                         " pairs) leaves no pair for the M-stage; increase n.");
    const std::size_t n2 = n - n1;

    auto checked = [&](const std::vector<double>& v, std::size_t m) {
        if (v.size() != m)
            throw InputError("sim_fd_emcfd: the evaluator returned " + std::to_string(v.size()) +
                             " components where " + std::to_string(m) + " were expected.");
    };

    // ---- E-stage --------------------------------------------------------
    const std::vector<double> d = sim_fd_emcfd_pilot_deltas(n1, o.pilot_scale, o.max_step);
    std::size_t m = 0;
    std::vector<std::vector<double>> Y(n1);
    std::vector<double> fsum;
    for (std::size_t i = 0; i < n1; ++i) {
        const std::vector<double> fp = fhat(x0 + d[i], i + 1);
        const std::vector<double> fm = fhat(x0 - d[i], i + 1);
        if (i == 0) {
            m = fp.size();
            fsum.assign(m, 0.0);
        }
        checked(fp, m);
        checked(fm, m);
        Y[i].resize(m);
        for (std::size_t j = 0; j < m; ++j) {
            Y[i][j] = fp[j] - fm[j];
            fsum[j] += fp[j] + fm[j];
        }
    }
    double s2 = 0.0, s4 = 0.0, s6 = 0.0, dmax = 0.0;
    for (std::size_t i = 0; i < n1; ++i) {
        const double d2 = d[i] * d[i];
        s2 += d2;
        s4 += d2 * d2;
        s6 += d2 * d2 * d2;
        dmax = std::max(dmax, d[i]);
    }
    const double det = s2 * s6 - s4 * s4;
    if (!(det > 0.0)) throw InputError("sim_fd_emcfd: the pilot steps are degenerate; increase pilot_scale.");

    SimFdEmcfdResult out;
    out.B.assign(m, 0.0);
    out.pilot_grad.assign(m, 0.0);
    out.sigma2.assign(m, 0.0);
    std::vector<double> fbar(m, 0.0);
    for (std::size_t j = 0; j < m; ++j) {
        double s1y = 0.0, s3y = 0.0;
        for (std::size_t i = 0; i < n1; ++i) {
            s1y += d[i] * Y[i][j];
            s3y += d[i] * d[i] * d[i] * Y[i][j];
        }
        out.B[j] = (s2 * s3y - s4 * s1y) / (2.0 * det);
        out.pilot_grad[j] = (s6 * s1y - s4 * s3y) / (2.0 * det);
        double ss = 0.0;
        for (std::size_t i = 0; i < n1; ++i) {
            const double res = Y[i][j] - 2.0 * d[i] * out.pilot_grad[j] - 2.0 * d[i] * d[i] * d[i] * out.B[j];
            ss += res * res;
        }
        // Var(y) -> 2 sigma^2 as d -> 0, and the fit spends two degrees of freedom.
        out.sigma2[j] = ss / static_cast<double>(n1 - 2) / 2.0;
        fbar[j] = fsum[j] / (2.0 * static_cast<double>(n1));
    }

    out.weights.assign(m, 0.0);
    if (o.weights.empty()) {
        bool any = false;
        for (std::size_t j = 0; j < m; ++j)
            if (std::fabs(fbar[j]) > 0.0) {
                out.weights[j] = 1.0 / (fbar[j] * fbar[j]);
                any = true;
            }
        if (!any) std::fill(out.weights.begin(), out.weights.end(), 1.0);
    } else {
        if (o.weights.size() != m)
            throw InputError("sim_fd_emcfd: the weights must be " + std::to_string(m) + " finite non-negative values.");
        for (std::size_t j = 0; j < m; ++j) {
            if (!(o.weights[j] >= 0.0) || !std::isfinite(o.weights[j]))
                throw InputError("sim_fd_emcfd: the weights must be " + std::to_string(m) +
                                 " finite non-negative values.");
            out.weights[j] = o.weights[j];
        }
    }

    double num = 0.0, den = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
        num += out.weights[j] * out.sigma2[j];
        den += out.weights[j] * out.B[j] * out.B[j];
    }
    double delta;
    if (den > 0.0 && num > 0.0)
        delta = std::pow(num / (4.0 * static_cast<double>(n2) * den), 1.0 / 6.0);
    else if (den > 0.0)
        delta = o.min_step;  // no noise: the bias alone sets the step
    else if (std::isfinite(o.max_step))
        delta = o.max_step;
    else
        delta = dmax;
    delta = std::min(std::max(delta, o.min_step), o.max_step);
    if (!(delta > 0.0)) delta = dmax;

    // ---- M-stage --------------------------------------------------------
    std::vector<std::vector<double>> Q(n2, std::vector<double>(m, 0.0));
    out.grad.assign(m, 0.0);
    for (std::size_t k = 0; k < n2; ++k) {
        const std::size_t idx = n1 + k + 1;
        const std::vector<double> fp = fhat(x0 + delta, idx);
        const std::vector<double> fm = fhat(x0 - delta, idx);
        checked(fp, m);
        checked(fm, m);
        for (std::size_t j = 0; j < m; ++j) {
            Q[k][j] = (fp[j] - fm[j]) / (2.0 * delta);
            out.grad[j] += Q[k][j];
        }
    }
    out.stderr_.assign(m, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t j = 0; j < m; ++j) {
        out.grad[j] /= static_cast<double>(n2);
        if (n2 > 1) {
            double ss = 0.0;
            for (std::size_t k = 0; k < n2; ++k) {
                const double e = Q[k][j] - out.grad[j];
                ss += e * e;
            }
            out.stderr_[j] = std::sqrt(ss / static_cast<double>(n2 - 1)) / std::sqrt(static_cast<double>(n2));
        }
    }
    out.delta = delta;
    out.pilot_deltas = d;
    out.n1 = n1;
    out.n2 = n2;
    out.nevals = 2 * n;
    return out;
}

}  // namespace sim
}  // namespace line

#endif  // LINE_API_SIM_SIM_FD_EMCFD_H

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sim;

/**
 * Gradient of a noisy function by central differences with a tuned step.
 *
 * <p>Implements the Estimation-Minimization Central Finite-Difference (EM-CFD)
 * scheme of Li and Lam (2020). Port of MATLAB {@code sim_fd_emcfd.m} and
 * {@code sim_fd_emcfd_pilot_deltas.m}, and of Python
 * {@code line_solver.api.sim.fdtune}.
 *
 * <p>THE STEP IS NOT GUESSED, IT IS ESTIMATED. The MSE of the central difference
 * averaged over n2 pairs at step d is {@code B^2 d^4 + sigma^2/(2 n2 d^2)} with
 * {@code B = f'''(x0)/6} and {@code sigma^2 = Var fhat(x0)}, minimized at
 * {@code d* = (sigma^2/(4 n2 B^2))^(1/6)}. The E-stage spends
 * {@code n1 = max(3, floor(lambda n))} pairs at varied pilot steps and regresses
 * the differences on 2d and 2d^3 (Li and Lam, eq. (2)) to estimate B; sigma^2 is
 * estimated from the regression residuals. The M-stage runs the remaining
 * {@code n2 = n - n1} pairs at d* and returns their average quotient. For a
 * vector output one step serves all components,
 * {@code d*^6 = sum_j w_j sigma_j^2 / (4 n2 sum_j w_j B_j^2)}, with default
 * weights {@code 1/fbar_j^2} (zero where the pilot mean fbar_j vanishes).
 *
 * <p>Reference: H. Li, H. Lam (2020). Optimally tuning finite-difference
 * estimators. Proceedings of the 2020 Winter Simulation Conference, 457-468.
 *
 * @since LINE 3.1.0
 */
public final class SimFdEmcfd {

    private SimFdEmcfd() {
    }

    /**
     * A noisy evaluator. Both evaluations of differencing pair k receive the same
     * k (1-based), so a caller may pair them with common random numbers; distinct
     * pairs must be independent.
     */
    public interface Evaluator {
        /**
         * @param x the point
         * @param k the replication index, 1..n
         * @return a noisy, unbiased estimate of f(x), one entry per component
         */
        double[] eval(double x, int k);
    }

    /** Result of {@link #sim_fd_emcfd}. */
    public static final class Result {
        /** Gradient estimate, one entry per component. */
        public double[] grad;
        /** Standard error of the gradient estimate. */
        public double[] stderr;
        /** Step used in the M-stage. */
        public double delta;
        /** E-stage estimate of f'''/6 per component. */
        public double[] B;
        /** E-stage estimate of the noise variance per component. */
        public double[] sigma2;
        /** E-stage regression slope per component. */
        public double[] pilotGrad;
        /** E-stage pilot steps. */
        public double[] pilotDeltas;
        /** Component weights of the step criterion. */
        public double[] weights;
        /** Number of E-stage pairs. */
        public int n1;
        /** Number of M-stage pairs. */
        public int n2;
        /** Number of evaluator calls. */
        public int nevals;
    }

    /**
     * The E-stage perturbation sizes
     * {@code d_i = s n1^(-1/10) Phi^{-1}(1/2 + (i - 1/2)/(2 n1))}, clipped to maxStep.
     * Stratified half-normal quantiles replace the paper's i.i.d. normal draw: the
     * same moments, and a bitwise reproducible estimate.
     *
     * @param n1         number of pilot pairs
     * @param pilotScale standard deviation of the pilot step law
     * @param maxStep    upper bound on the steps
     * @return the n1 pilot steps
     */
    public static double[] sim_fd_emcfd_pilot_deltas(int n1, double pilotScale, double maxStep) {
        double[] d = new double[n1];
        double scale = pilotScale * Math.pow(n1, -0.1);
        for (int i = 1; i <= n1; i++) {
            double q = SimDist.norminv(0.5 + 0.5 * (i - 0.5) / n1);
            d[i - 1] = Math.min(scale * q, maxStep);
        }
        return d;
    }

    /**
     * EM-CFD with the default options (lambda 0.2, pilot scale 0.1, no step bounds,
     * default weights).
     *
     * @param fhat noisy evaluator
     * @param x0   point at which the derivative is wanted
     * @param n    total number of differencing pairs, at least 4
     * @return the gradient estimate and diagnostics
     */
    public static Result sim_fd_emcfd(Evaluator fhat, double x0, int n) {
        return sim_fd_emcfd(fhat, x0, n, 0.2, 0.1, 0.0, Double.POSITIVE_INFINITY, null);
    }

    /**
     * EM-CFD gradient estimate.
     *
     * @param fhat       noisy evaluator
     * @param x0         point at which the derivative is wanted
     * @param n          total number of differencing pairs (2n calls), at least 4
     * @param lambda     E-stage allocation ratio in (0,1)
     * @param pilotScale standard deviation of the pilot step law, in units of x
     * @param minStep    lower bound on every step used
     * @param maxStep    upper bound on every step used
     * @param weights    per-component weights of the step criterion, or null
     * @return the gradient estimate and diagnostics
     */
    public static Result sim_fd_emcfd(Evaluator fhat, double x0, int n, double lambda,
                                      double pilotScale, double minStep, double maxStep,
                                      double[] weights) {
        if (n < 4) {
            throw new IllegalArgumentException("sim_fd_emcfd needs at least 4 differencing pairs, got " + n + ".");
        }
        if (!(lambda > 0.0 && lambda < 1.0)) {
            throw new IllegalArgumentException("The allocation ratio lambda must lie in (0,1).");
        }
        if (!(pilotScale > 0.0) || Double.isInfinite(pilotScale)) {
            throw new IllegalArgumentException("The pilot scale must be a positive finite number.");
        }
        if (!(minStep >= 0.0) || !(maxStep > 0.0) || minStep > maxStep) {
            throw new IllegalArgumentException("The step bounds must satisfy 0 <= minStep <= maxStep, maxStep > 0.");
        }
        int n1 = Math.max(3, (int) Math.floor(lambda * n));
        if (n1 >= n) {
            throw new IllegalArgumentException("The E-stage (" + n1
                    + " pairs) leaves no pair for the M-stage; increase n.");
        }
        int n2 = n - n1;

        // ---- E-stage ----------------------------------------------------
        double[] d = sim_fd_emcfd_pilot_deltas(n1, pilotScale, maxStep);
        double[][] Y = null;
        double[] fsum = null;
        int m = 0;
        for (int i = 0; i < n1; i++) {
            double[] fp = fhat.eval(x0 + d[i], i + 1);
            double[] fm = fhat.eval(x0 - d[i], i + 1);
            if (Y == null) {
                m = fp.length;
                Y = new double[n1][m];
                fsum = new double[m];
            }
            checkLength(fp, m);
            checkLength(fm, m);
            for (int j = 0; j < m; j++) {
                Y[i][j] = fp[j] - fm[j];
                fsum[j] += fp[j] + fm[j];
            }
        }
        double s2 = 0, s4 = 0, s6 = 0;
        for (int i = 0; i < n1; i++) {
            double d2 = d[i] * d[i];
            s2 += d2;
            s4 += d2 * d2;
            s6 += d2 * d2 * d2;
        }
        double det = s2 * s6 - s4 * s4;
        if (det <= 0) {
            throw new IllegalArgumentException("The pilot steps are degenerate; increase pilotScale.");
        }
        double[] B = new double[m];
        double[] beta1 = new double[m];
        double[] sigma2 = new double[m];
        double[] fbar = new double[m];
        for (int j = 0; j < m; j++) {
            double s1y = 0, s3y = 0;
            for (int i = 0; i < n1; i++) {
                s1y += d[i] * Y[i][j];
                s3y += d[i] * d[i] * d[i] * Y[i][j];
            }
            B[j] = (s2 * s3y - s4 * s1y) / (2.0 * det);
            beta1[j] = (s6 * s1y - s4 * s3y) / (2.0 * det);
            double ss = 0;
            for (int i = 0; i < n1; i++) {
                double res = Y[i][j] - 2.0 * d[i] * beta1[j] - 2.0 * d[i] * d[i] * d[i] * B[j];
                ss += res * res;
            }
            // Var(y) -> 2 sigma^2 as d -> 0, and the fit spends two degrees of freedom.
            sigma2[j] = ss / (n1 - 2) / 2.0;
            fbar[j] = fsum[j] / (2.0 * n1);
        }

        double[] w = new double[m];
        if (weights == null) {
            boolean any = false;
            for (int j = 0; j < m; j++) {
                if (Math.abs(fbar[j]) > 0) {
                    w[j] = 1.0 / (fbar[j] * fbar[j]);
                    any = true;
                }
            }
            if (!any) {
                java.util.Arrays.fill(w, 1.0);
            }
        } else {
            if (weights.length != m) {
                throw new IllegalArgumentException("The weights must be " + m + " finite non-negative values.");
            }
            for (int j = 0; j < m; j++) {
                if (!(weights[j] >= 0) || Double.isInfinite(weights[j])) {
                    throw new IllegalArgumentException("The weights must be " + m + " finite non-negative values.");
                }
                w[j] = weights[j];
            }
        }

        double num = 0, den = 0, dmax = 0;
        for (int j = 0; j < m; j++) {
            num += w[j] * sigma2[j];
            den += w[j] * B[j] * B[j];
        }
        for (int i = 0; i < n1; i++) {
            dmax = Math.max(dmax, d[i]);
        }
        double delta;
        if (den > 0 && num > 0) {
            delta = Math.pow(num / (4.0 * n2 * den), 1.0 / 6.0);
        } else if (den > 0) {
            delta = minStep;           // no noise: the bias alone sets the step
        } else if (!Double.isInfinite(maxStep)) {
            delta = maxStep;
        } else {
            delta = dmax;
        }
        delta = Math.min(Math.max(delta, minStep), maxStep);
        if (!(delta > 0)) {
            delta = dmax;
        }

        // ---- M-stage ----------------------------------------------------
        double[][] Q = new double[n2][m];
        double[] grad = new double[m];
        for (int k = 0; k < n2; k++) {
            int idx = n1 + k + 1;
            double[] fp = fhat.eval(x0 + delta, idx);
            double[] fm = fhat.eval(x0 - delta, idx);
            checkLength(fp, m);
            checkLength(fm, m);
            for (int j = 0; j < m; j++) {
                Q[k][j] = (fp[j] - fm[j]) / (2.0 * delta);
                grad[j] += Q[k][j];
            }
        }
        double[] stderr = new double[m];
        for (int j = 0; j < m; j++) {
            grad[j] /= n2;
            if (n2 > 1) {
                double ss = 0;
                for (int k = 0; k < n2; k++) {
                    double e = Q[k][j] - grad[j];
                    ss += e * e;
                }
                stderr[j] = Math.sqrt(ss / (n2 - 1)) / Math.sqrt(n2);
            } else {
                stderr[j] = Double.NaN;
            }
        }

        Result out = new Result();
        out.grad = grad;
        out.stderr = stderr;
        out.delta = delta;
        out.B = B;
        out.sigma2 = sigma2;
        out.pilotGrad = beta1;
        out.pilotDeltas = d;
        out.weights = w;
        out.n1 = n1;
        out.n2 = n2;
        out.nevals = 2 * n;
        return out;
    }

    private static void checkLength(double[] v, int m) {
        if (v.length != m) {
            throw new IllegalArgumentException("The evaluator returned " + v.length
                    + " components where " + m + " were expected.");
        }
    }
}

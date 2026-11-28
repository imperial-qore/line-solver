/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.infer;

import jline.api.sim.SimDist;

import java.util.Arrays;

/**
 * Fitting a nonstationary Poisson process from ONE observed sequence of
 * arrival times.
 *
 * <p>TWO NONPARAMETRIC ESTIMATORS. The step-function estimator Lambdabar(t)
 * counts the arrivals in (0,t]. It is unbiased for Lambda(t) and, a Poisson
 * count having its mean as variance, carries the approximate pointwise interval
 * Lambdabar(t) -/+ z sqrt(Lambdabar(t)), whose width grows with t: from one path
 * the count by time t is the only information about Lambda(t), so the estimate
 * is NOT consistent as T grows. For simulation the piecewise-linear estimator
 * of Leemis (1991) interpolates it; its derivative is constant on each gap
 * between arrivals, which is exactly an NHPP schedule (see
 * {@link jline.lang.processes.NHPP#fit}).
 *
 * <p>THE POWER LAW. Lambda(t) = (a t)^b has the closed-form maximum likelihood
 * estimator b = N/(N ln T - sum ln T_i), a = N^(1/b)/T, and the inverse of the
 * observed information matrix gives Wald intervals.
 *
 * <p>Port of MATLAB infer_nhpp_leemis.m and infer_nhpp_powerlaw.m.
 *
 * <p>Reference: B. L. Nelson, L. M. Leemis (2020). The ease of fitting but
 * futility of testing a nonstationary Poisson process from one sample path.
 * Proc. Winter Simulation Conference, 266-276; L. M. Leemis (1991).
 * Nonparametric estimation of the cumulative intensity function for a
 * nonhomogeneous Poisson process. Management Science 37(7), 886-900.
 *
 * @since LINE 3.1.0
 */
public final class InferNhppFit {

    private InferNhppFit() {
    }

    /** Outcome of {@link #infer_nhpp_leemis}. */
    public static final class LeemisResult {
        /** Number of arrivals N. */
        public int n;
        /** Observation horizon. */
        public double T;
        /** Breakpoints [0, times, T], length N+2. */
        public double[] knots;
        /** Piecewise-linear estimate at the knots, length N+2. */
        public double[] knotValues;
        /** Piecewise-constant rate on each gap, length N+1. */
        public double[] rates;
        /** Query points. */
        public double[] tq;
        /** Piecewise-linear estimate at tq. */
        public double[] cumRate;
        /** Step-function estimate at tq. */
        public double[] step;
        /** Lower pointwise bound at tq, floored at zero. */
        public double[] lower;
        /** Upper pointwise bound at tq. */
        public double[] upper;
    }

    /** Outcome of {@link #infer_nhpp_powerlaw}. */
    public static final class PowerLawResult {
        /** Number of arrivals N. */
        public int n;
        /** Observation horizon. */
        public double T;
        /** The power-law scale a. */
        public double scale;
        /** The power-law shape b. */
        public double shape;
        /** Maximised log-likelihood. */
        public double loglik;
        /** Observed information matrix, order (a, b). */
        public double[][] info;
        /** Inverse of the observed information matrix. */
        public double[][] cov;
        /** Standard errors of (a, b). */
        public double[] se;
        /** Wald interval for a. */
        public double[] scaleCI;
        /** Wald interval for b. */
        public double[] shapeCI;
    }

    /** The knots [0, sorted times, T], checked to be strictly increasing. */
    static double[] knots(double[] times, double T, String caller) {
        if (!(T > 0) || Double.isInfinite(T)) {
            throw new IllegalArgumentException(caller + ": the horizon T must be a positive finite scalar");
        }
        if (times == null || times.length == 0) {
            throw new IllegalArgumentException(caller + ": at least one arrival is needed to estimate the rate");
        }
        double[] t = times.clone();
        Arrays.sort(t);
        if (t[0] <= 0 || t[t.length - 1] > T) {
            throw new IllegalArgumentException(caller + ": the arrival times must lie in (0,T]");
        }
        double[] k = new double[t.length + 2];
        System.arraycopy(t, 0, k, 1, t.length);
        k[t.length + 1] = T;
        for (int i = 1; i < k.length; i++) {
            if (k[i] <= k[i - 1]) {
                throw new IllegalArgumentException(caller + ": the arrival times must be distinct and "
                        + "strictly below T: a tie gives the piecewise-linear estimator a jump that no "
                        + "finite rate carries");
            }
        }
        return k;
    }

    /** Leemis estimator at the knots, with the 95% interval. */
    public static LeemisResult infer_nhpp_leemis(double[] times, double T) {
        return infer_nhpp_leemis(times, T, null, 0.05);
    }

    /**
     * Nonparametric integrated-rate estimate of an NHPP from one sample path.
     *
     * @param times distinct arrival epochs in (0,T]
     * @param T     the observation horizon
     * @param tq    query points in [0,T], or null for the knots [0, times, T]
     * @param alpha significance level of the pointwise interval
     * @return the step-function and piecewise-linear estimates at tq
     */
    public static LeemisResult infer_nhpp_leemis(double[] times, double T, double[] tq, double alpha) {
        double[] k = knots(times, T, "infer_nhpp_leemis");
        int n = k.length - 2;
        if (!(alpha > 0 && alpha < 1)) {
            throw new IllegalArgumentException("infer_nhpp_leemis: alpha must lie in (0,1)");
        }
        double[] kv = new double[n + 2];
        for (int i = 0; i <= n; i++) {
            kv[i] = (double) i * n / (n + 1.0);
        }
        kv[n + 1] = n;
        double[] rates = new double[n + 1];
        for (int i = 0; i <= n; i++) {
            rates[i] = n / ((n + 1.0) * (k[i + 1] - k[i]));
        }
        double[] q;
        if (tq == null) {
            q = k.clone();
        } else {
            q = tq.clone();
            for (double x : q) {
                if (x < 0 || x > T) {
                    throw new IllegalArgumentException("infer_nhpp_leemis: the query points must lie in [0,T]");
                }
            }
        }
        double z = SimDist.norminv(1.0 - alpha / 2.0);
        double[] arrivals = Arrays.copyOfRange(k, 1, n + 1);
        LeemisResult r = new LeemisResult();
        r.n = n;
        r.T = T;
        r.knots = k;
        r.knotValues = kv;
        r.rates = rates;
        r.tq = q;
        r.cumRate = new double[q.length];
        r.step = new double[q.length];
        r.lower = new double[q.length];
        r.upper = new double[q.length];
        for (int j = 0; j < q.length; j++) {
            // Bin of q[j], with q[j] == T in the last (right-closed) bin.
            int idx = upperBound(k, q[j]) - 1;
            idx = Math.max(0, Math.min(idx, n));
            r.cumRate[j] = kv[idx] + rates[idx] * (q[j] - k[idx]);
            double s = upperBound(arrivals, q[j]);
            double half = z * Math.sqrt(s);
            r.step[j] = s;
            r.lower[j] = Math.max(s - half, 0.0);
            r.upper[j] = s + half;
        }
        return r;
    }

    /** Number of entries of the sorted array a that are less than or equal to x. */
    private static int upperBound(double[] a, double x) {
        int lo = 0;
        int hi = a.length;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (a[mid] <= x) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        return lo;
    }

    /** Power-law fit with 95% Wald intervals. */
    public static PowerLawResult infer_nhpp_powerlaw(double[] times, double T) {
        return infer_nhpp_powerlaw(times, T, 0.05);
    }

    /**
     * Maximum likelihood power-law NHPP fit, Lambda(t) = (a t)^b, from one
     * sample path.
     *
     * @param times arrival epochs in (0,T]
     * @param T     the observation horizon
     * @param alpha significance level of the Wald intervals
     * @return the estimates, observed information and intervals
     */
    public static PowerLawResult infer_nhpp_powerlaw(double[] times, double T, double alpha) {
        if (!(alpha > 0 && alpha < 1)) {
            throw new IllegalArgumentException("infer_nhpp_powerlaw: alpha must lie in (0,1)");
        }
        if (!(T > 0) || Double.isInfinite(T)) {
            throw new IllegalArgumentException("infer_nhpp_powerlaw: the horizon T must be a positive finite scalar");
        }
        if (times == null || times.length == 0) {
            throw new IllegalArgumentException("infer_nhpp_powerlaw: at least one arrival is needed to fit the power law");
        }
        int n = times.length;
        double sumLog = 0.0;
        for (double x : times) {
            if (x <= 0 || x > T) {
                throw new IllegalArgumentException("infer_nhpp_powerlaw: the arrival times must lie in (0,T]");
            }
            sumLog += Math.log(x);
        }
        double denom = n * Math.log(T) - sumLog;
        if (denom <= 0) {
            throw new IllegalArgumentException(
                    "infer_nhpp_powerlaw: every arrival is at T, so the power-law shape is unbounded");
        }
        double b = n / denom;
        double a = Math.pow(n, 1.0 / b) / T;
        double aT = a * T;
        double L = Math.pow(aT, b);
        double lnaT = Math.log(aT);
        // Negated second derivatives of ln L, Nelson and Leemis (2020) Section 3.2.
        double iaa = n * b / (a * a) + b * (b - 1.0) * Math.pow(a, b - 2.0) * Math.pow(T, b);
        double iab = -n / a + Math.pow(a, b - 1.0) * Math.pow(T, b) * (1.0 + b * lnaT);
        double ibb = n / (b * b) + L * lnaT * lnaT;
        double det = iaa * ibb - iab * iab;
        PowerLawResult r = new PowerLawResult();
        r.n = n;
        r.T = T;
        r.scale = a;
        r.shape = b;
        r.loglik = n * b * Math.log(a) + n * Math.log(b) + (b - 1.0) * sumLog - L;
        r.info = new double[][]{{iaa, iab}, {iab, ibb}};
        r.cov = new double[][]{{ibb / det, -iab / det}, {-iab / det, iaa / det}};
        r.se = new double[]{Math.sqrt(r.cov[0][0]), Math.sqrt(r.cov[1][1])};
        double z = SimDist.norminv(1.0 - alpha / 2.0);
        r.scaleCI = new double[]{a - z * r.se[0], a + z * r.se[0]};
        r.shapeCI = new double[]{b - z * r.se[1], b + z * r.se[1]};
        return r;
    }
}

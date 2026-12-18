/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/G/1 queue with non-preemptive shortest-job-first scheduling
 * (Phipps 1956): a job of size x waits
 * W(x) = (lambda E[S^2] / 2) / (1 - rho(x))^2, rho(x) = lambda int_0^x t dF(t),
 * and the class waiting time is W(x) averaged over its size law. Each class
 * size law is the two-moment fit (exponential, balanced H2 or Erlang mixture)
 * of its mean 1/mu and scv cs^2; the integrals use the trapezoid rule on a
 * fine grid.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_sjf.m}.
 */
public final class Qsys_mg1_sjf {

    private Qsys_mg1_sjf() {}

    public static QsysPrioRes qsys_mg1_sjf(double[] lambda, double[] mu, double[] cs) {
        if (lambda.length != mu.length || lambda.length != cs.length) {
            throw new LineInputException(ErrorId.input("Argument"), "lambda, mu and cs must have the same length");
        }
        int K = lambda.length;
        for (int r = 0; r < K; r++) {
            if (lambda[r] <= 0 || mu[r] <= 0 || cs[r] < 0) {
                throw new LineInputException(ErrorId.input("Argument"), "lambda and mu must be positive, cs non-negative");
            }
        }
        double lambda_total = 0, rho_util = 0, lES2 = 0;
        for (int r = 0; r < K; r++) {
            lambda_total += lambda[r];
            rho_util += lambda[r] / mu[r];
            lES2 += lambda[r] * (1 + cs[r] * cs[r]) / (mu[r] * mu[r]);
        }
        if (rho_util >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho_util));
        }
        boolean anyDet = false, allExp = true, allDet = true;
        for (int r = 0; r < K; r++) {
            if (cs[r] == 0.0) anyDet = true;
            allExp &= cs[r] == 1.0;
            allDet &= cs[r] == 0.0;
        }
        if (anyDet || allExp) {
            // A deterministic class puts an atom in the size law, which the grid
            // below cannot carry (the Tijms fit needs cs > 0, and the trapezoid
            // rule smears the jump of rho(x)). Use the exact quadrature over the
            // same two-moment laws plus the point mass, with rho-(x) and rho+(x)
            // at an atom (equal sizes served FCFS, Cobham), as MATLAB does.
            double[] Wqd = QsysSizeQuad.solve(lambda, mu, cs, "sjf");
            double[] xW = QsysSizeQuad.solve(lambda, mu, cs, "sjfx");
            double[] Wd = new double[K], Qd = new double[K];
            double Qs = 0, sx = 0;
            for (int r = 0; r < K; r++) {
                Wd[r] = Wqd[r] + 1 / mu[r];
                Qd[r] = lambda[r] * Wd[r];
                Qs += Qd[r];
                sx += lambda[r] * xW[r];
            }
            Map<String, Object> resd = new LinkedHashMap<String, Object>();
            resd.put("meanSojournTime", new Matrix(Wd));
            resd.put("meanWaitingTime", new Matrix(Wqd));
            resd.put("meanQueueLength", new Matrix(Qd));
            resd.put("utilization", rho_util);
            resd.put("conservationResidual", sx - rho_util * lES2 / (2 * (1 - rho_util)));
            resd.put("analyzer", allDet ? "exact:M/G/1-SJF" : "two-moment:M/G/1-SJF");
            return new QsysPrioRes(new Matrix(Wd), Qs / (1 + Qs), resd);
        }
        Fit[] fits = new Fit[K];
        double rate_min = Double.POSITIVE_INFINITY, rate_max = 0;
        for (int r = 0; r < K; r++) {
            fits[r] = new Fit(mu[r], cs[r]);
            rate_min = FastMath.min(rate_min, fits[r].rate_min);
            rate_max = FastMath.max(rate_max, fits[r].rate_max);
        }
        double xmax = 40.0 / rate_min;
        for (int r = 0; r < K; r++) {
            if (fits[r].type.equals("erlmix")) {
                // An Erlang-k phase rate does not bound the law, whose mass sits
                // near k/rate: also cover k + 15 sqrt(k) phases, or the grid ends
                // before the mean once k > 40 (cs < 0.16 gave W ~ 0).
                xmax = FastMath.max(xmax, (fits[r].k + 15.0 * FastMath.sqrt(fits[r].k)) / fits[r].rate);
            }
        }
        int N = (int) FastMath.min(2000000, FastMath.max(20000, FastMath.ceil(200.0 * rate_max / rate_min)));
        double[] x = linspace(0.0, xmax, N + 1);
        double[][] pdf = new double[K][];
        double[] fmix = new double[N + 1];
        for (int r = 0; r < K; r++) {
            pdf[r] = fits[r].pdf(x);
            double pr = lambda[r] / lambda_total;
            for (int i = 0; i <= N; i++) {
                fmix[i] += pr * pdf[r][i];
            }
        }
        double[] xf = new double[N + 1];
        for (int i = 0; i <= N; i++) {
            xf[i] = x[i] * fmix[i];
        }
        double[] rho_x = cumtrapz(x, xf);
        double[] Wx = new double[N + 1];
        double[] xfW = new double[N + 1];
        for (int i = 0; i <= N; i++) {
            double denom = FastMath.max(1.0 - lambda_total * rho_x[i], 1e-12);
            Wx[i] = (lES2 / 2) / (denom * denom);
            xfW[i] = xf[i] * Wx[i];
        }
        double[] Wq = new double[K], W = new double[K], Qr = new double[K];
        double Q = 0;
        double[] tmp = new double[N + 1];
        for (int r = 0; r < K; r++) {
            for (int i = 0; i <= N; i++) {
                tmp[i] = Wx[i] * pdf[r][i];
            }
            Wq[r] = trapz(x, tmp);
            W[r] = Wq[r] + 1 / mu[r];
            Qr[r] = lambda[r] * W[r];
            Q += Qr[r];
        }
        double rho_total = Q / (1 + Q);
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanSojournTime", new Matrix(W));
        res.put("meanWaitingTime", new Matrix(Wq));
        res.put("meanQueueLength", new Matrix(Qr));
        res.put("utilization", rho_util);
        res.put("conservationResidual", lambda_total * trapz(x, xfW) - rho_util * lES2 / (2 * (1 - rho_util)));
        res.put("analyzer", "two-moment:M/G/1-SJF");
        return new QsysPrioRes(new Matrix(W), rho_total, res);
    }

    /** Two-moment fit of a size law (MATLAB local function sjf_fit). */
    private static final class Fit {
        final String type;
        double rate, p, r1, r2, rate_min, rate_max;
        int k;

        Fit(double mu, double cs) {
            double mean_x = 1.0 / mu;
            double c2 = cs * cs;
            if (FastMath.abs(c2 - 1.0) < 1e-9) {
                type = "exp";
                rate = mu;
                rate_min = mu;
                rate_max = mu;
            } else if (c2 > 1.0) {
                type = "h2";
                p = 0.5 * (1.0 + FastMath.sqrt((c2 - 1.0) / (c2 + 1.0)));
                r1 = 2.0 * p * mu;
                r2 = 2.0 * (1.0 - p) * mu;
                rate_min = FastMath.min(r1, r2);
                rate_max = FastMath.max(r1, r2);
            } else {
                type = "erlmix";
                k = (int) FastMath.ceil(1.0 / c2);
                p = (1.0 / (1.0 + c2)) * (k * c2 - FastMath.sqrt(k * (1.0 + c2) - (double) k * k * c2));
                rate = (k - p) / mean_x;
                rate_min = rate;
                rate_max = rate;
            }
        }

        double[] pdf(double[] x) {
            double[] y = new double[x.length];
            if (type.equals("exp")) {
                for (int i = 0; i < x.length; i++) {
                    y[i] = rate * FastMath.exp(-rate * x[i]);
                }
            } else if (type.equals("h2")) {
                for (int i = 0; i < x.length; i++) {
                    y[i] = p * r1 * FastMath.exp(-r1 * x[i]) + (1.0 - p) * r2 * FastMath.exp(-r2 * x[i]);
                }
            } else {
                double[] a = erlangPdf(k - 1, rate, x);
                double[] b = erlangPdf(k, rate, x);
                for (int i = 0; i < x.length; i++) {
                    y[i] = p * a[i] + (1.0 - p) * b[i];
                }
            }
            return y;
        }
    }

    /** Erlang(n, rate) density as rate * Poisson(n-1; rate x); zero for n <= 0. */
    private static double[] erlangPdf(int n, double rate, double[] x) {
        double[] y = new double[x.length];
        if (n <= 0) {
            return y;
        }
        int m = n - 1;
        for (int i = 0; i < x.length; i++) {
            double t = rate * x[i];
            double logp;
            if (t <= 0) {
                logp = m == 0 ? 0 : Double.NEGATIVE_INFINITY;
            } else {
                logp = m * FastMath.log(t) - t - gammaln(m + 1);
            }
            y[i] = rate * FastMath.exp(logp);
        }
        return y;
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.function.UnaryOperator;

import org.apache.commons.math3.complex.Complex;

import jline.io.ErrorId;
import jline.io.LineInputException;

/**
 * Expected tardiness at arrival (ETA) E[(T - d)^+], tardiness probability
 * P(T &gt; d) and mean response time E[T] of a class-r order in a multiclass
 * priority M/M/c queue with a common service rate, conditional on the state
 * the order observes on arrival (Hafizoglu, Gel and Keskinocak, INFORMS J.
 * Comput. 25(2), 2013).
 *
 * <p>For type "np", v is the total number of orders in the system and q the
 * number of class &lt;= r orders waiting (used when v &gt;= c); for type "pr", v is
 * the number of class &lt;= r orders in the system and q is ignored. Classes with
 * no higher-priority traffic use the closed form of Theorem 1, the others
 * invert the transform of Theorem 2 ("np") or Theorem 4 and eq. (17) ("pr").
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mmc_prio_eta.m}.
 */
public final class Qsys_mmc_prio_eta {

    private Qsys_mmc_prio_eta() {}

    /** Results at each due date of the input. */
    public static final class Result {
        /** Expected tardiness at each due date. */
        public final double[] Tard;
        /** Tardiness probability at each due date. */
        public final double[] Ptard;
        /** Mean response time E[T]. */
        public final double S;

        public Result(double[] Tard, double[] Ptard, double S) {
            this.Tard = Tard;
            this.Ptard = Ptard;
            this.S = S;
        }
    }

    public static Result qsys_mmc_prio_eta(double[] lambda, double mu, int c, int r, int v, int q, double d,
                                           String type) {
        return qsys_mmc_prio_eta(lambda, mu, c, r, v, q, new double[]{d}, type, "euler");
    }

    /**
     * @param lambda per-class arrival rates in priority order (class 1 highest)
     * @param mu     common service rate
     * @param c      number of servers
     * @param r      class of the arriving order, 1-based as in MATLAB
     * @param v      orders in the system ("np") or class &lt;= r orders in the system ("pr")
     * @param q      class &lt;= r orders waiting ("np" only)
     * @param d      due dates
     * @param type   "np" or "pr"
     * @param method Laplace inversion method
     */
    public static Result qsys_mmc_prio_eta(double[] lambda, final double mu, final int c, int r, final int v, int q,
                                           double[] d, String type, String method) {
        boolean bad = lambda == null || lambda.length == 0 || !(mu > 0);
        if (!bad) {
            for (double l : lambda) {
                if (!(l >= 0)) {
                    bad = true;
                }
            }
        }
        if (bad) {
            throw new LineInputException(ErrorId.input("Argument"), "lambda must be nonnegative and mu a positive scalar");
        }
        if (c < 1) {
            throw new LineInputException(ErrorId.input("Argument"), "c must be a positive integer");
        }
        if (r < 1 || r > lambda.length) {
            throw new LineInputException(ErrorId.input("Argument"), "r must be a class index of lambda");
        }
        if (v < 0 || q < 0) {
            throw new LineInputException(ErrorId.input("Argument"), "v and q must be nonnegative integers");
        }
        for (double x : d) {
            if (Double.isNaN(x)) {
                throw new LineInputException(ErrorId.input("Argument"), "d must not be NaN");
            }
        }
        boolean preemptive = Qsys_mmc_prio_tardiness.isPreemptive(type);
        if (method == null) {
            method = "euler";
        }
        double acc = 0;
        for (int j = 0; j < r - 1; j++) {
            acc += lambda[j];
        }
        final double lb = acc;
        if (lb >= c * mu) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("higher-priority load %g >= 1", lb / (c * mu)));
        }
        final int K;
        if (preemptive) {
            K = Math.max(v - c + 1, 0);
        } else {
            K = v <= c - 1 ? 0 : q + 1;
        }
        double[] Tard = new double[d.length];
        double[] Ptard = new double[d.length];
        double S;
        if (lb == 0 || (K == 0 && !preemptive)) {
            S = 1 / mu + K / (c * mu - lb);
            for (int n = 0; n < d.length; n++) {
                double[] o = Qsys_mmc_prio_tardiness.hypoTard(K, mu, c * mu, d[n], S);
                Tard[n] = o[0];
                Ptard[n] = o[1];
            }
            return new Result(Tard, Ptard, S);
        }
        UnaryOperator<Complex> F;
        if (preemptive) {
            double[] Sv = Qsys_mmc_prio_tardiness.prMeans(lb, mu, c);
            if (v <= c - 1) {
                S = Sv[v];
                F = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        return Qsys_mmc_prio_tardiness.prStateLst(s, lb, mu, c)[v];
                    }
                };
            } else {
                S = Sv[c - 1] + K / (c * mu - lb);
                F = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        return Qsys_mmc_prio_tardiness.prStateLst(s, lb, mu, c)[c - 1]
                                .multiply(Qsys_mmc_prio_tardiness.ipow(Qsys_mmc_prio_tardiness.busyLst(s, lb, c * mu), K));
                    }
                };
            }
        } else {
            S = 1 / mu + K / (c * mu - lb);
            F = new UnaryOperator<Complex>() {
                @Override
                public Complex apply(Complex s) {
                    return Qsys_mmc_prio_tardiness.ipow(Qsys_mmc_prio_tardiness.busyLst(s, lb, c * mu), K)
                            .multiply(mu).divide(s.add(mu));
                }
            };
        }
        for (int n = 0; n < d.length; n++) {
            double[] o = Qsys_mmc_prio_tardiness.invertTard(F, S, d[n], method);
            Tard[n] = o[0];
            Ptard[n] = o[1];
        }
        return new Result(Tard, Ptard, S);
    }
}

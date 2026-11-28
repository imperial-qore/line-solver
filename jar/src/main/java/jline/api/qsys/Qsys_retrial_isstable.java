/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.constant.RetrialPolicy;

/**
 * Stability (positive recurrence) of the M/M/c/c retrial queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_retrial_isstable.m}. Poisson arrivals
 * of rate lambda, c exponential servers of rate mu and exponential retrials; lambda
 * and mu may be vectors, one entry per class.
 *
 * <p>Conditions: a finite orbit, gamma &gt; 0, or q &lt; 1 under LINEAR always gives a
 * stable chain. LINEAR with q = 1 and gamma = 0 is stable iff
 * sum_k lambda_k p_k / mu_k &lt; c (Falin and Templeton 1997, Sec. 2.1 for p = 1).
 * CONSTANT, single class, gamma = 0: with x = B((lambda+alpha)/mu, c) the orbit drift
 * is negative iff lambda p x &lt; alpha (1-x) + alpha (1-q) x (Artalejo, Gomez-Corral
 * and Neuts 2001 for p = q = 1). A multiclass queue under CONSTANT, or one mixing
 * self-limiting and persistent classes, is refused (LINE:unsupported:Retrial).
 */
public final class Qsys_retrial_isstable {

    private Qsys_retrial_isstable() {
    }

    /** Verdict, slack of the condition (positive iff stable) and the rule applied. */
    public static final class Result {
        public final boolean isStable;
        public final double margin;
        public final String reason;

        Result(boolean isStable, double margin, String reason) {
            this.isStable = isStable;
            this.margin = margin;
            this.reason = reason;
        }
    }

    /** Single-class form with LINEAR policy, p = q = 1, gamma = 0, unbounded orbit. */
    public static Result qsys_retrial_isstable(double lambda, double mu, int c, double alpha) {
        return qsys_retrial_isstable(new double[]{lambda}, new double[]{mu}, c, new double[]{alpha},
                RetrialPolicy.LINEAR, null, null, null, -1);
    }

    /** Single-class form. */
    public static Result qsys_retrial_isstable(double lambda, double mu, int c, double alpha, int policy,
                                               double p, double q, double gamma, double maxOrbit) {
        return qsys_retrial_isstable(new double[]{lambda}, new double[]{mu}, c, new double[]{alpha},
                policy, new double[]{p}, new double[]{q}, new double[]{gamma}, maxOrbit);
    }

    /**
     * Multiclass form. Any of mu, alpha, p, q, gamma may be a length-1 array (expanded
     * to all classes); p, q, gamma and alpha may be null for their defaults (1, 1, 0, 0).
     *
     * @param maxOrbit orbit capacity, negative or infinite for unbounded
     */
    public static Result qsys_retrial_isstable(double[] lambda, double[] mu, int c, double[] alpha, int policy,
                                               double[] p, double[] q, double[] gamma, double maxOrbit) {
        int K = lambda.length;
        p = expand(p, K, "p", 1.0);
        q = expand(q, K, "q", 1.0);
        gamma = expand(gamma, K, "gamma", 0.0);
        mu = expand(mu, K, "mu", Double.NaN);
        alpha = expand(alpha, K, "alpha", 0.0);
        for (int k = 0; k < K; k++) {
            if (lambda[k] < 0 || !(mu[k] > 0) || p[k] < 0 || p[k] > 1 || q[k] < 0 || q[k] > 1 || gamma[k] < 0) {
                throw new IllegalArgumentException("Invalid input: rates must be positive, c >= 1, and p, q in [0, 1].");
            }
        }
        if (c < 1) {
            throw new IllegalArgumentException("Invalid input: rates must be positive, c >= 1, and p, q in [0, 1].");
        }
        if (Double.isFinite(maxOrbit) && maxOrbit >= 0) {
            return new Result(true, Double.POSITIVE_INFINITY, "finite orbit: the chain is finite");
        }
        boolean allSelf = true;
        boolean anySelf = false;
        for (int k = 0; k < K; k++) {
            boolean self = gamma[k] > 0 || (policy == RetrialPolicy.LINEAR && q[k] < 1) || p[k] == 0 || lambda[k] == 0;
            allSelf &= self;
            anySelf |= self;
        }
        if (allSelf) {
            return new Result(true, Double.POSITIVE_INFINITY, "every orbit loses customers at a rate growing with its size");
        }
        switch (policy) {
            case RetrialPolicy.LINEAR: {
                if (anySelf) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Retrial"),
                            "No known stability condition for a multiclass retrial queue "
                                    + "that mixes persistent classes with self-limiting ones (q < 1 or orbit impatience).");
                }
                for (int k = 0; k < K; k++) {
                    if (alpha[k] <= 0) {
                        return new Result(false, Double.NEGATIVE_INFINITY,
                                "LINEAR retrial with zero retrial rate: the orbit never empties");
                    }
                }
                double load = 0;
                for (int k = 0; k < K; k++) {
                    load += lambda[k] * p[k] / mu[k];
                }
                double margin = c - load;
                return new Result(margin > 0, margin, "LINEAR retrial, persistent orbit: sum(lambda.*p./mu) < c");
            }
            case RetrialPolicy.CONSTANT: {
                if (K > 1) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Retrial"),
                            "No known necessary-and-sufficient stability condition for a multiclass retrial queue under the CONSTANT policy.");
                }
                if (alpha[0] <= 0) {
                    return new Result(false, Double.NEGATIVE_INFINITY,
                            "CONSTANT retrial with zero retrial rate: the orbit never empties");
                }
                double x = Qsys_mmcc_retrial_fp.erlangB((lambda[0] + alpha[0]) / mu[0], c);
                double margin = alpha[0] * (1 - x) + alpha[0] * (1 - q[0]) * x - lambda[0] * p[0] * x;
                return new Result(margin > 0, margin,
                        "CONSTANT retrial: lambda*p*x < alpha*(1-x) + alpha*(1-q)*x, x = ErlangB((lambda+alpha)/mu, c)");
            }
            default:
                throw new IllegalArgumentException("Unknown retrial policy " + policy + ".");
        }
    }

    private static double[] expand(double[] v, int K, String name, double def) {
        if (v == null || v.length == 0) {
            double[] out = new double[K];
            java.util.Arrays.fill(out, def);
            if (Double.isNaN(def)) {
                throw new IllegalArgumentException(name + " must be given.");
            }
            return out;
        }
        if (v.length == 1) {
            double[] out = new double[K];
            java.util.Arrays.fill(out, v[0]);
            return out;
        }
        if (v.length != K) {
            throw new IllegalArgumentException(String.format("%s must be a scalar or have one entry per class (%d).", name, K));
        }
        return v.clone();
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import jline.lang.constant.RetrialPolicy;

/**
 * Heavy-traffic approximation of the orbit size of the M/G/1/1 retrial queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_mg11_retrial_ht.m}. The number in
 * orbit is approximately Gamma(shape, scale).
 *
 * <p>LINEAR (default): Falin (Falin and Templeton 1997, Sec. 3.7; Phung-Duc 2019,
 * Sec. 3.1): scale lambda^2 b2/(2(1-rho)) and shape 1 + 2 rho/(nu lambda b2), which
 * has the heavy-traffic limit and reproduces the exact mean of
 * {@link Qsys_mg11_retrial} at every rho &lt; 1. CONSTANT: shape 1 and scale equal
 * to the exact mean orbit size.
 */
public final class Qsys_mg11_retrial_ht {

    private Qsys_mg11_retrial_ht() {
    }

    /** Gamma parameters of the orbit size and its mean and variance. */
    public static final class Result {
        public final double shape;
        public final double scale;
        public final double meanOrb;
        public final double varOrb;

        Result(double shape, double scale) {
            this.shape = shape;
            this.scale = scale;
            this.meanOrb = shape * scale;
            this.varOrb = shape * scale * scale;
        }
    }

    /** LINEAR policy. */
    public static Result qsys_mg11_retrial_ht(double lambda, double mu, double cs, double nu) {
        return qsys_mg11_retrial_ht(lambda, mu, cs, nu, RetrialPolicy.LINEAR);
    }

    public static Result qsys_mg11_retrial_ht(double lambda, double mu, double cs, double nu, int policy) {
        // validates and checks stability
        Qsys_mg11_retrial.Result ex = Qsys_mg11_retrial.qsys_mg11_retrial(lambda, mu, cs, nu, policy);
        double rho = lambda / mu;
        double b2 = (1 + cs * cs) / (mu * mu);
        if (policy == RetrialPolicy.LINEAR) {
            return new Result(1 + 2 * rho / (nu * lambda * b2), lambda * lambda * b2 / (2 * (1 - rho)));
        }
        return new Result(1, ex.Norb);
    }
}

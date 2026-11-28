/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineInputException;

/**
 * Kleinrock's conservation law for work-conserving non-preemptive M/G/1
 * disciplines whose order does not use the service times:
 * sum_i rho_i Wq_i = rho * sum_i lambda_i E[S_i^2] / (2 (1 - rho)).
 * Returns the invariant V and, given per-class waiting times W, the residual
 * sum_i rho_i W_i - V.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_conservation.m}; the
 * MATLAB outputs [V, res] are returned as the res struct, whose field
 * "invariant" is V.
 */
public final class Qsys_mg1_conservation {

    private Qsys_mg1_conservation() {}

    public static Map<String, Object> qsys_mg1_conservation(double[] lambda, double[] mu, double[] cs) {
        return qsys_mg1_conservation(lambda, mu, cs, null);
    }

    /**
     * @param W per-class mean waiting times to check against the law, or null
     */
    public static Map<String, Object> qsys_mg1_conservation(double[] lambda, double[] mu, double[] cs, double[] W) {
        boolean bad = lambda.length != mu.length || lambda.length != cs.length;
        if (!bad) {
            for (int i = 0; i < lambda.length; i++) {
                if (lambda[i] <= 0 || mu[i] <= 0 || cs[i] < 0) {
                    bad = true;
                }
            }
        }
        if (bad) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "lambda, mu, cs must be equal-length, lambda and mu positive, cs non-negative");
        }
        int R = lambda.length;
        double[] rho_i = new double[R];
        double rho = 0, lES2 = 0;
        for (int i = 0; i < R; i++) {
            rho_i[i] = lambda[i] / mu[i];
            rho += rho_i[i];
            lES2 += lambda[i] * (1 + cs[i] * cs[i]) / (mu[i] * mu[i]);
        }
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double V = rho * lES2 / (2 * (1 - rho));
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("invariant", V);
        res.put("fcfsWaitingTime", V / rho);
        res.put("residual", Double.NaN);
        if (W != null && W.length > 0) {
            if (W.length != R) {
                throw new LineInputException(ErrorId.input("Argument"), "W must have one entry per class");
            }
            double s = 0;
            for (int i = 0; i < R; i++) {
                s += rho_i[i] * W[i];
            }
            res.put("residual", s - V);
        }
        return res;
    }
}

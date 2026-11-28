/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

/**
 * Exact M/M/c queue with non-preemptive (HOL) priorities and a common
 * service rate mu (Cobham 1954): with C the Erlang-C probability of the
 * aggregate load and sigma_i = sum_{j<=i} lambda_j / (c mu),
 * Wq_i = (C / (c mu)) / ((1 - sigma_{i-1}) (1 - sigma_i)).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mmc_prio.m}.
 */
public final class Qsys_mmc_prio {

    private Qsys_mmc_prio() {}

    public static QsysPrioRes qsys_mmc_prio(double[] lambda, double mu, int c) {
        boolean bad = !(mu > 0);
        for (double l : lambda) {
            if (l <= 0) {
                bad = true;
            }
        }
        if (bad) {
            throw new LineInputException(ErrorId.input("Argument"), "lambda must be positive and mu a positive scalar");
        }
        if (c < 1) {
            throw new LineInputException(ErrorId.input("Argument"), "c must be a positive integer");
        }
        int R = lambda.length;
        double[] sig = new double[R + 1];
        for (int i = 0; i < R; i++) {
            sig[i + 1] = sig[i] + lambda[i];
        }
        double A = sig[R] / mu;
        if (A >= c) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: lambda/(c mu) = %g >= 1", A / c));
        }
        double B = 1;
        for (int k = 1; k <= c; k++) {
            B = A * B / (k + A * B);
        }
        double C = c * B / (c - A * (1 - B));
        for (int i = 0; i <= R; i++) {
            sig[i] = sig[i] / (c * mu);
        }
        double[] Wq = new double[R], W = new double[R], Qi = new double[R];
        double Q = 0;
        for (int i = 0; i < R; i++) {
            Wq[i] = (C / (c * mu)) / ((1 - sig[i]) * (1 - sig[i + 1]));
            W[i] = Wq[i] + 1 / mu;
            Qi[i] = lambda[i] * W[i];
            Q += Qi[i];
        }
        double rho = Q / (1 + Q);
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanSojournTime", new Matrix(W));
        res.put("meanWaitingTime", new Matrix(Wq));
        res.put("meanQueueLength", new Matrix(Qi));
        res.put("probWait", C);
        res.put("utilization", A / c);
        res.put("analyzer", String.format("exact:M/M/%d-prio", c));
        return new QsysPrioRes(new Matrix(W), rho, res);
    }
}

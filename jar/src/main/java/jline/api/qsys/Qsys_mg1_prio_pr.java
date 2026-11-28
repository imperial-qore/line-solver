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
 * Exact M/G/1 queue with preemptive-resume priorities (class 1 highest).
 * With sigma_i = sum_{j<=i} rho_j,
 * W_i = E[S_i]/(1 - sigma_{i-1}) + sum_{j<=i} lambda_j E[S_j^2] / (2 (1 - sigma_{i-1}) (1 - sigma_i)),
 * and, given the third moments, the sojourn-time variance of each class.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_prio_pr.m}.
 */
public final class Qsys_mg1_prio_pr {

    private Qsys_mg1_prio_pr() {}

    public static QsysPrioRes qsys_mg1_prio_pr(double[] lambda, double[] mu, double[] cs) {
        return qsys_mg1_prio_pr(lambda, mu, cs, null);
    }

    /**
     * @param ES3 third moments of the service times, one per class, or null
     */
    public static QsysPrioRes qsys_mg1_prio_pr(double[] lambda, double[] mu, double[] cs, double[] ES3) {
        if (lambda.length != mu.length || lambda.length != cs.length) {
            throw new LineInputException(ErrorId.input("Argument"), "lambda, mu and cs must have the same length");
        }
        int R = lambda.length;
        for (int i = 0; i < R; i++) {
            if (lambda[i] <= 0 || mu[i] <= 0 || cs[i] < 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "lambda and mu must be positive and cs non-negative");
            }
        }
        double[] ES = new double[R], ES2 = new double[R], rho_i = new double[R];
        double[] sig = new double[R + 1], M2 = new double[R + 1];
        for (int i = 0; i < R; i++) {
            ES[i] = 1 / mu[i];
            ES2[i] = (1 + cs[i] * cs[i]) / (mu[i] * mu[i]);
            rho_i[i] = lambda[i] * ES[i];
            sig[i + 1] = sig[i] + rho_i[i];
            M2[i + 1] = M2[i] + lambda[i] * ES2[i];
        }
        if (sig[R] >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", sig[R]));
        }
        double[] W = new double[R], Wq = new double[R], Qi = new double[R];
        double Q = 0;
        for (int i = 0; i < R; i++) {
            W[i] = ES[i] / (1 - sig[i]) + M2[i + 1] / (2 * (1 - sig[i]) * (1 - sig[i + 1]));
            Wq[i] = W[i] - ES[i];
            Qi[i] = lambda[i] * W[i];
            Q += Qi[i];
        }
        double rho = Q / (1 + Q);
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanSojournTime", new Matrix(W));
        res.put("meanWaitingTime", new Matrix(Wq));
        res.put("meanQueueLength", new Matrix(Qi));
        res.put("utilization", sig[R]);
        if (ES3 != null && ES3.length > 0) {
            if (ES3.length != R) {
                throw new LineInputException(ErrorId.input("Argument"), "ES3 must have one entry per class");
            }
            double[] M3 = new double[R + 1];
            for (int i = 0; i < R; i++) {
                M3[i + 1] = M3[i] + lambda[i] * ES3[i];
            }
            double[] V = new double[R];
            for (int i = 0; i < R; i++) {
                double a = 1 - sig[i], b = 1 - sig[i + 1];
                V[i] = (ES2[i] - ES[i] * ES[i]) / (a * a) + ES[i] * M2[i] / (a * a * a)
                        + M3[i + 1] / (3 * a * a * b) + M2[i + 1] * M2[i + 1] / (4 * a * a * b * b)
                        + M2[i + 1] * M2[i] / (2 * a * a * a * b);
            }
            res.put("varSojournTime", new Matrix(V));
        }
        res.put("analyzer", "exact:M/G/1-prio-pr");
        return new QsysPrioRes(new Matrix(W), rho, res);
    }
}

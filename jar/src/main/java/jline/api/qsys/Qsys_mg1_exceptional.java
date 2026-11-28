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
 * Exact M/G/1 queue with exceptional first service (Welch 1964): the job that
 * starts a busy period has service law Bf (rate muf, scv csf^2), the others
 * B (rate mu, scv cs^2). x = (1 - lambda E[B]) / (1 + lambda E[Bf] - lambda E[B])
 * is the probability that the server is empty.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_exceptional.m}.
 */
public final class Qsys_mg1_exceptional {

    private Qsys_mg1_exceptional() {}

    public static QsysMeanValueRes qsys_mg1_exceptional(double lambda, double mu, double cs, double muf, double csf) {
        if (!(lambda > 0) || !(mu > 0) || !(muf > 0) || !(cs >= 0) || !(csf >= 0)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "lambda, mu, muf must be positive scalars and cs, csf non-negative");
        }
        double EB = 1 / mu, EB2 = (1 + cs * cs) / (mu * mu);
        double EBf = 1 / muf, EBf2 = (1 + csf * csf) / (muf * muf);
        if (lambda * EB >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: lambda E[B] = %g >= 1", lambda * EB));
        }
        double x = (1 - lambda * EB) / (1 + lambda * EBf - lambda * EB);
        double rhof = lambda * x * EBf;
        double rho = lambda * (1 - x) * EB;
        double Wq = (rhof * EBf2 / (2 * EBf) + rho * EB2 / (2 * EB)) / (1 - lambda * EB);
        double W = Wq + x * EBf + (1 - x) * EB;
        double U = rhof + rho;
        double Q = lambda * W;
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanWaitingTime", Wq);
        res.put("meanSojournTime", W);
        res.put("meanQueueLength", Q);
        res.put("meanQueueLengthQ", lambda * Wq);
        res.put("utilization", U);
        res.put("probEmpty", x);
        res.put("rhoFirst", rhof);
        res.put("rhoOther", rho);
        res.put("analyzer", "exact:M/G/1-exceptional");
        return new QsysMeanValueRes(W, Wq, U, Q, res);
    }
}

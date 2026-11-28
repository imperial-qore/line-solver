/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.processes.Distribution;

/**
 * Exact M/G/1 queue with setup times: a server that empties switches off and
 * needs a setup time U, drawn afresh, before serving the next arrival. By the
 * decomposition property the waiting time is the M/G/1 one plus the residual
 * setup seen by an arrival:
 * Wq = lambda E[S^2] / (2 (1 - rho)) + (2 E[U] + lambda E[U^2]) / (2 (1 + lambda E[U])).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_setup.m}.
 */
public final class Qsys_mg1_setup {

    private Qsys_mg1_setup() {}

    /** Setup time given by a Distribution. */
    public static QsysMeanValueRes qsys_mg1_setup(double lambda, double mu, double cs, Distribution EU) {
        double m = EU.getMean();
        return qsys_mg1_setup(lambda, mu, cs, m, EU.getVar() + m * m);
    }

    /** Setup time given by its first two moments EU and EU2. */
    public static QsysMeanValueRes qsys_mg1_setup(double lambda, double mu, double cs, double EU, double EU2) {
        if (!(lambda > 0) || !(mu > 0) || !(cs >= 0)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "lambda and mu must be positive scalars and cs non-negative");
        }
        if (EU < 0 || EU2 < EU * EU - 1e-12 * Math.max(1, EU * EU)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "setup moments must satisfy EU >= 0 and EU2 >= EU^2");
        }
        double rho = lambda / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double ES2 = (1 + cs * cs) / (mu * mu);
        double Wq = lambda * ES2 / (2 * (1 - rho)) + (2 * EU + lambda * EU2) / (2 * (1 + lambda * EU));
        double W = Wq + 1 / mu;
        double U = rho;
        double Q = lambda * W;
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanWaitingTime", Wq);
        res.put("meanSojournTime", W);
        res.put("meanQueueLength", Q);
        res.put("meanQueueLengthQ", lambda * Wq);
        res.put("utilization", rho);
        res.put("probIdle", (1 - rho) / (1 + lambda * EU));
        res.put("probSetup", (1 - rho) * lambda * EU / (1 + lambda * EU));
        res.put("analyzer", "exact:M/G/1-setup");
        return new QsysMeanValueRes(W, Wq, U, Q, res);
    }
}

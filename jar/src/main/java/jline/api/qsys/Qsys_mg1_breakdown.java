/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;

/**
 * M/G/1 FCFS queue whose server fails after an exponential up time of rate
 * alpha, busy or idle, and is restored after a general repair time R, with
 * preemptive resume and arrivals continuing while down: the semantics of
 * Queue.setBreakdown without down service. Port of MATLAB qsys_mg1_breakdown.m.
 *
 * <p>The busy period opens with the residual repair time D met by a job arriving
 * to an empty system, and each job then holds the server for its completion
 * time C = S + repairs during S (Gaver 1962). The queue is an M/G/1 with
 * exceptional first service C0 = D + C (Welch 1964; Avi-Itzhak and Naor 1963).
 * Stable iff lambda E[S] (1 + alpha E[R]) &lt; 1.</p>
 */
public final class Qsys_mg1_breakdown {
    private Qsys_mg1_breakdown() {}

    /**
     * @param lambda Poisson arrival rate
     * @param mu     service rate, E[S] = 1/mu
     * @param cs     coefficient of variation of the service time
     * @param alpha  failure rate of an up server (0: no failures, the M/G/1)
     * @param ER     mean repair time
     * @param ER2    second raw moment of the repair time
     * @param rlst   repair LST at the arrival rate, R*(lambda), in (0,1)
     * @return W, Wq = W - 1/mu, U = lambda/mu, Q = mean number in system
     */
    public static QsysMeanValueResult qsys_mg1_breakdown(double lambda, double mu, double cs, double alpha,
                                                         double ER, double ER2, double rlst) {
        if (!(lambda > 0) || !(mu > 0) || Double.isInfinite(mu) || !(cs >= 0)) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mg1_breakdown needs lambda > 0, 0 < mu < Inf and cs >= 0");
        }
        if (!(alpha >= 0) || Double.isInfinite(alpha)) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mg1_breakdown needs a finite failure rate alpha >= 0");
        }
        if (!(ER > 0) || Double.isInfinite(ER) || !(ER2 >= ER * ER * (1 - 1e-12)) || Double.isInfinite(ER2)) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mg1_breakdown needs a repair time with 0 < E[R] < Inf and E[R]^2 <= E[R^2] < Inf");
        }
        if (!(rlst > 0 && rlst < 1)) {
            throw new LineInputException(ErrorId.input("Argument"), "the repair LST at lambda, R*(lambda), must lie in (0,1)");
        }
        double ES = 1.0 / mu;
        double ES2 = (1.0 + cs * cs) / (mu * mu);
        double avail = 1.0 + alpha * ER;
        double EC = ES * avail;
        double EC2 = ES2 * avail * avail + alpha * ES * ER2;
        double a = lambda * EC;
        if (a >= 1.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"),
                    String.format("System is unstable: lambda E[S] (1 + alpha E[R]) = %.6f >= 1", a));
        }
        double p = alpha / (lambda + alpha);
        double ED = p * (ER - (1.0 - rlst) / lambda) / (1.0 - p * rlst);
        double ED2 = p * (ER2 - 2.0 * ER / lambda + 2.0 * (1.0 - rlst) / (lambda * lambda)) / (1.0 - p * rlst);
        double EC0 = ED + EC;
        double EC02 = ED2 + 2.0 * ED * EC + EC2;
        double a0 = lambda * EC0;
        double a2 = lambda * lambda * EC2;
        double a02 = lambda * lambda * EC02;
        double Q = ((2.0 * a0 + a02) * (1.0 - a) + a0 * a2) / (2.0 * (1.0 - a) * (1.0 - a + a0));
        double W = Q / lambda;
        return new QsysMeanValueResult(W, W - ES, lambda * ES, Q);
    }
}

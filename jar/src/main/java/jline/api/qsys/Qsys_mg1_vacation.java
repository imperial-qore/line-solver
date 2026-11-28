/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;

/**
 * M/G/1 (and M^X/G/1) FCFS queue with exhaustive service and server
 * vacations. Port of MATLAB qsys_mg1_vacation.m.
 *
 * <ul>
 * <li>"multiple" (Haverkort 1998, eq. 5.38 and 5.41): Wq = E[V^2]/(2E[V]) + Wq(M^X/G/1);</li>
 * <li>"single" (Haverkort 1998, eq. 5.39): Wq = lambda E[V^2] / (2 (V*(lambda) + lambda E[V])) + Wq(M^X/G/1),
 * with V*(lambda) the vacation LST at the batch arrival rate.</li>
 * </ul>
 * lambda is the batch rate and each batch brings X jobs with moments EX, EX2.
 */
public final class Qsys_mg1_vacation {
    private Qsys_mg1_vacation() {}

    /** Multiple vacations with single (unit-batch) Poisson arrivals. */
    public static QsysMeanValueResult qsys_mg1_vacation(double lambda, double mu, double cs, double EV, double EV2) {
        return qsys_mg1_vacation(lambda, mu, cs, EV, EV2, "multiple", Double.NaN, 1.0, 1.0);
    }

    /**
     * Full form.
     *
     * @param lambda (batch) arrival rate
     * @param mu     service rate of a job
     * @param cs     coefficient of variation of the service time
     * @param EV     mean vacation time (EV > 0)
     * @param EV2    second raw moment of the vacation time
     * @param policy "multiple" or "single"
     * @param vlst   vacation LST at lambda, V*(lambda); read only by "single"
     * @param EX     mean batch size (1 for single arrivals)
     * @param EX2    second raw moment of the batch size (1 for single arrivals)
     * @return W, Wq, U = lambda EX / mu, Q = lambda EX W
     */
    public static QsysMeanValueResult qsys_mg1_vacation(double lambda, double mu, double cs, double EV, double EV2,
                                                        String policy, double vlst, double EX, double EX2) {
        if (!(EV > 0) || Double.isInfinite(EV) || !(EV2 >= EV * EV * (1 - 1e-12)) || Double.isInfinite(EV2)) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mg1_vacation needs a vacation with 0 < E[V] < Inf and E[V]^2 <= E[V^2] < Inf");
        }
        QsysMeanValueResult base = Qsys_mxg1.qsys_mxg1(lambda, mu, cs, EX, EX2);
        String pol = policy == null ? "multiple" : policy.toLowerCase();
        double Wvac;
        if ("multiple".equals(pol)) {
            Wvac = EV2 / (2.0 * EV);
        } else if ("single".equals(pol)) {
            if (!(vlst >= 0 && vlst < 1)) {
                throw new LineInputException(ErrorId.input("Argument"), "the vacation LST at lambda must lie in [0,1) for a vacation with E[V] > 0");
            }
            Wvac = lambda * EV2 / (2.0 * (vlst + lambda * EV));
        } else {
            throw new LineInputException(ErrorId.input("Argument"), "unknown vacation policy '" + policy + "'; use 'multiple' or 'single'");
        }
        double Wq = base.Wq + Wvac;
        double W = Wq + 1.0 / mu;
        return new QsysMeanValueResult(W, Wq, lambda * EX / mu, lambda * EX * W);
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;

/**
 * M^X/G/1 FCFS queue with batch Poisson arrivals. Port of MATLAB qsys_mxg1.m.
 *
 * <p>With E[S] = 1/mu and E[S^2] = (1+cs^2)/mu^2 (Haverkort 1998, eq. 5.31):
 * Wq = lambda E[S^2] / (2(1-rho)) + E[X(X-1)] E[S] / (2 E[X] (1-rho)), where
 * lambda = lambdaBatch E[X] and rho = lambda E[S]. cs = 1 gives qsys_mxm1 and a
 * batch size of 1 gives qsys_mg1.</p>
 */
public final class Qsys_mxg1 {
    private Qsys_mxg1() {}

    /**
     * M^X/G/1 from the first two raw moments of the batch size.
     *
     * @param lambdaBatch batch arrival rate
     * @param mu          service rate of a job
     * @param cs          coefficient of variation of the service time
     * @param EX          mean batch size
     * @param EX2         second raw moment of the batch size
     * @return W, Wq, U = rho, Q = lambda W
     */
    public static QsysMeanValueResult qsys_mxg1(double lambdaBatch, double mu, double cs, double EX, double EX2) {
        if (!(lambdaBatch > 0) || !(mu > 0) || !(cs >= 0) || Double.isInfinite(mu)) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mxg1 needs lambda_batch > 0, 0 < mu < Inf and cs >= 0");
        }
        if (!(EX >= 1) || !(EX2 >= EX * EX * (1 - 1e-12))) {
            throw new LineInputException(ErrorId.input("Argument"), "qsys_mxg1 needs a batch size of mean >= 1 with E[X^2] >= E[X]^2");
        }
        double ES = 1.0 / mu;
        double ES2 = (1.0 + cs * cs) / (mu * mu);
        double lambda = lambdaBatch * EX;
        double rho = lambda * ES;
        if (rho >= 1.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), String.format("System is unstable: rho = %.6f >= 1", rho));
        }
        double Wq = lambda * ES2 / (2.0 * (1.0 - rho)) + (EX2 - EX) * ES / (2.0 * EX * (1.0 - rho));
        double W = Wq + ES;
        return new QsysMeanValueResult(W, Wq, rho, lambda * W);
    }

    /**
     * M^X/G/1 from a batch-size pmf (weights are renormalised).
     */
    public static QsysMeanValueResult qsys_mxg1(double lambdaBatch, double mu, double cs, double[] batchSizes, double[] pmf) {
        if (batchSizes.length != pmf.length) {
            throw new LineInputException(ErrorId.input("Argument"), "Batch sizes and PMF must have the same length");
        }
        double sum = 0.0;
        for (double p : pmf) {
            if (p < 0) {
                throw new LineInputException(ErrorId.input("Argument"), "The batch-size PMF must be nonnegative with a positive sum");
            }
            sum += p;
        }
        if (!(sum > 0)) {
            throw new LineInputException(ErrorId.input("Argument"), "The batch-size PMF must be nonnegative with a positive sum");
        }
        double EX = 0.0;
        double EX2 = 0.0;
        for (int i = 0; i < batchSizes.length; i++) {
            double p = pmf[i] / sum;
            EX += batchSizes[i] * p;
            EX2 += batchSizes[i] * batchSizes[i] * p;
        }
        return qsys_mxg1(lambdaBatch, mu, cs, EX, EX2);
    }

    /**
     * M^X/G/1 from the mean and variance of the batch size.
     */
    public static QsysMeanValueResult qsys_mxg1_var(double lambdaBatch, double mu, double cs, double EX, double varX) {
        return qsys_mxg1(lambdaBatch, mu, cs, EX, varX + EX * EX);
    }
}

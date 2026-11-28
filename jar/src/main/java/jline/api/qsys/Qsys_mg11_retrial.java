/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.constant.RetrialPolicy;

/**
 * Exact mean performance of the M/G/1/1 retrial queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_mg11_retrial.m}. Poisson arrivals of
 * rate lambda, one server with a general service time of rate mu and squared
 * coefficient of variation cs^2, no waiting room, and blocked customers that join
 * an orbit and retry after exponential delays.
 *
 * <p>LINEAR (default, classical): each orbiting customer retries at rate nu
 * (Falin and Templeton 1997, Sec. 1.3):
 * E[Norb] = lambda^2 b2/(2(1-rho)) + lambda rho/(nu(1-rho)), rho &lt; 1.
 *
 * <p>CONSTANT: the orbit retries at rate nu whatever its size; with
 * a = nu/(lambda+nu), E[N] = (rho(1-rho) + lambda^2 b2/2)/(a - rho), rho &lt; a.
 *
 * <p>References: G. I. Falin and J. G. C. Templeton, Retrial Queues, Chapman and
 * Hall, 1997; T. Phung-Duc, Retrial queueing models: a survey on theory and
 * applications, arXiv:1906.09560, 2019, Sec. 3.1.
 */
public final class Qsys_mg11_retrial {

    private Qsys_mg11_retrial() {
    }

    /** Mean performance of the M/G/1/1 retrial queue. */
    public static final class Result {
        /** Mean number in system (orbit plus server). */
        public final double N;
        /** Mean number in orbit. */
        public final double Norb;
        /** Mean response time N/lambda. */
        public final double R;
        /** Server utilization rho = lambda/mu. */
        public final double U;
        /** 1 - rho. */
        public final double probIdle;
        /** Probability that an arrival finds the server busy (rho by PASTA). */
        public final double probBlock;
        /** Norb/lambda. */
        public final double meanOrbitTime;
        /** Expected failed retrials per customer (LINEAR only, NaN under CONSTANT). */
        public final double meanRetrials;
        /** P(N=0) (CONSTANT only, NaN under LINEAR). */
        public final double probEmpty;
        /** Throughput (lambda). */
        public final double throughput;
        /** Retrial policy. */
        public final int policy;

        Result(double N, double Norb, double R, double U, double probIdle, double probBlock, double meanOrbitTime,
               double meanRetrials, double probEmpty, double throughput, int policy) {
            this.N = N;
            this.Norb = Norb;
            this.R = R;
            this.U = U;
            this.probIdle = probIdle;
            this.probBlock = probBlock;
            this.meanOrbitTime = meanOrbitTime;
            this.meanRetrials = meanRetrials;
            this.probEmpty = probEmpty;
            this.throughput = throughput;
            this.policy = policy;
        }
    }

    /** LINEAR policy. */
    public static Result qsys_mg11_retrial(double lambda, double mu, double cs, double nu) {
        return qsys_mg11_retrial(lambda, mu, cs, nu, RetrialPolicy.LINEAR);
    }

    /**
     * @param lambda arrival rate
     * @param mu     service rate (mean service time 1/mu)
     * @param cs     coefficient of variation of the service time
     * @param nu     retrial rate (per customer under LINEAR, of the orbit under CONSTANT)
     * @param policy RetrialPolicy.LINEAR or RetrialPolicy.CONSTANT
     */
    public static Result qsys_mg11_retrial(double lambda, double mu, double cs, double nu, int policy) {
        if (lambda <= 0 || mu <= 0 || cs < 0 || nu <= 0) {
            throw new IllegalArgumentException("Rates must be positive and the coefficient of variation non-negative.");
        }
        double rho = lambda / mu;
        double b2 = (1 + cs * cs) / (mu * mu);
        double Norb;
        switch (policy) {
            case RetrialPolicy.LINEAR:
                if (rho >= 1) {
                    throw new LineInputException(ErrorId.input("Unstable"),
                            String.format("unstable retrial queue: rho = %g >= 1", rho));
                }
                Norb = lambda * lambda * b2 / (2 * (1 - rho)) + lambda * rho / (nu * (1 - rho));
                break;
            case RetrialPolicy.CONSTANT: {
                double a = nu / (lambda + nu);
                if (rho >= a) {
                    throw new LineInputException(ErrorId.input("Unstable"),
                            String.format("unstable retrial queue: rho = %g >= nu/(lambda+nu) = %g", rho, a));
                }
                Norb = (rho * (1 - rho) + lambda * lambda * b2 / 2) / (a - rho) - rho;
                break;
            }
            default:
                throw new IllegalArgumentException("Unknown retrial policy " + policy + ".");
        }
        double U = rho;
        double N = Norb + rho;
        double R = N / lambda;
        // Blocked arrivals (rate lambda*rho) all enter eventually, so that is the
        // rate of successful retrials; under LINEAR the orbit attempts at rate
        // nu*E[Norb]. Under CONSTANT the attempt rate needs the whole service law.
        double meanRetrials = (policy == RetrialPolicy.LINEAR) ? Math.max(nu * Norb - lambda * rho, 0) / lambda : Double.NaN;
        double probEmpty = (policy == RetrialPolicy.CONSTANT) ? 1 - rho * (lambda + nu) / nu : Double.NaN;
        return new Result(N, Norb, R, U, 1 - rho, rho, Norb / lambda, meanRetrials, probEmpty, lambda, policy);
    }
}

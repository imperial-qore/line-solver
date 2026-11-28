/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.constant.RetrialPolicy;

/**
 * Exact stationary distribution of the M/M/1/1 retrial queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_mm11_retrial.m}. P0[n] is the
 * probability that the server is idle with n customers in orbit, P1[n] that it is
 * busy with n in orbit, for n = 0..nmax (default: the smallest nmax leaving a tail
 * mass below 1e-12). N and Norb are the exact means (not truncated).
 *
 * <p>LINEAR (default): with rho = lambda/mu and a = lambda/nu (Falin and Templeton
 * 1997, Sec. 1.2), given the server state the orbit size is negative binomial.
 * CONSTANT: the levels decay geometrically with ratio r = lambda(lambda+nu)/(mu nu)
 * (Fayolle 1986), stable iff r &lt; 1.
 */
public final class Qsys_mm11_retrial {

    private Qsys_mm11_retrial() {
    }

    /** Stationary probabilities and exact means. */
    public static final class Result {
        public final double[] P0;
        public final double[] P1;
        public final double N;
        public final double Norb;

        Result(double[] P0, double[] P1, double N, double Norb) {
            this.P0 = P0;
            this.P1 = P1;
            this.N = N;
            this.Norb = Norb;
        }
    }

    /** LINEAR policy, automatic truncation. */
    public static Result qsys_mm11_retrial(double lambda, double mu, double nu) {
        return qsys_mm11_retrial(lambda, mu, nu, RetrialPolicy.LINEAR, -1);
    }

    /** Automatic truncation. */
    public static Result qsys_mm11_retrial(double lambda, double mu, double nu, int policy) {
        return qsys_mm11_retrial(lambda, mu, nu, policy, -1);
    }

    /**
     * @param nmax highest orbit level returned, negative for the automatic tail rule
     */
    public static Result qsys_mm11_retrial(double lambda, double mu, double nu, int policy, int nmax) {
        if (lambda <= 0 || mu <= 0 || nu <= 0) {
            throw new IllegalArgumentException("Rates must be positive.");
        }
        double rho = lambda / mu;
        double tailTol = 1e-12;
        double Norb;
        double[] P0;
        double[] P1;
        switch (policy) {
            case RetrialPolicy.LINEAR: {
                if (rho >= 1) {
                    throw new LineInputException(ErrorId.input("Unstable"),
                            String.format("unstable retrial queue: rho = %g >= 1", rho));
                }
                double a = lambda / nu;
                Norb = rho * rho / (1 - rho) + lambda * rho / (nu * (1 - rho));
                double c0 = Math.pow(1 - rho, a + 1);
                java.util.List<Double> l0 = new java.util.ArrayList<Double>();
                java.util.List<Double> l1 = new java.util.ArrayList<Double>();
                l0.add(c0);
                l1.add(rho * c0);
                double t0 = 1, t1 = 1, mass = c0 + rho * c0;
                int n = 0;
                while ((nmax < 0 && 1 - mass > tailTol) || (nmax >= 0 && n < nmax)) {
                    n++;
                    t0 = t0 * rho * (a + n - 1) / n;
                    t1 = t1 * rho * (a + n) / n;
                    l0.add(c0 * t0);
                    l1.add(rho * c0 * t1);
                    mass += c0 * t0 + rho * c0 * t1;
                    if (n > 1e7) {
                        throw new RuntimeException("Orbit distribution did not reach the tail tolerance within 1e7 levels.");
                    }
                }
                P0 = new double[l0.size()];
                P1 = new double[l1.size()];
                for (int i = 0; i < P0.length; i++) {
                    P0[i] = l0.get(i);
                    P1[i] = l1.get(i);
                }
                break;
            }
            case RetrialPolicy.CONSTANT: {
                double r = lambda * (lambda + nu) / (mu * nu);
                if (r >= 1) {
                    throw new LineInputException(ErrorId.input("Unstable"),
                            String.format("unstable retrial queue: lambda*(lambda+nu)/(mu*nu) = %g >= 1", r));
                }
                double g = lambda / (lambda + nu);
                double p00 = 1 / (1 + g * r / (1 - r) + rho / (1 - r));
                if (nmax < 0) {
                    nmax = (r > 0) ? Math.max(0, (int) Math.ceil(Math.log(tailTol * (1 - r)) / Math.log(r))) : 0;
                }
                P0 = new double[nmax + 1];
                P1 = new double[nmax + 1];
                for (int n = 0; n <= nmax; n++) {
                    double rn = Math.pow(r, n);
                    P1[n] = rho * rn * p00;
                    P0[n] = g * rn * p00;
                }
                P0[0] = p00;
                // E[orbit] = sum_n n (P0+P1) = (g + rho) p00 r/(1-r)^2
                Norb = (g + rho) * p00 * r / ((1 - r) * (1 - r));
                break;
            }
            default:
                throw new IllegalArgumentException("Unknown retrial policy " + policy + ".");
        }
        return new Result(P0, P1, Norb + rho, Norb);
    }
}

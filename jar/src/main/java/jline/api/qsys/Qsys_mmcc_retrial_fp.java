/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

/**
 * Fixed-point approximation for the M/M/c/c retrial queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_mmcc_retrial_fp.m}. Customers
 * arrive at rate lambda to a system of c servers each of rate mu, with no
 * waiting room; a blocked customer joins an orbit and retries. Under the
 * assumption that the retrial rate is small relative to the service rate, the
 * total arrival flow (fresh plus retrial) is approximated by a Poisson process
 * of rate lambda + r, with r the solution of
 *
 * <pre>
 *   r = (lambda + r) B(lambda/mu + r/mu, c),
 * </pre>
 *
 * B(a, c) being the Erlang-B blocking probability at offered load a.
 *
 * <p>With non-persistent customers (Phung-Duc 2019, Sec. 3.2), a blocked fresh
 * customer joins the orbit with probability p and a blocked retrial customer
 * returns to it with probability q. The orbit then sends retrials at the rate
 *
 * <pre>
 *   r = lambda p B / (1 - q B),   B = B((lambda + r)/mu, c),
 * </pre>
 *
 * which is the equation above when p = q = 1. A fresh customer is lost with
 * probability lossProb = B(1-p) + B p (1-q) B/(1-qB), zero when p = q = 1.
 *
 * <p>References: Cohen (1957); Phung-Duc, "Retrial Queueing Models: A Survey on
 * Theory and Applications", 2019, Eq. (1).
 */
public final class Qsys_mmcc_retrial_fp {

    private Qsys_mmcc_retrial_fp() {
    }

    /** Blocking probability, orbit-induced rate and iteration count. */
    public static final class Result {
        /** Fraction of arrivals blocked, hence retried. */
        public final double blocProb;
        /** Additional arrival rate contributed by retrials. */
        public final double r;
        /** Iterations taken to converge. */
        public final int niter;
        /** Probability that a fresh customer is eventually lost (0 when p = q = 1). */
        public final double lossProb;

        Result(double blocProb, double r, int niter) {
            this(blocProb, r, niter, 0.0);
        }

        Result(double blocProb, double r, int niter, double lossProb) {
            this.blocProb = blocProb;
            this.r = r;
            this.niter = niter;
            this.lossProb = lossProb;
        }
    }

    /** The fixed point at the reference defaults tol = 1e-10, maxiter = 10000. */
    public static Result qsys_mmcc_retrial_fp(double lambda, double mu, int c) {
        return qsys_mmcc_retrial_fp(lambda, mu, c, 1e-10, 10000);
    }

    /**
     * The retrial fixed point.
     *
     * @param lambda  fresh arrival rate
     * @param mu      service rate per server
     * @param c       number of servers, equal to the capacity
     * @param tol     convergence tolerance on r
     * @param maxiter iteration cap
     */
    public static Result qsys_mmcc_retrial_fp(double lambda, double mu, int c, double tol,
                                              int maxiter) {
        return qsys_mmcc_retrial_fp(lambda, mu, c, tol, maxiter, 1.0, 1.0);
    }

    /**
     * The retrial fixed point with non-persistent customers.
     *
     * @param lambda  fresh arrival rate
     * @param mu      service rate per server
     * @param c       number of servers, equal to the capacity
     * @param tol     convergence tolerance on r
     * @param maxiter iteration cap
     * @param p       probability that a blocked fresh customer joins the orbit
     * @param q       probability that a blocked retrial customer stays in the orbit
     */
    public static Result qsys_mmcc_retrial_fp(double lambda, double mu, int c, double tol,
                                              int maxiter, double p, double q) {
        if (p < 0 || p > 1 || q < 0 || q > 1) {
            throw new IllegalArgumentException("The join and persistence probabilities P and Q must be in [0, 1].");
        }
        if (q >= 1 && p > 0 && lambda * p / mu >= c) {
            // a persistent orbit grows without bound: no fixed point exists
            throw new jline.io.LineInputException(jline.io.ErrorId.input("Unstable"), String.format(
                    "unstable retrial queue: lambda*p/mu = %g >= c = %d, the persistent orbit grows without bound",
                    lambda * p / mu, c));
        }
        double r = 0.0;
        int niter = 0;
        for (int iter = 1; iter <= maxiter; iter++) {
            niter = iter;
            double a = (lambda + r) / mu;
            double b = erlangB(a, c);
            // r = lambda*p*B + q*B*r, solved by the same iteration as Cohen's
            // r = (lambda + r)*B, to which it reduces when p = q = 1
            double rNew = lambda * p * b + q * b * r;
            if (Math.abs(rNew - r) < tol) {
                r = rNew;
                break;
            }
            r = rNew;
        }
        double blocProb = erlangB((lambda + r) / mu, c);
        double lossProb = blocProb * (1 - p) + blocProb * p * (1 - q) * blocProb / (1 - q * blocProb);
        return new Result(blocProb, r, niter, lossProb);
    }

    /** Erlang-B by the recursion B_i = a B_{i-1}/(i + a B_{i-1}), numerically stable. */
    public static double erlangB(double a, int c) {
        double B = 1.0;
        for (int i = 1; i <= c; i++) {
            B = a * B / (i + a * B);
        }
        return B;
    }
}

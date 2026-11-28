/**
 * CTMC stationary distribution by the power method on the uniformised DTMC
 *
 * Iterates x <- x*P with P = I + Q/q and q = 1.1*max|q_ii|, the uniformisation rate of
 * Ctmc_uniformization (Stewart 1994, sec. 3.1; Haverkort 1998, sec. 15.1.3). Because q
 * exceeds every exit rate each state of P keeps a self-loop, so P is aperiodic even when
 * the embedded jump chain of Q is periodic, and the iteration converges on any
 * irreducible generator.
 *
 * Q is an infinitesimal generator; the stationary row vector p solves p*Q = 0,
 * sum(p) = 1. Defaults: tol = 1e-12, maxiter = 10000, p0 uniform. relres is the scaled
 * residual |p*Q|_1/max|q_ii| of the returned p. flag: 0 converged, 1 maxiter reached,
 * 2 a state has zero outflow (diagonal splitting undefined; not for the power method),
 * 4 breakdown (a sweep summed to zero or a non-finite value). iter counts sweeps.
 * Callers must check flag, as for {@link Ctmc_gmres} and {@link Ctmc_bicgstab}.
 *
 * Reducible chains: with one closed class the iteration converges to the unique
 * stationary vector; with several it converges to the one reached from p0, the same
 * non-uniqueness the Krylov solvers meet as a singular system.
 *
 * Twin of MATLAB ctmc_power.m. Reference: W. J. Stewart, Introduction to the Numerical
 * Solution of Markov Chains, Princeton University Press, 1994.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Ctmc_power {
    private Ctmc_power() {}

    public static final double DEFAULT_TOL = StationarySweep.DEFAULT_TOL;
    public static final int DEFAULT_MAXITER = StationarySweep.DEFAULT_MAXITER;

    /** Outcome: row vector p, flag, scaled residual relres and sweep count iter. */
    public static final class Result {
        public final Matrix p;
        public final int flag;
        public final double relres;
        public final int iter;

        Result(StationarySweep.Outcome o) {
            this.p = o.p;
            this.flag = o.flag;
            this.relres = o.relres;
            this.iter = o.iter;
        }
    }

    /** Stationary vector with the default tolerance, sweep cap and uniform start. */
    public static Result ctmc_power(Matrix Q) {
        return ctmc_power(Q, DEFAULT_TOL, DEFAULT_MAXITER, null);
    }

    /**
     * @param Q       infinitesimal generator
     * @param tol     residual tolerance (<= 0 selects the default)
     * @param maxiter sweep cap (<= 0 selects the default)
     * @param p0      initial vector, or null for uniform
     */
    public static Result ctmc_power(Matrix Q, double tol, int maxiter, Matrix p0) {
        return new Result(StationarySweep.run(StationarySweep.KIND_POWER, Q, tol, maxiter, 0.0, p0));
    }
}

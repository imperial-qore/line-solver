/**
 * CTMC stationary distribution by successive over-relaxation
 *
 * Solves Q'*x = 0 by x <- (D + omega*L)^{-1}((1-omega)*D - omega*U)x with
 * Q' = D + L + U, renormalised to sum 1 (Stewart 1994, sec. 3.2; Haverkort 1998,
 * sec. 15.1.3); omega = 1 is Gauss-Seidel. A fixed omega must lie in (0,2). With
 * omega <= 0 (the default) it is chosen adaptively: start at 1 and every 10 sweeps
 * estimate the SOR spectral radius lambda from the ratio of successive iterate
 * differences, recover the Jacobi radius from Young's relation
 * mu^2 = (lambda+omega-1)^2/(lambda*omega^2) and raise omega to 2/(1+sqrt(1-mu^2))
 * (Carre 1961; Young 1971), capped at 1.95; a hundredfold residual growth after a change
 * resets omega to 1 for good. The result reports the omega in use at the stop.
 *
 * Q is an infinitesimal generator; the stationary row vector p solves p*Q = 0,
 * sum(p) = 1. Defaults: tol = 1e-12, maxiter = 10000, p0 uniform. relres is the scaled
 * residual |p*Q|_1/max|q_ii| of the returned p. flag: 0 converged, 1 maxiter reached,
 * 2 a state has zero outflow, 4 breakdown. iter counts sweeps. Callers must check flag,
 * as for {@link Ctmc_gmres} and {@link Ctmc_bicgstab}. Reducible chains behave as for
 * {@link Ctmc_gaussseidel}.
 *
 * Twin of MATLAB ctmc_sor.m. Reference: W. J. Stewart, Introduction to the Numerical
 * Solution of Markov Chains, Princeton University Press, 1994.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Ctmc_sor {
    private Ctmc_sor() {}

    public static final double DEFAULT_TOL = StationarySweep.DEFAULT_TOL;
    public static final int DEFAULT_MAXITER = StationarySweep.DEFAULT_MAXITER;

    /** Outcome: row vector p, flag, scaled residual relres, sweep count iter and final omega. */
    public static final class SorResult {
        public final Matrix p;
        public final int flag;
        public final double relres;
        public final int iter;
        public final double omega;

        SorResult(StationarySweep.Outcome o) {
            this.p = o.p;
            this.flag = o.flag;
            this.relres = o.relres;
            this.iter = o.iter;
            this.omega = o.omega;
        }
    }

    /** Adaptive SOR with the default tolerance, sweep cap and uniform start. */
    public static SorResult ctmc_sor(Matrix Q) {
        return ctmc_sor(Q, DEFAULT_TOL, DEFAULT_MAXITER, 0.0, null);
    }

    /**
     * @param Q       infinitesimal generator
     * @param tol     residual tolerance (<= 0 selects the default)
     * @param maxiter sweep cap (<= 0 selects the default)
     * @param omega   relaxation factor in (0,2), or <= 0 for the adaptive choice
     * @param p0      initial vector, or null for uniform
     */
    public static SorResult ctmc_sor(Matrix Q, double tol, int maxiter, double omega, Matrix p0) {
        return new SorResult(StationarySweep.run(StationarySweep.KIND_SOR, Q, tol, maxiter, omega, p0));
    }
}

/**
 * @file 1-Limited Polling System Analysis
 *
 * Implements analysis algorithms for 1-limited polling systems where the
 * server serves at most one customer per visit to each queue. Provides
 * performance evaluation for multi-queue polling systems with limited service.
 *
 * @since LINE 3.0
 */
package jline.api.polling;

import jline.api.mam.Map_lambda;
import jline.api.mam.Map_mean;
import jline.api.mam.Map_moment;
import jline.api.mam.Map_var;
import jline.util.matrix.MatrixCell;

public final class Polling_qsys_1limited {
    private Polling_qsys_1limited() {}

    /**
     * Computes the approximate (Boxma-Meister; exact for symmetric systems) mean waiting time solution for a polling system with open arrivals.
     * The system assumes that all queues use 1-limited service discipline.
     *
     * Reference: O. J. Boxma and B. Meister, "Waiting-time approximations for cyclic-service
     * systems with switch-over times", SIGMETRICS/PERFORMANCE '86, pp. 254-262.
     *
     * @param arvMAPs    arrival process MAPs
     * @param svcMAPs    service process MAPs
     * @param switchMAPs switching times MAPs
     * @return mean waiting times for each queue in the system
     */
    public static double[] polling_qsys_1limited(MatrixCell[] arvMAPs, MatrixCell[] svcMAPs, MatrixCell[] switchMAPs) {
        int n = arvMAPs.length;
        double[] lambda = new double[n];
        double[] b = new double[n];
        double[] b2 = new double[n];
        double[] r1 = new double[n];
        double[] delta2 = new double[n];
        for (int i = 0; i < n; i++) {
            lambda[i] = Map_lambda.map_lambda(arvMAPs[i]);
            b[i] = Map_mean.map_mean(svcMAPs[i]);
            b2[i] = Map_moment.map_moment(svcMAPs[i], 2);
            r1[i] = Map_mean.map_mean(switchMAPs[i]);
            delta2[i] = Map_var.map_var(switchMAPs[i]);
        }
        return polling_qsys_1limited(lambda, b, b2, r1, delta2);
    }

    /**
     * Moment form. The formulas read only the per-queue arrival rate, the first
     * two service moments and the switchover mean and variance, so a caller
     * holding a law with no MAP (a Det or Uniform switchover, a general service)
     * passes those directly instead of a MAP surrogate of the wrong variance.
     *
     * @param lambda per-queue Poisson arrival rate
     * @param b      per-queue mean service time E[S]
     * @param b2     per-queue second service moment E[S^2]
     * @param r1     mean of the switchover out of each queue (Takagi's r_i)
     * @param delta2 variance of the switchover out of each queue
     * @return mean waiting time per queue
     */
    public static double[] polling_qsys_1limited(double[] lambda, double[] b, double[] b2,
                                 double[] r1, double[] delta2) {
        int n = lambda.length;
        double[] rho1 = new double[n];
        double rho = 0.0;
        double r = 0.0;
        double d = 0.0;
        for (int i = 0; i < n; i++) {
            rho1[i] = lambda[i] * b[i];
            rho += rho1[i];
            r += r1[i];
            d += delta2[i];
        }

        double[] W = new double[n];
        double sumOfSquares = 0.0;
        for (int i = 0; i < rho1.length; i++) {
            sumOfSquares += rho1[i] * rho1[i];
        }
        double sumProduct = 0.0;
        for (int i = 0; i < lambda.length; i++) {
            sumProduct += lambda[i] * b2[i];
        }
        // Pseudo-conservation-law term: summed over ALL queues, not rho_i(1+rho_i) of queue i alone.
        double sumRhoOnePlusRho = 0.0;
        for (int i = 0; i < rho1.length; i++) {
            sumRhoOnePlusRho += rho1[i] * (1 + rho1[i]);
        }

        for (int i = 0; i < n; i++) {
            // Queue i is stable while rho + lambda_i r < 1. Past the boundary the formula turns negative, but the wait diverges.
            if (1 - rho - lambda[i] * r <= 0) {
                W[i] = Double.POSITIVE_INFINITY;
                continue;
            }
            W[i] = (1 - rho + rho1[i]) / (1 - rho - lambda[i] * r);

            W[i] = W[i] * (1 - rho) / ((1 - rho) * rho + sumOfSquares);
            W[i] = W[i] * (rho / (2 * (1 - rho)) * sumProduct + rho * d / 2 / r
                    + r / (2 * (1 - rho)) * sumRhoOnePlusRho);
        }
        return W;
    }
}

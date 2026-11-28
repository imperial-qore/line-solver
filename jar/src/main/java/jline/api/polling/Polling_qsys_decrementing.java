/**
 * @file Decrementing (Semiexhaustive) Polling System Analysis
 *
 * @since LINE 3.0
 */
package jline.api.polling;

import jline.api.mam.*;
import jline.util.matrix.MatrixCell;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
/**
 * Mean waiting-time analysis for a decrementing (semiexhaustive)
 * polling system with Poisson arrivals and general service and switchover times.
 * <p>
 * The decrementing discipline serves a queue until the number of jobs present drops
 * to one less than the number found at the polling instant. For a symmetric system of
 * N queues the mean message waiting time is given in closed form by Pittel (1973) and
 * Takagi (1984); see also Takagi, "Queuing Analysis of Polling Models", ACM Computing
 * Surveys 20(1), 1988, eq. (28):
 * <pre>
 *   E[W] = delta2/(2 r)
 *        + ( N lambda b2 (1 - lambda r) + (r + lambda delta2)(N - rho) )
 *          / ( 2 ( 1 - rho - lambda r (N - rho) ) )
 * </pre>
 * where lambda is the per-queue arrival rate, b and b2 the first and second moments of
 * the service time, r and delta2 the mean and variance of the per-queue switchover time,
 * and rho = N lambda b the total offered load. No exact closed-form expression for the
 * individual E[W_i] is known for asymmetric decrementing systems. There an
 * approximation is returned: E[W_i] = c f_i with
 * f_i = (1-rho_i)/(1-rho-lambda_i(1-rho_i)R), R the total switchover time, and c
 * chosen so that the W satisfy the exact pseudo-conservation law (see
 * {@link Polling_pcl}). It is exact for symmetric systems; against the exact CTMC
 * of two- and three-queue exponential systems its error was within about 15%.
 */
public final class Polling_qsys_decrementing {
    private Polling_qsys_decrementing() {}

    /**
     * Computes mean waiting times for a decrementing polling system (exact when
     * symmetric, PCL-scaled approximation otherwise).
     *
     * @param arvMAPs    per-class arrival MAPs (assumed Poisson; only the rate is used)
     * @param svcMAPs    per-class service MAPs (first and second moments are used)
     * @param switchMAPs per-class switchover MAPs (mean and variance are used)
     * @return array of mean waiting times, one per class
     */
    public static double[] polling_qsys_decrementing(MatrixCell[] arvMAPs,
                                                     MatrixCell[] svcMAPs,
                                                     MatrixCell[] switchMAPs) {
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
        return polling_qsys_decrementing(lambda, b, b2, r1, delta2);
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
    public static double[] polling_qsys_decrementing(double[] lambda, double[] b, double[] b2,
                                     double[] r1, double[] delta2) {
        int n = lambda.length;

        // The exact result of Takagi (1984) requires a symmetric system: identical
        // arrival, service and switchover parameters across all queues.
        double tol = 1e-6;
        for (int i = 1; i < n; i++) {
            if (relDiff(lambda[i], lambda[0]) > tol
                    || relDiff(b[i], b[0]) > tol
                    || relDiff(b2[i], b2[0]) > tol
                    || relDiff(r1[i], r1[0]) > tol
                    || relDiff(delta2[i], delta2[0]) > tol) {
                return asymmetric(lambda, b, b2, r1, delta2);
            }
        }

        double N = n;
        double lam = lambda[0];
        double b2s = b2[0];
        double r = r1[0];
        double d2 = delta2[0];
        double rho = N * lam * b[0];

        double denom = 2.0 * (1.0 - rho - lam * r * (N - rho));
        if (denom <= 0.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "Decrementing polling system is unstable: "
                    + "rho + lambda*r*(N-rho) >= 1.");
        }

        // Mean residual switchover time; zero when there is no switchover (r = 0).
        double residualSwitchover = (r > 0.0) ? d2 / (2.0 * r) : 0.0;

        double W = residualSwitchover
                + (N * lam * b2s * (1.0 - lam * r) + (r + lam * d2) * (N - rho)) / denom;

        double[] result = new double[n];
        for (int i = 0; i < n; i++) {
            result[i] = W;
        }
        return result;
    }

    /** PCL-scaled approximation for an asymmetric system (MATLAB parity). */
    private static double[] asymmetric(double[] lambda, double[] b, double[] b2,
                                       double[] r1, double[] delta2) {
        int n = lambda.length;
        double rho = 0.0, R = 0.0;
        for (int i = 0; i < n; i++) {
            rho += lambda[i] * b[i];
            R += r1[i];
        }
        double[] f = new double[n];
        boolean unstable = rho >= 1.0;
        for (int i = 0; i < n; i++) {
            double rhoi = lambda[i] * b[i];
            double den = 1.0 - rho - lambda[i] * (1.0 - rhoi) * R;
            if (den <= 0.0) {
                unstable = true;
            }
            f[i] = (1.0 - rhoi) / den;
        }
        if (unstable) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "Decrementing polling system is unstable: "
                    + "rho + lambda_i*(1-rho_i)*R >= 1 for some queue.");
        }
        char[] code = new char[n];
        java.util.Arrays.fill(code, 'D');
        Polling_pcl.Result pcl = Polling_pcl.polling_pcl(lambda, b, b2, r1, delta2, code);
        double wf = 0.0;
        for (int i = 0; i < n; i++) {
            wf += pcl.w[i] * f[i];
        }
        double c = pcl.rhs / wf;
        double[] W = new double[n];
        for (int i = 0; i < n; i++) {
            W[i] = c * f[i];
        }
        return W;
    }

    private static double relDiff(double a, double bb) {
        double scale = Math.max(Math.abs(a), Math.abs(bb));
        if (scale < 1e-30) {
            return 0.0;
        }
        return Math.abs(a - bb) / scale;
    }
}

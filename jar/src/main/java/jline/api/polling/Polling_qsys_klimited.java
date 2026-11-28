/**
 * @file K-Limited Polling System Analysis
 *
 * Approximate mean waiting times of a cyclic polling system with K-limited
 * service, by Fuhrmann's bound (Haverkort eq. 9.27; Takagi 1988 eq. 27).
 */
package jline.api.polling;

import jline.api.mam.Map_lambda;
import jline.api.mam.Map_mean;
import jline.api.mam.Map_moment;
import jline.api.mam.Map_var;
import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineNumericalException;
import jline.util.matrix.MatrixCell;

public final class Polling_qsys_klimited {
    private Polling_qsys_klimited() {}

    /**
     * MAP form. Queue i is served K_i-limited: a visit ends after K_i services
     * or when the queue empties (arrivals during the visit are eligible).
     *
     *   E[W_i] + b_i = (1-rho) / (1 - rho - lambda_i R / K_i) (E[W_i^E] + b_i)
     *
     * with E[W_i^E] the exact exhaustive wait of the same system and R the mean
     * total switchover per cycle. Exact for symmetric systems at K=1 and as K
     * grows; for asymmetric systems a queue-by-queue scaling.
     *
     * @param K one positive integer per queue, or a single entry for all queues
     * @return mean waiting time per queue
     */
    public static double[] polling_qsys_klimited(MatrixCell[] arvMAPs, MatrixCell[] svcMAPs,
                                                 MatrixCell[] switchMAPs, int[] K) {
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
        return polling_qsys_klimited(lambda, b, b2, r1, delta2, K);
    }

    /** MAP form with the same limit K at every queue. */
    public static double[] polling_qsys_klimited(MatrixCell[] arvMAPs, MatrixCell[] svcMAPs,
                                                 MatrixCell[] switchMAPs, int K) {
        return polling_qsys_klimited(arvMAPs, svcMAPs, switchMAPs, new int[]{K});
    }

    /**
     * Moment form (see Polling_qsys_exhaustive for the parameters).
     *
     * @param K one positive integer per queue, or a single entry for all queues
     */
    public static double[] polling_qsys_klimited(double[] lambda, double[] b, double[] b2,
                                                 double[] r1, double[] delta2, int[] K) {
        int n = lambda.length;
        int[] k = K;
        if (K != null && K.length == 1 && n != 1) {
            k = new int[n];
            java.util.Arrays.fill(k, K[0]);
        }
        boolean ok = k != null && k.length == n;
        for (int i = 0; ok && i < n; i++) {
            ok = k[i] >= 1;
        }
        if (!ok) {
            throw LineException.create(ErrorId.input("Argument"),
                    "K must be a positive integer, or one positive integer per queue.", null);
        }
        double rho = 0, R = 0;
        for (int i = 0; i < n; i++) {
            rho += lambda[i] * b[i];
            R += r1[i];
        }
        double[] den = new double[n];
        for (int i = 0; i < n; i++) {
            den[i] = 1 - rho - lambda[i] * R / k[i];
            if (den[i] <= 0) {
                throw new LineNumericalException(ErrorId.numerical("Instability"),
                        "The k-limited polling system is unstable: rho + lambda_i*R/K_i >= 1 at some queue.");
            }
        }
        double[] WE = Polling_qsys_exhaustive.polling_qsys_exhaustive(lambda, b, b2, r1, delta2);
        double[] W = new double[n];
        for (int i = 0; i < n; i++) {
            W[i] = (1 - rho) / den[i] * (WE[i] + b[i]) - b[i];
        }
        return W;
    }
}

/**
 * @file Pseudo-conservation law of cyclic polling systems
 *
 * @since LINE 3.0
 */
package jline.api.polling;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.constant.PollingType;

/**
 * Pseudo-conservation law of a cyclic polling system with Poisson arrivals
 * (Boxma and Groenendijk 1987; Takagi, "Queuing Analysis of Polling Models",
 * ACM Computing Surveys 20(1), 1988, eq. (10)). The law is exact for any mix of
 * exhaustive (E), gated (G), 1-limited (L) and decrementing (D) queues:
 * <pre>
 *   SUM_i w_i E[W_i] = rhs
 *
 *   w_i = rho_i                                   (E, G)
 *       = rho_i (1 - lambda_i R/(1-rho))           (L)
 *       = rho_i (1 - lambda_i (1-rho_i) R/(1-rho)) (D)
 *
 *   rhs = rho SUM_i lambda_i b2_i/(2(1-rho)) + rho Delta2/(2R)
 *       + R (rho - SUM_i rho_i^2)/(2(1-rho)) + R/(1-rho) SUM_{G,L} rho_i^2
 *       - R/(2(1-rho)) SUM_D rho_i lambda_i^2 b2_i
 * </pre>
 * where R and Delta2 are the mean and variance of the total switchover time
 * per cycle. Port of MATLAB {@code polling_pcl.m}.
 */
public final class Polling_pcl {
    private Polling_pcl() {}

    /** Weights and right-hand side of the law; {@code pcl = rhs / SUM(w)}. */
    public static final class Result {
        public double[] w;
        public double rhs;
        public double pcl;
    }

    /**
     * Pseudo-conservation law for one discipline at every queue.
     *
     * @param lambda per-queue Poisson arrival rate
     * @param b      per-queue mean service time
     * @param b2     per-queue second service moment
     * @param r1     mean switchover out of each queue
     * @param delta2 variance of the switchover out of each queue
     * @param type   polling discipline; K-limited and G-limited mean K=1
     */
    public static Result polling_pcl(double[] lambda, double[] b, double[] b2,
                                     double[] r1, double[] delta2, PollingType type) {
        char[] code = new char[lambda.length];
        java.util.Arrays.fill(code, code(type));
        return polling_pcl(lambda, b, b2, r1, delta2, code);
    }

    /**
     * Pseudo-conservation law for a per-queue mix of disciplines.
     *
     * @param code per-queue class: 'E', 'G', 'L' (1-limited) or 'D'
     */
    public static Result polling_pcl(double[] lambda, double[] b, double[] b2,
                                     double[] r1, double[] delta2, char[] code) {
        int n = lambda.length;
        double rho = 0.0, R = 0.0, D2 = 0.0, sumsq = 0.0, sumlb2 = 0.0;
        double[] rhoi = new double[n];
        for (int i = 0; i < n; i++) {
            rhoi[i] = lambda[i] * b[i];
            rho += rhoi[i];
            R += r1[i];
            D2 += delta2[i];
            sumsq += rhoi[i] * rhoi[i];
            sumlb2 += lambda[i] * b2[i];
        }
        Result res = new Result();
        res.w = new double[n];
        double sumGL = 0.0, sumD = 0.0, sumw = 0.0;
        for (int i = 0; i < n; i++) {
            char c = Character.toUpperCase(code[i]);
            switch (c) {
                case 'E':
                    res.w[i] = rhoi[i];
                    break;
                case 'G':
                    res.w[i] = rhoi[i];
                    sumGL += rhoi[i] * rhoi[i];
                    break;
                case 'L':
                    res.w[i] = rhoi[i] * (1.0 - lambda[i] * R / (1.0 - rho));
                    sumGL += rhoi[i] * rhoi[i];
                    break;
                case 'D':
                    res.w[i] = rhoi[i] * (1.0 - lambda[i] * (1.0 - rhoi[i]) * R / (1.0 - rho));
                    sumD += rhoi[i] * lambda[i] * lambda[i] * b2[i];
                    break;
                default:
                    throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"),
                            "polling_pcl: unsupported discipline '" + code[i] + "'.");
            }
            sumw += res.w[i];
        }
        double resid = (R > 0.0) ? rho * D2 / (2.0 * R) : 0.0;
        res.rhs = rho * sumlb2 / (2.0 * (1.0 - rho)) + resid
                + R * (rho - sumsq) / (2.0 * (1.0 - rho))
                + R / (1.0 - rho) * sumGL
                - R / (2.0 * (1.0 - rho)) * sumD;
        res.pcl = res.rhs / sumw;
        return res;
    }

    /** PCL class of a polling discipline; limited service stands for K=1. */
    static char code(PollingType type) {
        switch (type) {
            case EXHAUSTIVE:
                return 'E';
            case GATED:
                return 'G';
            case KLIMITED:
            case GLIMITED:
                return 'L';
            case DECREMENTING:
                return 'D';
            default:
                throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"),
                        "polling_pcl: unsupported polling type " + type + ".");
        }
    }
}

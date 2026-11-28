/**
 * @file Critical-loading asymptotic blocking of the stochastic knapsack
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import org.apache.commons.math3.special.Erf;

import jline.io.LineException;
import jline.util.matrix.Matrix;

/**
 * Normal approximation of multirate single-link blocking for large C.
 */
public final class Lossn_kr_asy {
    private Lossn_kr_asy() {}

    /**
     * Result of {@link #lossn_kr_asy(Matrix, Matrix, double)}.
     */
    public static final class LossnKrAsyResult {
        /** Approximate blocking probability of class k (1xK). */
        public Matrix B;
        /** Normalized spare capacity (C - sum b rho)/sqrt(C). */
        public double alpha;
        /** Normalized occupancy standard deviation. */
        public double sigma;
        /** Blocking per unit of call size, times sqrt(C). */
        public double delta;

        public LossnKrAsyResult(Matrix B, double alpha, double sigma, double delta) {
            this.B = B;
            this.alpha = alpha;
            this.sigma = sigma;
            this.delta = delta;
        }
    }

    /**
     * Normal approximation of multirate single-link blocking for large C.
     *
     * <p>In the critically loaded regime, where C and the offered loads grow
     * together with sum_k b_k rho_k / C -&gt; 1, the normalized occupancy of a
     * stochastic knapsack converges to a truncated multivariate normal law
     * (Kelly 1991; Ross 1995, Theorem 2.8) and blocking is asymptotically
     * proportional to the call size (Ross 1995, Corollary 2.7). For a knapsack
     * of fixed capacity C the resulting approximation is
     * <pre>
     *      alpha   = (C - sum_k b_k rho_k) / sqrt(C),
     *      sigma^2 = sum_k b_k^2 rho_k / C,
     *      delta   = phi(alpha/sigma) / (sigma Phi(alpha/sigma)),
     *      B_k     = b_k delta / sqrt(C),
     * </pre>
     * with phi and Phi the standard normal density and distribution function.
     * B_k is capped at 1. The approximation is accurate when |alpha| is small
     * (roughly below 1); far from critical loading use {@link Lossn_kr}
     * for the exact values, or {@link Lossn_asy} for the fluid (Kelly) limit.</p>
     *
     * <p>References: K. W. Ross, "Multiservice Loss Models for Broadband
     * Telecommunication Networks", Springer, 1995, Sec. 2.7. M. I. Reiman, "A
     * critically loaded multirate link with trunk reservation", Queueing Systems
     * 9, 1991.</p>
     *
     * @param rho offered load of class k (1xK, nonnegative)
     * @param b   bandwidth units held by a class-k call (1xK, nonnegative)
     * @param C   link capacity (positive)
     * @return approximate blocking B, and alpha, sigma, delta
     */
    public static LossnKrAsyResult lossn_kr_asy(Matrix rho, Matrix b, double C) {
        double[] r = rho.toArray1D();
        double[] bd = b.toArray1D();
        int K = r.length;
        if (bd.length != K) {
            throw new LineException(String.format("lossn_kr_asy: b has %d entries but rho has %d.",
                    bd.length, K));
        }
        for (int k = 0; k < K; k++) {
            if (r[k] < 0 || bd[k] < 0) {
                throw new LineException("lossn_kr_asy: rho and b must be nonnegative.");
            }
        }
        if (C <= 0) {
            throw new LineException("lossn_kr_asy: C must be a positive scalar.");
        }

        double sbr = 0.0;
        double sb2r = 0.0;
        for (int k = 0; k < K; k++) {
            sbr += bd[k] * r[k];
            sb2r += bd[k] * bd[k] * r[k];
        }
        double alpha = (C - sbr) / Math.sqrt(C);
        double sigma = Math.sqrt(sb2r / C);
        double[] B = new double[K];
        if (sigma == 0) {
            // no class asks for any bandwidth: nothing is ever blocked
            return new LossnKrAsyResult(Lossn_kr.rowVector(B), alpha, sigma, 0.0);
        }
        double delta = normalHazard(alpha / sigma) / sigma;
        for (int k = 0; k < K; k++) {
            B[k] = Math.min(1.0, bd[k] * delta / Math.sqrt(C));
        }
        return new LossnKrAsyResult(Lossn_kr.rowVector(B), alpha, sigma, delta);
    }

    /**
     * phi(x)/Phi(x). For x far in the lower tail both factors underflow, so the
     * ratio is taken from the asymptotic Mills-ratio series instead.
     */
    private static double normalHazard(double x) {
        if (x >= -35) {
            return Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI) / (0.5 * Erf.erfc(-x / Math.sqrt(2)));
        } else {
            double x2 = x * x;
            return -x / (1 - 1 / x2 + 3 / (x2 * x2) - 15 / (x2 * x2 * x2));
        }
    }
}

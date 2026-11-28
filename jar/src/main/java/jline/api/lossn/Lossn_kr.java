/**
 * @file Kaufman-Roberts recursion for the multirate single-link loss system
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import jline.io.LineException;
import jline.util.matrix.Matrix;

/**
 * Kaufman-Roberts recursion for the multirate single-link loss system
 * (stochastic knapsack).
 */
public final class Lossn_kr {
    private Lossn_kr() {}

    /**
     * Result of {@link #lossn_kr(Matrix, Matrix, double)}.
     */
    public static final class LossnKrResult {
        /** Occupancy distribution, q(n) = P(n units busy), n = 0..C (1x(C+1)). */
        public Matrix q;
        /** Blocking probability of class k (1xK). */
        public Matrix B;
        /** Mean number of class-k calls in progress, rho_k (1 - B_k) (1xK). */
        public Matrix QLen;

        public LossnKrResult(Matrix q, Matrix B, Matrix QLen) {
            this.q = q;
            this.B = B;
            this.QLen = QLen;
        }
    }

    /**
     * Exact occupancy distribution and per-class blocking of a stochastic knapsack.
     *
     * <p>A single link of C bandwidth units is offered K classes of calls. Class k
     * arrives as a Poisson process with offered load rho_k (arrival rate times
     * mean holding time) and holds b_k units for the whole call; a call that
     * finds fewer than b_k free units is lost. The occupancy distribution
     * q(n) = P(n units busy), n = 0..C, satisfies the Kaufman-Roberts recursion
     * <pre>
     *      n q(n) = sum_k b_k rho_k q(n - b_k),   q(n) = 0 for n &lt; 0,
     * </pre>
     * and a class-k call is blocked when more than C - b_k units are busy,
     * <pre>
     *      B_k = sum_{n = C-b_k+1}^{C} q(n).
     * </pre>
     * The result is insensitive to the holding-time distributions beyond their
     * means. A class with b_k = 0 is never blocked; a class with b_k &gt; C always is.</p>
     *
     * <p>References: J. S. Kaufman, "Blocking in a Shared Resource Environment",
     * IEEE Trans. Commun. 29(10), 1981. J. W. Roberts, "A Service System with
     * Heterogeneous User Requirements", 1981. K. W. Ross, "Multiservice Loss Models
     * for Broadband Telecommunication Networks", Springer, 1995, Sec. 2.2.</p>
     *
     * @param rho offered load of class k (1xK, nonnegative)
     * @param b   bandwidth units held by a class-k call (1xK, nonnegative integers)
     * @param C   link capacity in bandwidth units (nonnegative integer)
     * @return occupancy distribution q, blocking B and mean calls in progress QLen
     */
    public static LossnKrResult lossn_kr(Matrix rho, Matrix b, double C) {
        double[] r = rho.toArray1D();
        double[] bd = b.toArray1D();
        int K = r.length;
        if (bd.length != K) {
            throw new LineException(String.format("lossn_kr: b has %d entries but rho has %d.",
                    bd.length, K));
        }
        for (int k = 0; k < K; k++) {
            if (r[k] < 0) {
                throw new LineException("lossn_kr: rho must be nonnegative.");
            }
        }
        for (int k = 0; k < K; k++) {
            if (bd[k] < 0 || Math.abs(bd[k] - matlabRound(bd[k])) > 1e-9) {
                throw new LineException("lossn_kr: b must contain nonnegative integers.");
            }
        }
        if (Double.isNaN(C) || C < 0 || Math.abs(C - matlabRound(C)) > 1e-9) {
            throw new LineException("lossn_kr: C must be a nonnegative integer.");
        }
        long[] bi = new long[K];
        for (int k = 0; k < K; k++) {
            bi[k] = (long) matlabRound(bd[k]);
        }
        int Ci = (int) matlabRound(C);

        double[] q = new double[Ci + 1];
        q[0] = 1.0;
        for (int n = 1; n <= Ci; n++) {
            double s = 0.0;
            for (int k = 0; k < K; k++) {
                if (bi[k] > 0 && n - bi[k] >= 0) {
                    s += bi[k] * r[k] * q[(int) (n - bi[k])];
                }
            }
            q[n] = s / n;
            if (q[n] > 1e250) {
                double scale = q[n];
                for (int m = 0; m <= Ci; m++) {
                    q[m] /= scale;   // rescale; only the normalized distribution is used
                }
            }
        }
        double tot = 0.0;
        for (int n = 0; n <= Ci; n++) {
            tot += q[n];
        }
        for (int n = 0; n <= Ci; n++) {
            q[n] /= tot;
        }

        double[] B = new double[K];
        double[] QLen = new double[K];
        for (int k = 0; k < K; k++) {
            if (bi[k] > 0) {
                double s = 0.0;
                for (long n = Math.max(0, Ci - bi[k] + 1); n <= Ci; n++) {
                    s += q[(int) n];
                }
                B[k] = Math.min(1.0, s);
            }
            QLen[k] = r[k] * (1.0 - B[k]);
        }
        return new LossnKrResult(rowVector(q), rowVector(B), rowVector(QLen));
    }

    /** MATLAB round: half away from zero. */
    static double matlabRound(double x) {
        return x < 0 ? -Math.floor(-x + 0.5) : Math.floor(x + 0.5);
    }

    /** 1xn row vector holding x. */
    static Matrix rowVector(double[] x) {
        Matrix m = new Matrix(1, x.length);
        for (int i = 0; i < x.length; i++) {
            m.set(0, i, x[i]);
        }
        return m;
    }
}

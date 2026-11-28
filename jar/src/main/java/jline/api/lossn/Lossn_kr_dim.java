/**
 * @file Smallest link capacity meeting per-class blocking targets
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import java.util.Arrays;

import jline.io.LineException;
import jline.util.matrix.Matrix;

/**
 * Dimensions a multirate link by the Kaufman-Roberts recursion.
 */
public final class Lossn_kr_dim {
    private Lossn_kr_dim() {}

    /** Far beyond any knapsack the recursion can be asked to size. */
    private static final long CMAX = 100000000L;

    /**
     * Result of {@link #lossn_kr_dim(Matrix, Matrix, Matrix)}.
     */
    public static final class LossnKrDimResult {
        /** Smallest capacity with B_k(C) &lt;= Btarget_k for all k. */
        public long C;
        /** Blocking probabilities at that capacity (1xK). */
        public Matrix B;

        public LossnKrDimResult(long C, Matrix B) {
            this.C = C;
            this.B = B;
        }
    }

    /**
     * Smallest link capacity meeting per-class blocking targets.
     *
     * <p>Returns the smallest integer capacity C such that every class of the
     * stochastic knapsack (see {@link Lossn_kr}) has blocking B_k(C)
     * no larger than its target. The unnormalized Kaufman-Roberts terms
     * <pre>
     *      n q(n) = sum_k b_k rho_k q(n - b_k),   q(0) = 1,
     * </pre>
     * do not depend on C, so the search extends a single recursion one unit at
     * a time and evaluates B_k(C) = sum_{n&gt;C-b_k} q(n) / sum_{n&lt;=C} q(n) at each
     * step, at a total cost of O(C K). The search scans every C upwards rather
     * than bisecting because the blocking of a wide class need not decrease
     * monotonically in C (Ross 1995, Sec. 2.6).</p>
     *
     * @param rho     offered load of class k (1xK, nonnegative)
     * @param b       bandwidth units held by a class-k call (1xK, nonnegative integers)
     * @param Btarget blocking target, 1x1 (applied to every class) or 1xK, each in (0,1]
     * @return the smallest feasible capacity C and the blocking B at C
     */
    public static LossnKrDimResult lossn_kr_dim(Matrix rho, Matrix b, Matrix Btarget) {
        double[] r = rho.toArray1D();
        double[] bd = b.toArray1D();
        int K = r.length;
        if (bd.length != K) {
            throw new LineException(String.format("lossn_kr_dim: b has %d entries but rho has %d.",
                    bd.length, K));
        }
        for (int k = 0; k < K; k++) {
            if (r[k] < 0) {
                throw new LineException("lossn_kr_dim: rho must be nonnegative.");
            }
        }
        for (int k = 0; k < K; k++) {
            if (bd[k] < 0 || Math.abs(bd[k] - Lossn_kr.matlabRound(bd[k])) > 1e-9) {
                throw new LineException("lossn_kr_dim: b must contain nonnegative integers.");
            }
        }
        long[] bi = new long[K];
        for (int k = 0; k < K; k++) {
            bi[k] = (long) Lossn_kr.matlabRound(bd[k]);
        }
        double[] tgt = Btarget.toArray1D();
        if (tgt.length == 1) {
            double t0 = tgt[0];
            tgt = new double[K];
            Arrays.fill(tgt, t0);
        }
        if (tgt.length != K) {
            throw new LineException(String.format("lossn_kr_dim: Btarget has %d entries but rho has %d.",
                    tgt.length, K));
        }
        for (int k = 0; k < K; k++) {
            if (tgt[k] <= 0 || tgt[k] > 1) {
                throw new LineException("lossn_kr_dim: Btarget must lie in (0,1].");
            }
        }

        double[] q = new double[1024];
        q[0] = 1.0;
        double total = 1.0;
        long C = 0;
        while (true) {
            double[] B = new double[K];
            boolean ok = true;
            for (int k = 0; k < K; k++) {
                if (bi[k] > 0) {
                    double s = 0.0;
                    for (long n = Math.max(0, C - bi[k] + 1); n <= C; n++) {
                        s += q[(int) n];
                    }
                    B[k] = Math.min(1.0, s / total);
                }
                if (!(B[k] <= tgt[k])) {
                    ok = false;
                }
            }
            if (ok) {
                return new LossnKrDimResult(C, Lossn_kr.rowVector(B));
            }
            if (C >= CMAX) {
                throw new LineException(String.format(
                        "lossn_kr_dim: No capacity up to %d meets the blocking targets.", CMAX));
            }
            C = C + 1;
            if (C + 1 > q.length) {
                q = Arrays.copyOf(q, 2 * q.length);
            }
            double s = 0.0;
            for (int k = 0; k < K; k++) {
                if (bi[k] > 0 && C - bi[k] >= 0) {
                    s += bi[k] * r[k] * q[(int) (C - bi[k])];
                }
            }
            q[(int) C] = s / C;
            total = total + q[(int) C];
            if (q[(int) C] > 1e250) {
                double scale = q[(int) C];
                for (int n = 0; n <= C; n++) {
                    q[n] /= scale;   // only ratios of the terms are used
                }
                total = total / scale;
            }
        }
    }

    /**
     * Smallest link capacity meeting a common blocking target for every class.
     *
     * @param rho     offered load of class k (1xK, nonnegative)
     * @param b       bandwidth units held by a class-k call (1xK, nonnegative integers)
     * @param Btarget blocking target in (0,1], applied to every class
     * @return the smallest feasible capacity C and the blocking B at C
     */
    public static LossnKrDimResult lossn_kr_dim(Matrix rho, Matrix b, double Btarget) {
        Matrix t = new Matrix(1, 1);
        t.set(0, 0, Btarget);
        return lossn_kr_dim(rho, b, t);
    }
}

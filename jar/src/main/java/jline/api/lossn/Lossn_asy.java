/**
 * @file Large-capacity (Kelly limit) approximation of loss networks
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import java.util.ArrayList;
import java.util.List;

import jline.io.LineException;
import jline.util.matrix.Matrix;

/**
 * Computes the fluid limit of a loss network by convex duality.
 */
public final class Lossn_asy {
    private Lossn_asy() {}

    /**
     * Result of {@link #lossn_asy(Matrix, Matrix, Matrix)}.
     */
    public static final class LossnAsyResult {
        /** Mean number of route-r calls in progress, nu_r (1-Loss_r) (1xR). */
        public Matrix QLen;
        /** Limiting loss probability of route r (1xR). */
        public Matrix Loss;
        /** Limiting blocking probability of link j (Jx1). */
        public Matrix a;
        /** Number of coordinate-descent sweeps. */
        public int niter;

        public LossnAsyResult(Matrix QLen, Matrix Loss, Matrix a, int niter) {
            this.QLen = QLen;
            this.Loss = Loss;
            this.a = a;
            this.niter = niter;
        }
    }

    /**
     * Computes the fluid limit of a loss network by convex duality.
     *
     * <p>Scales offered loads nu and capacities C together, nu -&gt; N nu and
     * C -&gt; N C, and returns the limit of the class loss probabilities as N
     * grows (Kelly 1986; Ross 1995, Theorem 5.13). In this limit link j blocks
     * independently with probability a_j, and the a_j solve the complementary
     * slackness conditions
     * <pre>
     *   sum_k A(j,k) nu_k prod_i (1-a_i)^A(i,k) = C_j  if a_j &gt; 0,
     *                                           &lt;= C_j  if a_j = 0,
     * </pre>
     * the route loss being 1 - prod_j (1-a_j)^A(j,k). With y_j = -log(1-a_j)
     * these are the optimality conditions of the strictly convex problem
     * <pre>
     *   minimize  sum_k nu_k exp(-sum_j A(j,k) y_j) + sum_j C_j y_j,  y &gt;= 0,
     * </pre>
     * solved here by cyclic coordinate descent, each coordinate by Newton's
     * method on a concave increasing function. The result needs no summation
     * over states and costs O(J R) per sweep, so it scales to any capacity; it
     * reports zero loss on links that are underloaded at the fluid scale, so it
     * is accurate in heavy (overloaded) traffic and for large C. A and C need
     * not be integral.</p>
     *
     * <p>References: F. P. Kelly, "Blocking probabilities in large circuit-switched
     * networks", Adv. Appl. Probab. 18, 1986. F. P. Kelly, "Loss Networks", Ann.
     * Appl. Probab. 1(3), 1991. K. W. Ross, "Multiservice Loss Models for Broadband
     * Telecommunication Networks", Springer, 1995, Sec. 5.8.</p>
     *
     * @param nuVec offered load of route (class) r (1xR)
     * @param Amat  capacity requirement of link j for route r (JxR, nonnegative)
     * @param cVec  capacity of link j (Jx1, nonnegative)
     * @return QLen, Loss, the link blocking a and the sweep count
     */
    public static LossnAsyResult lossn_asy(Matrix nuVec, Matrix Amat, Matrix cVec) {
        double[] nu = nuVec.toArray1D();
        double[] C = cVec.toArray1D();
        int R = nu.length;
        int J = C.length;
        if (Amat.getNumRows() != J || Amat.getNumCols() != R) {
            throw new LineException(String.format("lossn_asy: A must be %dx%d (J x R).", J, R));
        }
        double[][] A = Amat.toArray2D();
        for (int r = 0; r < R; r++) {
            if (nu[r] < 0) {
                throw new LineException("lossn_asy: nu, A and C must be nonnegative.");
            }
        }
        for (int j = 0; j < J; j++) {
            if (C[j] < 0) {
                throw new LineException("lossn_asy: nu, A and C must be nonnegative.");
            }
            for (int r = 0; r < R; r++) {
                if (A[j][r] < 0) {
                    throw new LineException("lossn_asy: nu, A and C must be nonnegative.");
                }
            }
        }

        final double tol = 1e-12;
        final int maxsweeps = 10000;

        // A link of zero capacity blocks every route through it with certainty;
        // those routes carry nothing and drop out of the optimization
        double[] a = new double[J];
        boolean[] dead = new boolean[J];
        for (int j = 0; j < J; j++) {
            boolean used = false;
            for (int r = 0; r < R; r++) {
                if (A[j][r] > 0) {
                    used = true;
                }
            }
            dead[j] = (C[j] <= 0) && used;
            if (dead[j]) {
                a[j] = 1.0;
            }
        }
        boolean[] lost = new boolean[R];
        for (int r = 0; r < R; r++) {
            for (int j = 0; j < J; j++) {
                if (dead[j] && A[j][r] > 0) {
                    lost[r] = true;
                }
            }
        }
        List<Integer> live = new ArrayList<Integer>();
        for (int j = 0; j < J; j++) {
            if (!dead[j]) {
                live.add(j);
            }
        }
        double[] nul = nu.clone();
        for (int r = 0; r < R; r++) {
            if (lost[r]) {
                nul[r] = 0;
            }
        }

        double[] y = new double[J];
        double[] s = new double[R];   // s_k = sum_j A(j,k) y_j over live links
        int niter = 0;
        for (int sweep = 1; sweep <= maxsweeps; sweep++) {
            niter = sweep;
            double change = 0;
            for (int li = 0; li < live.size(); li++) {
                int j = live.get(li);
                int nusers = 0;
                int[] usersTmp = new int[R];
                for (int r = 0; r < R; r++) {
                    if (A[j][r] > 0 && nul[r] > 0) {
                        usersTmp[nusers++] = r;
                    }
                }
                if (nusers == 0) {
                    continue;
                }
                double[] Aj = new double[nusers];
                double[] rest = new double[nusers];
                double[] base = new double[nusers];
                double sAb = 0.0;
                for (int u = 0; u < nusers; u++) {
                    int r = usersTmp[u];
                    Aj[u] = A[j][r];
                    rest[u] = s[r] - Aj[u] * y[j];   // contribution of the other links
                    base[u] = nul[r] * Math.exp(-rest[u]);
                    sAb += Aj[u] * base[u];
                }
                // g(t) = C_j - sum_k A_jk base_k exp(-A_jk t) is concave increasing
                double t;
                if (C[j] - sAb >= 0) {
                    t = 0;
                } else {
                    t = y[j];
                    double g0 = 0.0;
                    for (int u = 0; u < nusers; u++) {
                        g0 += Aj[u] * base[u] * Math.exp(-Aj[u] * t);
                    }
                    if (C[j] - g0 > 0) {
                        t = 0;   // restart left of the root
                    }
                    for (int it = 1; it <= 100; it++) {
                        double sg = 0.0;
                        double dg = 0.0;
                        for (int u = 0; u < nusers; u++) {
                            double e = base[u] * Math.exp(-Aj[u] * t);
                            sg += Aj[u] * e;
                            dg += Aj[u] * Aj[u] * e;
                        }
                        double g = C[j] - sg;
                        double step = -g / dg;
                        t = t + step;
                        if (Math.abs(step) <= 1e-14 * Math.max(1, t)) {
                            break;
                        }
                    }
                }
                double anew = -Math.expm1(-t);
                change = Math.max(change, Math.abs(anew + Math.expm1(-y[j])));
                for (int u = 0; u < nusers; u++) {
                    s[usersTmp[u]] = rest[u] + Aj[u] * t;
                }
                y[j] = t;
            }
            if (change <= tol) {
                break;
            }
        }
        for (int li = 0; li < live.size(); li++) {
            int j = live.get(li);
            a[j] = -Math.expm1(-y[j]);
        }

        double[] Loss = new double[R];
        double[] QLen = new double[R];
        for (int k = 0; k < R; k++) {
            if (lost[k]) {
                Loss[k] = 1;
            } else {
                double z = 0.0;
                for (int li = 0; li < live.size(); li++) {
                    int j = live.get(li);
                    z += A[j][k] * y[j];
                }
                Loss[k] = -Math.expm1(-z);
            }
            QLen[k] = nu[k] * (1 - Loss[k]);
        }
        Matrix aMat = new Matrix(J, 1);
        for (int j = 0; j < J; j++) {
            aMat.set(j, 0, a[j]);
        }
        return new LossnAsyResult(Lossn_kr.rowVector(QLen), Lossn_kr.rowVector(Loss),
                aMat, niter);
    }
}

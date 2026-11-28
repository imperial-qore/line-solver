/**
 * @file Revenue sensitivities and implied costs of a loss network
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.RealVector;
import org.apache.commons.math3.util.FastMath;

import jline.io.LineException;
import jline.io.Ret;
import jline.util.matrix.Matrix;

/**
 * Derivative of the long-run revenue rate of a loss network with respect to
 * the offered loads, and the implied costs.
 */
public final class Lossn_revsens {
    private Lossn_revsens() {}

    /**
     * Monte Carlo confidence information returned by the 'mci' method.
     */
    public static final class MciCI {
        /** Revenue sensitivity point estimate dW/dnu (1xR). */
        public Matrix revsens;
        /** Revenue-sensitivity confidence intervals (Rx2). */
        public Matrix revsensCI;
        /** Confidence level 1 - alpha. */
        public double level;

        public MciCI(Matrix revsens, Matrix revsensCI, double level) {
            this.revsens = revsens;
            this.revsensCI = revsensCI;
            this.level = level;
        }
    }

    /**
     * Result of {@link #lossn_revsens(Matrix, Matrix, Matrix, Matrix, String, Lossn_mci.Options)}.
     */
    public static final class LossnRevsensResult {
        /** Revenue sensitivity dW/dnu_k (1xR). */
        public Matrix dW;
        /** Route implied cost c_k (1xR; NaN if a route-k call never fits). */
        public Matrix c;
        /** Revenue rate sum_k w_k QLen_k. */
        public double W;
        /** Link implied cost of route k on link j (JxR; 0 where A(j,k)=0). */
        public Matrix clink;
        /** 'mci' only: revsens, revsensCI and level; null for the other methods. */
        public MciCI ci;

        public LossnRevsensResult(Matrix dW, Matrix c, double W, Matrix clink, MciCI ci) {
            this.dW = dW;
            this.c = c;
            this.W = W;
            this.clink = clink;
            this.ci = ci;
        }
    }

    /**
     * Revenue sensitivities and implied costs by the exact method.
     *
     * @param nu offered load of route k (1xR)
     * @param A  capacity requirement of link j for route k (JxR)
     * @param C  capacity of link j (Jx1)
     * @param w  revenue per unit time of a route-k call in progress (1xR)
     * @return dW, c, W, clink and ci
     */
    public static LossnRevsensResult lossn_revsens(Matrix nu, Matrix A, Matrix C, Matrix w) {
        return lossn_revsens(nu, A, C, w, "exact", null);
    }

    /**
     * Revenue sensitivities and implied costs by the given method.
     *
     * @param nu     offered load of route k (1xR)
     * @param A      capacity requirement of link j for route k (JxR)
     * @param C      capacity of link j (Jx1)
     * @param w      revenue per unit time of a route-k call in progress (1xR)
     * @param method 'exact' (default), 'rec', 'erlangfp' or 'mci'
     * @return dW, c, W, clink and ci
     */
    public static LossnRevsensResult lossn_revsens(Matrix nu, Matrix A, Matrix C, Matrix w, String method) {
        return lossn_revsens(nu, A, C, w, method, null);
    }

    /**
     * Derivative of the long-run revenue rate with respect to offered loads.
     *
     * <p>A loss network with offered loads nu (unit mean holding times),
     * requirement matrix A and capacities C earns w_k per unit time for each
     * route-k call in progress, so its revenue rate is W = sum_k w_k QLen_k.
     * This function returns the sensitivity dW/dnu_k and the implied costs: the
     * expected revenue lost over the lifetime of an admitted route-k call
     * through the extra blocking it causes to later calls. They satisfy
     * (Ross 1995, Theorem 5.11)
     * <pre>
     *      dW/dnu_k = (1 - B_k) (w_k - c_k),   c_k = W(C) - W(C - A e_k),
     * </pre>
     * so admitting a route-k call raises revenue only if w_k exceeds c_k.
     * The link implied cost (shadow price) of route k on link j is
     * W(C) - W(C - A(j,k) e_j), the revenue lost when link j alone loses the
     * units of one route-k call.</p>
     *
     * <p>Supported methods:
     * <ul>
     * <li>'exact' (or 'manjunath', 'ms'), 'rec': Theorem 5.11 with exact
     *     normalization constants</li>
     * <li>'erlangfp': reduced-load approximation of the implied costs: the link
     *     costs c(j,k) solve Ross (1995) eq. 5.21,
     *     c(j,k) = sum_l D(j,l,k) eta(j,l) [w_l - sum_{i~=j} c(i,l)],
     *     with eta the Erlang fixed point reduced loads and D the change of the
     *     Kaufman-Roberts blocking of route l on link j when its capacity drops
     *     by A(j,k); then dW/dnu_k = prod_j (1 - E(j,k)) (w_k - sum_j c(j,k))</li>
     * <li>'mci': Monte Carlo summation: dW/dnu_l = Cov(X_l, r(X))/nu_l from the
     *     importance samples, with delta-method confidence intervals</li>
     * </ul></p>
     *
     * <p>References: K. W. Ross, "Multiservice Loss Models for Broadband
     * Telecommunication Networks", Springer, 1995, Sec. 5.7 and 6.3. F. P. Kelly,
     * "Routing in circuit-switched networks: optimization, shadow prices and
     * decentralization", Adv. Appl. Probab. 20, 1988.</p>
     *
     * @param nuVec   offered load of route k (1xR)
     * @param Amat    capacity requirement of link j for route k (JxR)
     * @param cVec    capacity of link j (Jx1)
     * @param wVec    revenue per unit time of a route-k call in progress (1xR)
     * @param method  'exact' (default when null or empty), 'rec', 'erlangfp' or 'mci'
     * @param options Lossn_mci options (samples, seed, alpha, gamma), used by 'mci'; may be null
     * @return dW, c, W, clink and ci
     */
    public static LossnRevsensResult lossn_revsens(Matrix nuVec, Matrix Amat, Matrix cVec, Matrix wVec,
                                                   String method, Lossn_mci.Options options) {
        if (method == null || method.isEmpty()) {
            method = "exact";
        }
        double[] nu = nuVec.toArray1D();
        double[] w = wVec.toArray1D();
        double[] C = cVec.toArray1D();
        int R = nu.length;
        int J = C.length;
        if (Amat.getNumRows() != J || Amat.getNumCols() != R) {
            throw new LineException(String.format("lossn_revsens: A must be %dx%d (J x R).", J, R));
        }
        if (w.length != R) {
            throw new LineException(String.format("lossn_revsens: w must have %d entries.", R));
        }
        double[][] A = Amat.toArray2D();
        Matrix nuRow = Lossn_kr.rowVector(nu);
        Matrix Ccol = Lossn_links.columnVector(C);

        String m = method.toLowerCase();
        if (m.equals("exact") || m.equals("manjunath") || m.equals("ms") || m.equals("rec")) {
            boolean useRec = m.equals("rec");
            Lossn_links.ExactSolution base = Lossn_links.solveExact(useRec, nuRow, Amat, Ccol);
            double W = dot(w, base.QLen);
            double[] c = new double[R];
            double[] dW = new double[R];
            for (int k = 0; k < R; k++) {
                c[k] = Double.NaN;
                double[] Ck = new double[J];
                boolean neg = false;
                boolean allZero = true;
                for (int j = 0; j < J; j++) {
                    Ck[j] = C[j] - A[j][k];
                    if (Ck[j] < 0) {
                        neg = true;
                    }
                    if (A[j][k] != 0) {
                        allZero = false;
                    }
                }
                if (neg) {
                    continue;   // never admitted: B_k = 1 and dW_k = 0
                }
                if (allZero) {
                    c[k] = 0;
                } else {
                    Lossn_links.ExactSolution red = Lossn_links.solveExact(useRec, nuRow, Amat,
                            Lossn_links.columnVector(Ck));
                    c[k] = W - dot(w, red.QLen);
                }
                dW[k] = (1 - base.Loss[k]) * (w[k] - c[k]);
            }
            double[][] clink = new double[J][R];
            for (int j = 0; j < J; j++) {
                double[] avals = Lossn_mci.distinctPositive(A[j]);
                for (int q = 0; q < avals.length; q++) {
                    double a = avals[q];
                    double val;
                    if (C[j] - a < 0) {
                        val = Double.NaN;
                    } else {
                        double[] Cs = C.clone();
                        Cs[j] = C[j] - a;
                        Lossn_links.ExactSolution red = Lossn_links.solveExact(useRec, nuRow, Amat,
                                Lossn_links.columnVector(Cs));
                        val = W - dot(w, red.QLen);
                    }
                    for (int r = 0; r < R; r++) {
                        if (A[j][r] == a) {
                            clink[j][r] = val;
                        }
                    }
                }
            }
            return new LossnRevsensResult(Lossn_kr.rowVector(dW), Lossn_kr.rowVector(c),
                    W, new Matrix(clink), null);
        } else if (m.equals("erlangfp")) {
            return revsensErlangfp(nu, A, C, w, nuRow, Amat, Ccol);
        } else if (m.equals("mci")) {
            Lossn_mci.Options o = (options == null) ? new Lossn_mci.Options() : options.copy();
            o.revenue = Lossn_kr.rowVector(w);
            Ret.lossnMCI cim = Lossn_mci.lossn_mci(nuRow, Amat, Ccol, o);
            MciCI ci = new MciCI(cim.revsens, cim.revsensCI, cim.level);
            return new LossnRevsensResult(cim.revsens, cim.impliedCost, cim.revenue, cim.linkImpliedCost, ci);
        } else {
            throw new LineException(String.format("lossn_revsens: Unknown method '%s'; use exact, rec, "
                    + "erlangfp or mci.", method));
        }
    }

    private static LossnRevsensResult revsensErlangfp(double[] nu, double[][] A, double[] C, double[] w,
                                                      Matrix nuRow, Matrix Amat, Matrix Ccol) {
        int R = nu.length;
        int J = C.length;
        // Same integral rescaling of each link as lossn_erlangfp, so that the
        // Kaufman-Roberts recursion counts whole units
        long[][] Aint = new long[J][R];
        long[] Cint = new long[J];
        for (int j = 0; j < J; j++) {
            long m = 1;
            for (int r = 0; r <= R; r++) {
                long d = Lossn_erlangfp.ratDen(r < R ? A[j][r] : C[j], 1e-12);
                m = m / Lossn_erlangfp.gcd(m, d) * d;
            }
            for (int r = 0; r < R; r++) {
                Aint[j][r] = FastMath.round(m * A[j][r]);
            }
            Cint[j] = (long) FastMath.floor(m * C[j] + 1e-9);
        }
        Ret.lossnErlangFP fp = Lossn_erlangfp.lossn_erlangfp(nuRow, Amat, Ccol);
        double[] QLen = fp.qLen.toArray1D();
        double[][] E = fp.blockProb.toArray2D();
        double W = dot(w, QLen);

        // Reduced load of route l on link j: thinned by every other link it uses
        double[][] eta = new double[J][R];
        for (int j = 0; j < J; j++) {
            for (int l = 0; l < R; l++) {
                if (Aint[j][l] > 0) {
                    double t = nu[l];
                    for (int i = 0; i < J; i++) {
                        if (i != j && Aint[i][l] > 0) {
                            t = t * (1 - E[i][l]);
                        }
                    }
                    eta[j][l] = t;
                }
            }
        }

        // Unknowns c(j,k) for every pair with Aint(j,k) > 0, in column-major order
        int[][] idx = new int[J][R];
        int P = 0;
        for (int k = 0; k < R; k++) {
            for (int j = 0; j < J; j++) {
                if (Aint[j][k] > 0) {
                    idx[j][k] = P++;
                } else {
                    idx[j][k] = -1;
                }
            }
        }
        double[][] M = new double[P][P];
        for (int p = 0; p < P; p++) {
            M[p][p] = 1.0;
        }
        double[] rhs = new double[P];
        for (int j = 0; j < J; j++) {
            double[] arow = new double[R];
            for (int l = 0; l < R; l++) {
                arow[l] = Aint[j][l];
            }
            Matrix etaRow = Lossn_kr.rowVector(eta[j]);
            Matrix aRow = Lossn_kr.rowVector(arow);
            double[] Q0 = Lossn_kr.lossn_kr(etaRow, aRow, Cint[j]).B.toArray1D();
            double[] avals = Lossn_mci.distinctPositive(arow);
            for (int q = 0; q < avals.length; q++) {
                long a = (long) avals[q];
                double[] Qa;
                if (Cint[j] - a < 0) {
                    Qa = new double[R];
                    java.util.Arrays.fill(Qa, 1.0);
                } else {
                    Qa = Lossn_kr.lossn_kr(etaRow, aRow, Cint[j] - a).B.toArray1D();
                }
                double[] D = new double[R];   // extra blocking of each route l
                for (int l = 0; l < R; l++) {
                    D[l] = Qa[l] - Q0[l];
                }
                for (int k = 0; k < R; k++) {
                    if (Aint[j][k] != a) {
                        continue;
                    }
                    int p = idx[j][k];
                    for (int l = 0; l < R; l++) {
                        if (Aint[j][l] <= 0) {
                            continue;
                        }
                        double coef = D[l] * eta[j][l];
                        rhs[p] = rhs[p] + coef * w[l];
                        for (int i = 0; i < J; i++) {
                            if (i != j && Aint[i][l] > 0) {
                                M[p][idx[i][l]] = M[p][idx[i][l]] + coef;
                            }
                        }
                    }
                }
            }
        }
        double[] cvec = new double[P];
        if (P > 0) {
            RealVector sol = new LUDecomposition(new Array2DRowRealMatrix(M, false)).getSolver()
                    .solve(new ArrayRealVector(rhs, false));
            cvec = sol.toArray();
        }
        double[][] clink = new double[J][R];
        double[] c = new double[R];
        double[] dW = new double[R];
        for (int k = 0; k < R; k++) {
            for (int j = 0; j < J; j++) {
                if (idx[j][k] >= 0) {
                    clink[j][k] = cvec[idx[j][k]];
                }
            }
            double s = 0.0;
            double pass = 1.0;
            for (int j = 0; j < J; j++) {
                s += clink[j][k];
                pass *= (1 - E[j][k]);
            }
            c[k] = s;
            dW[k] = pass * (w[k] - c[k]);
        }
        return new LossnRevsensResult(Lossn_kr.rowVector(dW), Lossn_kr.rowVector(c),
                W, new Matrix(clink), null);
    }

    private static double dot(double[] x, double[] y) {
        double s = 0.0;
        for (int i = 0; i < x.length; i++) {
            s += x[i] * y[i];
        }
        return s;
    }
}

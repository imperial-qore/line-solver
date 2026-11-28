/**
 * @file Per-link blocking and occupancy of a loss network
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import jline.io.LineException;
import jline.io.Ret;
import jline.util.matrix.Matrix;

/**
 * Link-level performance measures of a product-form loss network.
 */
public final class Lossn_links {
    private Lossn_links() {}

    /**
     * Result of {@link #lossn_links(Matrix, Matrix, Matrix, String, Lossn_mci.Options)}.
     */
    public static final class LossnLinksResult {
        /** Blocking probability of route r on link j (JxR; 0 where A(j,r)=0). */
        public Matrix E;
        /** Mean number of busy units on link j (Jx1). */
        public Matrix Occ;
        /** Loss probability of route r (1xR). */
        public Matrix Loss;
        /** Mean number of route-r calls in progress (1xR). */
        public Matrix QLen;

        public LossnLinksResult(Matrix E, Matrix Occ, Matrix Loss, Matrix QLen) {
            this.E = E;
            this.Occ = Occ;
            this.Loss = Loss;
            this.QLen = QLen;
        }
    }

    /** QLen, Loss and log normalization constant from one of the exact solvers. */
    static final class ExactSolution {
        final double[] QLen;
        final double[] Loss;
        final double lG;

        ExactSolution(double[] QLen, double[] Loss, double lG) {
            this.QLen = QLen;
            this.Loss = Loss;
            this.lG = lG;
        }
    }

    /**
     * Solves the loss network (nu, A, C) by MDD-rec when useRec is true, by the
     * Manjunath-Sikdar transform otherwise.
     */
    static ExactSolution solveExact(boolean useRec, Matrix nu, Matrix A, Matrix C) {
        if (useRec) {
            Lossn_rec.LossnRecResult r = Lossn_rec.lossn_rec(nu, A, C);
            return new ExactSolution(r.QLen.clone(), r.Loss.clone(), r.lG);
        } else {
            Ret.lossnManjunath r = Lossn_manjunath.lossn_manjunath(nu, A, C);
            return new ExactSolution(r.qLen.toArray1D(), r.lossProb.toArray1D(), r.lG);
        }
    }

    /**
     * Per-link blocking and occupancy by the exact Manjunath-Sikdar transform.
     *
     * @param nu offered load of route r (1xR)
     * @param A  capacity requirement of link j for route r (JxR)
     * @param C  capacity of link j (Jx1)
     * @return E, Occ, Loss and QLen
     */
    public static LossnLinksResult lossn_links(Matrix nu, Matrix A, Matrix C) {
        return lossn_links(nu, A, C, "exact", null);
    }

    /**
     * Per-link blocking and occupancy with the given method.
     *
     * @param nu     offered load of route r (1xR)
     * @param A      capacity requirement of link j for route r (JxR)
     * @param C      capacity of link j (Jx1)
     * @param method 'exact' (default), 'rec', 'erlangfp', 'asy' or 'mci'
     * @return E, Occ, Loss and QLen
     */
    public static LossnLinksResult lossn_links(Matrix nu, Matrix A, Matrix C, String method) {
        return lossn_links(nu, A, C, method, null);
    }

    /**
     * Link-level performance measures of a product-form loss network.
     *
     * <p>For a loss network with offered loads nu, requirement matrix A and
     * capacities C (A n &lt;= C), returns for every link j and route r the
     * probability E(j,r) that link j alone lacks the A(j,r) free units a
     * route-r call needs, the mean occupancy of each link, and the route
     * losses. With the exact methods the link blocking is
     * <pre>
     *      E(j,r) = 1 - G(C - A(j,r) e_j) / G(C),
     * </pre>
     * where G is the product-form normalization constant and e_j the j-th unit
     * vector, computed from one extra constant per distinct (j, A(j,r)) pair.
     * A route-r call is lost when ANY of its links blocks, so Loss_r is at
     * least max_j E(j,r). The mean occupancy of link j is sum_r A(j,r) QLen_r.</p>
     *
     * <p>Supported methods:
     * <ul>
     * <li>'exact' (or 'manjunath', 'ms'): Manjunath-style exact recursion</li>
     * <li>'rec': recursive decision diagram (Kirby-Wang style) normalization</li>
     * <li>'erlangfp': Erlang fixed point; E is the per-link Kaufman-Roberts
     *     blocking on the reduced loads</li>
     * <li>'asy': Kelly limit; E(j,r) = 1 - (1-a_j)^A(j,r)</li>
     * <li>'mci': Monte Carlo summation; E from the same samples as Loss</li>
     * </ul></p>
     *
     * @param nuVec   offered load of route r (1xR)
     * @param Amat    capacity requirement of link j for route r (JxR)
     * @param cVec    capacity of link j (Jx1)
     * @param method  'exact' (default when null or empty), 'rec', 'erlangfp', 'asy' or 'mci'
     * @param options Lossn_mci options (samples, seed, alpha, gamma), used by 'mci'; may be null
     * @return E, Occ, Loss and QLen
     */
    public static LossnLinksResult lossn_links(Matrix nuVec, Matrix Amat, Matrix cVec, String method,
                                               Lossn_mci.Options options) {
        if (method == null || method.isEmpty()) {
            method = "exact";
        }
        if (options == null) {
            options = new Lossn_mci.Options();
        }
        double[] nu = nuVec.toArray1D();
        double[] C = cVec.toArray1D();
        int R = nu.length;
        int J = C.length;
        if (Amat.getNumRows() != J || Amat.getNumCols() != R) {
            throw new LineException(String.format("lossn_links: A must be %dx%d (J x R).", J, R));
        }
        double[][] A = Amat.toArray2D();
        Matrix nuRow = Lossn_kr.rowVector(nu);
        Matrix Ccol = columnVector(C);

        double[][] E = new double[J][R];
        double[] QLen;
        double[] Loss;
        String m = method.toLowerCase();
        if (m.equals("exact") || m.equals("manjunath") || m.equals("ms") || m.equals("rec")) {
            boolean useRec = m.equals("rec");
            ExactSolution base = solveExact(useRec, nuRow, Amat, Ccol);
            QLen = base.QLen;
            Loss = base.Loss;
            for (int j = 0; j < J; j++) {
                double[] avals = Lossn_mci.distinctPositive(A[j]);
                for (int q = 0; q < avals.length; q++) {
                    double a = avals[q];
                    double val;
                    if (C[j] - a < 0) {
                        val = 1.0;
                    } else {
                        double[] Cs = C.clone();
                        Cs[j] = C[j] - a;
                        ExactSolution red = solveExact(useRec, nuRow, Amat, columnVector(Cs));
                        val = Math.min(1.0, Math.max(0.0, -Math.expm1(red.lG - base.lG)));
                    }
                    for (int r = 0; r < R; r++) {
                        if (A[j][r] == a) {
                            E[j][r] = val;
                        }
                    }
                }
            }
        } else if (m.equals("erlangfp")) {
            Ret.lossnErlangFP fp = Lossn_erlangfp.lossn_erlangfp(nuRow, Amat, Ccol);
            QLen = fp.qLen.toArray1D();
            Loss = fp.lossProb.toArray1D();
            E = fp.blockProb.toArray2D();
        } else if (m.equals("asy")) {
            Lossn_asy.LossnAsyResult as = Lossn_asy.lossn_asy(nuRow, Amat, Ccol);
            QLen = as.QLen.toArray1D();
            Loss = as.Loss.toArray1D();
            double[] alink = as.a.toArray1D();
            for (int j = 0; j < J; j++) {
                for (int r = 0; r < R; r++) {
                    if (A[j][r] > 0) {
                        if (alink[j] >= 1) {
                            E[j][r] = 1;
                        } else {
                            E[j][r] = -Math.expm1(A[j][r] * Math.log1p(-alink[j]));
                        }
                    }
                }
            }
        } else if (m.equals("mci")) {
            Ret.lossnMCI mc = Lossn_mci.lossn_mci(nuRow, Amat, Ccol, options);
            QLen = mc.qLen.toArray1D();
            Loss = mc.lossProb.toArray1D();
            E = mc.linkLossPoint.toArray2D();
        } else {
            throw new LineException(String.format("lossn_links: Unknown method '%s'; use exact, rec, "
                    + "erlangfp, asy or mci.", method));
        }
        double[] Occ = new double[J];
        for (int j = 0; j < J; j++) {
            double s = 0.0;
            for (int r = 0; r < R; r++) {
                s += A[j][r] * QLen[r];
            }
            Occ[j] = s;
        }
        return new LossnLinksResult(new Matrix(E), columnVector(Occ),
                Lossn_kr.rowVector(Loss), Lossn_kr.rowVector(QLen));
    }

    /** nx1 column vector holding x. */
    static Matrix columnVector(double[] x) {
        Matrix m = new Matrix(x.length, 1);
        for (int i = 0; i < x.length; i++) {
            m.set(i, 0, x[i]);
        }
        return m;
    }
}

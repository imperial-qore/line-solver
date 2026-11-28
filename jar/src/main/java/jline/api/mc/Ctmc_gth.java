/**
 * CTMC stationary distribution by Grassmann-Taksar-Heyman (GTH) elimination
 *
 * Gaussian elimination on the balance equations with every pivot computed as the sum of
 * the off-diagonal rates still present in its row, never as a difference, so the algorithm
 * performs no subtraction at all and the stationary probabilities keep small RELATIVE error
 * componentwise, also on stiff and nearly completely decomposable chains. Only the
 * off-diagonal entries of Q are read. Dense, O(n^3) time and O(n^2) memory.
 *
 * Unichain generators are accepted: the closed class is found from the transition graph,
 * solved by GTH, and the transient states get zero mass. flag: 0 success; 1 several closed
 * classes, the stationary vector is not unique and p is NaN (use {@link Ctmc_cesaro}).
 * {@link #ctmc_gth(Matrix)} throws on flag 1; {@link #ctmc_gth_flag(Matrix)} returns it.
 *
 * Twin of MATLAB ctmc_gth.m. Reference: W. K. Grassmann, M. I. Taksar, D. P. Heyman,
 * "Regenerative analysis and steady state distributions for Markov chains", Operations
 * Research 33(5):1107-1116, 1985.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.graph.DirectedGraph;
import jline.util.matrix.Matrix;

public final class Ctmc_gth {
    private Ctmc_gth() {}

    /** Outcome: row vector p and flag (0 success, 1 several closed classes). */
    public static final class Result {
        public final Matrix p;
        public final int flag;

        Result(Matrix p, int flag) {
            this.p = p;
            this.flag = flag;
        }
    }

    /** Stationary vector; throws when the chain has several closed classes. */
    public static Matrix ctmc_gth(Matrix Q) {
        Result r = ctmc_gth_flag(Q);
        if (r.flag != 0) {
            throw new IllegalArgumentException("ctmc_gth: the chain has several closed classes, so its "
                    + "stationary distribution is not unique. Use ctmc_cesaro(Q) for the limit from every "
                    + "initial state, or ctmc_solve_reducible(Q, pi0).");
        }
        return r.p;
    }

    /** Stationary vector and flag; never throws on a multichain generator. */
    public static Result ctmc_gth_flag(Matrix Q) {
        double[][] A = offDiagonal(Q, "ctmc_gth");
        int n = A.length;
        Matrix p = new Matrix(1, n);
        if (n == 1) {
            p.set(0, 0, 1.0);
            return new Result(p, 0);
        }
        DirectedGraph.SCCResult s = new DirectedGraph(toMatrix(A)).stronglyconncomp();
        int closed = -1;
        int nclosed = 0;
        for (int c = 0; c < s.recurrent.length; c++) {
            if (s.recurrent[c]) {
                closed = c + 1;
                nclosed++;
            }
        }
        if (nclosed != 1) {
            for (int i = 0; i < n; i++) p.set(0, i, Double.NaN);
            return new Result(p, 1);
        }
        int[] S = members(s.I, closed);
        double[] x = gthIrreducible(sub(A, S, S));
        if (x == null) {
            throw new ArithmeticException("ctmc_gth: GTH elimination met a zero pivot on a closed class: "
                    + "the rates underflowed.");
        }
        for (int k = 0; k < S.length; k++) p.set(0, S[k], x[k]);
        return new Result(p, 0);
    }

    /**
     * GTH on the off-diagonal rates of an irreducible chain (the diagonal of A is never
     * read); returns the stationary vector, or null when a pivot is not positive and finite.
     * A is not modified. Shared by Ctmc_cesaro and Ctmc_ssd; same operation order as the
     * MATLAB private gth_irreducible.m.
     */
    static double[] gthIrreducible(double[][] A0) {
        int n = A0.length;
        if (n == 1) return new double[]{1.0};
        double[][] A = new double[n][];
        for (int i = 0; i < n; i++) {
            A[i] = A0[i].clone();
            A[i][i] = 0.0;
        }
        for (int k = n - 1; k >= 1; k--) {
            double s = 0.0;
            for (int j = 0; j < k; j++) s += A[k][j];
            if (!(s > 0.0) || Double.isInfinite(s)) return null;
            for (int i = 0; i < k; i++) A[i][k] /= s;
            for (int i = 0; i < k; i++) {
                double aik = A[i][k];
                if (aik == 0.0) continue;
                for (int j = 0; j < k; j++) A[i][j] += aik * A[k][j];
            }
        }
        double[] x = new double[n];
        x[0] = 1.0;
        for (int k = 1; k < n; k++) {
            double v = 0.0;
            for (int i = 0; i < k; i++) v += x[i] * A[i][k];
            x[k] = v;
        }
        double tot = 0.0;
        for (int k = 0; k < n; k++) tot += x[k];
        for (int k = 0; k < n; k++) x[k] /= tot;
        return x;
    }

    /** Off-diagonal entries of a square matrix, validated finite and nonnegative. */
    static double[][] offDiagonal(Matrix Q, String fn) {
        int n = Q.getNumRows();
        if (Q.getNumCols() != n) throw new IllegalArgumentException(fn + ": the generator must be square.");
        double[][] A = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (i == j) continue;
                double v = Q.get(i, j);
                if (!(v >= 0.0) || Double.isInfinite(v)) {
                    throw new IllegalArgumentException(fn + ": the off-diagonal rates must be finite and nonnegative.");
                }
                A[i][j] = v;
            }
        }
        return A;
    }

    static Matrix toMatrix(double[][] A) {
        int n = A.length;
        int m = n == 0 ? 0 : A[0].length;
        Matrix M = new Matrix(n, m);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                if (A[i][j] != 0.0) M.set(i, j, A[i][j]);
        return M;
    }

    /** 0-based member states of the 1-based component c, ascending. */
    static int[] members(int[] I, int c) {
        int cnt = 0;
        for (int v : I) if (v == c) cnt++;
        int[] out = new int[cnt];
        int k = 0;
        for (int v = 0; v < I.length; v++) if (I[v] == c) out[k++] = v;
        return out;
    }

    static double[][] sub(double[][] A, int[] r, int[] c) {
        double[][] B = new double[r.length][c.length];
        for (int i = 0; i < r.length; i++)
            for (int j = 0; j < c.length; j++)
                B[i][j] = A[r[i]][c[j]];
        return B;
    }

    /** Solves M X = B by Gaussian elimination with partial pivoting; M and B are not modified. */
    static double[][] solveDense(double[][] M0, double[][] B0) {
        int n = M0.length;
        int m = n == 0 ? 0 : B0[0].length;
        double[][] M = new double[n][];
        double[][] B = new double[n][];
        for (int i = 0; i < n; i++) {
            M[i] = M0[i].clone();
            B[i] = B0[i].clone();
        }
        for (int k = 0; k < n; k++) {
            int piv = k;
            for (int i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > Math.abs(M[piv][k])) piv = i;
            if (M[piv][k] == 0.0) throw new ArithmeticException("solveDense: singular matrix");
            double[] t = M[k]; M[k] = M[piv]; M[piv] = t;
            t = B[k]; B[k] = B[piv]; B[piv] = t;
            for (int i = k + 1; i < n; i++) {
                double f = M[i][k] / M[k][k];
                if (f == 0.0) continue;
                for (int j = k; j < n; j++) M[i][j] -= f * M[k][j];
                for (int j = 0; j < m; j++) B[i][j] -= f * B[k][j];
            }
        }
        double[][] X = new double[n][m];
        for (int i = n - 1; i >= 0; i--) {
            for (int j = 0; j < m; j++) {
                double v = B[i][j];
                for (int l = i + 1; l < n; l++) v -= M[i][l] * X[l][j];
                X[i][j] = v / M[i][i];
            }
        }
        return X;
    }
}

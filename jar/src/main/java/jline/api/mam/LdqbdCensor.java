/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mam;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineNumericalException;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixEntry;

/**
 * Stationary distribution of a chain of connected LDQBDs by successive censoring.
 *
 * <p>Port of matlab/src/api/mam/ldqbd_censor.m, implementing the algorithm of
 * N. Baer, A. Al Hanbali, R. J. Boucherie, J. C. W. van Ommeren, "A successive
 * censoring algorithm for a system of connected LDQBD-processes", Annals of
 * Operations Research 310:389-410, 2022.
 *
 * <p>The state space is split into S sets, each a level-dependent QBD on its
 * own; set s has levels 1..L_s and level l of set s has {@code phases.get(s)[l]}
 * phases. States are ordered by (set, level, phase). Transitions between sets
 * are arbitrary. Sets 1..S-1 are censored out in turn, the last LDQBD is solved
 * by level reduction, and the vector is expanded back. Each transient LDQBD is
 * factored once by block-tridiagonal LU, each diagonal Schur complement by LU
 * with partial pivoting; no inverse is ever formed. An explicit inverse is not
 * accurate enough here: a chain with vanishing states (a Router's immediate
 * transitions at rate {@code GlobalConstants.Immediate}) has blocks whose
 * condition reaches 1e8, and multiplying by their inverses moved a 41-state
 * M/M/1 behind a Router by 2.3e-7 in its mean queue length, where the LU
 * solve is exact to round-off. If a censored diagonal block is no
 * longer block tridiagonal by level, {@code LINE:unsupported:Structure} is
 * thrown (another order of the sets may succeed).
 */
public final class LdqbdCensor {
    private LdqbdCensor() {}

    public static LdqbdCensorResult ldqbdCensor(Matrix Q, List<int[]> phases) {
        return ldqbdCensor(Q, phases, 1e-10);
    }

    /**
     * @param Q      infinitesimal generator ordered by (set, level, phase)
     * @param phases phases.get(s)[l] is the number of phases of level l of set s
     * @param tol    relative tolerance on the generator row sums
     */
    public static LdqbdCensorResult ldqbdCensor(Matrix Q, List<int[]> phases, double tol) {
        if (phases == null || phases.isEmpty()) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "ldqbd_censor: phases must give one vector of phase counts per set.");
        }
        int S = phases.size();
        int[] nset = new int[S];
        int[] setOff = new int[S + 1];
        for (int s = 0; s < S; s++) {
            int[] P = phases.get(s);
            if (P == null || P.length == 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "ldqbd_censor: phases{" + (s + 1) + "} must be a non-empty vector of positive integers.");
            }
            for (int p : P) {
                if (p < 1) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "ldqbd_censor: phases{" + (s + 1) + "} must be a non-empty vector of positive integers.");
                }
                nset[s] += p;
            }
            setOff[s + 1] = setOff[s] + nset[s];
        }
        int n = setOff[S];
        if (Q.getNumRows() != Q.getNumCols()) {
            throw new LineInputException(ErrorId.input("Argument"), "ldqbd_censor: Q must be square.");
        }
        if (Q.getNumRows() != n) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "ldqbd_censor: Q has order " + Q.getNumRows() + " but the phase counts add up to " + n + ".");
        }

        // sparse row store of the working generator, indexed by global state
        List<Map<Integer, Double>> rows = new ArrayList<Map<Integer, Double>>(n);
        for (int i = 0; i < n; i++) rows.add(new HashMap<Integer, Double>());
        double[] rowSum = new double[n];
        double scale = 1.0;
        Iterator<MatrixEntry> it = Q.nonZeroIterator();
        while (it.hasNext()) {
            MatrixEntry e = it.next();
            if (e.value == 0.0) continue;
            if (e.row != e.col && e.value < 0) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "ldqbd_censor: the off-diagonal entries of Q must be nonnegative.");
            }
            if (e.row == e.col) scale = Math.max(scale, Math.abs(e.value));
            rows.get(e.row).put(e.col, e.value);
            rowSum[e.row] += e.value;
        }
        for (int i = 0; i < n; i++) {
            if (Math.abs(rowSum[i]) > tol * scale) {
                throw new LineInputException(ErrorId.input("Argument"), "ldqbd_censor: the rows of Q must sum to zero.");
            }
        }

        // successive censoring of sets 1..S-1
        Factor[] fac = new Factor[S];
        int[][] bRows = new int[S][];
        double[][][] bVals = new double[S][][];
        for (int k = 0; k < S - 1; k++) {
            int o0 = setOff[k], o1 = setOff[k + 1], nk = nset[k];
            double[][] M = new double[nk][nk];
            TreeSet<Integer> colSet = new TreeSet<Integer>();
            for (int i = 0; i < nk; i++) {
                for (Map.Entry<Integer, Double> e : rows.get(o0 + i).entrySet()) {
                    int c = e.getKey();
                    if (c >= o0 && c < o1) M[i][c - o0] = -e.getValue();
                    else if (c >= o1) colSet.add(c);
                }
            }
            check(M, phases.get(k), k);
            fac[k] = new Factor(M, phases.get(k), k, false);
            int[] cols = new int[colSet.size()];
            int ci = 0;
            for (int c : colSet) cols[ci++] = c;
            double[][] QkB = new double[nk][cols.length];
            for (int j = 0; j < cols.length; j++) {
                for (int i = 0; i < nk; i++) {
                    Double v = rows.get(o0 + i).get(cols[j]);
                    if (v != null) QkB[i][j] = v;
                }
            }
            List<Integer> rl = new ArrayList<Integer>();
            List<double[]> rv = new ArrayList<double[]>();
            for (int r = o1; r < n; r++) {
                double[] v = null;
                for (Map.Entry<Integer, Double> e : rows.get(r).entrySet()) {
                    int c = e.getKey();
                    if (c >= o0 && c < o1 && e.getValue() != 0.0) {
                        if (v == null) v = new double[nk];
                        v[c - o0] = e.getValue();
                    }
                }
                if (v != null) {
                    rl.add(r);
                    rv.add(v);
                }
            }
            bRows[k] = new int[rl.size()];
            bVals[k] = new double[rl.size()][];
            for (int i = 0; i < rl.size(); i++) {
                bRows[k][i] = rl.get(i);
                bVals[k][i] = rv.get(i);
            }
            if (cols.length > 0 && rl.size() > 0) {
                double[][] X = fac[k].colsolve(QkB);
                for (int i = 0; i < bRows[k].length; i++) {
                    double[] a = bVals[k][i];
                    Map<Integer, Double> row = rows.get(bRows[k][i]);
                    for (int j = 0; j < cols.length; j++) {
                        double u = 0.0;
                        for (int t = 0; t < nk; t++) u += a[t] * X[t][j];
                        if (u != 0.0) {
                            Double old = row.get(cols[j]);
                            row.put(cols[j], (old == null ? 0.0 : old) + u);
                        }
                    }
                }
            }
        }

        // intermediate step: level reduction on the last LDQBD
        int oS = setOff[S - 1], nS = nset[S - 1];
        double[][] MS = new double[nS][nS];
        for (int i = 0; i < nS; i++) {
            for (Map.Entry<Integer, Double> e : rows.get(oS + i).entrySet()) {
                int c = e.getKey();
                if (c >= oS) MS[i][c - oS] = -e.getValue();
            }
        }
        check(MS, phases.get(S - 1), S - 1);
        Factor f = new Factor(MS, phases.get(S - 1), S - 1, true);
        int L = f.L;
        double[][] A = copy(f.S[L - 1]);
        for (int i = 0; i < A.length; i++) A[i][0] = 1.0;
        // x A = e1, as MATLAB's e1 / A
        int[] apiv = luFactor(A);
        if (apiv == null) {
            throw new LineNumericalException(ErrorId.numerical("Singular"),
                    "ldqbd_censor: the last level of set " + S + " has no unique stationary vector; the chain may be reducible.");
        }
        double[] e1 = new double[A.length];
        e1[0] = 1.0;
        double[] xL = luSolveT(A, apiv, e1);
        double[] pB = new double[n];
        System.arraycopy(xL, 0, pB, oS + f.off[L - 1], A.length);
        for (int l = L - 2; l >= 0; l--) {
            double[] xn = slice(pB, oS + f.off[l + 1], f.P[l + 1]);
            double[] xl = vecMat(xn, f.G[l + 1]);
            for (int i = 0; i < xl.length; i++) pB[oS + f.off[l] + i] = -xl[i];
        }

        // expansion back through sets S-1..1
        for (int k = S - 2; k >= 0; k--) {
            int nk = nset[k];
            double[] y = new double[nk];
            for (int i = 0; i < bRows[k].length; i++) {
                double p = pB[bRows[k][i]];
                if (p == 0.0) continue;
                double[] a = bVals[k][i];
                for (int t = 0; t < nk; t++) y[t] += p * a[t];
            }
            double[] x = fac[k].rowsolve(y);
            System.arraycopy(x, 0, pB, setOff[k], nk);
        }
        double tot = 0.0;
        for (double v : pB) tot += v;
        Matrix pi = new Matrix(1, n);
        for (int i = 0; i < n; i++) pi.set(0, i, pB[i] / tot);

        List<List<Matrix>> piCells = new ArrayList<List<Matrix>>(S);
        int pos = 0;
        for (int s = 0; s < S; s++) {
            List<Matrix> cells = new ArrayList<Matrix>();
            for (int p : phases.get(s)) {
                Matrix c = new Matrix(1, p);
                for (int i = 0; i < p; i++) c.set(0, i, pB[pos + i] / tot);
                cells.add(c);
                pos += p;
            }
            piCells.add(cells);
        }
        return new LdqbdCensorResult(pi, piCells);
    }

    /** Throws if M (a set's diagonal block) is not block tridiagonal by level. */
    private static void check(double[][] M, int[] P, int k) {
        int[] lev = new int[M.length];
        int pos = 0;
        for (int l = 0; l < P.length; l++) {
            for (int i = 0; i < P[l]; i++) lev[pos++] = l + 1;
        }
        for (int i = 0; i < M.length; i++) {
            for (int j = 0; j < M.length; j++) {
                if (M[i][j] != 0.0 && Math.abs(lev[i] - lev[j]) > 1) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                            "ldqbd_censor: set " + (k + 1) + " is not block tridiagonal by level after censoring out the sets"
                                    + " before it (transition from level " + lev[i] + " to level " + lev[j]
                                    + "); successive censoring does not apply in this set order.");
                }
            }
        }
    }

    /**
     * Block-tridiagonal LU of M = -Q_kk: S on the diagonal, G below, U above.
     * Each S_l is held as its LU with partial pivoting ({@code lu}, {@code piv});
     * products with S_l^{-1} are triangular solves, never an explicit inverse.
     */
    private static final class Factor {
        final int L;
        final int[] P;
        final int[] off;
        final double[][][] S, lu, G, U;
        final int[][] piv;

        Factor(double[][] M, int[] P, int k, boolean lastSingular) {
            this.P = P;
            L = P.length;
            off = new int[L + 1];
            for (int l = 0; l < L; l++) off[l + 1] = off[l] + P[l];
            S = new double[L][][];
            lu = new double[L][][];
            piv = new int[L][];
            G = new double[L][][];
            U = new double[L][][];
            for (int l = 0; l < L; l++) {
                double[][] D = block(M, off[l], P[l], off[l], P[l]);
                if (l > 0) {
                    double[][] W = block(M, off[l], P[l], off[l - 1], P[l - 1]);
                    // G_l = W S_{l-1}^{-1}, row by row
                    G[l] = new double[P[l]][];
                    for (int i = 0; i < P[l]; i++) G[l][i] = luSolveT(lu[l - 1], piv[l - 1], W[i]);
                    double[][] GU = matMul(G[l], U[l - 1]);
                    for (int i = 0; i < D.length; i++)
                        for (int j = 0; j < D.length; j++) D[i][j] -= GU[i][j];
                }
                if (l < L - 1) U[l] = block(M, off[l], P[l], off[l + 1], P[l + 1]);
                S[l] = D;
                if (l < L - 1 || !lastSingular) {
                    double[][] F = copy(D);
                    int[] pv = luFactor(F);
                    if (pv == null || 1.0 / (norm1(D) * invNorm1(F, pv)) < 2.220446049250313e-16) {
                        throw new LineNumericalException(ErrorId.numerical("Singular"),
                                "ldqbd_censor: the Schur complement of level " + (l + 1) + " of set " + (k + 1)
                                        + " is singular; the chain may be reducible.");
                    }
                    lu[l] = F;
                    piv[l] = pv;
                }
            }
        }

        /** X = S_l^{-1} Z, column by column. */
        private double[][] leftSolve(int l, double[][] Z) {
            int m = Z.length == 0 ? 0 : Z[0].length;
            double[][] X = new double[P[l]][m];
            double[] col = new double[P[l]];
            for (int j = 0; j < m; j++) {
                for (int i = 0; i < P[l]; i++) col[i] = Z[i][j];
                double[] x = luSolve(lu[l], piv[l], col);
                for (int i = 0; i < P[l]; i++) X[i][j] = x[i];
            }
            return X;
        }

        /** X = M^{-1} Y. */
        double[][] colsolve(double[][] Y) {
            int m = Y.length == 0 ? 0 : Y[0].length;
            double[][][] Z = new double[L][][];
            Z[0] = rowsOf(Y, off[0], P[0]);
            for (int l = 1; l < L; l++) {
                Z[l] = rowsOf(Y, off[l], P[l]);
                double[][] GZ = matMul(G[l], Z[l - 1]);
                for (int i = 0; i < P[l]; i++)
                    for (int j = 0; j < m; j++) Z[l][i][j] -= GZ[i][j];
            }
            double[][][] Xl = new double[L][][];
            Xl[L - 1] = leftSolve(L - 1, Z[L - 1]);
            for (int l = L - 2; l >= 0; l--) {
                double[][] UX = matMul(U[l], Xl[l + 1]);
                for (int i = 0; i < P[l]; i++)
                    for (int j = 0; j < m; j++) Z[l][i][j] -= UX[i][j];
                Xl[l] = leftSolve(l, Z[l]);
            }
            double[][] X = new double[Y.length][];
            for (int l = 0; l < L; l++)
                for (int i = 0; i < P[l]; i++) X[off[l] + i] = Xl[l][i];
            return X;
        }

        /** x = y M^{-1}. */
        double[] rowsolve(double[] y) {
            double[][] w = new double[L][];
            w[0] = luSolveT(lu[0], piv[0], slice(y, off[0], P[0]));
            for (int l = 1; l < L; l++) {
                double[] r = slice(y, off[l], P[l]);
                double[] wu = vecMat(w[l - 1], U[l - 1]);
                for (int i = 0; i < r.length; i++) r[i] -= wu[i];
                w[l] = luSolveT(lu[l], piv[l], r);
            }
            double[] x = new double[y.length];
            System.arraycopy(w[L - 1], 0, x, off[L - 1], P[L - 1]);
            for (int l = L - 2; l >= 0; l--) {
                double[] xg = vecMat(slice(x, off[l + 1], P[l + 1]), G[l + 1]);
                for (int i = 0; i < P[l]; i++) x[off[l] + i] = w[l][i] - xg[i];
            }
            return x;
        }
    }

    private static double[][] block(double[][] M, int r0, int nr, int c0, int nc) {
        double[][] B = new double[nr][nc];
        for (int i = 0; i < nr; i++) System.arraycopy(M[r0 + i], c0, B[i], 0, nc);
        return B;
    }

    private static double[][] rowsOf(double[][] Y, int r0, int nr) {
        double[][] B = new double[nr][];
        for (int i = 0; i < nr; i++) B[i] = Y[r0 + i].clone();
        return B;
    }

    private static double[] slice(double[] v, int o, int len) {
        double[] r = new double[len];
        System.arraycopy(v, o, r, 0, len);
        return r;
    }

    private static double[][] copy(double[][] A) {
        double[][] B = new double[A.length][];
        for (int i = 0; i < A.length; i++) B[i] = A[i].clone();
        return B;
    }

    private static double[][] matMul(double[][] A, double[][] B) {
        int n = A.length, m = B.length == 0 ? 0 : B[0].length, p = B.length;
        double[][] C = new double[n][m];
        for (int i = 0; i < n; i++) {
            for (int t = 0; t < p; t++) {
                double a = A[i][t];
                if (a == 0.0) continue;
                double[] Bt = B[t], Ci = C[i];
                for (int j = 0; j < m; j++) Ci[j] += a * Bt[j];
            }
        }
        return C;
    }

    private static double[] vecMat(double[] x, double[][] A) {
        int m = A.length == 0 ? 0 : A[0].length;
        double[] y = new double[m];
        for (int t = 0; t < x.length; t++) {
            double a = x[t];
            if (a == 0.0) continue;
            for (int j = 0; j < m; j++) y[j] += a * A[t][j];
        }
        return y;
    }

    private static double norm1(double[][] A) {
        double best = 0.0;
        for (int j = 0; j < A.length; j++) {
            double s = 0.0;
            for (double[] row : A) s += Math.abs(row[j]);
            best = Math.max(best, s);
        }
        return best;
    }

    /**
     * In-place LU with partial pivoting of the square A: on return A holds L
     * (unit diagonal, implicit) below and U on and above the diagonal, and the
     * result is the row interchange of each step. Null if a pivot is exactly zero.
     */
    private static int[] luFactor(double[][] A) {
        int n = A.length;
        int[] piv = new int[n];
        for (int c = 0; c < n; c++) {
            int p = c;
            for (int r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
            if (A[p][c] == 0.0) return null;
            piv[c] = p;
            if (p != c) { double[] t = A[c]; A[c] = A[p]; A[p] = t; }
            double d = A[c][c];
            double[] Ac = A[c];
            for (int r = c + 1; r < n; r++) {
                double[] Ar = A[r];
                if (Ar[c] == 0.0) continue;
                double fct = Ar[c] / d;
                Ar[c] = fct;
                for (int j = c + 1; j < n; j++) Ar[j] -= fct * Ac[j];
            }
        }
        return piv;
    }

    /** x with A x = b, from the factors of {@link #luFactor}; b is not modified. */
    private static double[] luSolve(double[][] LU, int[] piv, double[] b) {
        int n = LU.length;
        double[] x = b.clone();
        // the whole permutation first: the factor swapped entire rows, multipliers included
        for (int k = 0; k < n; k++) if (piv[k] != k) { double t = x[k]; x[k] = x[piv[k]]; x[piv[k]] = t; }
        for (int i = 0; i < n; i++) {
            double s = x[i];
            for (int k = 0; k < i; k++) s -= LU[i][k] * x[k];
            x[i] = s;
        }
        for (int i = n - 1; i >= 0; i--) {
            double s = x[i];
            for (int j = i + 1; j < n; j++) s -= LU[i][j] * x[j];
            x[i] = s / LU[i][i];
        }
        return x;
    }

    /** x with x A = y, i.e. A^T x^T = y^T, from the factors of {@link #luFactor}; y is not modified. */
    private static double[] luSolveT(double[][] LU, int[] piv, double[] y) {
        int n = LU.length;
        double[] x = y.clone();
        // P A = L U, so A^T = U^T L^T P: solve U^T z = y, then L^T w = z, then x = P^T w
        for (int i = 0; i < n; i++) {
            double s = x[i];
            for (int k = 0; k < i; k++) s -= LU[k][i] * x[k];
            x[i] = s / LU[i][i];
        }
        for (int i = n - 1; i >= 0; i--) {
            double s = x[i];
            for (int k = i + 1; k < n; k++) s -= LU[k][i] * x[k];
            x[i] = s;
        }
        for (int k = n - 1; k >= 0; k--) if (piv[k] != k) { double t = x[k]; x[k] = x[piv[k]]; x[piv[k]] = t; }
        return x;
    }

    /**
     * 1-norm of A^{-1} from the LU factors of A, by Hager's estimator (the one
     * behind LAPACK's condition estimate and MATLAB's rcond), so the singularity
     * test does not need the inverse it exists to avoid.
     */
    private static double invNorm1(double[][] LU, int[] piv) {
        int n = LU.length;
        if (n == 0) return 0.0;
        double[] x = new double[n];
        java.util.Arrays.fill(x, 1.0 / n);
        double est = 0.0;
        int last = -1;
        for (int it = 0; it < 5; it++) {
            double[] y = luSolve(LU, piv, x);
            double ny = 0.0;
            for (double v : y) ny += Math.abs(v);
            if (it > 0 && ny <= est) break;
            est = ny;
            double[] xi = new double[n];
            for (int i = 0; i < n; i++) xi[i] = y[i] >= 0 ? 1.0 : -1.0;
            double[] z = luSolveT(LU, piv, xi);
            int j = 0;
            double zx = 0.0;
            for (int i = 0; i < n; i++) {
                if (Math.abs(z[i]) > Math.abs(z[j])) j = i;
                zx += z[i] * x[i];
            }
            if (Math.abs(z[j]) <= zx || j == last) break;
            java.util.Arrays.fill(x, 0.0);
            x[j] = 1.0;
            last = j;
        }
        return est;
    }
}

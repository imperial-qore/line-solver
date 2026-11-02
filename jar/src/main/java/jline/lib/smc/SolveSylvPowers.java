/**
 * @file Sylvester equations with matrix powers, sum_{j=1}^N B_j Y A^{j-1} = C
 *
 * Ports of solveSylvPowersDirectSum.m, solveSylvPowersRealSchur_FW.m and
 * solveSylvPowersComplexSchur_FW.m (SMCSolver, Perez, Telek, Van Houdt), the
 * linear solve inside each Newton step of MG1_NI.
 *
 * @since LINE 3.1.0
 */
package jline.lib.smc;

import java.util.Map;

import org.apache.commons.math3.complex.Complex;

import jline.util.matrix.ComplexMatrix;
import jline.util.matrix.Matrix;

import static jline.lib.smc.MG1Dense.*;

public final class SolveSylvPowers {
    private SolveSylvPowers() {}

    /**
     * Assembles sum_j kron((A')^{j-1}, B_j) and solves for vec(Y) directly.
     * Port of solveSylvPowersDirectSum.m.
     *
     * @param A m x m
     * @param B [B_1 ... B_N], n x (N n)
     * @param C n x m
     * @return Y, n x m
     */
    public static Matrix directSum(Matrix A, Matrix B, Matrix C) {
        return toMatrix(directSum(of(A), of(B), of(C)));
    }

    /** Real Schur variant, port of solveSylvPowersRealSchur_FW.m. */
    public static Matrix realSchur(Matrix A, Matrix B, Matrix C) {
        return toMatrix(realSchur(of(A), of(B), of(C)));
    }

    /** Complex Schur variant, port of solveSylvPowersComplexSchur_FW.m. */
    public static Matrix complexSchur(Matrix A, Matrix B, Matrix C) {
        return toMatrix(complexSchur(of(A), of(B), of(C)));
    }

    static double[][] directSum(double[][] A, double[][] B, double[][] C) {
        int m = rows(A), n = rows(B), N = cols(B) / n;
        double[][] At = transpose(A);
        double[][] Z = new double[m * n][m * n];
        double[][] P = eye(m);
        for (int j = 0; j < N; j++) {
            if (j > 0) P = mul(P, At);
            double[][] Bj = blk(B, j, n);
            for (int a = 0; a < m; a++)
                for (int b = 0; b < m; b++) {
                    double p = P[a][b];
                    if (p == 0.0) continue;
                    for (int r = 0; r < n; r++)
                        for (int s = 0; s < n; s++) Z[a * n + r][b * n + s] += p * Bj[r][s];
                }
        }
        double[][] c = new double[m * n][1];
        for (int col = 0; col < m; col++)
            for (int r = 0; r < n; r++) c[col * n + r][0] = C[r][col];
        double[][] y = solve(Z, c);
        double[][] Y = new double[n][m];
        for (int col = 0; col < m; col++)
            for (int r = 0; r < n; r++) Y[r][col] = y[col * n + r][0];
        return Y;
    }

    /** sum_j B_j * Tpow[j](i,k), the n x n coefficient of X_i in column k of the transformed system. */
    private static double[][] coeff(double[][] B, double[][][] Tpow, int i, int k, int n) {
        double[][] Z = new double[n][n];
        for (int j = 0; j < Tpow.length; j++) {
            double t = Tpow[j][i][k];
            if (t == 0.0) continue;
            for (int r = 0; r < n; r++)
                for (int s = 0; s < n; s++) Z[r][s] += t * B[r][j * n + s];
        }
        return Z;
    }

    static double[][] realSchur(double[][] A, double[][] B, double[][] C) {
        int m = rows(A), n = rows(B), N = cols(B) / n;
        Map<String, Matrix> sf = toMatrix(A).schur();
        double[][] U = of(sf.get("U"));
        double[][] T = of(sf.get("T"));
        double[][] E = mul(C, U);
        double[][][] Tpow = new double[N][][];
        Tpow[0] = eye(m);
        for (int j = 1; j < N; j++) Tpow[j] = mul(Tpow[j - 1], T);

        double[][] X = new double[n][m];  // column k holds X_k
        double epsilon = 10e-14;
        int k = 0;
        while (k <= m - 2) {
            if (Math.abs(T[k + 1][k]) < epsilon) {
                double[] rhs = new double[n];
                for (int r = 0; r < n; r++) rhs[r] = E[r][k];
                subtractKnown(rhs, 0, B, Tpow, X, k, k, n);
                double[] x = solveVec(coeff(B, Tpow, k, k, n), rhs);
                for (int r = 0; r < n; r++) X[r][k] = x[r];
                k = k + 1;
            } else {
                double[] rhs = new double[2 * n];
                for (int r = 0; r < n; r++) {
                    rhs[r] = E[r][k];
                    rhs[n + r] = E[r][k + 1];
                }
                subtractKnown(rhs, 0, B, Tpow, X, k, k, n);
                subtractKnown(rhs, n, B, Tpow, X, k, k + 1, n);
                double[][] Z = new double[2 * n][2 * n];
                put(Z, 0, 0, coeff(B, Tpow, k, k, n));
                put(Z, 0, n, coeff(B, Tpow, k + 1, k, n));
                put(Z, n, 0, coeff(B, Tpow, k, k + 1, n));
                put(Z, n, n, coeff(B, Tpow, k + 1, k + 1, n));
                double[] x = solveVec(Z, rhs);
                for (int r = 0; r < n; r++) {
                    X[r][k] = x[r];
                    X[r][k + 1] = x[n + r];
                }
                k = k + 2;
            }
        }
        if (k == m - 1) {
            double[] rhs = new double[n];
            for (int r = 0; r < n; r++) rhs[r] = E[r][k];
            subtractKnown(rhs, 0, B, Tpow, X, k, k, n);
            double[] x = solveVec(coeff(B, Tpow, k, k, n), rhs);
            for (int r = 0; r < n; r++) X[r][k] = x[r];
        }
        return mul(X, transpose(U));
    }

    /** rhs(off:off+n) -= sum_{i<upto} coeff(i,col) X_i, the W term of the reference. */
    private static void subtractKnown(double[] rhs, int off, double[][] B, double[][][] Tpow,
                                      double[][] X, int upto, int col, int n) {
        for (int i = 0; i < upto; i++) {
            double[][] Z = coeff(B, Tpow, i, col, n);
            for (int r = 0; r < n; r++) {
                double s = 0.0;
                for (int t = 0; t < n; t++) s += Z[r][t] * X[t][i];
                rhs[off + r] -= s;
            }
        }
    }

    private static double[] solveVec(double[][] Z, double[] rhs) {
        double[][] b = new double[rhs.length][1];
        for (int i = 0; i < rhs.length; i++) b[i][0] = rhs[i];
        double[][] x = solve(Z, b);
        double[] out = new double[rhs.length];
        for (int i = 0; i < rhs.length; i++) out[i] = x[i][0];
        return out;
    }

    static double[][] complexSchur(double[][] A, double[][] B, double[][] C) {
        int m = rows(A), n = rows(B), N = cols(B) / n;
        Map<String, ComplexMatrix> sf = toMatrix(A).schurComplex();
        Complex[][] U = cx(sf.get("U"));
        Complex[][] T = cx(sf.get("T"));
        // E = C*U
        Complex[][] E = new Complex[n][m];
        for (int r = 0; r < n; r++)
            for (int k = 0; k < m; k++) {
                Complex s = Complex.ZERO;
                for (int t = 0; t < m; t++) s = s.add(U[t][k].multiply(C[r][t]));
                E[r][k] = s;
            }
        Complex[][][] Tpow = new Complex[N][][];
        Tpow[0] = new Complex[m][m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < m; j++) Tpow[0][i][j] = i == j ? Complex.ONE : Complex.ZERO;
        for (int j = 1; j < N; j++) Tpow[j] = cmul(Tpow[j - 1], T);

        Complex[][] X = new Complex[n][m];
        for (int k = 0; k < m; k++) {
            Complex[] rhs = new Complex[n];
            for (int r = 0; r < n; r++) rhs[r] = E[r][k];
            for (int i = 0; i < k; i++) {
                Complex[][] Z = ccoeff(B, Tpow, i, k, n);
                for (int r = 0; r < n; r++) {
                    Complex s = Complex.ZERO;
                    for (int t = 0; t < n; t++) s = s.add(Z[r][t].multiply(X[t][i]));
                    rhs[r] = rhs[r].subtract(s);
                }
            }
            ComplexMatrix Zm = toCM(ccoeff(B, Tpow, k, k, n));
            ComplexMatrix bm = new ComplexMatrix(n, 1);
            for (int r = 0; r < n; r++) bm.set(r, 0, rhs[r]);
            ComplexMatrix x = Zm.leftMatrixDivide(bm);
            for (int r = 0; r < n; r++) X[r][k] = x.get(r, 0);
        }
        // Y = real(X*U')
        double[][] Y = new double[n][m];
        for (int r = 0; r < n; r++)
            for (int c = 0; c < m; c++) {
                double s = 0.0;
                for (int t = 0; t < m; t++) s += X[r][t].multiply(U[c][t].conjugate()).getReal();
                Y[r][c] = s;
            }
        return Y;
    }

    private static Complex[][] ccoeff(double[][] B, Complex[][][] Tpow, int i, int k, int n) {
        Complex[][] Z = new Complex[n][n];
        for (int r = 0; r < n; r++)
            for (int s = 0; s < n; s++) Z[r][s] = Complex.ZERO;
        for (int j = 0; j < Tpow.length; j++) {
            Complex t = Tpow[j][i][k];
            if (t.getReal() == 0.0 && t.getImaginary() == 0.0) continue;
            for (int r = 0; r < n; r++)
                for (int s = 0; s < n; s++) Z[r][s] = Z[r][s].add(t.multiply(B[r][j * n + s]));
        }
        return Z;
    }

    private static Complex[][] cx(ComplexMatrix M) {
        Complex[][] out = new Complex[M.getNumRows()][M.getNumCols()];
        for (int i = 0; i < out.length; i++)
            for (int j = 0; j < out[i].length; j++) out[i][j] = M.get(i, j);
        return out;
    }

    private static ComplexMatrix toCM(Complex[][] a) {
        ComplexMatrix M = new ComplexMatrix(a.length, a[0].length);
        for (int i = 0; i < a.length; i++)
            for (int j = 0; j < a[i].length; j++) M.set(i, j, a[i][j]);
        return M;
    }

    private static Complex[][] cmul(Complex[][] a, Complex[][] b) {
        int n = a.length, k = b.length, p = b[0].length;
        Complex[][] c = new Complex[n][p];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++) {
                Complex s = Complex.ZERO;
                for (int t = 0; t < k; t++) s = s.add(a[i][t].multiply(b[t][j]));
                c[i][j] = s;
            }
        return c;
    }
}

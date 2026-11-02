/**
 * @file Dense kernels shared by the M/G/1 G solvers (MG1_NI, MG1_RR, MG1_IS)
 *
 * The SMCSolver ports below work on small dense blocks, so they are written on
 * {@code double[][]} with Commons Math factorizations rather than on the sparse
 * {@link jline.util.matrix.Matrix}; the public entry points convert at the boundary.
 *
 * @since LINE 3.1.0
 */
package jline.lib.smc;

import java.util.ArrayList;
import java.util.List;

import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.QRDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.apache.commons.math3.transform.DftNormalization;
import org.apache.commons.math3.transform.FastFourierTransformer;
import org.apache.commons.math3.transform.TransformType;

import jline.util.matrix.Matrix;

final class MG1Dense {
    private MG1Dense() {}

    static double[][] of(Matrix A) {
        double[][] out = new double[A.getNumRows()][A.getNumCols()];
        for (int i = 0; i < out.length; i++) {
            for (int j = 0; j < out[i].length; j++) {
                out[i][j] = A.get(i, j);
            }
        }
        return out;
    }

    static Matrix toMatrix(double[][] a) {
        Matrix M = Matrix.dense(a.length, a.length == 0 ? 0 : a[0].length);
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[i].length; j++) {
                M.set(i, j, a[i][j]);
            }
        }
        return M;
    }

    static int rows(double[][] a) { return a.length; }

    static int cols(double[][] a) { return a.length == 0 ? 0 : a[0].length; }

    static double[][] zeros(int r, int c) { return new double[r][c]; }

    static double[][] eye(int n) {
        double[][] I = new double[n][n];
        for (int i = 0; i < n; i++) I[i][i] = 1.0;
        return I;
    }

    static double[][] copy(double[][] a) {
        double[][] out = new double[a.length][];
        for (int i = 0; i < a.length; i++) out[i] = a[i].clone();
        return out;
    }

    static double[][] mul(double[][] a, double[][] b) {
        int n = rows(a), k = cols(a), p = cols(b);
        double[][] c = new double[n][p];
        for (int i = 0; i < n; i++) {
            for (int t = 0; t < k; t++) {
                double v = a[i][t];
                if (v == 0.0) continue;
                for (int j = 0; j < p; j++) c[i][j] += v * b[t][j];
            }
        }
        return c;
    }

    static double[][] add(double[][] a, double[][] b) {
        double[][] c = new double[rows(a)][cols(a)];
        for (int i = 0; i < c.length; i++)
            for (int j = 0; j < c[i].length; j++) c[i][j] = a[i][j] + b[i][j];
        return c;
    }

    static double[][] sub(double[][] a, double[][] b) {
        double[][] c = new double[rows(a)][cols(a)];
        for (int i = 0; i < c.length; i++)
            for (int j = 0; j < c[i].length; j++) c[i][j] = a[i][j] - b[i][j];
        return c;
    }

    static double[][] scale(double[][] a, double s) {
        double[][] c = new double[rows(a)][cols(a)];
        for (int i = 0; i < c.length; i++)
            for (int j = 0; j < c[i].length; j++) c[i][j] = s * a[i][j];
        return c;
    }

    static double[][] transpose(double[][] a) {
        double[][] t = new double[cols(a)][rows(a)];
        for (int i = 0; i < rows(a); i++)
            for (int j = 0; j < cols(a); j++) t[j][i] = a[i][j];
        return t;
    }

    /** a(r0:r0+nr-1, c0:c0+nc-1), 0-based. */
    static double[][] sub(double[][] a, int r0, int nr, int c0, int nc) {
        double[][] out = new double[nr][nc];
        for (int i = 0; i < nr; i++) System.arraycopy(a[r0 + i], c0, out[i], 0, nc);
        return out;
    }

    static void put(double[][] a, int r0, int c0, double[][] s) {
        for (int i = 0; i < s.length; i++) System.arraycopy(s[i], 0, a[r0 + i], c0, s[i].length);
    }

    static double[][] hcat(double[][]... parts) {
        int r = rows(parts[0]);
        int c = 0;
        for (double[][] p : parts) c += cols(p);
        double[][] out = new double[r][c];
        int at = 0;
        for (double[][] p : parts) {
            put(out, 0, at, p);
            at += cols(p);
        }
        return out;
    }

    static double[][] vcat(double[][]... parts) {
        int c = 0;
        int r = 0;
        for (double[][] p : parts) {
            r += rows(p);
            if (rows(p) > 0) c = cols(p);
        }
        double[][] out = new double[r][c];
        int at = 0;
        for (double[][] p : parts) {
            put(out, at, 0, p);
            at += rows(p);
        }
        return out;
    }

    /** Block k (0-based) of the horizontal sequence [A0 A1 ...] with m x m blocks. */
    static double[][] blk(double[][] A, int k, int m) {
        return sub(A, 0, m, k * m, m);
    }

    /** MATLAB norm(A,inf): the largest absolute row sum. */
    static double normInf(double[][] a) {
        double best = 0.0;
        for (double[] row : a) {
            double s = 0.0;
            for (double v : row) s += Math.abs(v);
            if (s > best || Double.isNaN(s)) best = s;
        }
        return best;
    }

    /** MATLAB norm(A,1): the largest absolute column sum. */
    static double norm1(double[][] a) {
        double best = 0.0;
        for (int j = 0; j < cols(a); j++) {
            double s = 0.0;
            for (double[] row : a) s += Math.abs(row[j]);
            if (s > best || Double.isNaN(s)) best = s;
        }
        return best;
    }

    static double sumAll(double[][] a) {
        double s = 0.0;
        for (double[] row : a)
            for (double v : row) s += v;
        return s;
    }

    static double[] rowSums(double[][] a) {
        double[] s = new double[a.length];
        for (int i = 0; i < a.length; i++)
            for (double v : a[i]) s[i] += v;
        return s;
    }

    static RealMatrix rm(double[][] a) {
        return new Array2DRowRealMatrix(a, true);
    }

    static double[][] inv(double[][] a) {
        return new LUDecomposition(rm(a)).getSolver().getInverse().getData();
    }

    /** A \ B for square A. */
    static double[][] solve(double[][] a, double[][] b) {
        return new LUDecomposition(rm(a)).getSolver().solve(rm(b)).getData();
    }

    static double det(double[][] a) {
        return new LUDecomposition(rm(a)).getDeterminant();
    }

    /** MATLAB [Q,R] = qr(A,0): Q is rows x min(rows,cols), R is min(rows,cols) x cols. */
    static double[][][] qrEcon(double[][] a) {
        int r = rows(a), c = cols(a), k = Math.min(r, c);
        QRDecomposition qr = new QRDecomposition(rm(a));
        double[][] Q = sub(qr.getQ().getData(), 0, r, 0, k);
        double[][] R = sub(qr.getR().getData(), 0, k, 0, c);
        return new double[][][]{Q, R};
    }

    /** Thin SVD: {U (r x p), s (1 x p), V (c x p)}, p = min(r,c), s descending. */
    static double[][][] svd(double[][] a) {
        SingularValueDecomposition sv = new SingularValueDecomposition(rm(a));
        return new double[][][]{sv.getU().getData(), new double[][]{sv.getSingularValues()},
                sv.getV().getData()};
    }

    /**
     * MATLAB orth(A): an orthonormal basis of the range of A, the left singular vectors whose
     * singular value exceeds max(size(A)) * eps(max(s)).
     */
    static double[][] orth(double[][] a) {
        double[][][] f = svd(a);
        double[] s = f[1][0];
        double smax = s.length == 0 ? 0.0 : s[0];
        double tol = Math.max(rows(a), cols(a)) * Math.ulp(smax);
        int r = 0;
        for (double v : s) if (v > tol) r++;
        return sub(f[0], 0, rows(a), 0, r);
    }

    /**
     * Linear convolution of two block sequences, Z_k = sum_{i+j=k} X_i Y_j (k = 0..|X|+|Y|-2),
     * either summed directly or through blockwise FFTs of length 2*2^ceil(log2(n)) as the
     * reference's MG1_RR_*FFT scripts do (n the longer of the two sequences).
     */
    static List<double[][]> blockConv(List<double[][]> X, List<double[][]> Y, boolean fft) {
        int nx = X.size(), ny = Y.size();
        int r = rows(X.get(0)), k = cols(X.get(0)), c = cols(Y.get(0));
        int len = nx + ny - 1;
        List<double[][]> Z = new ArrayList<double[][]>(len);
        if (!fft) {
            for (int s = 0; s < len; s++) Z.add(new double[r][c]);
            for (int i = 0; i < nx; i++)
                for (int j = 0; j < ny; j++) {
                    double[][] p = mul(X.get(i), Y.get(j));
                    double[][] z = Z.get(i + j);
                    for (int a = 0; a < r; a++)
                        for (int b = 0; b < c; b++) z[a][b] += p[a][b];
                }
            return Z;
        }
        int n = Math.max(nx, ny);
        int pow = 1;
        while (pow < n) pow <<= 1;
        int dim = 2 * pow;  // >= 2n > len, so the circular convolution is the linear one
        FastFourierTransformer tr = new FastFourierTransformer(DftNormalization.STANDARD);
        Complex[][][] FX = dftEntries(X, r, k, dim, tr);
        Complex[][][] FY = dftEntries(Y, k, c, dim, tr);
        Complex[][][] FZ = new Complex[r][c][dim];
        for (int a = 0; a < r; a++)
            for (int b = 0; b < c; b++)
                for (int f = 0; f < dim; f++) {
                    double re = 0.0, im = 0.0;
                    for (int t = 0; t < k; t++) {
                        Complex u = FX[a][t][f], v = FY[t][b][f];
                        re += u.getReal() * v.getReal() - u.getImaginary() * v.getImaginary();
                        im += u.getReal() * v.getImaginary() + u.getImaginary() * v.getReal();
                    }
                    FZ[a][b][f] = new Complex(re, im);
                }
        for (int s = 0; s < len; s++) Z.add(new double[r][c]);
        for (int a = 0; a < r; a++)
            for (int b = 0; b < c; b++) {
                Complex[] z = tr.transform(FZ[a][b], TransformType.INVERSE);
                for (int s = 0; s < len; s++) Z.get(s)[a][b] = z[s].getReal();
            }
        return Z;
    }

    private static Complex[][][] dftEntries(List<double[][]> X, int r, int c, int dim,
                                            FastFourierTransformer tr) {
        Complex[][][] F = new Complex[r][c][];
        for (int a = 0; a < r; a++)
            for (int b = 0; b < c; b++) {
                double[] seq = new double[dim];
                for (int i = 0; i < X.size(); i++) seq[i] = X.get(i)[a][b];
                F[a][b] = tr.transform(seq, TransformType.FORWARD);
            }
        return F;
    }

    /** Split the rows of a stacked (n*m) x c matrix into n blocks of m rows. */
    static List<double[][]> rowBlocks(double[][] a, int m) {
        int n = rows(a) / m;
        List<double[][]> out = new ArrayList<double[][]>(n);
        for (int i = 0; i < n; i++) out.add(sub(a, i * m, m, 0, cols(a)));
        return out;
    }

    /** Split the columns of an r x (n*m) matrix into n blocks of m columns. */
    static List<double[][]> colBlocks(double[][] a, int m) {
        int n = cols(a) / m;
        List<double[][]> out = new ArrayList<double[][]>(n);
        for (int i = 0; i < n; i++) out.add(sub(a, 0, rows(a), i * m, m));
        return out;
    }
}

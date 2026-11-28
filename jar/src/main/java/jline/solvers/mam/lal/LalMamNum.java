package jline.solvers.mam.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.complex.Complex;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Dense numeric helpers for the LAL matrix-analytic lowerings, on
 * {@code double[][]} so that every step is the numpy expression of the Python
 * {@code solver_mam/lal_*.py} modules.
 */
public final class LalMamNum {
    private LalMamNum() {}

    public static final long MIB = 1024L * 1024L;

    /** A refusal with id {@code LINE:unsupported:<kind>}. */
    public static LineUnsupportedException refuse(String kind, String message) {
        return new LineUnsupportedException(ErrorId.unsupported(kind), message);
    }

    public static LineUnsupportedException refuse(String kind, String message, Throwable cause) {
        return new LineUnsupportedException(ErrorId.unsupported(kind), message, cause);
    }

    /** Python {@code format(x, 'g')}: six significant digits, trailing zeros removed. */
    public static String g(double x) {
        if (Double.isNaN(x)) return "nan";
        if (Double.isInfinite(x)) return x > 0 ? "inf" : "-inf";
        if (x == 0) return (1 / x < 0) ? "-0" : "0";
        int exp = (int) Math.floor(Math.log10(Math.abs(x)));
        String s;
        // Round first so that e.g. 999999.5 moves to the next decade, as %g does.
        String e = String.format(java.util.Locale.ROOT, "%.5e", x);
        int ePos = e.indexOf('e');
        exp = Integer.parseInt(e.substring(ePos + 1));
        if (exp < -4 || exp >= 6) {
            String mant = stripZeros(e.substring(0, ePos));
            String sign = exp < 0 ? "-" : "+";
            int ae = Math.abs(exp);
            s = mant + "e" + sign + (ae < 10 ? "0" : "") + ae;
        } else {
            s = stripZeros(String.format(java.util.Locale.ROOT, "%." + Math.max(0, 5 - exp) + "f", x));
        }
        return s;
    }

    private static String stripZeros(String s) {
        if (s.indexOf('.') < 0) return s;
        int end = s.length();
        while (end > 0 && s.charAt(end - 1) == '0') end--;
        if (end > 0 && s.charAt(end - 1) == '.') end--;
        return s.substring(0, end);
    }

    public static double[][] zeros(int n, int m) { return new double[n][m]; }

    public static double[][] eye(int n) {
        double[][] e = new double[n][n];
        for (int i = 0; i < n; i++) e[i][i] = 1;
        return e;
    }

    public static double[][] copy(double[][] a) {
        double[][] c = new double[a.length][];
        for (int i = 0; i < a.length; i++) c[i] = a[i].clone();
        return c;
    }

    public static double[][] add(double[][] a, double[][] b) {
        double[][] c = new double[a.length][a.length == 0 ? 0 : a[0].length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) c[i][j] = a[i][j] + b[i][j];
        return c;
    }

    public static double[][] sub(double[][] a, double[][] b) {
        double[][] c = new double[a.length][a.length == 0 ? 0 : a[0].length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) c[i][j] = a[i][j] - b[i][j];
        return c;
    }

    public static double[][] scale(double[][] a, double s) {
        double[][] c = new double[a.length][a.length == 0 ? 0 : a[0].length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) c[i][j] = a[i][j] * s;
        return c;
    }

    public static void addInPlace(double[][] a, double[][] b) {
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) a[i][j] += b[i][j];
    }

    public static double[][] mul(double[][] a, double[][] b) {
        int n = a.length, k = b.length, m = k == 0 ? 0 : b[0].length;
        double[][] c = new double[n][m];
        for (int i = 0; i < n; i++) {
            double[] ci = c[i];
            for (int l = 0; l < k; l++) {
                double x = a[i][l];
                if (x == 0) continue;
                double[] bl = b[l];
                for (int j = 0; j < m; j++) ci[j] += x * bl[j];
            }
        }
        return c;
    }

    /** Row vector times matrix. */
    public static double[] vm(double[] v, double[][] a) {
        int m = a.length == 0 ? 0 : a[0].length;
        double[] out = new double[m];
        for (int l = 0; l < v.length; l++) {
            double x = v[l];
            if (x == 0) continue;
            for (int j = 0; j < m; j++) out[j] += x * a[l][j];
        }
        return out;
    }

    /** Matrix times column vector. */
    public static double[] mv(double[][] a, double[] v) {
        double[] out = new double[a.length];
        for (int i = 0; i < a.length; i++) {
            double s = 0;
            for (int j = 0; j < v.length; j++) s += a[i][j] * v[j];
            out[i] = s;
        }
        return out;
    }

    public static double dot(double[] a, double[] b) {
        double s = 0;
        for (int i = 0; i < a.length; i++) s += a[i] * b[i];
        return s;
    }

    public static double sum(double[] a) {
        double s = 0;
        for (double x : a) s += x;
        return s;
    }

    public static double sum(double[][] a) {
        double s = 0;
        for (double[] r : a) for (double x : r) s += x;
        return s;
    }

    public static double[] rowSums(double[][] a) {
        double[] s = new double[a.length];
        for (int i = 0; i < a.length; i++) s[i] = sum(a[i]);
        return s;
    }

    public static double[][] transpose(double[][] a) {
        int n = a.length, m = n == 0 ? 0 : a[0].length;
        double[][] t = new double[m][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) t[j][i] = a[i][j];
        return t;
    }

    public static double[][] kron(double[][] a, double[][] b) {
        int ar = a.length, ac = ar == 0 ? 0 : a[0].length, br = b.length, bc = br == 0 ? 0 : b[0].length;
        double[][] k = new double[ar * br][ac * bc];
        for (int i = 0; i < ar; i++) for (int j = 0; j < ac; j++) {
            double x = a[i][j];
            if (x == 0) continue;
            for (int p = 0; p < br; p++) for (int q = 0; q < bc; q++) k[i * br + p][j * bc + q] = x * b[p][q];
        }
        return k;
    }

    public static double maxAbs(double[][] a) {
        double m = 0;
        for (double[] r : a) for (double x : r) m = Math.max(m, Math.abs(x));
        return m;
    }

    public static double maxAbs(double[] a) {
        double m = 0;
        for (double x : a) m = Math.max(m, Math.abs(x));
        return m;
    }

    /** Infinity norm (max absolute row sum). */
    public static double normInf(double[][] a) {
        double m = 0;
        for (double[] r : a) {
            double s = 0;
            for (double x : r) s += Math.abs(x);
            m = Math.max(m, s);
        }
        return m;
    }

    public static boolean allFinite(double[][] a) {
        for (double[] r : a) for (double x : r) if (Double.isNaN(x) || Double.isInfinite(x)) return false;
        return true;
    }

    public static boolean allFinite(double[] a) {
        for (double x : a) if (Double.isNaN(x) || Double.isInfinite(x)) return false;
        return true;
    }

    public static double min(double[][] a) {
        double m = Double.POSITIVE_INFINITY;
        for (double[] r : a) for (double x : r) m = Math.min(m, x);
        return m;
    }

    public static double min(double[] a) {
        double m = Double.POSITIVE_INFINITY;
        for (double x : a) m = Math.min(m, x);
        return m;
    }

    /** {@code numpy.allclose(a, b, rtol, atol)}. */
    public static boolean allclose(double[][] a, double[][] b, double rtol, double atol) {
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) {
            if (!isclose(a[i][j], b[i][j], rtol, atol)) return false;
        }
        return true;
    }

    public static boolean allclose(double[] a, double[] b, double rtol, double atol) {
        for (int i = 0; i < a.length; i++) if (!isclose(a[i], b[i], rtol, atol)) return false;
        return true;
    }

    /** {@code numpy.isclose}: NaN never equals NaN. */
    public static boolean isclose(double a, double b, double rtol, double atol) {
        if (Double.isNaN(a) || Double.isNaN(b)) return false;
        if (Double.isInfinite(a) || Double.isInfinite(b)) return a == b;
        return Math.abs(a - b) <= atol + rtol * Math.abs(b);
    }

    /** Solve {@code A X = B}; throws {@link ArithmeticException} when singular. */
    public static double[][] solve(double[][] a, double[][] b) {
        return jline.lang.lal.LalLinalg.solve(a, b);
    }

    public static double[] solve(double[][] a, double[] b) {
        return jline.lang.lal.LalLinalg.solve(a, b);
    }

    /** Inverse via LU; throws {@link ArithmeticException} when singular. */
    public static double[][] inv(double[][] a) {
        return solve(a, eye(a.length));
    }

    /**
     * Solve a uniquely stationary generator with scale-free balance rows
     * (Python {@code lal_qbd.stationary_generator}). The generator is divided by
     * its largest entry, each balance row is scaled by its own largest entry and
     * the last row is replaced by the normalization.
     */
    public static double[] stationaryGenerator(double[][] generator) {
        int n = generator.length;
        double scale = maxAbs(generator);
        if (n == 1) return new double[]{1.0};
        if (Double.isNaN(scale) || Double.isInfinite(scale) || scale == 0) {
            throw refuse("Numerical", "QBD phase generator has no unique stationary solution.");
        }
        double[][] matrix = scale(generator, 1.0 / scale);
        double[][] equations = transpose(matrix);
        for (int i = 0; i < n; i++) {
            double rs = 0;
            for (int j = 0; j < n; j++) rs = Math.max(rs, Math.abs(equations[i][j]));
            if (rs > 0) for (int j = 0; j < n; j++) equations[i][j] /= rs;
        }
        for (int j = 0; j < n; j++) equations[n - 1][j] = 1.0;
        double[] rhs = new double[n];
        rhs[n - 1] = 1.0;
        double[] p;
        try {
            p = solve(equations, rhs);
        } catch (ArithmeticException exc) {
            throw refuse("Numerical", "QBD phase balance equations are singular.", exc);
        }
        boolean bad = !allFinite(p) || min(p) < -1e-10;
        if (!bad) {
            double norm = 0;
            for (double x : vm(p, matrix)) norm += Math.abs(x);
            bad = norm > 1e-8;
        }
        if (bad) throw refuse("Numerical", "QBD phase balance equations produced invalid probabilities.");
        double total = 0;
        for (int i = 0; i < n; i++) { p[i] = Math.max(p[i], 0); total += p[i]; }
        for (int i = 0; i < n; i++) p[i] /= total;
        return p;
    }

    /** Largest eigenvalue modulus. */
    public static double spectralRadius(double[][] a) {
        if (a.length == 0) return 0;
        List<Complex> ev = new Matrix(a).eig();
        double r = 0;
        for (Complex c : ev) r = Math.max(r, c.abs());
        return r;
    }

    // ------------------------------------------------------------- graphs

    /** Adjacency lists of the positive off-diagonal entries of a dense matrix. */
    public static int[][] adjacency(double[][] q) {
        int n = q.length;
        int[][] adj = new int[n][];
        int[] buf = new int[n];
        for (int i = 0; i < n; i++) {
            int k = 0;
            for (int j = 0; j < n; j++) if (j != i && q[i][j] > 0) buf[k++] = j;
            adj[i] = Arrays.copyOf(buf, k);
        }
        return adj;
    }

    /** Adjacency lists from edge lists (self-loops kept, which do not affect SCCs). */
    public static int[][] adjacency(int n, List<int[]> edges) {
        int[] deg = new int[n];
        for (int[] e : edges) deg[e[0]]++;
        int[][] adj = new int[n][];
        for (int i = 0; i < n; i++) adj[i] = new int[deg[i]];
        int[] pos = new int[n];
        for (int[] e : edges) adj[e[0]][pos[e[0]]++] = e[1];
        return adj;
    }

    /** Iterative Tarjan labelling of the strongly connected components. */
    public static int[] scc(int[][] adj) {
        int n = adj.length;
        int[] index = new int[n], low = new int[n], comp = new int[n];
        Arrays.fill(index, -1);
        Arrays.fill(comp, -1);
        boolean[] onStack = new boolean[n];
        int[] stack = new int[n];
        int[] callNode = new int[n], callNext = new int[n];
        int sp = 0, counter = 0, label = 0;
        for (int root = 0; root < n; root++) {
            if (index[root] >= 0) continue;
            int depth = 0;
            callNode[0] = root;
            callNext[0] = 0;
            index[root] = low[root] = counter++;
            stack[sp++] = root;
            onStack[root] = true;
            while (depth >= 0) {
                int v = callNode[depth];
                if (callNext[depth] < adj[v].length) {
                    int w = adj[v][callNext[depth]++];
                    if (index[w] < 0) {
                        index[w] = low[w] = counter++;
                        stack[sp++] = w;
                        onStack[w] = true;
                        depth++;
                        callNode[depth] = w;
                        callNext[depth] = 0;
                    } else if (onStack[w]) {
                        low[v] = Math.min(low[v], index[w]);
                    }
                } else {
                    if (low[v] == index[v]) {
                        int w;
                        do {
                            w = stack[--sp];
                            onStack[w] = false;
                            comp[w] = label;
                        } while (w != v);
                        label++;
                    }
                    depth--;
                    if (depth >= 0) {
                        int u = callNode[depth];
                        low[u] = Math.min(low[u], low[v]);
                    }
                }
            }
        }
        return comp;
    }

    public static int count(int[] comp) {
        int c = 0;
        for (int x : comp) c = Math.max(c, x + 1);
        return c;
    }

    /** Python {@code unique_closed_class}: exactly one closed communicating class. */
    public static boolean uniqueClosedClass(int[][] adj) {
        int[] comp = scc(adj);
        int count = count(comp);
        if (count == 1) return true;
        boolean[] opened = new boolean[count];
        for (int i = 0; i < adj.length; i++) for (int j : adj[i]) if (comp[i] != comp[j]) opened[comp[i]] = true;
        int closed = 0;
        for (boolean o : opened) if (!o) closed++;
        return closed == 1;
    }

    /** One strongly connected component over the positive off-diagonal entries. */
    public static boolean irreducible(double[][] q) {
        return count(scc(adjacency(q))) == 1;
    }

    // ------------------------------------------------------------- MMAPs

    /** Python {@code mmap_normalize} on a [D0, D1, D11, ...] list (copies). */
    public static double[][][] mmapNormalize(double[][][] mmap) {
        int n = mmap[0].length;
        double[][][] out = new double[mmap.length][][];
        for (int k = 0; k < mmap.length; k++) out[k] = copy(mmap[k]);
        if (mmap.length < 2) return out;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) out[0][i][j] = Math.max(out[0][i][j], 0.0);
        double[][] d1 = new double[n][n];
        for (int c = 2; c < out.length; c++) {
            boolean allNaN = n > 0;
            for (double[] r : out[c]) for (int j = 0; j < r.length; j++) {
                if (r[j] < 0) r[j] = 0;
                if (!Double.isNaN(r[j])) allNaN = false;
            }
            if (allNaN) out[c] = new double[n][n];
            addInPlace(d1, out[c]);
        }
        out[1] = d1;
        for (int k = 0; k < n; k++) {
            out[0][k][k] = 0;
            double s = 0;
            for (int j = 0; j < n; j++) s += out[0][k][j] + d1[k][j];
            out[0][k][k] = -s;
        }
        return out;
    }

    /** Python {@code mmap_super(a, b, opt='default')}, normalised. */
    public static double[][][] mmapSuper(double[][][] a, double[][][] b) {
        int n1 = a[0].length, n2 = b[0].length;
        int k1 = a.length - 2, k2 = b.length - 2;
        double[][][] r = new double[2 + k1 + k2][][];
        double[][] e1 = eye(n1), e2 = eye(n2);
        r[0] = add(kron(a[0], e2), kron(e1, b[0]));
        r[1] = add(kron(a[1], e2), kron(e1, b[1]));
        for (int i = 0; i < k1; i++) r[2 + i] = kron(a[2 + i], e2);
        for (int j = 0; j < k2; j++) r[2 + k1 + j] = kron(e1, b[2 + j]);
        return mmapNormalize(r);
    }

    /** Python {@code mmap_isfeasible(mmap, tol)}. */
    public static boolean mmapIsFeasible(double[][][] mmap, double tol) {
        if (mmap.length < 2) return false;
        double[][] d0 = mmap[0], d1 = mmap[1];
        int n = d0.length;
        for (int i = 0; i < n; i++) {
            double s = 0;
            for (int j = 0; j < n; j++) s += d0[i][j] + d1[i][j];
            if (Math.abs(s) > tol || Double.isNaN(s)) return false;
        }
        for (int i = 0; i < n; i++) if (d0[i][i] > tol) return false;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j && d0[i][j] < -tol) return false;
        if (n > 0) {
            // np.min over the off-diagonal copy also sees the zeroed diagonal
            if (0 < -tol) return false;
        }
        int c = mmap.length - 2;
        for (int k = 0; k < c; k++) if (min(mmap[2 + k]) < -tol) return false;
        if (mmap.length > 2) {
            double[][] s = new double[n][n];
            for (int k = 0; k < c; k++) addInPlace(s, mmap[2 + k]);
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (Math.abs(d1[i][j] - s[i][j]) > tol) return false;
        }
        return true;
    }

    public static boolean mmapIsFeasible(double[][][] mmap) {
        return mmapIsFeasible(mmap, 1e-6);
    }

    public static Matrix toMatrix(double[][] a) {
        return new Matrix(a);
    }

    public static double[][] toArray(Matrix m) {
        int r = m.getNumRows(), c = m.getNumCols();
        double[][] a = new double[r][c];
        for (int i = 0; i < r; i++) for (int j = 0; j < c; j++) a[i][j] = m.get(i, j);
        return a;
    }

    public static MatrixCell toCell(double[][][] mmap) {
        MatrixCell cell = new MatrixCell(mmap.length);
        for (int i = 0; i < mmap.length; i++) cell.set(i, new Matrix(mmap[i]));
        return cell;
    }

    public static double[][][] fromCell(MatrixCell cell) {
        double[][][] out = new double[cell.size()][][];
        for (int i = 0; i < cell.size(); i++) out[i] = toArray(cell.get(i));
        return out;
    }

    public static double[][][] fromArray(Matrix[] arr) {
        double[][][] out = new double[arr.length][][];
        for (int i = 0; i < arr.length; i++) out[i] = toArray(arr[i]);
        return out;
    }

    public static Matrix[] toMatrices(double[][][] mmap) {
        Matrix[] out = new Matrix[mmap.length];
        for (int i = 0; i < mmap.length; i++) out[i] = new Matrix(mmap[i]);
        return out;
    }

    /**
     * Logarithmic reduction for the QBD rate matrix with an explicit tolerance
     * (Python {@code qbd_R_logred(B, L, F, iter_max, tol)}); the JAR's
     * {@code Qbd_R_logred} fixes the tolerance at 1e-12.
     */
    public static double[][] qbdRLogred(double[][] b, double[][] l, double[][] f, int iterMax, double tol) {
        int r = l.length;
        double[][] linv = inv(l);
        double[][] iLF = scale(mul(linv, f), -1);
        double[][] iLB = scale(mul(linv, b), -1);
        double[][] t = copy(iLF);
        double[][] s = copy(iLB);
        double[] ones = new double[r];
        Arrays.fill(ones, 1.0);
        for (int it = 0; it < iterMax; it++) {
            double[][] d = add(mul(iLF, iLB), mul(iLB, iLF));
            double[][] minv = inv(sub(eye(r), d));
            iLF = mul(minv, mul(iLF, iLF));
            iLB = mul(minv, mul(iLB, iLB));
            s = add(s, mul(t, iLB));
            t = mul(t, iLF);
            double[] se = mv(s, ones);
            double c1 = 0, c2 = 0;
            for (int i = 0; i < r; i++) c1 += Math.abs(1 - se[i]);
            double[] te = mv(t, ones);
            for (int i = 0; i < r; i++) c2 += Math.abs(te[i]);
            if (c1 <= tol || c2 <= tol) break;
        }
        double[][] u = add(l, mul(f, s));
        return scale(mul(f, inv(u)), -1);
    }

    /** Block-diagonal concatenation. */
    public static double[][] blockDiag(List<double[][]> blocks) {
        int n = 0;
        for (double[][] b : blocks) n += b.length;
        double[][] out = new double[n][n];
        int off = 0;
        for (double[][] b : blocks) {
            for (int i = 0; i < b.length; i++) System.arraycopy(b[i], 0, out[off + i], off, b[i].length);
            off += b.length;
        }
        return out;
    }

    /** Smallest eigenvalue of a symmetric matrix. */
    public static double minEigSym(double[][] a) {
        if (a.length == 0) return 0;
        org.apache.commons.math3.linear.EigenDecomposition ed =
                new org.apache.commons.math3.linear.EigenDecomposition(
                        new org.apache.commons.math3.linear.Array2DRowRealMatrix(a));
        double m = Double.POSITIVE_INFINITY;
        for (double x : ed.getRealEigenvalues()) m = Math.min(m, x);
        return m;
    }

    public static List<String> list(String... xs) {
        return new ArrayList<String>(Arrays.asList(xs));
    }

    /** Product of sizes, saturating at {@link Long#MAX_VALUE}. */
    public static long satMul(long a, long b) {
        if (a == 0 || b == 0) return 0;
        if (a > Long.MAX_VALUE / b) return Long.MAX_VALUE;
        return a * b;
    }
}

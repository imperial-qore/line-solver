package jline.lang.lal;

/**
 * Dense LU solves with partial pivoting on {@code double[][]}, the numpy
 * {@code linalg.solve} used throughout the Python LAL code.
 */
public final class LalLinalg {
    private LalLinalg() {}

    /** Solve {@code A X = B} for a square nonsingular {@code A}; throws {@link ArithmeticException} if singular. */
    public static double[][] solve(double[][] a, double[][] b) {
        int n = a.length;
        int m = b.length == 0 ? 0 : b[0].length;
        double[][] lu = new double[n][];
        for (int i = 0; i < n; i++) lu[i] = a[i].clone();
        double[][] x = new double[n][];
        for (int i = 0; i < n; i++) x[i] = b[i].clone();
        for (int k = 0; k < n; k++) {
            int p = k;
            double best = Math.abs(lu[k][k]);
            for (int i = k + 1; i < n; i++) {
                if (Math.abs(lu[i][k]) > best) { best = Math.abs(lu[i][k]); p = i; }
            }
            if (best == 0.0 || Double.isNaN(best)) throw new ArithmeticException("Singular matrix");
            if (p != k) {
                double[] t = lu[p]; lu[p] = lu[k]; lu[k] = t;
                t = x[p]; x[p] = x[k]; x[k] = t;
            }
            for (int i = k + 1; i < n; i++) {
                double f = lu[i][k] / lu[k][k];
                if (f == 0.0) continue;
                for (int j = k + 1; j < n; j++) lu[i][j] -= f * lu[k][j];
                for (int j = 0; j < m; j++) x[i][j] -= f * x[k][j];
            }
        }
        for (int k = n - 1; k >= 0; k--) {
            for (int j = 0; j < m; j++) {
                double s = x[k][j];
                for (int i = k + 1; i < n; i++) s -= lu[k][i] * x[i][j];
                x[k][j] = s / lu[k][k];
            }
        }
        return x;
    }

    /** Solve {@code A x = b} for a vector right-hand side. */
    public static double[] solve(double[][] a, double[] b) {
        double[][] bb = new double[b.length][1];
        for (int i = 0; i < b.length; i++) bb[i][0] = b[i];
        double[][] x = solve(a, bb);
        double[] out = new double[b.length];
        for (int i = 0; i < b.length; i++) out[i] = x[i][0];
        return out;
    }
}

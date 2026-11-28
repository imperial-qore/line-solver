/**
 * @file Polling-Table System Analysis
 *
 * Exact mean waiting times of a polling system whose server walks a general
 * polling table (Haverkort section 9.1.2) under exhaustive or gated service,
 * by the buffer-occupancy method of Eisenberg (1972).
 */
package jline.api.polling;

import jline.api.mam.Map_lambda;
import jline.api.mam.Map_mean;
import jline.api.mam.Map_moment;
import jline.api.mam.Map_var;
import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineNumericalException;
import jline.io.LineUnsupportedException;
import jline.lang.constant.PollingType;
import jline.util.matrix.MatrixCell;

public final class Polling_qsys_table {
    private Polling_qsys_table() {}

    /**
     * Full result: mean waiting time per queue, and E[X] and E[X X'] at the
     * polling instant of every table position.
     */
    public static final class Result {
        /** Mean waiting time per queue. */
        public double[] W;
        /** EX[m][i]: mean length of queue i at the polling instant of position m. */
        public double[][] EX;
        /** EX2[m][i][j]: E[X_i X_j] at the polling instant of position m. */
        public double[][][] EX2;
    }

    /**
     * MAP form. table holds 0-based queue indices (e.g. {0, 1, 0, 2}); every
     * queue must appear at least once. switchMAPs has one entry PER TABLE
     * POSITION: the switchover of the leg from position m to m+1, the last one
     * closing the cycle. Arrivals must be Poisson (a MAP is reduced to its rate).
     *
     * @param discipline "exhaustive" or "gated"
     * @return mean waiting time per queue
     */
    public static double[] polling_qsys_table(MatrixCell[] arvMAPs, MatrixCell[] svcMAPs,
                                              MatrixCell[] switchMAPs, int[] table, String discipline) {
        int n = arvMAPs.length;
        double[] lambda = new double[n];
        double[] b = new double[n];
        double[] b2 = new double[n];
        for (int i = 0; i < n; i++) {
            lambda[i] = Map_lambda.map_lambda(arvMAPs[i]);
            b[i] = Map_mean.map_mean(svcMAPs[i]);
            b2[i] = Map_moment.map_moment(svcMAPs[i], 2);
        }
        int M = switchMAPs.length;
        double[] s1 = new double[M];
        double[] sv = new double[M];
        for (int m = 0; m < M; m++) {
            s1[m] = Map_mean.map_mean(switchMAPs[m]);
            sv[m] = Map_var.map_var(switchMAPs[m]);
        }
        return solve(lambda, b, b2, s1, sv, table, isGated(discipline)).W;
    }

    /**
     * Moment form.
     *
     * @param lambda per-queue Poisson arrival rate
     * @param b      per-queue mean service time E[S]
     * @param b2     per-queue second service moment E[S^2]
     * @param s1     mean switchover of each table position's outgoing leg
     * @param sv     variance of each table position's outgoing leg
     * @param table  0-based queue index per table position
     * @param discipline "exhaustive" or "gated"
     * @return mean waiting time per queue
     */
    public static double[] polling_qsys_table(double[] lambda, double[] b, double[] b2,
                                              double[] s1, double[] sv, int[] table, String discipline) {
        return solve(lambda, b, b2, s1, sv, table, isGated(discipline)).W;
    }

    /** Moment form taking the discipline as a PollingType (EXHAUSTIVE or GATED). */
    public static double[] polling_qsys_table(double[] lambda, double[] b, double[] b2,
                                              double[] s1, double[] sv, int[] table, PollingType discipline) {
        return solve(lambda, b, b2, s1, sv, table, isGated(discipline)).W;
    }

    private static boolean isGated(String discipline) {
        if (discipline != null) {
            String d = discipline.trim().toLowerCase();
            if (d.equals("exhaustive")) {
                return false;
            }
            if (d.equals("gated")) {
                return true;
            }
        }
        throw LineException.create(ErrorId.input("Argument"),
                "The discipline must be 'exhaustive' or 'gated'.", null);
    }

    private static boolean isGated(PollingType discipline) {
        if (discipline == PollingType.EXHAUSTIVE) {
            return false;
        }
        if (discipline == PollingType.GATED) {
            return true;
        }
        throw new LineUnsupportedException(ErrorId.unsupported("SchedStrategy_POLLING"),
                "polling_qsys_table is exact for exhaustive or gated service only.");
    }

    /**
     * Solves the buffer-occupancy recursion and returns W, EX and EX2.
     */
    public static Result solve(double[] lambda, double[] b, double[] b2,
                               double[] s1in, double[] sv, int[] table, boolean gated) {
        final int n = lambda.length;
        final int M = table.length;
        if (s1in.length != M || sv.length != M) {
            throw LineException.create(ErrorId.input("Argument"), String.format(
                    "polling_qsys_table needs one switchover per table position (%d).", M), null);
        }
        boolean[] seen = new boolean[n];
        for (int m = 0; m < M; m++) {
            if (table[m] < 0 || table[m] >= n) {
                seen = null;
                break;
            }
            seen[table[m]] = true;
        }
        boolean ok = seen != null;
        for (int i = 0; ok && i < n; i++) {
            ok = seen[i];
        }
        if (!ok) {
            throw LineException.create(ErrorId.input("Argument"), String.format(
                    "The polling table must list every queue 1..%d at least once.", n), null);
        }
        final double[] s1 = s1in.clone();
        final double[] s2 = new double[M];
        boolean anyS = false;
        for (int m = 0; m < M; m++) {
            s2[m] = sv[m] + s1[m] * s1[m];
            anyS |= s1[m] != 0;
        }
        double rho = 0;
        final double[] rho1 = new double[n];
        for (int i = 0; i < n; i++) {
            if (lambda[i] <= 0) {
                throw LineException.create(ErrorId.input("Argument"),
                        "polling_qsys_table needs a positive arrival rate at every queue.", null);
            }
            rho1[i] = lambda[i] * b[i];
            rho += rho1[i];
        }
        if (rho >= 1) {
            throw new LineNumericalException(ErrorId.numerical("Instability"),
                    "The polling system is unstable: rho >= 1.");
        }
        if (!anyS) {
            throw LineException.create(ErrorId.input("Argument"),
                    "polling_qsys_table needs a positive total switchover time per cycle.", null);
        }
        final double[] y1 = new double[n];
        final double[] y2 = new double[n];
        for (int q = 0; q < n; q++) {
            if (gated) {
                y1[q] = b[q];
                y2[q] = b2[q];
            } else {
                y1[q] = b[q] / (1 - rho1[q]);
                y2[q] = b2[q] / Math.pow(1 - rho1[q], 3);
            }
        }

        final int N = n + n * n;
        double[][][] A = new double[M][][];
        double[][] c = new double[M][];
        for (int m = 0; m < M; m++) {
            c[m] = step(new double[N], table[m], m, n, lambda, y1, y2, s1, s2, gated);
            A[m] = new double[N][N];
            for (int k = 0; k < N; k++) {
                double[] e = new double[N];
                e[k] = 1;
                double[] col = step(e, table[m], m, n, lambda, y1, y2, s1, s2, gated);
                for (int r = 0; r < N; r++) {
                    A[m][r][k] = col[r] - c[m][r];
                }
            }
        }
        double[][] Acyc = new double[N][N];
        for (int k = 0; k < N; k++) {
            Acyc[k][k] = 1;
        }
        double[] ccyc = new double[N];
        for (int m = 0; m < M; m++) {
            double[] nc = matvec(A[m], ccyc);
            for (int r = 0; r < N; r++) {
                nc[r] += c[m][r];
            }
            ccyc = nc;
            Acyc = matmul(A[m], Acyc);
        }
        double[][] IA = new double[N][N];
        for (int r = 0; r < N; r++) {
            for (int k = 0; k < N; k++) {
                IA[r][k] = (r == k ? 1 : 0) - Acyc[r][k];
            }
        }
        double[][] z = new double[M][];
        z[0] = gauss(IA, ccyc);
        for (int m = 0; m < M - 1; m++) {
            z[m + 1] = matvec(A[m], z[m]);
            for (int r = 0; r < N; r++) {
                z[m + 1][r] += c[m][r];
            }
        }
        Result res = new Result();
        res.EX = new double[M][n];
        res.EX2 = new double[M][n][n];
        for (int m = 0; m < M; m++) {
            for (int i = 0; i < n; i++) {
                res.EX[m][i] = z[m][i];
                for (int j = 0; j < n; j++) {
                    // column-major S(i,j) = z(n + i + j*n)
                    res.EX2[m][i][j] = (z[m][n + i + j * n] + z[m][n + j + i * n]) / 2;
                }
            }
        }
        res.W = new double[n];
        for (int i = 0; i < n; i++) {
            double num = 0, den = 0;
            for (int m = 0; m < M; m++) {
                if (table[m] == i) {
                    num += res.EX2[m][i][i] - res.EX[m][i];
                    den += res.EX[m][i];
                }
            }
            double resid = num / (2 * lambda[i] * den);
            if (gated) {
                res.W[i] = (1 + rho1[i]) * resid;
            } else {
                res.W[i] = lambda[i] * b2[i] / (2 * (1 - rho1[i])) + resid;
            }
        }
        return res;
    }

    /** Visit of queue q at position m followed by the switchover leg m. */
    private static double[] step(double[] zi, int q, int m, int n, double[] lambda,
                                 double[] y1, double[] y2, double[] s1, double[] s2, boolean gated) {
        double[] mu = new double[n];
        double[][] S = new double[n][n];
        for (int i = 0; i < n; i++) {
            mu[i] = zi[i];
            for (int j = 0; j < n; j++) {
                S[i][j] = zi[n + i + j * n];
            }
        }
        double[] lp = lambda.clone();
        if (!gated) {
            lp[q] = 0;
        }
        double[] d = new double[n];
        for (int i = 0; i < n; i++) {
            d[i] = (i == q) ? 0 : 1;
        }
        double EV = y1[q] * mu[q];
        double EV2 = mu[q] * (y2[q] - y1[q] * y1[q]) + S[q][q] * y1[q] * y1[q];
        double[] mu1 = new double[n];
        for (int i = 0; i < n; i++) {
            mu1[i] = d[i] * mu[i] + lp[i] * y1[q] * mu[q];
        }
        double[][] S1 = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                S1[i][j] = d[i] * S[i][j] * d[j]
                        + d[i] * S[i][q] * y1[q] * lp[j]
                        + lp[i] * y1[q] * S[q][j] * d[j]
                        + lp[i] * lp[j] * EV2
                        + (i == j ? lp[i] * EV : 0);
            }
        }
        double[] zo = new double[n + n * n];
        for (int i = 0; i < n; i++) {
            zo[i] = mu1[i] + lambda[i] * s1[m];
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                zo[n + i + j * n] = S1[i][j] + mu1[i] * lambda[j] * s1[m] + lambda[i] * mu1[j] * s1[m]
                        + lambda[i] * lambda[j] * s2[m] + (i == j ? lambda[i] * s1[m] : 0);
            }
        }
        return zo;
    }

    private static double[] matvec(double[][] A, double[] x) {
        double[] y = new double[A.length];
        for (int r = 0; r < A.length; r++) {
            double s = 0;
            for (int k = 0; k < x.length; k++) {
                s += A[r][k] * x[k];
            }
            y[r] = s;
        }
        return y;
    }

    private static double[][] matmul(double[][] A, double[][] B) {
        int N = A.length, K = B.length, P = B[0].length;
        double[][] C = new double[N][P];
        for (int r = 0; r < N; r++) {
            for (int k = 0; k < K; k++) {
                double a = A[r][k];
                if (a == 0) {
                    continue;
                }
                for (int p = 0; p < P; p++) {
                    C[r][p] += a * B[k][p];
                }
            }
        }
        return C;
    }

    /** Gaussian elimination with partial pivoting. */
    private static double[] gauss(double[][] Ain, double[] bin) {
        int N = bin.length;
        double[][] A = new double[N][];
        for (int r = 0; r < N; r++) {
            A[r] = Ain[r].clone();
        }
        double[] x = bin.clone();
        for (int col = 0; col < N; col++) {
            int piv = col;
            for (int r = col + 1; r < N; r++) {
                if (Math.abs(A[r][col]) > Math.abs(A[piv][col])) {
                    piv = r;
                }
            }
            double[] t = A[col]; A[col] = A[piv]; A[piv] = t;
            double tb = x[col]; x[col] = x[piv]; x[piv] = tb;
            double p = A[col][col];
            if (p == 0) {
                throw LineException.create(ErrorId.numerical("Singular"),
                        "polling_qsys_table: singular buffer-occupancy system.", null);
            }
            for (int r = col + 1; r < N; r++) {
                double f = A[r][col] / p;
                if (f == 0) {
                    continue;
                }
                for (int k = col; k < N; k++) {
                    A[r][k] -= f * A[col][k];
                }
                x[r] -= f * x[col];
            }
        }
        for (int r = N - 1; r >= 0; r--) {
            double s = x[r];
            for (int k = r + 1; k < N; k++) {
                s -= A[r][k] * x[k];
            }
            x[r] = s / A[r][r];
        }
        return x;
    }
}

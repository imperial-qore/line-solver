/**
 * @file debeMVA: MVA-based approximation of closed networks with finite (BAS) buffers
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;

/**
 * debeMVA (Algorithms 1 and 2) of V. de Nitto Persone and A. Di Lonardo, "Approximating
 * finite resources: An approach based on MVA", Performance Evaluation 131:1-21, 2019.
 * Port of MATLAB {@code pfqn_debemva.m}.
 *
 * <p>Closed single-class network of M stations. A queue is a single exponential server
 * with total capacity K(i); a delay is an infinite server of any distribution, never full.
 * Blocking is Blocking-After-Service with first-blocked-first-unblocked release.</p>
 *
 * <p>MVA on k = 1..N with residence time S(i)*(z(i)+n(i,k-1))+BT(i) at a queue and
 * S(i)+BT(i)/k at a delay. The arrival job function z (start 1) and the blocking time BT
 * (start 0) persist across populations. Algorithm 2 first adjusts them around the slowest
 * finite stations once k &gt; K(j)+1; each pass then moves the share 1-K(j)/k of z(j)
 * upstream for every station with n(j) &gt; K(j)+tol, charges the blocking time
 * P(i,j)*S(j)^2/(S(i)+S(j)), and restores any queue that fell below its value at k-1 by
 * taking the difference from its upstream stations. tol = 0 is the paper's strict test. A
 * capacity K(i) &gt;= N is treated as unbounded.</p>
 *
 * <p>Results follow the paper, so a blocked job is counted at the SOURCE, whereas LINE's
 * CTMC/JMT/LDES count it at the full destination.</p>
 */
public final class Pfqn_debemva {
    private Pfqn_debemva() {}

    /** Result of {@link #pfqn_debemva}; every vector is M x 1. */
    public static final class Result {
        /** Throughput of each station. */
        public Matrix X;
        /** Mean number of jobs at each station, blocked jobs at the source. */
        public Matrix Q;
        /** Utilization X.*S, blocked time excluded. */
        public Matrix U;
        /** Mean residence time per visit, blocking time included. */
        public Matrix R;
        /** Blocking time accumulated at each station. */
        public Matrix BT;
        /** Arrival job function at each station. */
        public Matrix z;
        /** Number of capacity violations corrected (the paper's theta). */
        public long theta;
        /** Total number of passes over all populations. */
        public long iter;
        /** False if a population exhausted iter_max passes. */
        public boolean converged;
    }

    /**
     * Runs debeMVA.
     *
     * @param N        population (positive integer)
     * @param S        mean service time per visit at each station (M x 1)
     * @param P        station routing matrix (M x M, row-stochastic, irreducible)
     * @param K        station capacity (M x 1, Infinity for unbounded; ignored at delays)
     * @param isdelay  true at infinite-server stations (length M), or null for none
     * @param tol      slack on the capacity test n(j) &gt; K(j)+tol (the paper: 0)
     * @param iter_max maximum passes at one population
     * @return the per-station measures and the convergence status
     */
    public static Result pfqn_debemva(int N, Matrix S, Matrix P, Matrix K, boolean[] isdelay,
                                      double tol, int iter_max) {
        int M = S.getNumElements();
        if (isdelay == null) {
            isdelay = new boolean[M];
        }
        if (N <= 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "pfqn_debemva: debeMVA requires a positive integer population N.");
        }
        if (P.getNumRows() != M || P.getNumCols() != M || K.getNumElements() != M || isdelay.length != M) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "pfqn_debemva: debeMVA requires S, K and isdelay of length M and an M x M routing matrix P.");
        }
        double[] s = new double[M];
        double[] B = new double[M];
        double[][] p = new double[M][M];
        for (int i = 0; i < M; i++) {
            s[i] = S.get(i);
            double ki = K.get(i);
            if (s[i] < 0 || Double.isNaN(s[i]) || Double.isInfinite(s[i])) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_debemva: debeMVA requires finite nonnegative service times.");
            }
            if (!isdelay[i] && ki < 1) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_debemva: debeMVA requires every queue capacity K(i) to be at least 1.");
            }
            B[i] = (isdelay[i] || ki >= N) ? Double.POSITIVE_INFINITY : ki;
            double row = 0.0;
            for (int j = 0; j < M; j++) {
                p[i][j] = P.get(i, j);
                if (p[i][j] < 0) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "pfqn_debemva: debeMVA requires a row-stochastic routing matrix P.");
                }
                row += p[i][j];
            }
            if (Math.abs(row - 1.0) > 1e-8) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_debemva: debeMVA requires a row-stochastic routing matrix P.");
            }
        }
        boolean[][] reach = new boolean[M][M];
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                reach[i][j] = p[i][j] > 0 || i == j;
            }
        }
        int squarings = (int) Math.ceil(Math.log(Math.max(M, 2)) / Math.log(2)) + 1;
        for (int h = 0; h < squarings; h++) {
            boolean[][] next = new boolean[M][M];
            for (int i = 0; i < M; i++) {
                for (int j = 0; j < M; j++) {
                    boolean r = reach[i][j];
                    for (int l = 0; l < M && !r; l++) {
                        r = reach[i][l] && reach[l][j];
                    }
                    next[i][j] = r;
                }
            }
            reach = next;
        }
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                if (!reach[i][j]) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "pfqn_debemva: debeMVA requires a routing matrix that is irreducible on the stations.");
                }
            }
        }
        // minimum total capacity of a directed cycle of finite stations (Floyd-Warshall)
        double[][] W = new double[M][M];
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                W[i][j] = (i != j && p[i][j] > 0 && !Double.isInfinite(B[j])) ? B[j] : Double.POSITIVE_INFINITY;
            }
        }
        for (int h = 0; h < M; h++) {
            for (int i = 0; i < M; i++) {
                for (int j = 0; j < M; j++) {
                    W[i][j] = Math.min(W[i][j], W[i][h] + W[h][j]);
                }
            }
        }
        double cyc = Double.POSITIVE_INFINITY;
        for (int i = 0; i < M; i++) {
            cyc = Math.min(cyc, W[i][i]);
        }
        if (N >= cyc) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                    "pfqn_debemva: debeMVA requires N below the total capacity %g of every cycle of finite "
                            + "stations, to rule out a deadlock of the blocking network; N = %d.", cyc, N));
        }

        // visit ratios e = e*P, normalized at station 1; every output is invariant to the scale
        Matrix A = new Matrix(M, M);
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                A.set(i, j, p[j][i] - (i == j ? 1.0 : 0.0));
            }
        }
        for (int j = 0; j < M; j++) {
            A.set(0, j, j == 0 ? 1.0 : 0.0);
        }
        Matrix b = new Matrix(M, 1);
        b.set(0, 0, 1.0);
        Matrix ev = A.inv().mult(b);
        double[] e = new double[M];
        for (int i = 0; i < M; i++) {
            e[i] = ev.get(i, 0);
        }

        int[] nd = new int[M];
        double smax = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < M; i++) {
            for (int l = 0; l < M; l++) {
                if (p[i][l] > 0) {
                    nd[i]++;
                }
            }
            if (!Double.isInfinite(B[i])) {
                smax = Math.max(smax, s[i]);
            }
        }
        boolean[] slow = new boolean[M];
        for (int i = 0; i < M; i++) {
            slow[i] = !Double.isInfinite(B[i]) && s[i] == smax;
        }

        double[] z = new double[M];
        double[] bt = new double[M];
        double[] n = new double[M];
        double[] t = s.clone();
        double[] X = new double[M];
        double[] beta = new double[M];
        boolean[] first = new boolean[M];
        java.util.Arrays.fill(z, 1.0);
        long theta = 0;
        long iter = 0;
        boolean converged = true;
        for (int k = 1; k <= N; k++) {
            double[] nprev = n.clone();
            for (int j = 0; j < M; j++) {
                beta[j] = B[j] < k ? 1.0 - B[j] / k : 0.0;
            }
            // Algorithm 2: initialization around the slowest finite stations
            for (int j = 0; j < M; j++) {
                if (slow[j] && k > B[j] + 1 && !first[j]) {
                    first[j] = true;
                    for (int i = 0; i < M; i++) {
                        if (i != j && p[i][j] > 0) {
                            z[i] = z[i] + p[i][j] * z[j] * beta[j];
                            bt[i] = bt[i] + p[i][j] * s[j] * (s[j] / (s[j] + s[i]));
                        }
                    }
                    z[j] = z[j] - z[j] * beta[j];
                }
            }
            for (int j = 0; j < M; j++) {
                if (slow[j] && k > B[j] + 1) {
                    for (int i = 0; i < M; i++) {
                        if (i != j && p[i][j] > 0 && nd[i] > 1) {
                            for (int l = 0; l < M; l++) {
                                if (l != j && p[i][l] > 0) {
                                    z[l] = z[l] + z[i] * beta[j] * p[i][l];
                                }
                            }
                            z[i] = z[i] - z[i] * beta[j];
                        }
                    }
                }
            }
            // Algorithm 1: passes until no capacity is exceeded
            int passes = 0;
            while (true) {
                passes++;
                iter++;
                double denom = 0.0;
                for (int i = 0; i < M; i++) {
                    t[i] = isdelay[i] ? s[i] + bt[i] / k : s[i] * (z[i] + nprev[i]) + bt[i];
                    denom += e[i] * t[i];
                }
                for (int i = 0; i < M; i++) {
                    X[i] = k * e[i] / denom;
                    n[i] = t[i] * X[i];
                }
                boolean rep = false;
                for (int j = 0; j < M; j++) {
                    if (n[j] > B[j] + tol) {
                        rep = true;
                        theta++;
                        for (int i = 0; i < M; i++) {
                            if (i != j && p[i][j] > 0 && (isdelay[i] || n[i] < B[i])) {
                                z[i] = z[i] + p[i][j] * z[j] * beta[j];
                                bt[i] = bt[i] + p[i][j] * s[j] * (s[j] / (s[j] + s[i]));
                            }
                        }
                        z[j] = z[j] - z[j] * beta[j];
                    } else if (n[j] < nprev[j]) {
                        double d = nprev[j] - n[j];
                        n[j] = nprev[j];
                        double den = 0.0;
                        for (int i = 0; i < M; i++) {
                            if (i != j && p[i][j] > 0) {
                                den += p[i][j];
                            }
                        }
                        if (den > 0) {
                            for (int i = 0; i < M; i++) {
                                if (i != j && p[i][j] > 0) {
                                    n[i] = n[i] - p[i][j] * d / den;
                                }
                            }
                        }
                    }
                }
                if (!rep) {
                    break;
                }
                if (passes >= iter_max) {
                    converged = false;
                    break;
                }
            }
        }
        Result res = new Result();
        res.X = new Matrix(M, 1);
        res.Q = new Matrix(M, 1);
        res.U = new Matrix(M, 1);
        res.R = new Matrix(M, 1);
        res.BT = new Matrix(M, 1);
        res.z = new Matrix(M, 1);
        for (int i = 0; i < M; i++) {
            res.X.set(i, 0, X[i]);
            res.Q.set(i, 0, n[i]);
            res.U.set(i, 0, X[i] * s[i]);
            res.R.set(i, 0, t[i]);
            res.BT.set(i, 0, bt[i]);
            res.z.set(i, 0, z[i]);
        }
        res.theta = theta;
        res.iter = iter;
        res.converged = converged;
        return res;
    }
}

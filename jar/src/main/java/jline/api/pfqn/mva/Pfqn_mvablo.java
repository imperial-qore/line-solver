/**
 * @file MVABLO: approximate MVA for closed networks with Blocking-After-Service (BAS)
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;

/**
 * MVABLO of I. F. Akyildiz, "Mean Value Analysis for Blocking Queueing Networks",
 * IEEE TSE 14(4):418-428, 1988 (Sec. III-IV). Port of MATLAB {@code pfqn_mvablo.m}.
 *
 * <p>Closed single-class network of M stations with exponential service. A queue is a
 * single server with total capacity K(i) (waiting plus in service). Blocking is
 * Blocking-After-Service (BAS): a job completing service at j whose next
 * station i is full stays at j, and j's server stops, until i releases a job. Delay
 * (infinite-server) stations are a LINE extension: no queueing term, never full, but they
 * can be blocked.</p>
 *
 * <p>The population recursion is exact MVA until a mean queue length exceeds its capacity,
 * Q(i) &gt; K(i)+tol. The pass is then repeated with station i marked full (its arriving
 * job's own "+1" term is dropped, eq. 15) and each upstream station j charged the blocking
 * time S(i)*P(j,i)*e(j)/e(i) (eq. 14). Passes repeat until no capacity is exceeded; the full
 * marks and blocking times carry over to the next population, as in the paper.</p>
 *
 * <p>Results follow the paper, so a blocked job is counted at the SOURCE, whereas LINE's
 * CTMC/JMT/LDES count it at the full destination.</p>
 */
public final class Pfqn_mvablo {
    private Pfqn_mvablo() {}

    /** Result of {@link #pfqn_mvablo}; every vector is M x 1. */
    public static final class Result {
        /** Throughput of each station. */
        public Matrix X;
        /** Mean number of jobs at each station, blocked jobs at the source. */
        public Matrix Q;
        /** Utilization X.*S, blocked time excluded. */
        public Matrix U;
        /** Mean residence time per visit, blocking time included. */
        public Matrix R;
        /** Per-visit blocking time BT(j,i) at station j caused by a full station i (M x M). */
        public Matrix BT;
        /** Total number of passes over all populations. */
        public int iter;
        /** False if a population exhausted iter_max passes (the paper's deadlock outcome). */
        public boolean converged;
    }

    /**
     * Runs MVABLO.
     *
     * @param N        population (positive integer)
     * @param S        mean service time per visit at each station (M x 1)
     * @param P        station routing matrix (M x M, row-stochastic, irreducible)
     * @param K        station capacity (M x 1, Infinity for unbounded; ignored at delays)
     * @param isdelay  true at infinite-server stations (length M), or null for none
     * @param tol      slack on the capacity test Q(i) &gt; K(i)+tol
     * @param iter_max maximum passes at one population
     * @return the per-station measures, the blocking-time matrix and the convergence status
     */
    public static Result pfqn_mvablo(int N, Matrix S, Matrix P, Matrix K, boolean[] isdelay,
                                     double tol, int iter_max) {
        int M = S.getNumElements();
        if (isdelay == null) {
            isdelay = new boolean[M];
        }
        if (N <= 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "pfqn_mvablo: MVABLO requires a positive integer population N.");
        }
        if (P.getNumRows() != M || P.getNumCols() != M || K.getNumElements() != M || isdelay.length != M) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "pfqn_mvablo: MVABLO requires S, K and isdelay of length M and an M x M routing matrix P.");
        }
        double[] s = new double[M];
        double[] k = new double[M];
        double[][] p = new double[M][M];
        double sumK = 0.0;
        boolean anyDelay = false;
        for (int i = 0; i < M; i++) {
            s[i] = S.get(i);
            k[i] = K.get(i);
            if (s[i] < 0 || Double.isNaN(s[i]) || Double.isInfinite(s[i])) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvablo: MVABLO requires finite nonnegative service times.");
            }
            if (!isdelay[i] && k[i] < 1) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvablo: MVABLO requires every queue capacity K(i) to be at least 1.");
            }
            sumK += k[i];
            anyDelay |= isdelay[i];
            double row = 0.0;
            for (int j = 0; j < M; j++) {
                p[i][j] = P.get(i, j);
                if (p[i][j] < 0) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "pfqn_mvablo: MVABLO requires a row-stochastic routing matrix P.");
                }
                row += p[i][j];
            }
            if (Math.abs(row - 1.0) > 1e-8) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "pfqn_mvablo: MVABLO requires a row-stochastic routing matrix P.");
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
                            "pfqn_mvablo: MVABLO requires a routing matrix that is irreducible on the stations.");
                }
            }
        }
        if (!anyDelay && N >= sumK) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                    "pfqn_mvablo: MVABLO requires N < sum(K) = %g to rule out a deadlock of the blocking "
                            + "network; N = %d.", sumK, N));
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

        double[] q = new double[M];
        double[] z = new double[M];
        double[] t = new double[M];
        double[][] bt = new double[M][M];
        java.util.Arrays.fill(z, 1.0);
        int iter = 0;
        boolean converged = true;
        double lambda = 0.0;
        for (int n = 1; n <= N; n++) {
            double[] qprev = q.clone();
            int passes = 0;
            while (true) {
                passes++;
                iter++;
                double denom = 0.0;
                for (int i = 0; i < M; i++) {
                    double bsum = 0.0;
                    for (int j = 0; j < M; j++) {
                        bsum += bt[i][j];
                    }
                    t[i] = (isdelay[i] ? s[i] : s[i] * (z[i] + qprev[i])) + bsum;
                    denom += e[i] * t[i];
                }
                lambda = n / denom;
                boolean anyFull = false;
                boolean[] full = new boolean[M];
                for (int i = 0; i < M; i++) {
                    q[i] = e[i] * lambda * t[i];
                    full[i] = !isdelay[i] && q[i] > k[i] + tol;
                    anyFull |= full[i];
                }
                if (!anyFull) {
                    break;
                }
                if (passes >= iter_max) {
                    converged = false;
                    break;
                }
                for (int i = 0; i < M; i++) {
                    if (!full[i]) {
                        continue;
                    }
                    z[i] = 0.0;
                    for (int j = 0; j < M; j++) {
                        if (j != i && p[j][i] > 0) {
                            bt[j][i] += s[i] * p[j][i] * e[j] / e[i];
                        }
                    }
                }
            }
        }
        Result res = new Result();
        res.X = new Matrix(M, 1);
        res.Q = new Matrix(M, 1);
        res.U = new Matrix(M, 1);
        res.R = new Matrix(M, 1);
        res.BT = new Matrix(M, M);
        for (int i = 0; i < M; i++) {
            double x = e[i] * lambda;
            res.X.set(i, 0, x);
            res.Q.set(i, 0, q[i]);
            res.U.set(i, 0, x * s[i]);
            res.R.set(i, 0, t[i]);
            for (int j = 0; j < M; j++) {
                res.BT.set(i, j, bt[i][j]);
            }
        }
        res.iter = iter;
        res.converged = converged;
        return res;
    }
}

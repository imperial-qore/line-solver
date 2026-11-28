/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

/**
 * DETS waiting-time distribution of the Mt/M/st+M queue under time-varying
 * staffing (Konrad and Liu, WSC 2023).
 *
 * <p>A customer arrives at time 0 to the FCFS Mt/M/st+M queue (exponential
 * service of rate mu, exponential patience of rate theta, a staffing level that
 * changes at known times) and finds all servers busy with nq customers waiting
 * ahead. Its position in the queue is a transient CTMC. Between two staffing
 * changes it moves down at rate s*mu + q*theta and is absorbed when the
 * customer enters service; at a change it jumps by a matrix L(k), so
 * P(W &gt; tau) = beta0 * prod_k exp(Q(k-1)(t_k - t_(k-1))) L(k) * exp(Q(K)(tau - t_K)) * e
 * (Theorem 1). Customers behind the tagged one never overtake it, so the result
 * holds for any arrival process (Gt).
 *
 * <p>The policy says what happens to a busy server whose shift ends:
 * <ul>
 *   <li>{@code "pe"} preemptive: its customer goes back to the head of the queue;</li>
 *   <li>{@code "ec"} exhaustive completion: it finishes its customer and serves nobody else;</li>
 *   <li>{@code "eh"} exhaustive handoff: it keeps its customer until a staying server
 *       frees up and takes the customer over, which needs a second state variable,
 *       the number r of servers still waiting to leave. A server joining under
 *       {@code "eh"} first takes over a leaving server's customer.</li>
 * </ul>
 * The three policies agree when the staffing only increases; PE and EH agree when
 * mu = theta.
 *
 * <p>CONVENTIONS. The change at tk[k] is applied at tau = tk[k] itself, so
 * {@code Fc} is the right-continuous P(W &gt; tau): a server added at tk[k] can
 * admit the tagged customer exactly then, so the law has an atom there. The
 * paper's Theorem 1 applies only the changes strictly before tau, which gives the
 * left limit P(W &gt;= tau) at the change points and the same values elsewhere.
 * Arrays are 0-based here; they hold the same entries as the MATLAB column
 * vectors. The means are integrals of the CCDF computed exactly piece by piece,
 * a finite piece through the block exponential [Q e; 0 0]; meanPWT is Inf when
 * the final staffing is 0 and theta = 0.
 *
 * <p>Twin of MATLAB {@code qsys_mtmstm_dets} and of the Python
 * {@code api.qsys.qsys_mtmstm_dets}; the errors carry the same ids
 * ({@code LINE:input:Option} for the wait option, {@code LINE:input:Argument}
 * otherwise).
 *
 * <p>Reference: K. Konrad, Y. Liu, "Real-time estimations for the waiting-time
 * distribution in time-varying queues", Proc. Winter Simulation Conference 2023,
 * 315-326.
 *
 * @since LINE 3.1.0
 */
public final class Qsys_mtmstm_dets {

    private static final String CALLER = "qsys_mtmstm_dets";

    private Qsys_mtmstm_dets() {
    }

    /** Waiting-time CCDF and its moments. */
    public static final class Result {
        /** P(W &gt; tau[i]) for each target, right-continuous. */
        public double[] Fc;
        /** 1 - Fc. */
        public double[] cdf;
        /** E[W], the mean potential waiting time (Inf when the final staffing is 0 and theta = 0). */
        public double meanPWT;
        /** E[min(W, A)], the mean actual waiting time. */
        public double meanAWT;
        /** Probability of abandonment, theta*meanAWT. */
        public double poa;
        /** Staffing level after each change (length K). */
        public int[] s;
    }

    /**
     * Potential waiting time with signed net staffing changes.
     *
     * @see #qsys_mtmstm_dets(double, double, int, double[], int[], int, double[], String, String)
     */
    public static Result qsys_mtmstm_dets(double mu, double theta, int s0, double[] tk, int[] dsk, int nq,
                                          double[] tau, String policy) {
        return qsys_mtmstm_dets(mu, theta, s0, tk, dsk, nq, tau, policy, "pwt");
    }

    /**
     * DETS with signed net staffing changes.
     *
     * @param mu     service rate (&gt; 0)
     * @param theta  abandonment rate of a waiting customer (&gt;= 0)
     * @param s0     servers at time 0 (&gt;= 0), all busy
     * @param tk     staffing change times, strictly increasing and &gt; 0, measured from
     *               the tagged customer's arrival (null or empty for constant staffing,
     *               the myopic predictor of the paper)
     * @param dsk    net change at each tk (null or empty when tk is)
     * @param nq     customers waiting ahead of the tagged customer (&gt;= 0)
     * @param tau    waiting-time targets (&gt;= 0), non-empty
     * @param policy "pe", "ec" or "eh"
     * @param wait   "pwt" (potential waiting time) or "awt" (actual waiting time
     *               min(W, patience), Remark 1)
     * @return Fc, cdf, meanPWT, meanAWT, poa and s
     */
    public static Result qsys_mtmstm_dets(double mu, double theta, int s0, double[] tk, int[] dsk, int nq,
                                          double[] tau, String policy, String wait) {
        int K = tk == null ? 0 : tk.length;
        int[] add = null;
        int[] rem = null;
        if (dsk != null && dsk.length == K) {
            add = new int[K];
            rem = new int[K];
            for (int k = 0; k < K; k++) {
                add[k] = Math.max(dsk[k], 0);
                rem[k] = Math.max(-dsk[k], 0);
            }
        }
        boolean dskEmpty = dsk == null || dsk.length == 0;
        return run(mu, theta, s0, tk, add, rem, dskEmpty, nq, tau, policy, wait);
    }

    /**
     * Potential waiting time with [added, removed] staffing changes.
     *
     * @see #qsys_mtmstm_dets(double, double, int, double[], int[][], int, double[], String, String)
     */
    public static Result qsys_mtmstm_dets(double mu, double theta, int s0, double[] tk, int[][] dsk, int nq,
                                          double[] tau, String policy) {
        return qsys_mtmstm_dets(mu, theta, s0, tk, dsk, nq, tau, policy, "pwt");
    }

    /**
     * DETS with servers joining and leaving at the same time. The two forms of
     * the staffing changes differ only under "ec" (Remark 2): a joining server
     * takes a customer from the queue, and a leaving one only lowers the service
     * rate.
     *
     * @param dsk K-by-2 matrix, row k = [added, removed] at tk[k] (null or empty when tk is)
     * @see #qsys_mtmstm_dets(double, double, int, double[], int[], int, double[], String, String)
     */
    public static Result qsys_mtmstm_dets(double mu, double theta, int s0, double[] tk, int[][] dsk, int nq,
                                          double[] tau, String policy, String wait) {
        int K = tk == null ? 0 : tk.length;
        int[] add = null;
        int[] rem = null;
        if (dsk != null && dsk.length == K) {
            boolean ok = true;
            for (int k = 0; k < K; k++) {
                if (dsk[k] == null || dsk[k].length != 2) {
                    ok = false;
                    break;
                }
            }
            if (ok) {
                add = new int[K];
                rem = new int[K];
                for (int k = 0; k < K; k++) {
                    add[k] = dsk[k][0];
                    rem[k] = dsk[k][1];
                }
            }
        }
        boolean dskEmpty = dsk == null || dsk.length == 0;
        return run(mu, theta, s0, tk, add, rem, dskEmpty, nq, tau, policy, wait);
    }

    private static LineInputException arg(String msg) {
        return new LineInputException(ErrorId.input("Argument"), CALLER + ": " + msg);
    }

    private static Result run(double mu, double theta, int s0, double[] tk, int[] add, int[] rem,
                              boolean dskEmpty, int nq, double[] tau, String policy, String wait) {
        String w = wait == null ? "pwt" : wait.toLowerCase();
        if (!w.equals("pwt") && !w.equals("awt")) {
            throw new LineInputException(ErrorId.input("Option"),
                    CALLER + ": options.wait must be 'pwt' or 'awt'.");
        }
        String pol = policy == null ? "" : policy.toLowerCase();
        if (!pol.equals("pe") && !pol.equals("ec") && !pol.equals("eh")) {
            throw arg("POLICY must be 'pe', 'ec' or 'eh'.");
        }
        if (!Double.isFinite(mu) || !(mu > 0)) {
            throw arg("MU must be a positive finite rate.");
        }
        if (!Double.isFinite(theta) || theta < 0) {
            throw arg("THETA must be a nonnegative finite rate.");
        }
        if (s0 < 0) {
            throw arg("S0 must be a nonnegative integer.");
        }
        if (nq < 0) {
            throw arg("NQ must be a nonnegative integer.");
        }
        int K = tk == null ? 0 : tk.length;
        if (K > 0) {
            for (int k = 0; k < K; k++) {
                if (!Double.isFinite(tk[k]) || tk[k] <= 0 || (k > 0 && tk[k] - tk[k - 1] <= 0)) {
                    throw arg("TK must be strictly increasing, finite and positive.");
                }
            }
        }
        if (K == 0) {
            if (!dskEmpty) {
                throw arg("DSK must be empty when TK is.");
            }
            add = new int[0];
            rem = new int[0];
        } else if (add == null) {
            throw arg("DSK must have one entry per change time, or be a K-by-2 [added, removed] matrix.");
        }
        for (int k = 0; k < K; k++) {
            if (add[k] < 0 || rem[k] < 0) {
                throw arg("The staffing changes must be integers.");
            }
        }
        int[] s = new int[K];
        int acc = s0;
        for (int k = 0; k < K; k++) {
            acc += add[k] - rem[k];
            s[k] = acc;
        }
        for (int k = 0; k < K; k++) {
            if (s[k] < 0) {
                throw arg("The staffing level becomes negative.");
            }
        }
        if (tau == null || tau.length == 0) {
            throw arg("TAU must be a non-empty vector of finite nonnegative times.");
        }
        for (double x : tau) {
            if (!Double.isFinite(x) || x < 0) {
                throw arg("TAU must be a non-empty vector of finite nonnegative times.");
            }
        }

        // piecewise chains: piece k (0..K) runs on [t_k, t_(k+1)) with sk[k] servers
        int[] sk = new int[K + 1];
        double[] tb = new double[K + 1];
        sk[0] = s0;
        tb[0] = 0.0;
        for (int k = 0; k < K; k++) {
            sk[k + 1] = s[k];
            tb[k + 1] = tk[k];
        }
        int[] qbar = new int[K + 1];
        int[] rbar = new int[K + 1];
        qbar[0] = nq;
        double[][] v = new double[K + 1][];
        v[0] = new double[nq + 1];
        v[0][nq] = 1.0;                           // beta0: state (q = nq, r = 0)
        double[][][] Qp = new double[K + 1][][];
        double[][][] Qa = new double[K + 1][][];
        double[][][] gen = generator(qbar[0], rbar[0], sk[0], mu, theta);
        Qp[0] = gen[0];
        Qa[0] = gen[1];
        boolean[] alive = new boolean[K + 1];
        java.util.Arrays.fill(alive, true);       // false once every state is absorbed
        for (int k = 0; k < K; k++) {
            if (!alive[k]) {
                alive[k + 1] = false;
                continue;
            }
            // state at t_k^- under the PWT chain (the AWT chain is the PWT one
            // killed at rate theta, so it carries the factor exp(-theta t) and the same L)
            double[] vend = vecExpm(v[k], Qp[k], tb[k + 1] - tb[k]);
            int[] qr = new int[2];
            double[] vnew = jump(vend, qbar[k], rbar[k], add[k], rem[k], pol, qr);
            v[k + 1] = vnew;
            qbar[k + 1] = qr[0];
            rbar[k + 1] = qr[1];
            if (qbar[k + 1] < 0) {
                alive[k + 1] = false;
            } else {
                gen = generator(qbar[k + 1], rbar[k + 1], sk[k + 1], mu, theta);
                Qp[k + 1] = gen[0];
                Qa[k + 1] = gen[1];
            }
        }

        // CCDF at the targets
        double[] Fc = new double[tau.length];
        for (int i = 0; i < tau.length; i++) {
            int k = 0;                             // last piece with t_k <= tau: changes at t_k <= tau applied
            for (int j = 0; j <= K; j++) {
                if (tb[j] <= tau[i]) {
                    k = j;
                }
            }
            if (!alive[k]) {
                Fc[i] = 0.0;
                continue;
            }
            if (w.equals("pwt")) {
                Fc[i] = sum(vecExpm(v[k], Qp[k], tau[i] - tb[k]));
            } else {
                Fc[i] = Math.exp(-theta * tb[k]) * sum(vecExpm(v[k], Qa[k], tau[i] - tb[k]));
            }
        }

        // means: integral of the CCDF, piece by piece, exactly
        double meanPWT = mean(v, Qp, tb, alive, 0.0, sk[K], 0.0);
        double meanAWT = mean(v, Qa, tb, alive, theta, sk[K], theta);

        Result res = new Result();
        res.Fc = Fc;
        res.cdf = new double[Fc.length];
        for (int i = 0; i < Fc.length; i++) {
            res.cdf[i] = 1.0 - Fc[i];
        }
        res.meanPWT = meanPWT;
        res.meanAWT = meanAWT;
        res.poa = theta * meanAWT;
        res.s = s;
        return res;
    }

    /**
     * Transient generators {Qp, Qa} over the states (q, r), q = 0..qbar,
     * r = 0..rbar, 0-based index r*(qbar+1) + q. Level r = 0 moves down in q at
     * rate s*mu + q*theta and is absorbed from q = 0. A level r &gt; 0 (servers due
     * to leave under EH) drops to r - 1 at rate (s + r)*mu and moves down in q by
     * abandonment only. Qa = Qp - theta*I.
     */
    private static double[][][] generator(int qbar, int rbar, int s, double mu, double theta) {
        int nq1 = qbar + 1;
        int n = nq1 * (rbar + 1);
        double[][] Qp = new double[n][n];
        for (int r = 0; r <= rbar; r++) {
            for (int q = 0; q <= qbar; q++) {
                int i = r * nq1 + q;
                double out;
                if (r == 0) {
                    out = s * mu + q * theta;
                    if (q > 0) {
                        Qp[i][i - 1] += out;
                    }
                } else {
                    out = (s + r) * mu + q * theta;
                    Qp[i][i - nq1] += (s + r) * mu;
                    if (q > 0) {
                        Qp[i][i - 1] += q * theta;
                    }
                }
                Qp[i][i] += -out;
            }
        }
        double[][] Qa = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                Qa[i][j] = i == j ? Qp[i][j] - theta : Qp[i][j];
            }
        }
        return new double[][][]{Qp, Qa};
    }

    /**
     * Applies the staffing change at t_k to the row vector v over (q, r); writes
     * the new (qbar, rbar) into qr and returns an empty vector when qbar &lt; 0
     * (the customer has entered service in every state).
     */
    private static double[] jump(double[] v, int qbar, int rbar, int add, int rem, String policy, int[] qr) {
        int net = add - rem;
        int nq1 = qbar + 1;
        int qn;
        int rn;
        if (policy.equals("pe")) {
            qn = qbar - net;
            rn = 0;
        } else if (policy.equals("ec")) {
            qn = qbar - add;
            rn = 0;
        } else {
            if (net >= 0) {
                qn = qbar - Math.max(net - rbar, 0);
                rn = Math.max(rbar - net, 0);
            } else {
                qn = qbar;
                rn = rbar - net;
            }
        }
        qr[0] = qn;
        qr[1] = rn;
        if (qn < 0) {
            return new double[0];
        }
        double[] vnew = new double[(qn + 1) * (rn + 1)];
        for (int r = 0; r <= rbar; r++) {
            for (int q = 0; q <= qbar; q++) {
                double wgt = v[r * nq1 + q];
                if (wgt == 0) {
                    continue;
                }
                int q2;
                int r2;
                if (policy.equals("pe")) {
                    q2 = q - net;
                    r2 = 0;
                } else if (policy.equals("ec")) {
                    q2 = q - add;
                    r2 = 0;
                } else {
                    if (net >= 0) {
                        q2 = q - Math.max(net - r, 0);
                        r2 = Math.max(r - net, 0);
                    } else {
                        q2 = q;
                        r2 = r - net;
                    }
                }
                if (q2 >= 0) {                     // q2 < 0: the customer entered service
                    int j = r2 * (qn + 1) + q2;
                    vnew[j] = vnew[j] + wgt;
                }
            }
        }
        return vnew;
    }

    /**
     * Integral over [0, inf) of v_k exp(Q_k (x - t_k)) e exp(-theta t_k) on each
     * piece. A finite piece uses the block exponential [Q e; 0 0], the last one
     * (-Q)^{-1} e. The last chain has no way out, and the mean is infinite, when
     * it has no server and no killing: a customer at the head of the queue then
     * waits forever (an abandonment only moves the ones ahead of it).
     */
    private static double mean(double[][] v, double[][][] Qs, double[] tb, boolean[] alive,
                               double theta, int sK, double kill) {
        int K = tb.length - 1;
        double m = 0.0;
        for (int k = 0; k <= K; k++) {
            if (!alive[k]) {
                break;
            }
            double[][] Q = Qs[k];
            int n = Q.length;
            double f = Math.exp(-theta * tb[k]);
            double[] w = new double[n];
            boolean any = false;
            for (int i = 0; i < n; i++) {
                w[i] = f * v[k][i];
                if (w[i] != 0) {
                    any = true;
                }
            }
            if (!any) {
                continue;
            }
            if (k < K) {
                double d = tb[k + 1] - tb[k];
                double[][] B = new double[n + 1][n + 1];
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) {
                        B[i][j] = Q[i][j] * d;
                    }
                    B[i][n] = d;
                }
                Matrix E = new Matrix(B).expm();
                double acc = 0.0;
                for (int i = 0; i < n; i++) {
                    acc += w[i] * E.get(i, n);
                }
                m = m + acc;
            } else if (sK == 0 && kill == 0) {
                m = Double.POSITIVE_INFINITY;
            } else {
                double[] x = lowerSolveNegQ(Q);
                double acc = 0.0;
                for (int i = 0; i < n; i++) {
                    acc += w[i] * x[i];
                }
                m = m + acc;
            }
        }
        return m;
    }

    /**
     * (-Q) \ e. Every transition of the DETS chain lowers the state index (q - 1
     * or r - 1), so Q is lower triangular and the system is solved by forward
     * substitution, as MATLAB's backslash does on a triangular matrix.
     */
    private static double[] lowerSolveNegQ(double[][] Q) {
        int n = Q.length;
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            double acc = 1.0;
            for (int j = 0; j < i; j++) {
                acc -= (-Q[i][j]) * x[j];
            }
            x[i] = acc / (-Q[i][i]);
        }
        return x;
    }

    /** Row vector v times expm(Q*dt). */
    private static double[] vecExpm(double[] v, double[][] Q, double dt) {
        int n = Q.length;
        double[][] A = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                A[i][j] = Q[i][j] * dt;
            }
        }
        Matrix E = new Matrix(A).expm();
        double[] out = new double[n];
        for (int j = 0; j < n; j++) {
            double acc = 0.0;
            for (int i = 0; i < n; i++) {
                acc += v[i] * E.get(i, j);
            }
            out[j] = acc;
        }
        return out;
    }

    private static double sum(double[] x) {
        double acc = 0.0;
        for (double y : x) {
            acc += y;
        }
        return acc;
    }
}

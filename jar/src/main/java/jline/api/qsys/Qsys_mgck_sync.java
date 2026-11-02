/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.io.ErrorId;

import static jline.io.InputOutput.line_error;

/**
 * Synchronous approximation of the M/G/c/K queue with dual bounds (German,
 * EPEW 2025).
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_mgck_sync.m}. The concurrent
 * service clocks of the c servers are replaced by clocks that are synchronized,
 * so that at most one non-Markovian activity is enabled at any time and the
 * process is solved exactly by Markov renewal theory through its embedded Markov
 * chain. Synchronizing is done so that every customer receives either its true
 * service time or a shorter one (variant "faster") or a longer one ("slower"),
 * which brackets the M/G/c/K measures: the faster model gives a lower bound on
 * the mean number in system, on the response time and on P(full), and an upper
 * bound on P(idle) and the throughput; the slower model gives the opposite
 * bounds. The argument is customer-wise and holds without losses; with blocking
 * the bounds are observed, not proven.
 *
 * <p>MODEL WITHOUT EXPANSION (nphases = 0), state i = jobs in system. All jobs
 * in service share one clock. "faster": an arrival that finds a free server
 * joins the running batch and completes with it. "slower": such an arrival
 * preempts the clock, so the whole batch restarts with it. On expiry min(i,c)
 * jobs depart and the next min(i-c,c) start together. For c = 1 both variants
 * are the exact M/G/1/K queue.
 *
 * <p>MODEL WITH EXPANSION (nphases = N &gt;= 1, deterministic service only),
 * state (a, B, q): a = 1 when the owner is busy, B the multiset of phases
 * completed by the other busy servers, q the waiting jobs. While the owner is
 * busy, a tick of length d/N advances every phase and the owner completes after
 * N ticks; a newcomer to another server starts at phase 0 ("faster", its first
 * phase is partial) or -1 ("slower", it waits for the next tick). With the owner
 * idle the ticks continue; an arrival takes the owner role and preempts the
 * tick, the other phases being rounded up ("faster") or kept ("slower"). A job
 * taking a server at a tick boundary starts exactly. An arrival to the empty
 * system takes the owner role with probability 1/c.
 *
 * <p>Embedded chain (German 2000, cascaded embedding for the expansion):
 * <pre>
 *   P = I_E - diag^{-1}(Q_E) Q_E + Omega*Delta + Psi*Qbar
 *   C = -diag^{-1}(Q_E) + Psi,   pi = u*C/(u*C*e),  u = u*P
 * </pre>
 * with Omega = I_G E[exp(Q_G S)] and Psi = I_G E[int_0^S exp(Q_G t) dt], both
 * evaluated by uniformization of Q_G at rate lambda with the service-law
 * coefficients of {@link Qsys_mapg1k}.
 *
 * <p>The "slower" expansion counts the jobs in phase -1 as in system. The
 * reference notebooks leave those states out of the aggregation, which is why
 * Table 1 of [1] reports R = 1.04482 at N = 10 for lambda = 0.5, where this
 * function returns 1.05607 (both are upper bounds of the exact 1.0375).
 *
 * <p>References:
 * <br>[1] R. German, On Synchronous Approximations of Non-Markovian Processes
 * with Dual Bounds, EPEW 2025.
 * <br>[2] R. German, Performance Analysis of Communication Systems with
 * Non-Markovian Stochastic Petri Nets, Wiley, 2000.
 */
public final class Qsys_mgck_sync {

    private Qsys_mgck_sync() {
    }

    private static final String CALLER = "qsys_mgck_sync";

    /** Synchronous approximation without phase expansion, default tolerances. */
    public static QsysMgckSyncResult qsys_mgck_sync(double lambda, int c, int K, QsysServiceLaw svc,
                                                    String variant) {
        return qsys_mgck_sync(lambda, c, K, svc, variant, 0, Qsys_mapg1k.DEFAULT_TOL, Qsys_mapg1k.DEFAULT_NMAX);
    }

    /** Synchronous approximation with nphases phases (0 = no expansion), default tolerances. */
    public static QsysMgckSyncResult qsys_mgck_sync(double lambda, int c, int K, QsysServiceLaw svc,
                                                    String variant, int nphases) {
        return qsys_mgck_sync(lambda, c, K, svc, variant, nphases, Qsys_mapg1k.DEFAULT_TOL,
                Qsys_mapg1k.DEFAULT_NMAX);
    }

    /**
     * Synchronous approximation of the M/G/c/K queue.
     *
     * @param lambda  Poisson arrival rate (&gt; 0)
     * @param c       number of identical FCFS servers (&gt;= 1)
     * @param K       system capacity, jobs in service included (K &gt;= c)
     * @param svc     service law
     * @param variant "faster" (lower bounds on queue length) or "slower" (upper bounds)
     * @param nphases phases of the synchronous phase expansion; 0 solves without expansion,
     *                N &gt;= 1 requires a deterministic service time
     * @param tol     uniformization truncation tolerance of the service law
     * @param nmaxCap cap on the uniformization order
     * @return the result
     */
    public static QsysMgckSyncResult qsys_mgck_sync(double lambda, int c, int K, QsysServiceLaw svc,
                                                    String variant, int nphases, double tol, int nmaxCap) {
        if (!(lambda > 0.0) || Double.isInfinite(lambda)) {
            line_error(CALLER, "lambda must be a positive real scalar");
        }
        if (c < 1) {
            line_error(CALLER, "c must be a positive integer");
        }
        if (K < c) {
            line_error(CALLER, "K must be an integer >= c");
        }
        if (nphases < 0) {
            line_error(CALLER, "nphases must be a non-negative integer");
        }
        String v = variant == null ? "" : variant.toLowerCase();
        if (!"faster".equals(v) && !"slower".equals(v)) {
            line_error(CALLER, "Unknown variant '" + variant + "'; use 'faster' or 'slower'.");
        }
        if (svc == null) {
            line_error(CALLER, "Service descriptor must be given.");
        }
        boolean faster = "faster".equals(v);

        double[] pi;
        int[] level;
        if (nphases == 0) {
            pi = plain(lambda, c, K, svc, faster, tol, nmaxCap);
            level = new int[K + 1];
            for (int i = 0; i <= K; i++) {
                level[i] = i;
            }
        } else {
            if (svc.kind != QsysServiceLaw.Kind.DETERMINISTIC) {
                line_error(ErrorId.unsupported("Distribution"), CALLER,
                        "The synchronous phase expansion (nphases >= 1) requires a deterministic service time.");
            }
            Expanded ex = expanded(lambda, c, K, svc.det, nphases, faster, tol, nmaxCap);
            pi = ex.pi;
            level = ex.level;
        }

        double[] plevel = new double[K + 1];
        for (int s = 0; s < pi.length; s++) {
            plevel[level[s]] += pi[s];
        }
        double L = 0.0, Lq = 0.0, busy = 0.0;
        for (int n = 0; n <= K; n++) {
            L += n * plevel[n];
            Lq += Math.max(n - c, 0) * plevel[n];
            busy += Math.min(n, c) * plevel[n];
        }
        double pK = plevel[K];
        double X = lambda * (1.0 - pK);

        QsysMgckSyncResult r = new QsysMgckSyncResult();
        r.queueLengthDist = plevel;
        r.p0 = plevel[0];
        r.pK = pK;
        r.meanQueueLength = L;
        r.meanQueueLengthQ = Lq;
        r.throughput = X;
        r.lossProbability = pK;
        r.meanSojournTime = L / X;
        r.meanWaitingTime = Lq / X;
        r.utilization = busy / c;
        r.variant = v;
        r.nphases = nphases;
        r.stateSpaceSize = pi.length;
        if (nphases == 0) {
            r.analyzer = "sync." + v + ":M/G/" + c + "/" + K;
        } else {
            r.analyzer = "sync." + v + ".n" + nphases + ":M/D/" + c + "/" + K;
        }
        return r;
    }

    /** Uniformization coefficients of the service law at rate theta, with the truncation warning. */
    private static double[] coefficients(QsysServiceLaw svc, double theta, double tol, int nmaxCap) {
        return Qsys_svclaw_coeffs.qsys_svclaw_coeffs(svc, theta, tol, nmaxCap).cn;
    }

    /** Synchronous approximation without state expansion; state index i = i jobs. */
    private static double[] plain(double lambda, int c, int K, QsysServiceLaw svc, boolean faster,
                                  double tol, int nmaxCap) {
        int dim = K + 1;
        double[][] Q = new double[dim][dim];
        double[][] Qbar = new double[dim][dim];
        double[][] Delta = new double[dim][dim];
        Q[0][0] = -lambda;
        Q[0][1] = lambda;
        for (int i = 1; i <= K; i++) {
            if (i < K) {
                Q[i][i] = -lambda;
                if (!faster && i < c) {
                    Qbar[i][i + 1] = lambda;   // joining a partial batch restarts its clock
                } else {
                    Q[i][i + 1] = lambda;
                }
            }
            Delta[i][Math.max(i - c, 0)] = 1.0;
        }
        boolean[] inE = new boolean[dim];
        inE[0] = true;
        boolean[] inG = new boolean[dim];
        for (int i = 1; i < dim; i++) {
            inG[i] = true;
        }
        double[] cn = coefficients(svc, lambda, tol, nmaxCap);
        double[][][] u = unif(maskRows(Q, inG), cn, lambda);
        double[][] Om = maskRows(u[0], inG);
        double[][] Ps = maskRows(u[1], inG);
        return emc(Q, inE, mult(Om, Delta), Ps, Qbar);
    }

    private static final class Expanded {
        double[] pi;
        int[] level;
    }

    /** Builder of the expanded state space; a state is [a, q, sorted B phases]. */
    private static final class StateSpace {
        final List<int[]> states = new ArrayList<int[]>();
        final Map<String, Integer> keys = new HashMap<String, Integer>();

        int add(int[] s) {
            String k = Arrays.toString(s);
            Integer id = keys.get(k);
            if (id != null) {
                return id.intValue();
            }
            states.add(s);
            keys.put(k, Integer.valueOf(states.size() - 1));
            return states.size() - 1;
        }
    }

    /** Triplet list accumulated into a dense matrix, duplicates summed as by MATLAB sparse(). */
    private static final class Triplets {
        final List<int[]> ij = new ArrayList<int[]>();
        final List<Double> val = new ArrayList<Double>();

        void add(int i, int j, double v) {
            ij.add(new int[]{i, j});
            val.add(Double.valueOf(v));
        }

        double[][] toDense(int dim) {
            double[][] M = new double[dim][dim];
            for (int k = 0; k < ij.size(); k++) {
                int[] e = ij.get(k);
                M[e[0]][e[1]] += val.get(k).doubleValue();
            }
            return M;
        }
    }

    private static int[] state(int a, int q, int[] B) {
        int[] s = new int[2 + B.length];
        s[0] = a;
        s[1] = q;
        int[] Bs = B.clone();
        Arrays.sort(Bs);
        System.arraycopy(Bs, 0, s, 2, Bs.length);
        return s;
    }

    /** Synchronous phase expansion of the M/D/c/K queue. */
    private static Expanded expanded(double lambda, int c, int K, double d, int nph, boolean faster,
                                     double tol, int nmaxCap) {
        int lo = faster ? 0 : -1;
        StateSpace ss = new StateSpace();
        ss.add(new int[]{0, 0});
        // Q, Qbar, DBA (tick, owner busy), DA (owner completion), DB (tick, owner idle)
        Triplets tQ = new Triplets();
        Triplets tQbar = new Triplets();
        Triplets tDBA = new Triplets();
        Triplets tDA = new Triplets();
        Triplets tDB = new Triplets();
        List<Boolean> inAl = new ArrayList<Boolean>();
        List<Boolean> inBl = new ArrayList<Boolean>();
        int head = 0;
        while (head < ss.states.size()) {
            int[] s = ss.states.get(head);
            int a = s[0];
            int q = s[1];
            int[] B = Arrays.copyOfRange(s, 2, s.length);
            int tot = a + q + B.length;
            if (tot == 0) {
                tQ.add(head, head, -lambda);
                tQ.add(head, ss.add(new int[]{1, 0}), lambda / c);
                if (c > 1) {
                    tQ.add(head, ss.add(new int[]{0, 0, 0}), lambda * (c - 1) / c);
                }
                inAl.add(Boolean.FALSE);
                inBl.add(Boolean.FALSE);
            } else if (a == 1) {
                inAl.add(Boolean.TRUE);
                inBl.add(Boolean.FALSE);
                if (tot < K) {
                    int[] t;
                    if (1 + B.length < c) {
                        int[] Bn = Arrays.copyOf(B, B.length + 1);
                        Bn[B.length] = lo;
                        t = state(1, 0, Bn);
                    } else {
                        t = state(1, q + 1, B);
                    }
                    tQ.add(head, head, -lambda);
                    tQ.add(head, ss.add(t), lambda);
                }
                tDBA.add(head, ss.add(tick(1, q, B, nph)), 1.0);
                int[] t = (q > 0) ? state(1, q - 1, B) : state(0, 0, B);
                tDA.add(head, ss.add(t), 1.0);
            } else {
                inAl.add(Boolean.FALSE);
                inBl.add(Boolean.TRUE);
                if (tot < K) {
                    int[] Bn;
                    if (faster) {
                        // a credited phase may complete the service
                        int cnt = 0;
                        int[] tmp = new int[B.length];
                        for (int b : B) {
                            if (b + 1 < nph) {
                                tmp[cnt++] = b + 1;
                            }
                        }
                        Bn = Arrays.copyOf(tmp, cnt);
                    } else {
                        Bn = B;
                    }
                    tQ.add(head, head, -lambda);
                    tQbar.add(head, ss.add(state(1, 0, Bn)), lambda);
                }
                tDB.add(head, ss.add(tick(0, q, B, nph)), 1.0);
            }
            head++;
        }
        int dim = ss.states.size();
        boolean[] inA = new boolean[dim];
        boolean[] inB = new boolean[dim];
        boolean[] inE = new boolean[dim];
        for (int i = 0; i < dim; i++) {
            inA[i] = inAl.get(i).booleanValue();
            inB[i] = inBl.get(i).booleanValue();
            inE[i] = !inA[i] && !inB[i];
        }
        double[][] Q = tQ.toDense(dim);
        double[][] Qbar = tQbar.toDense(dim);
        double[][] DBA = tDBA.toDense(dim);
        double[][] DA = tDA.toDense(dim);
        double[][] DB = tDB.toDense(dim);

        double theta = d / nph;
        double[] cn = coefficients(QsysServiceLaw.deterministic(theta), lambda, tol, nmaxCap);
        double[][][] uA = unif(maskRows(Q, inA), cn, lambda);
        double[][] OmTick = mult(maskRows(uA[0], inA), DBA);   // one tick with the owner busy, phases advanced
        double[][] PsiTick = maskCols(maskRows(uA[1], inA), inA);
        double[][] PsiA = copy(PsiTick);
        double[][] W = OmTick;
        for (int j = 1; j <= nph - 1; j++) {
            addInPlace(PsiA, mult(W, PsiTick));
            W = mult(W, OmTick);
        }
        double[][] OmA = mult(W, DA);                           // owner service: N ticks then its completion
        double[][][] uB = unif(maskRows(Q, inB), cn, lambda);
        double[][] OmB = mult(maskRows(uB[0], inB), DB);
        double[][] PsiB = maskCols(maskRows(uB[1], inB), inB);
        addInPlace(OmA, OmB);
        addInPlace(PsiA, PsiB);

        Expanded ex = new Expanded();
        ex.pi = emc(Q, inE, OmA, PsiA, Qbar);
        ex.level = new int[dim];
        for (int i = 0; i < dim; i++) {
            int[] s = ss.states.get(i);
            ex.level[i] = s[0] + s[1] + s.length - 2;
        }
        return ex;
    }

    /**
     * Advance every non-owner phase by one tick; a completed job frees its server
     * for a waiting one, which starts at phase 0 on the boundary.
     */
    private static int[] tick(int a, int q, int[] B, int nph) {
        int done = 0;
        int[] kept = new int[B.length];
        int cnt = 0;
        for (int b : B) {
            if (b + 1 >= nph) {
                done++;
            } else {
                kept[cnt++] = b + 1;
            }
        }
        int start = Math.min(done, q);
        int[] Bn = new int[cnt + start];
        System.arraycopy(kept, 0, Bn, 0, cnt);   // the trailing start entries stay at phase 0
        return state(a, q - start, Bn);
    }

    /**
     * Om = E[exp(QG*S)], Ps = E[int_0^S exp(QG*t) dt] from c_n at rate theta,
     * d_n = (1 - sum_{k&lt;=n} c_k)/theta.
     */
    private static double[][][] unif(double[][] QG, double[] cn, double theta) {
        int dim = QG.length;
        double[][] P = new double[dim][dim];
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                P[i][j] = (i == j ? 1.0 : 0.0) + QG[i][j] / theta;
            }
        }
        int nc = cn.length;
        double[] dn = new double[nc];
        double tail = 0.0;
        for (int k = nc - 1; k >= 0; k--) {
            dn[k] = tail / theta;
            tail += cn[k];
        }
        double[][] Om = new double[dim][dim];
        double[][] Ps = new double[dim][dim];
        double[][] Pn = identity(dim);
        for (int k = 0; k < nc; k++) {
            for (int i = 0; i < dim; i++) {
                double[] pr = Pn[i];
                double[] or = Om[i];
                double[] sr = Ps[i];
                for (int j = 0; j < dim; j++) {
                    double x = pr[j];
                    if (x != 0.0) {
                        or[j] += cn[k] * x;
                        sr[j] += dn[k] * x;
                    }
                }
            }
            if (k < nc - 1) {
                Pn = mult(Pn, P);
            }
        }
        return new double[][][]{Om, Ps};
    }

    /** Stationary law of the embedded chain at regenerations, converted to time. */
    private static double[] emc(double[][] Q, boolean[] inE, double[][] OmDelta, double[][] Psi,
                                double[][] Qbar) {
        int dim = Q.length;
        double[] dinv = new double[dim];
        for (int i = 0; i < dim; i++) {
            double dq = inE[i] ? Q[i][i] : 0.0;
            dinv[i] = dq != 0.0 ? 1.0 / dq : 0.0;
        }
        double[][] PsiQbar = mult(Psi, Qbar);
        double[][] P = new double[dim][dim];
        double[][] C = new double[dim][dim];
        double rowdev = 0.0;
        for (int i = 0; i < dim; i++) {
            double rs = 0.0;
            for (int j = 0; j < dim; j++) {
                double qe = inE[i] ? Q[i][j] : 0.0;
                double v = (i == j && inE[i] ? 1.0 : 0.0) - dinv[i] * qe + OmDelta[i][j] + PsiQbar[i][j];
                P[i][j] = v;
                rs += v;
                C[i][j] = (i == j ? -dinv[i] : 0.0) + Psi[i][j];
            }
            rowdev = Math.max(rowdev, Math.abs(rs - 1.0));
        }
        if (rowdev > 1e-8) {
            line_error(ErrorId.numerical("NonConvergence"), CALLER, String.format(
                    "Embedded chain rows deviate from 1 by %.2e; raise 'nmax'.", rowdev));
        }
        // A = (P - I)^T with its last row replaced by (C e)^T; A u = e_dim
        double[][] A = new double[dim][dim];
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                A[j][i] = P[i][j] - (i == j ? 1.0 : 0.0);
            }
        }
        for (int j = 0; j < dim; j++) {
            double s = 0.0;
            for (int k = 0; k < dim; k++) {
                s += C[j][k];
            }
            A[dim - 1][j] = s;
        }
        double[] b = new double[dim];
        b[dim - 1] = 1.0;
        double[] u = solve(A, b);
        double[] pi = new double[dim];
        for (int i = 0; i < dim; i++) {
            double ui = u[i];
            if (ui == 0.0) {
                continue;
            }
            for (int j = 0; j < dim; j++) {
                pi[j] += ui * C[i][j];
            }
        }
        double tot = 0.0;
        for (int j = 0; j < dim; j++) {
            tot += pi[j];
        }
        for (int j = 0; j < dim; j++) {
            pi[j] /= tot;
        }
        return pi;
    }

    /** Gaussian elimination with partial pivoting, as MATLAB's A\b on a square system. */
    private static double[] solve(double[][] A0, double[] b0) {
        int n = A0.length;
        double[][] A = copy(A0);
        double[] b = b0.clone();
        for (int k = 0; k < n; k++) {
            int p = k;
            double best = Math.abs(A[k][k]);
            for (int i = k + 1; i < n; i++) {
                double v = Math.abs(A[i][k]);
                if (v > best) {
                    best = v;
                    p = i;
                }
            }
            if (best == 0.0) {
                line_error(ErrorId.numerical("Singular"), CALLER, "The embedded chain system is singular.");
            }
            if (p != k) {
                double[] tr = A[p];
                A[p] = A[k];
                A[k] = tr;
                double tb = b[p];
                b[p] = b[k];
                b[k] = tb;
            }
            double[] rk = A[k];
            double piv = rk[k];
            for (int i = k + 1; i < n; i++) {
                double[] ri = A[i];
                double f = ri[k] / piv;
                if (f == 0.0) {
                    continue;
                }
                ri[k] = 0.0;
                for (int j = k + 1; j < n; j++) {
                    ri[j] -= f * rk[j];
                }
                b[i] -= f * b[k];
            }
        }
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double s = b[i];
            for (int j = i + 1; j < n; j++) {
                s -= A[i][j] * x[j];
            }
            x[i] = s / A[i][i];
        }
        return x;
    }

    /** A*B skipping the zeros of A and visiting only the nonzeros of each row of B. */
    private static double[][] mult(double[][] A, double[][] B) {
        int n = A.length;
        int m = B.length;
        int p = m == 0 ? 0 : B[0].length;
        int[][] nz = new int[m][];
        int[] buf = new int[p];
        for (int k = 0; k < m; k++) {
            int cnt = 0;
            for (int j = 0; j < p; j++) {
                if (B[k][j] != 0.0) {
                    buf[cnt++] = j;
                }
            }
            nz[k] = Arrays.copyOf(buf, cnt);
        }
        double[][] C = new double[n][p];
        for (int i = 0; i < n; i++) {
            double[] ai = A[i];
            double[] ci = C[i];
            for (int k = 0; k < m; k++) {
                double a = ai[k];
                if (a == 0.0) {
                    continue;
                }
                double[] bk = B[k];
                for (int j : nz[k]) {
                    ci[j] += a * bk[j];
                }
            }
        }
        return C;
    }

    /** diag(mask)*M. */
    private static double[][] maskRows(double[][] M, boolean[] mask) {
        int n = M.length;
        double[][] R = new double[n][];
        for (int i = 0; i < n; i++) {
            R[i] = mask[i] ? M[i].clone() : new double[M[i].length];
        }
        return R;
    }

    /** M*diag(mask), in place on a fresh copy. */
    private static double[][] maskCols(double[][] M, boolean[] mask) {
        double[][] R = copy(M);
        for (double[] row : R) {
            for (int j = 0; j < row.length; j++) {
                if (!mask[j]) {
                    row[j] = 0.0;
                }
            }
        }
        return R;
    }

    private static void addInPlace(double[][] A, double[][] B) {
        for (int i = 0; i < A.length; i++) {
            for (int j = 0; j < A[i].length; j++) {
                A[i][j] += B[i][j];
            }
        }
    }

    private static double[][] copy(double[][] M) {
        double[][] R = new double[M.length][];
        for (int i = 0; i < M.length; i++) {
            R[i] = M[i].clone();
        }
        return R;
    }

    private static double[][] identity(int n) {
        double[][] I = new double[n][n];
        for (int i = 0; i < n; i++) {
            I[i][i] = 1.0;
        }
        return I;
    }
}

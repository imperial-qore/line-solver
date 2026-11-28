/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Exact steady-state means of an isolated FCFS parallel-server system with
 * job-server compatibilities under Assign Longest Idle Server (ALIS).
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_fcfs_alis.m}. C job classes arrive
 * as Poisson streams at rates lambda, M servers serve at rates mu that depend
 * on the server only (exponential, noncollaborative: one server per job), a
 * class-c job may only be served by the servers m with compat(c,m) true, a
 * server that frees up takes the OLDEST waiting job it is compatible with, and
 * an arriving job that finds compatible idle servers starts on the one that
 * has been idle longest.
 *
 * <p>PRODUCT FORM. With the partially aggregated state of Adan and Weiss
 * (Gardner, Righter 2020, Thm 5.2): the idle servers s in the order they became
 * idle, the busy servers b in the arrival order of the jobs they serve, and n_j
 * the number of waiting jobs between the j-th and (j+1)-th job in service,
 * <pre>
 *   pi(s, b, n) = G * prod_j alpha_j^{n_j} / mu(b_1..b_j) * prod_j 1/lambda(C(s_1..s_j)),
 * </pre>
 * alpha_j = lambda(R(b_1..b_j)) / mu(b_1..b_j), where R(B) are the classes whose
 * compatible servers all lie in B and C(S) the classes compatible with some
 * server of S. Given (s, b) the n_j are independent geometric, and each job of
 * segment j is class c in R(b_1..b_j) with probability
 * lambda_c / lambda(R(b_1..b_j)), which gives the mean waiting counts Qw.
 *
 * <p>PER-CLASS MEANS. The classes of the jobs in service are not part of that
 * state, so the in-service means come from the matching rates X(c,m), the rate
 * at which class-c jobs start service at server m: a completion at b_j hands
 * the server to the first waiting job it is compatible with (scanning segments
 * i &gt;= j, segment i holds none with probability
 * (1 - alpha_i) / (1 - alpha_i q_i), q_i the probability that one of its jobs is
 * incompatible with b_j), and an arrival of class c that finds compatible idle
 * servers starts at the first of them in s. Then
 * E[in service, class c] = sum_m X(c,m) / mu_m and Q = Qw plus that.
 *
 * <p>The system is exact only IN ISOLATION: the noncollaborative ALIS pool has
 * no balance function independent of lambda, so it does not compose into a
 * product-form network. This is the textbook ALIS of the literature, which
 * orders individual SERVERS by idle time; it is NOT HeteroSchedPolicy.ALIS, so
 * this function is not used by any solver route.
 *
 * <p>Cost: one visit per ordered busy set and per ordered idle set, about
 * e * M! of each, so M is limited to 9 servers with traffic.
 *
 * <p>References: I. Adan, G. Weiss, "A skill based parallel service system
 * under FCFS-ALIS: steady state, overloads, and abandonments", Stochastic
 * Systems 4(1):250-299, 2014; K. Gardner, R. Righter, "Product forms for FCFS
 * queueing models with arbitrary server-job compatibilities: an overview",
 * Queueing Systems 96:3-51, 2020, Sec. 3.2 and 5.1.
 */
public final class Qsys_fcfs_alis {
    private Qsys_fcfs_alis() {}

    /** Means of the isolated FCFS-ALIS pool. */
    public static final class Result {
        /** (C) mean number of class-c jobs in the system (Inf when unstable). */
        public final double[] Q;
        /** (C) mean number of class-c jobs waiting, not in service (Inf when unstable). */
        public final double[] Qw;
        /** (C x M) matching rates: class-c service starts per unit time at server m (NaN when unstable). */
        public final double[][] X;
        /** (M) probability that server m is busy (NaN when unstable). */
        public final double[] U;
        /** probability that the system is empty (NaN when unstable). */
        public final double P0;
        /** false when lambda(A) &gt;= mu(S(A)) for some class subset A. */
        public final boolean stable;

        public Result(double[] Q, double[] Qw, double[][] X, double[] U, double P0, boolean stable) {
            this.Q = Q;
            this.Qw = Qw;
            this.X = X;
            this.U = U;
            this.P0 = P0;
            this.stable = stable;
        }
    }

    /**
     * @param lambda (C) arrival rates (&gt;= 0)
     * @param mu     (M) server rates (&gt; 0)
     * @param compat (C x M) compatibility matrix; a class with lambda_c = 0 and a
     *               server no class with traffic can use are left out (the
     *               server stays idle)
     * @return the per-class means, matching rates, server utilizations and P0
     */
    public static Result qsys_fcfs_alis(double[] lambda, double[] mu, boolean[][] compat) {
        int C = lambda.length;
        int M = mu.length;
        if (compat.length != C) {
            throw new IllegalArgumentException(String.format("qsys_fcfs_alis: compat must be %d x %d (classes x servers).", C, M));
        }
        for (boolean[] row : compat) {
            if (row.length != M) {
                throw new IllegalArgumentException(String.format("qsys_fcfs_alis: compat must be %d x %d (classes x servers).", C, M));
            }
        }
        for (double l : lambda) {
            if (!Double.isFinite(l) || l < 0) {
                throw new IllegalArgumentException("qsys_fcfs_alis: lambda must be finite and nonnegative.");
            }
        }
        for (double m : mu) {
            if (!Double.isFinite(m) || m <= 0) {
                throw new IllegalArgumentException("qsys_fcfs_alis: mu must be finite and positive.");
            }
        }
        double[] Q = new double[C];
        double[] Qw = new double[C];
        double[][] X = new double[C][M];
        double[] U = new double[M];
        List<Integer> clsL = new ArrayList<Integer>();
        for (int c = 0; c < C; c++) {
            if (lambda[c] > 0) {
                clsL.add(c);
            }
        }
        if (clsL.isEmpty()) {
            return new Result(Q, Qw, X, U, 1.0, true);
        }
        for (int c : clsL) {
            boolean any = false;
            for (int m = 0; m < M; m++) {
                any |= compat[c][m];
            }
            if (!any) {
                throw new IllegalArgumentException("qsys_fcfs_alis: every class with traffic needs at least one compatible server.");
            }
        }
        List<Integer> srvL = new ArrayList<Integer>();
        for (int m = 0; m < M; m++) {
            for (int c : clsL) {
                if (compat[c][m]) {
                    srvL.add(m);
                    break;
                }
            }
        }
        if (srvL.size() > 9) {
            throw new IllegalArgumentException(String.format(
                    "qsys_fcfs_alis: at most 9 servers with traffic are supported (got %d): the cost grows as M!.", srvL.size()));
        }
        int Cr = clsL.size();
        int Mr = srvL.size();
        int[] cls = new int[Cr];
        int[] srv = new int[Mr];
        double[] lam = new double[Cr];
        double[] mus = new double[Mr];
        boolean[][] A = new boolean[Cr][Mr];
        for (int c = 0; c < Cr; c++) {
            cls[c] = clsL.get(c);
            lam[c] = lambda[cls[c]];
        }
        for (int m = 0; m < Mr; m++) {
            srv[m] = srvL.get(m);
            mus[m] = mu[srv[m]];
        }
        for (int c = 0; c < Cr; c++) {
            for (int m = 0; m < Mr; m++) {
                A[c][m] = compat[cls[c]][srv[m]];
            }
        }
        Dfs dfs = new Dfs(lam, mus, A);
        dfs.busy(new int[0], 0, 1.0, new ArrayList<Segment>());
        if (!dfs.stable) {
            for (int c = 0; c < C; c++) {
                Q[c] = lambda[c] <= 0 ? 0.0 : Double.POSITIVE_INFINITY;
                Qw[c] = Q[c];
                Arrays.fill(X[c], Double.NaN);
            }
            Arrays.fill(U, Double.NaN);
            return new Result(Q, Qw, X, U, Double.NaN, false);
        }
        dfs.idle(new int[0], 0, 1.0);

        // ---- join the complementary halves ----------------------------------
        int full = dfs.nmask - 1;
        double W = 0;
        double[] Wq = new double[Cr];
        double[][] Rm = new double[Cr][Mr];
        for (int bm = 0; bm <= full; bm++) {
            int im = full - bm;
            if (dfs.WB[bm] == 0 || dfs.WI[im] == 0) {
                continue;
            }
            W += dfs.WB[bm] * dfs.WI[im];
            for (int c = 0; c < Cr; c++) {
                Wq[c] += dfs.WBq[bm][c] * dfs.WI[im];
                for (int m = 0; m < Mr; m++) {
                    Rm[c][m] += dfs.RBq[bm][c][m] * dfs.WI[im] + dfs.WB[bm] * dfs.RIa[im][c][m];
                }
            }
        }
        double[] busy = new double[Mr];
        for (int c = 0; c < Cr; c++) {
            double qwr = Wq[c] / W;
            double insvc = 0;
            for (int m = 0; m < Mr; m++) {
                double x = Rm[c][m] / W;
                X[cls[c]][srv[m]] = x;
                insvc += x / mus[m];
                busy[m] += x;
            }
            Qw[cls[c]] = qwr;
            Q[cls[c]] = qwr + insvc;
        }
        for (int m = 0; m < Mr; m++) {
            U[srv[m]] = busy[m] / mus[m];
        }
        double P0 = dfs.WI[full] / W;   // every server idle (busy part is the empty ordering)
        return new Result(Q, Qw, X, U, P0, true);
    }

    /** One segment of the busy ordering: classes R(b_1..b_j), their rate, alpha_j. */
    private static final class Segment {
        final int[] R;
        final double lr;
        final double a;

        Segment(int[] R, double lr, double a) {
            this.R = R;
            this.lr = lr;
            this.a = a;
        }
    }

    /** The two depth-first passes, over ordered busy sets and ordered idle sets. */
    private static final class Dfs {
        final double[] lam;
        final double[] mus;
        final boolean[][] A;
        final int Cr;
        final int Mr;
        final int nmask;
        final int[] smask;              // class c's server set as a bit mask
        final double[] WB;              // sum over orderings of the busy weight
        final double[][] WBq;           // ... times the mean waiting count per class
        final double[][][] RBq;         // ... times the queue-start rate X(c,m)
        final double[] WI;
        final double[][][] RIa;         // ... times the arrival-start rate X(c,m)
        boolean stable = true;

        Dfs(double[] lam, double[] mus, boolean[][] A) {
            this.lam = lam;
            this.mus = mus;
            this.A = A;
            this.Cr = lam.length;
            this.Mr = mus.length;
            this.nmask = 1 << Mr;
            this.smask = new int[Cr];
            for (int c = 0; c < Cr; c++) {
                for (int m = 0; m < Mr; m++) {
                    if (A[c][m]) {
                        smask[c] |= 1 << m;
                    }
                }
            }
            WB = new double[nmask];
            WBq = new double[nmask][Cr];
            RBq = new double[nmask][Cr][Mr];
            WI = new double[nmask];
            RIa = new double[nmask][Cr][Mr];
            WB[0] = 1;
            WI[0] = 1;
        }

        /** Visit the ordered busy set b (bit mask bmask, weight wb, segments seg). */
        void busy(int[] b, int bmask, double wb, List<Segment> seg) {
            int l = b.length;
            if (l > 0) {
                WB[bmask] += wb;
                for (int j = 0; j < l; j++) {
                    Segment sj = seg.get(j);
                    if (sj.lr > 0) {
                        for (int c : sj.R) {
                            WBq[bmask][c] += wb * (lam[c] / sj.lr * sj.a / (1 - sj.a));
                        }
                    }
                }
                for (int j = 0; j < l; j++) {
                    int m = b[j];
                    double surv = 1;
                    for (int i = j; i < l; i++) {
                        Segment si = seg.get(i);
                        if (si.lr <= 0) {
                            continue;
                        }
                        double lc = 0;
                        boolean anyComp = false;
                        for (int c : si.R) {
                            if (A[c][m]) {
                                lc += lam[c];
                                anyComp = true;
                            }
                        }
                        if (!anyComp) {
                            continue;
                        }
                        double q = 1 - lc / si.lr;
                        double pnone = (1 - si.a) / (1 - si.a * q);
                        for (int c : si.R) {
                            if (A[c][m]) {
                                RBq[bmask][c][m] += wb * (mus[m] * surv * (1 - pnone) * lam[c] / lc);
                            }
                        }
                        surv *= pnone;
                    }
                }
            }
            for (int m = 0; m < Mr; m++) {
                int bit = 1 << m;
                if ((bmask & bit) != 0) {
                    continue;
                }
                int nm = bmask + bit;
                List<Integer> RjL = new ArrayList<Integer>();
                double lr = 0;
                for (int c = 0; c < Cr; c++) {
                    if ((smask[c] & nm) == smask[c]) {   // classes needing only servers in b
                        RjL.add(c);
                        lr += lam[c];
                    }
                }
                double muj = 0;
                for (int k = 0; k < Mr; k++) {
                    if ((nm & (1 << k)) != 0) {
                        muj += mus[k];
                    }
                }
                double a = lr / muj;
                if (a >= 1 - 1e-14) {
                    stable = false;
                    return;
                }
                int[] Rj = new int[RjL.size()];
                for (int k = 0; k < Rj.length; k++) {
                    Rj[k] = RjL.get(k);
                }
                List<Segment> s = new ArrayList<Segment>(seg);
                s.add(new Segment(Rj, lr, a));
                int[] nb = Arrays.copyOf(b, l + 1);
                nb[l] = m;
                busy(nb, nm, wb / (muj * (1 - a)), s);
                if (!stable) {
                    return;
                }
            }
        }

        /** Visit the ordered idle set s (bit mask smk, weight wi). */
        void idle(int[] s, int smk, double wi) {
            if (s.length > 0) {
                WI[smk] += wi;
                for (int c = 0; c < Cr; c++) {
                    for (int k = 0; k < s.length; k++) {
                        if (A[c][s[k]]) {
                            RIa[smk][c][s[k]] += wi * lam[c];
                            break;
                        }
                    }
                }
            }
            for (int m = 0; m < Mr; m++) {
                int bit = 1 << m;
                if ((smk & bit) != 0) {
                    continue;
                }
                int nm = smk + bit;
                double cover = 0;
                for (int c = 0; c < Cr; c++) {
                    if ((smask[c] & nm) != 0) {
                        cover += lam[c];
                    }
                }
                int[] ns = Arrays.copyOf(s, s.length + 1);
                ns[s.length] = m;
                idle(ns, nm, wi / cover);
            }
        }
    }
}

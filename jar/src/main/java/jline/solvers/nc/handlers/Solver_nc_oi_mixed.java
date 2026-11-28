/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.nc.handlers;

import jline.api.pfqn.nc.Pfqn_oi_mixed;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.solvers.nc.SolverNC;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.special.Gamma;

import java.util.function.ToDoubleFunction;

/**
 * Exact normalizing-constant analysis of a MIXED (open and closed) queueing
 * network of order-independent (OI) and BCMP product-form stations.
 *
 * <p>Port of {@code matlab/src/solvers/NC/solver_nc_oi_mixed.m}. OI queues are
 * quasi-reversible (Berezner, Kriel, Krzesinski 1995), so the joint law is a
 * product of station factors f_i(c_i, o_i) over closed counts c and open
 * counts o. Summing each factor over its open counts gives a closed-lattice
 * station table W_i(c) = sum_o f_i(c, o), after which the closed chains are
 * analyzed by the lattice convolution G = conv_i W_i over 0 &lt;= c &lt;= N:
 * <ul>
 * <li>OI station: {@link Pfqn_oi_mixed} (open coordinates summed exactly by the
 * saturation recursion, closed coordinates kept on the lattice);</li>
 * <li>INF: the open classes are independent Poisson counts, so the closed table
 * is the multinomial delay factor prod_r Z_r^{c_r}/c_r!;</li>
 * <li>c-server BCMP queue (PS, LCFS-PR, class-independent FCFS/SIRO): the
 * load-dependent factor (|c|+|o|)!/(prod c_r! prod o_s!) D^c rho^o /
 * prod_{j&lt;=|c|+|o|} min(j, c_srv), summed over o in closed form per |o|;
 * the series is geometric with ratio rho_open/c_srv beyond c_srv and is summed
 * to machine precision.</li>
 * </ul>
 * Per-class means then follow from the station's mean-weight tables H_i and the
 * complement G_{-i} = conv_{j != i} W_j:
 * E[n_ir] = sum_c H_ir(c) G_{-i}(N - c) / G(N), for closed and open classes
 * alike, and closed throughputs are X_r = G(N - e_r)/G(N). Open throughputs
 * are lambda_s V_is.
 */
public final class Solver_nc_oi_mixed {
    private Solver_nc_oi_mixed() {}

    /** Per-class visits at each station normalized to the class reference station. */
    static Matrix refVisits(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix V = new Matrix(M, K);
        for (int r = 0; r < K; r++) {
            int c = -1;
            for (int cc = 0; cc < sn.nchains; cc++) {
                if (sn.chains.get(cc, r) != 0) {
                    c = cc;
                    break;
                }
            }
            if (c < 0) {
                continue;
            }
            Matrix vis = sn.visits.get(c);
            for (int ist = 0; ist < M; ist++) {
                V.set(ist, r, vis.get((int) sn.stationToStateful.get(ist), r));
            }
            double vref = V.get((int) sn.refstat.get(r), r);
            if (vref > 0) {
                for (int ist = 0; ist < M; ist++) {
                    V.set(ist, r, V.get(ist, r) / vref);
                }
            }
        }
        return V;
    }

    public static SolverNC.SolverNCReturn solver_nc_oi_mixed(NetworkStruct sn, SolverOptions options) {
        long tStart = System.nanoTime();
        String oiReason = Solver_nc_oi.nc_oi_refusal(sn);
        if (!oiReason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), oiReason);
        }
        int M = sn.nstations;
        int K = sn.nclasses;
        boolean[] isOpen = new boolean[K];
        double[] Nfull = new double[K];
        int nclosed = 0;
        for (int r = 0; r < K; r++) {
            Nfull[r] = sn.njobs.get(r);
            isOpen[r] = Double.isInfinite(Nfull[r]);
            if (!isOpen[r]) nclosed++;
        }
        int[] closedIdx = new int[nclosed];
        int[] Nc = new int[nclosed];
        int[] dimsC = new int[nclosed];
        int[] strC = new int[nclosed];
        int ncl = 1;
        for (int r = 0, a = 0; r < K; r++) {
            if (!isOpen[r]) {
                closedIdx[a] = r;
                Nc[a] = (int) Math.round(Nfull[r]);
                dimsC[a] = Nc[a] + 1;
                strC[a] = ncl;
                ncl *= dimsC[a];
                a++;
            }
        }
        int[][] cnt = new int[ncl][nclosed];
        for (int k = 0; k < ncl; k++) {
            for (int a = 0; a < nclosed; a++) {
                cnt[k][a] = (k / strC[a]) % dimsC[a];
            }
        }

        // ---- visits normalized to each class's reference station; open lambda
        Matrix V = refVisits(sn);
        double[] lam = new double[K];
        for (int r = 0; r < K; r++) {
            if (isOpen[r]) {
                lam[r] = sn.rates.get((int) sn.refstat.get(r), r);
                if (!Double.isFinite(lam[r]) || lam[r] < 0) {
                    lam[r] = 0;
                }
            }
        }
        double[][] ST = new double[M][K];
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                double v = 1.0 / sn.rates.get(i, r);
                ST[i][r] = Double.isFinite(v) ? v : 0.0;
            }
        }
        double tol = (options != null && options.tol > 0) ? options.tol : Pfqn_oi_mixed.DEFAULT_TOL;

        // ---- station tables over the closed lattice -----------------------------
        double[][] Wt = new double[M][];        // closed-lattice weight table
        double[][][] Ht = new double[M][][];    // (ncl x K) mean weights
        double[][][] St = new double[M][][];    // (ncl x K) in-service weights (OI only)
        int[] kind = new int[M];                // 0 source, 1 INF, 2 OI, 3 BCMP queue
        boolean anyTrunc = false;
        boolean anyUnstable = false;
        boolean[] unstableAt = new boolean[M];
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            if (sn.nodetype.get(ind) == NodeType.Source) {
                kind[ist] = 0;
                Wt[ist] = unit(ncl);
            } else if (s == SchedStrategy.INF) {
                kind[ist] = 1;
                double[] Z = new double[nclosed];
                for (int a = 0; a < nclosed; a++) {
                    Z[a] = V.get(ist, closedIdx[a]) * ST[ist][closedIdx[a]];
                }
                Wt[ist] = delayTable(Z, cnt);
            } else if (s == SchedStrategy.OI || s == SchedStrategy.PAS) {
                kind[ist] = 2;
                double[] w = new double[K];
                for (int r = 0; r < K; r++) {
                    w[r] = isOpen[r] ? lam[r] * V.get(ist, r) : V.get(ist, r);
                }
                ToDoubleFunction<int[]> rate = Solver_nc_oi.rankRate(sn, ist);
                Pfqn_oi_mixed.Result res = Pfqn_oi_mixed.pfqn_oi_mixed(w, Nfull, rate, tol,
                        Pfqn_oi_mixed.DEFAULT_TAUMAX, Pfqn_oi_mixed.DEFAULT_MAXSTATES);
                anyTrunc |= "oi.trunc".equals(res.method);
                if (!res.stable) {
                    anyUnstable = true;
                    unstableAt[ist] = true;
                    Wt[ist] = unit(ncl);
                } else {
                    Wt[ist] = res.W;
                    Ht[ist] = res.H;
                    St[ist] = res.S;
                }
            } else {
                kind[ist] = 3;
                double csrv = sn.nservers.get(ist);
                if (!Double.isFinite(csrv) || csrv <= 0) {
                    csrv = 1;
                }
                double[] D = new double[nclosed];
                for (int a = 0; a < nclosed; a++) {
                    D[a] = V.get(ist, closedIdx[a]) * ST[ist][closedIdx[a]];
                }
                double[] rhoO = new double[K];
                for (int r = 0; r < K; r++) {
                    if (isOpen[r]) {
                        rhoO[r] = lam[r] * V.get(ist, r) * ST[ist][r];
                    }
                }
                double[] Wi = new double[ncl];
                double[][] Hi = new double[ncl][K];
                if (!bcmpMixedTable(D, rhoO, (int) csrv, cnt, closedIdx, Wi, Hi)) {
                    anyUnstable = true;
                    unstableAt[ist] = true;
                    Wt[ist] = unit(ncl);
                } else {
                    Wt[ist] = Wi;
                    Ht[ist] = Hi;
                }
            }
        }

        // ---- network normalizing constant and closed throughputs ---------------
        double[] Gfull = unit(ncl);
        for (int ist = 0; ist < M; ist++) {
            Gfull = conv(Gfull, Wt[ist], cnt, strC, ncl, Nc);
        }
        double G = Gfull[ncl - 1];
        double[] X = new double[K];
        for (int r = 0; r < K; r++) {
            if (isOpen[r]) X[r] = lam[r];
        }
        for (int a = 0; a < nclosed; a++) {
            if (Nc[a] > 0) {
                X[closedIdx[a]] = Gfull[ncl - 1 - strC[a]] / G;
            }
        }

        // ---- per-station means via the complement convolution ------------------
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                TN.set(ist, r, V.get(ist, r) * X[r]);
            }
        }
        for (int ist = 0; ist < M; ist++) {
            if (kind[ist] == 0) {
                continue;
            }
            if (unstableAt[ist]) {
                double tot = 0;
                double[] load = new double[K];
                for (int r = 0; r < K; r++) {
                    load[r] = TN.get(ist, r) * ST[ist][r];
                    tot += load[r];
                }
                for (int r = 0; r < K; r++) {
                    if (isOpen[r] && TN.get(ist, r) > 0) {
                        QN.set(ist, r, Double.POSITIVE_INFINITY);
                    }
                    if (tot > 0) {
                        UN.set(ist, r, load[r] / tot);
                    }
                }
                continue;
            }
            if (kind[ist] == 1) {
                for (int r = 0; r < K; r++) {
                    double q = TN.get(ist, r) * ST[ist][r];
                    QN.set(ist, r, q);
                    UN.set(ist, r, q);
                }
                continue;
            }
            double[] Gm = unit(ncl);
            for (int j = 0; j < M; j++) {
                if (j != ist) {
                    Gm = conv(Gm, Wt[j], cnt, strC, ncl, Nc);
                }
            }
            double csrv = sn.nservers.get(ist);
            if (!Double.isFinite(csrv) || csrv <= 0) {
                csrv = 1;
            }
            for (int r = 0; r < K; r++) {
                double q = 0;
                double u = 0;
                for (int k = 0; k < ncl; k++) {
                    double gflip = Gm[ncl - 1 - k];   // G_{-i}(N - c)
                    q += Ht[ist][k][r] * gflip;
                    if (kind[ist] == 2) {
                        u += St[ist][k][r] * gflip;
                    }
                }
                QN.set(ist, r, q / G);
                if (kind[ist] == 2) {
                    UN.set(ist, r, u / G / csrv);
                } else {
                    UN.set(ist, r, TN.get(ist, r) * ST[ist][r] / csrv);
                }
            }
        }
        Matrix RN = new Matrix(M, K);
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                if (TN.get(ist, r) > 0) {
                    RN.set(ist, r, QN.get(ist, r) / TN.get(ist, r));
                }
            }
        }
        Matrix XN = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            XN.set(r, X[r]);
        }
        double lG = anyUnstable ? Double.POSITIVE_INFINITY : Math.log(G);
        double runtime = (System.nanoTime() - tStart) / 1.0e9;
        SolverNC.SolverNCReturn ret = new SolverNC.SolverNCReturn(QN, UN, RN, TN, sn.nchains, XN, lG,
                RN.copy(), 1, runtime, anyTrunc ? "oi.trunc" : "oi");
        ret.runtime = runtime;
        return ret;
    }

    // ==========================================================================

    private static double[] unit(int ncl) {
        double[] u = new double[ncl];
        u[0] = 1.0;
        return u;
    }

    private static double[] delayTable(double[] Z, int[][] cnt) {
        int ncl = cnt.length;
        double[] W = new double[ncl];
        for (int k = 0; k < ncl; k++) {
            int[] c = cnt[k];
            boolean ok = true;
            double lw = 0;
            for (int a = 0; a < c.length; a++) {
                if (c[a] > 0) {
                    if (!(Z[a] > 0)) {
                        ok = false;
                        break;
                    }
                    lw += c[a] * Math.log(Z[a]) - Gamma.logGamma(c[a] + 1);
                }
            }
            if (ok) {
                W[k] = Math.exp(lw);
            }
        }
        return W;
    }

    /**
     * Closed-lattice table of a c-server BCMP queue carrying open load rhoO.
     * Writes W and H (zero on entry); false when the open load saturates it.
     */
    private static boolean bcmpMixedTable(double[] D, double[] rhoO, int csrv, int[][] cnt, int[] closedIdx,
                                          double[] W, double[][] H) {
        int ncl = cnt.length;
        int K = rhoO.length;
        double ro = 0;
        for (double v : rhoO) {
            ro += v;
        }
        if (!(ro < csrv)) {
            return false;
        }
        for (int k = 0; k < ncl; k++) {
            int[] c = cnt[k];
            int n = 0;
            boolean skip = false;
            for (int a = 0; a < c.length; a++) {
                n += c[a];
                if (c[a] > 0 && D[a] <= 0) {
                    skip = true;
                }
            }
            if (skip) {
                continue;
            }
            double logb = Gamma.logGamma(n + 1);
            for (int a = 0; a < c.length; a++) {
                if (c[a] > 0) {
                    logb += c[a] * Math.log(D[a]) - Gamma.logGamma(c[a] + 1);
                }
            }
            for (int j = 1; j <= n; j++) {
                logb -= Math.log(Math.min(j, csrv));
            }
            // series over the open total kk:
            // t_kk = C(n+kk,kk) ro^kk / prod_{j=n+1}^{n+kk} min(j,csrv)
            double s0 = 1;
            double s1 = 0;
            double t = 1;
            int kk = 0;
            if (ro > 0) {
                while (true) {
                    t = t * (n + kk + 1) / (kk + 1) * ro / Math.min(n + kk + 1, csrv);
                    kk = kk + 1;
                    s0 += t;
                    s1 += kk * t;
                    if (kk > csrv && t < 1e-17 * s0 && kk * t < 1e-17 * Math.max(s1, Double.MIN_NORMAL)) {
                        break;
                    }
                }
            }
            double base = Math.exp(logb);
            W[k] = base * s0;
            for (int a = 0; a < c.length; a++) {
                H[k][closedIdx[a]] = c[a] * W[k];
            }
            if (ro > 0) {
                for (int r = 0; r < K; r++) {
                    if (rhoO[r] > 0) {
                        H[k][r] += base * s1 * rhoO[r] / ro;
                    }
                }
            }
        }
        return true;
    }

    /** Lattice convolution Cv(m) = sum_{0&lt;=a&lt;=m} Av(a) Bv(m-a) over the closed box. */
    private static double[] conv(double[] Av, double[] Bv, int[][] cnt, int[] strC, int ncl, int[] Nc) {
        double[] Cv = new double[ncl];
        int nc = Nc.length;
        for (int i = 0; i < ncl; i++) {
            if (Av[i] == 0) {
                continue;
            }
            for (int j = 0; j < ncl; j++) {
                if (Bv[j] == 0) {
                    continue;
                }
                boolean ok = true;
                int idx = 0;
                for (int a = 0; a < nc; a++) {
                    int m = cnt[i][a] + cnt[j][a];
                    if (m > Nc[a]) {
                        ok = false;
                        break;
                    }
                    idx += m * strC[a];
                }
                if (ok) {
                    Cv[idx] += Av[i] * Bv[j];
                }
            }
        }
        return Cv;
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.nc.handlers;

import jline.api.pfqn.nc.Pfqn_oi_mixed;
import jline.api.pfqn.nc.Pfqn_oi_open;
import jline.api.qsys.Qsys_oi_loss;
import jline.api.sn.SnIsOiLoss;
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
 * Exact analysis of an OPEN queueing network that mixes order-independent (OI)
 * stations with BCMP product-form stations. Shared by SolverNC
 * ({@link Solver_nc_oi}) and SolverMVA (MVARunner), since an open product-form
 * network decomposes station by station and both solvers would otherwise
 * carry the same code under two names.
 *
 * <p>Port of {@code matlab/src/solvers/NC/solver_oi_open_analyzer.m}. An OI
 * queue is quasi-reversible (Berezner, Kriel, Krzesinski 1995), so with Poisson
 * arrivals and Markov routing the joint law is the product of the isolated
 * station marginals, each fed by its traffic-equation load
 * lambda_ir = lambda_r * V(i,r):
 * <ul>
 * <li>OI station: {@link Pfqn_oi_open}, exact (saturation recursion) or
 * {@code oi.trunc};</li>
 * <li>INF: Poisson, Q_ir = lambda_ir / rate_ir;</li>
 * <li>c-server PS / LCFS-PR / class-independent-rate FCFS / SIRO: the
 * load-dependent BCMP station with capacity min(k,c), i.e. the Erlang-C total
 * queue length split in proportion to the class loads rho_ir.</li>
 * </ul>
 * An unstable station follows the getAvg instability convention (open-class
 * QN/RN Inf, UN split to a station total of 1, TN untouched). OI stations are
 * exempt from getAvg's own rho test, which reads sn.rates, the single-job rate
 * mu([r]) of an OI station, so the decision is taken here from the OI rate.
 * The isolated OI loss queue ({@link SnIsOiLoss}) is answered by
 * {@link Qsys_oi_loss}, route {@code oi.loss}.
 */
public final class Solver_oi_open_analyzer {
    private Solver_oi_open_analyzer() {}

    public static SolverNC.SolverNCReturn solver_oi_open_analyzer(NetworkStruct sn, SolverOptions options) {
        long tStart = System.nanoTime();
        int M = sn.nstations;
        int K = sn.nclasses;
        for (int r = 0; r < K; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                        "solver_oi_open_analyzer serves open networks only.");
            }
        }
        String oiReason = Solver_nc_oi.nc_oi_refusal(sn);
        if (!oiReason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), oiReason);
        }
        int qist = SnIsOiLoss.queueStation(sn);
        if (qist >= 0) {
            return oiLossStation(sn, qist, tStart);
        }

        // ---- per-class arrival rate and station traffic lambda_ir ------------
        Oi_open_traffic.Result traffic = Oi_open_traffic.oi_open_traffic(sn);
        double[] lam = traffic.lam;
        Matrix Lst = traffic.L;
        double tol = (options != null && options.tol > 0) ? options.tol : Pfqn_oi_mixed.DEFAULT_TOL;

        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        double lG = 0;
        boolean anyTrunc = false;
        boolean anyUnstable = false;
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            double[] L = new double[K];
            for (int r = 0; r < K; r++) {
                L[r] = Lst.get(ist, r);
                TN.set(ist, r, L[r]);
            }
            if (sn.nodetype.get(ind) == NodeType.Source) {
                continue;
            }
            double sv = sn.nservers.get(ist);
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            if (s == SchedStrategy.OI || s == SchedStrategy.PAS) {
                ToDoubleFunction<int[]> rate = Solver_nc_oi.rankRate(sn, ist);
                Pfqn_oi_open.Result res = Pfqn_oi_open.pfqn_oi_open(L, rate, tol,
                        Pfqn_oi_mixed.DEFAULT_TAUMAX, Pfqn_oi_mixed.DEFAULT_MAXSTATES);
                anyTrunc |= "oi.trunc".equals(res.method);
                if (!Double.isFinite(sv) || sv <= 0) {
                    sv = 1;
                }
                if (res.stable) {
                    for (int r = 0; r < K; r++) {
                        QN.set(ist, r, res.Q[r]);
                        UN.set(ist, r, res.Usir[r] / sv);
                    }
                    lG -= Math.log(res.P0);
                } else {
                    anyUnstable = true;
                    unstableRow(QN, UN, ist, L);
                }
            } else if (s == SchedStrategy.INF) {
                for (int r = 0; r < K; r++) {
                    double rho = L[r] / sn.rates.get(ist, r);
                    if (!Double.isFinite(rho)) {
                        rho = 0;
                    }
                    QN.set(ist, r, rho);
                    UN.set(ist, r, rho);
                    lG += rho;
                }
            } else {
                // c-server BCMP station; class-independent FCFS/SIRO already gated.
                double[] rho = new double[K];
                double a = 0;
                for (int r = 0; r < K; r++) {
                    rho[r] = L[r] / sn.rates.get(ist, r);
                    if (!Double.isFinite(rho[r]) || L[r] <= 0) {
                        rho[r] = 0;
                    }
                    a += rho[r];
                }
                if (!Double.isFinite(sv) || sv <= 0) {
                    sv = 1;
                }
                if (a >= sv) {
                    anyUnstable = true;
                    unstableRow(QN, UN, ist, rho);
                    continue;
                }
                double[] lp = erlangCLen(a, (int) sv);
                for (int r = 0; r < K; r++) {
                    if (a > 0) {
                        QN.set(ist, r, lp[0] * rho[r] / a);
                    }
                    UN.set(ist, r, rho[r] / sv);
                }
                lG -= Math.log(lp[1]);
            }
        }
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                if (TN.get(ist, r) > 0) {
                    RN.set(ist, r, QN.get(ist, r) / TN.get(ist, r));
                }
            }
        }
        if (anyUnstable) {
            lG = Double.POSITIVE_INFINITY;
        }
        Matrix XN = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            XN.set(r, lam[r]);
        }
        double runtime = (System.nanoTime() - tStart) / 1.0e9;
        SolverNC.SolverNCReturn ret = new SolverNC.SolverNCReturn(QN, UN, RN, TN, sn.nchains, XN, lG,
                RN.copy(), 1, runtime, anyTrunc ? "oi.trunc" : "oi");
        ret.runtime = runtime;
        return ret;
    }

    /**
     * Isolated OI loss queue ({@link SnIsOiLoss}): {@link Qsys_oi_loss} on the
     * station, offered traffic at the Source row, carried traffic at the queue
     * (the M/M/1/K convention of SolverNC's mm1k.loss branch).
     */
    private static SolverNC.SolverNCReturn oiLossStation(NetworkStruct sn, int qist, long tStart) {
        int M = sn.nstations;
        int K = sn.nclasses;
        int src = -1;
        for (int ind = 0; ind < sn.nodetype.size(); ind++) {
            if (sn.nodetype.get(ind) == NodeType.Source) {
                src = (int) sn.nodeToStation.get(ind);
            }
        }
        double[] lam = new double[K];
        double[] Kr = new double[K];
        for (int r = 0; r < K; r++) {
            lam[r] = sn.rates.get(src, r);
            if (!Double.isFinite(lam[r]) || lam[r] < 0) {
                lam[r] = 0;
            }
            double kr = sn.classcap.get(qist, r);
            Kr[r] = SnIsOiLoss.isFiniteCap(kr) ? kr : Double.POSITIVE_INFINITY;
        }
        double cap = sn.cap.get(qist);
        double Ktot = SnIsOiLoss.isFiniteCap(cap) ? cap : Double.POSITIVE_INFINITY;
        Qsys_oi_loss.Result res = Qsys_oi_loss.qsys_oi_loss(lam, Solver_nc_oi.rankRate(sn, qist), Ktot, Kr);
        double sv = sn.nservers.get(qist);
        if (!Double.isFinite(sv) || sv <= 0) {
            sv = 1;
        }
        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        Matrix XN = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            QN.set(qist, r, res.Q[r]);
            UN.set(qist, r, res.Usir[r] / sv);
            TN.set(qist, r, res.Xadm[r]);
            TN.set(src, r, lam[r]);
            if (res.Xadm[r] > 0) {
                RN.set(qist, r, res.Q[r] / res.Xadm[r]);
            }
            XN.set(r, res.Xadm[r]);
        }
        double runtime = (System.nanoTime() - tStart) / 1.0e9;
        SolverNC.SolverNCReturn ret = new SolverNC.SolverNCReturn(QN, UN, RN, TN, sn.nchains, XN,
                -Math.log(res.P0), RN.copy(), 1, runtime, "oi.loss");
        ret.runtime = runtime;
        return ret;
    }

    /**
     * getAvg instability convention: Inf queue length for the offered classes,
     * utilization split to a station total of 1.
     */
    static void unstableRow(Matrix QN, Matrix UN, int ist, double[] load) {
        double tot = 0;
        for (double v : load) {
            tot += v;
        }
        for (int r = 0; r < load.length; r++) {
            QN.set(ist, r, load[r] > 0 ? Double.POSITIVE_INFINITY : 0.0);
            UN.set(ist, r, tot > 0 ? load[r] / tot : 0.0);
        }
    }

    /** Mean number in an M/M/c queue with offered load a &lt; c, and P(empty): {Ltot, P0}. */
    static double[] erlangCLen(double a, int c) {
        if (a == 0) {
            return new double[]{0.0, 1.0};
        }
        double la = Math.log(Math.max(a, Double.MIN_NORMAL));
        double[] logterms = new double[c];
        double mx = Double.NEGATIVE_INFINITY;
        for (int k = 0; k < c; k++) {
            logterms[k] = k * la - Gamma.logGamma(k + 1);
            mx = Math.max(mx, logterms[k]);
        }
        double lastlog = c * la - Gamma.logGamma(c + 1) - Math.log(1 - a / c);
        mx = Math.max(mx, lastlog);
        double S = 0;
        for (int k = 0; k < c; k++) {
            S += Math.exp(logterms[k] - mx);
        }
        S += Math.exp(lastlog - mx);
        double P0 = Math.exp(-mx) / S;
        double PC = Math.exp(lastlog - mx) / S;     // Erlang-C probability of waiting
        double Ltot = a + PC * (a / c) / (1 - a / c);
        return new double[]{Ltot, P0};
    }
}

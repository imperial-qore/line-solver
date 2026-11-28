/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.nc.handlers;

import jline.GlobalConstants;
import jline.api.mam.Map_cdf;
import jline.api.mam.Map_mean;
import jline.api.pfqn.nc.Pfqn_oi_mixed;
import jline.api.pfqn.nc.Pfqn_oi_respt;
import jline.api.sn.SnIsOiLoss;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.special.Gamma;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/**
 * Per-visit response-time distributions of an OPEN network of
 * order-independent (OI) and BCMP stations, the getCdfRespT route of SolverNC
 * for the models {@link Solver_oi_open_analyzer} solves.
 *
 * <p>Port of {@code matlab/src/solvers/NC/solver_oi_open_cdfrespt.m}. Every
 * station is quasi-reversible, so in an open network it sees Poisson traffic
 * of rate lambda_ir and its sojourn-time law is that of the isolated station:
 * <ul>
 * <li>OI station whose rate is a NESTED collaborative pool: the phase-type law
 * of {@link Pfqn_oi_respt} (Gardner, Righter 2020, Thm 4.5);</li>
 * <li>INF: the service law;</li>
 * <li>c-server FCFS with a class-independent exponential rate mu: the M/M/c
 * sojourn, Exp(mu) plus an Erlang-C-weighted Exp(c*mu - lambda).</li>
 * </ul>
 * Anything else is refused by name ({@code LINE:unsupported:Analysis}).
 *
 * <p>The result is indexed [station][class], each entry a (100 x 2) matrix of
 * [F(t) t] on a common logarithmic grid spanning two decades below to one above
 * the largest mean sojourn, the layout of SolverNC.getCdfRespT on closed FCFS
 * networks; Source rows and classes with no traffic at a station are null.
 */
public final class Solver_oi_open_cdfrespt {
    private Solver_oi_open_cdfrespt() {}

    /**
     * Poisson tail-mass tolerance handed to Map_cdf: these laws are exact, so the
     * CDF is evaluated to GlobalConstants.Zero rather than to Map_cdf's 1e-12
     * default (MATLAB map_cdf uses a direct matrix exponential).
     */
    static final double CDF_TOL = GlobalConstants.Zero;

    public static List<List<Matrix>> solver_oi_open_cdfrespt(NetworkStruct sn, SolverOptions options) {
        int M = sn.nstations;
        int K = sn.nclasses;
        for (int r = 0; r < K; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                        "solver_oi_open_cdfrespt serves open networks only.");
            }
        }
        String oiReason = Solver_nc_oi.nc_oi_refusal(sn);
        if (!oiReason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), oiReason);
        }
        if (SnIsOiLoss.snIsOiLoss(sn)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                    "getCdfRespT has no exact law for the order-independent LOSS queue; use SolverCTMC or SolverLDES.");
        }
        double tol = (options != null && options.tol > 0) ? options.tol : Pfqn_oi_mixed.DEFAULT_TOL;
        Matrix L = Oi_open_traffic.oi_open_traffic(sn).L;
        MatrixCell[][] laws = new MatrixCell[M][K];
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (sn.nodetype.get(ind) == NodeType.Source) {
                continue;
            }
            String name = sn.nodenames.get(ind);
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            double[] Li = new double[K];
            for (int r = 0; r < K; r++) {
                Li[r] = L.get(ist, r);
            }
            if (s == SchedStrategy.OI || s == SchedStrategy.PAS) {
                Pfqn_oi_respt.Result res = Pfqn_oi_respt.pfqn_oi_respt(Li, Solver_nc_oi.rankRate(sn, ist), tol,
                        Pfqn_oi_mixed.DEFAULT_TAUMAX, Pfqn_oi_mixed.DEFAULT_MAXSTATES);
                if (!res.ok) {
                    String msg;
                    if ("unstable".equals(res.why)) {
                        msg = String.format("station '%s' is unstable, so it has no stationary response time.", name);
                    } else if ("not support-only".equals(res.why)) {
                        msg = String.format("the rate of OI station '%s' depends on how many jobs of a class are present; "
                                + "the exact response-time law (Gardner, Righter 2020) needs a collaborative server pool, "
                                + "whose rate depends only on which classes are present.", name);
                    } else if ("not nested".equals(res.why)) {
                        msg = String.format("two classes at OI station '%s' share some but not all servers; the exact "
                                + "response-time law (Gardner, Righter 2020) needs a NESTED compatibility structure.", name);
                    } else if ("not a pool".equals(res.why)) {
                        msg = String.format("the rate of OI station '%s' is not the rate of a nested collaborative server "
                                + "pool, which the exact response-time law (Gardner, Righter 2020) requires.", name);
                    } else {
                        msg = String.format("OI station '%s' has more than 16 classes with traffic.", name);
                    }
                    throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                            "getCdfRespT: " + msg + " Use SolverCTMC, SolverSSA or SolverLDES for this model.");
                }
                for (int r = 0; r < K; r++) {
                    if (Li[r] > 0) {
                        laws[ist][r] = res.PH[r];
                    }
                }
            } else if (s == SchedStrategy.INF) {
                Map<JobClass, MatrixCell> stProc = sn.proc.get(sn.stations.get(ist));
                for (int r = 0; r < K; r++) {
                    if (Li[r] > 0) {
                        laws[ist][r] = stProc.get(sn.jobclasses.get(r));
                    }
                }
            } else if (s == SchedStrategy.FCFS) {
                double a = 0;
                for (int r = 0; r < K; r++) {
                    double rho = Li[r] / sn.rates.get(ist, r);
                    if (!Double.isFinite(rho) || Li[r] <= 0) {
                        rho = 0;
                    }
                    a += rho;
                }
                double cd = sn.nservers.get(ist);
                if (!Double.isFinite(cd) || cd <= 0) {
                    cd = 1;
                }
                int c = (int) cd;
                if (a >= c) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), String.format(
                            "getCdfRespT: station '%s' is unstable, so it has no stationary response time.", name));
                }
                int rfirst = -1;
                for (int r = 0; r < K; r++) {
                    if (Li[r] > 0) {
                        rfirst = r;
                        break;
                    }
                }
                if (rfirst < 0) {
                    continue;
                }
                double mu = sn.rates.get(ist, rfirst);  // class-independent, gated by nc_oi_refusal
                double PC = erlangC(a, c);
                Matrix D0 = new Matrix(2, 2);
                D0.set(0, 0, -(c * mu - a * mu));
                D0.set(0, 1, c * mu - a * mu);
                D0.set(1, 1, -mu);
                double[] alpha = new double[]{PC, 1 - PC};
                Matrix D1 = new Matrix(2, 2);
                for (int i = 0; i < 2; i++) {
                    double ex = -(D0.get(i, 0) + D0.get(i, 1));
                    for (int j = 0; j < 2; j++) {
                        D1.set(i, j, ex * alpha[j]);
                    }
                }
                MatrixCell law = new MatrixCell(D0, D1);
                for (int r = 0; r < K; r++) {
                    if (Li[r] > 0) {
                        laws[ist][r] = law;
                    }
                }
            } else {
                throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), String.format(
                        "getCdfRespT on an open order-independent network supports OI, INF and FCFS stations; "
                                + "station '%s' is %s. Use SolverCTMC, SolverSSA or SolverLDES for this model.",
                        name, SchedStrategy.toText(s)));
            }
        }
        // common grid around the largest mean sojourn
        double Tm = 0;
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                if (laws[ist][r] != null) {
                    Tm = Math.max(Tm, Map_mean.map_mean(laws[ist][r]));
                }
            }
        }
        List<List<Matrix>> RD = new ArrayList<List<Matrix>>();
        for (int ist = 0; ist < M; ist++) {
            List<Matrix> row = new ArrayList<Matrix>();
            for (int r = 0; r < K; r++) {
                row.add(null);
            }
            RD.add(row);
        }
        if (Tm <= 0) {
            return RD;
        }
        double[] tset = new double[100];
        double lo = Math.log10(Tm) - 2.0;
        for (int i = 0; i < 100; i++) {
            tset[i] = Math.pow(10, lo + 3.0 * i / 99.0);
        }
        Matrix points = new Matrix(1, tset.length);
        for (int t = 0; t < tset.length; t++) {
            points.set(0, t, tset[t]);
        }
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                if (laws[ist][r] != null) {
                    Matrix F = Map_cdf.map_cdf(laws[ist][r], points, CDF_TOL);
                    Matrix cdf = new Matrix(tset.length, 2);
                    for (int t = 0; t < tset.length; t++) {
                        cdf.set(t, 0, F.get(0, t));
                        cdf.set(t, 1, tset[t]);
                    }
                    RD.get(ist).set(r, cdf);
                }
            }
        }
        return RD;
    }

    /** Erlang-C probability of waiting in an M/M/c queue with offered load a &lt; c. */
    static double erlangC(double a, int c) {
        if (a <= 0) {
            return 0;
        }
        double la = Math.log(a);
        double mx = Double.NEGATIVE_INFINITY;
        double[] logterms = new double[c];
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
        return Math.exp(lastlog - mx) / (S + Math.exp(lastlog - mx));
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.nc.handlers;

import jline.GlobalConstants;
import jline.api.mam.Map_cdf;
import jline.api.mam.Map_mean;
import jline.api.mam.Map_pie;
import jline.api.qsys.QsysMg1PsResult;
import jline.api.qsys.QsysMmapGk1LcfsprResult;
import jline.api.qsys.Qsys_mg1_ps;
import jline.api.qsys.Qsys_mmapgk1;
import jline.api.qsys.Qsys_mmapgk1_lcfspr;
import jline.api.sn.SnIsOiLoss;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.List;

/**
 * Per-visit response-time distributions of an OPEN product-form (BCMP / Jackson)
 * network with no order-independent station, the getCdfRespT route of SolverNC for
 * all-open models that {@code nc_is_oi_model} does not claim.
 *
 * <p>Port of {@code matlab/src/solvers/NC/solver_nc_open_cdfrespt.m}. In an open
 * product-form network an arriving job sees the time-average state (the open
 * arrival theorem), with or without feedback; and on a route that never returns to
 * a station, the arrivals after a tagged job are a Poisson stream independent of the
 * state it found, so the station is the isolated queue fed by Poisson traffic.
 * <ul>
 * <li>FCFS, c servers, one exponential rate for every class: the M/M/c sojourn, at
 * every visit, feedback included;</li>
 * <li>INF: the class's own phase-type service law;</li>
 * <li>PS, one server, no feedback: the M/PH/1-PS law of {@link Qsys_mg1_ps} with the
 * class's own block as tagAlpha;</li>
 * <li>LCFS-PR, one server, no feedback: the per-class sojourn of the MMAP[K]/G[K]/1
 * LCFS-PR queue fed by K independent Poisson streams, {@link Qsys_mmapgk1_lcfspr}.</li>
 * </ul>
 * A fed-back PS or LCFS-PR station and anything outside product form are refused by
 * name. The result is [station][class], each a (100 x 2) matrix [F(t) t] on a common
 * logarithmic grid from two decades below the largest mean sojourn Tm up to the
 * first of 10*Tm, ..., 1e4*Tm by which every law holds 1 - FineTol.
 */
public final class Solver_nc_open_cdfrespt {
    private Solver_nc_open_cdfrespt() {}

    private static final String USE =
            " Use SolverMAM (single queue), SolverFluid, SolverLDES or SolverJMT for this model.";

    /** A law tabulated by evaluation, t -> F(t). */
    private interface Tab {
        double[] eval(double[] t);
    }

    public static List<List<Matrix>> solver_nc_open_cdfrespt(NetworkStruct sn, SolverOptions options) {
        final int M = sn.nstations;
        final int K = sn.nclasses;
        for (int r = 0; r < K; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                        "solver_nc_open_cdfrespt serves open networks only.");
            }
        }
        if (sn.nodetype != null && sn.nodetype.contains(NodeType.Fork)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getCdfRespT has no exact per-visit law for an open fork-join network." + USE);
        }
        if ((sn.lldscaling != null && !sn.lldscaling.isEmpty())
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty())) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getCdfRespT on an open network reads no load-, class- or joint-dependent rate." + USE);
        }
        // the exogenous streams must be Poisson for the network to be product form
        for (int r = 0; r < K; r++) {
            int ref = (int) sn.refstat.get(r);
            if (sn.nodetype.get((int) sn.stationToNode.get(ref)) != NodeType.Source || !(sn.rates.get(ref, r) > 0)) {
                continue;
            }
            MatrixCell p = proc(sn, ref, r);
            if (p == null || p.get(0).getNumRows() != 1) {
                throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                        "getCdfRespT on an open network needs Poisson arrivals; class '%s' arrives as a "
                                + "non-exponential process, which breaks the product form.%s",
                        sn.classnames.get(r), USE));
            }
        }

        final Matrix L = traffic(sn);
        final boolean[] fb = feedback(sn);
        final MatrixCell[][] laws = new MatrixCell[M][K];
        final Tab[][] tabs = new Tab[M][K];
        final double[][] means = new double[M][K];
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (sn.nodetype.get(ind) == NodeType.Source) {
                continue;
            }
            String name = sn.nodenames.get(ind);
            List<Integer> rpos = new ArrayList<Integer>();
            for (int r = 0; r < K; r++) {
                if (L.get(ist, r) > 0) rpos.add(r);
            }
            if (rpos.isEmpty()) {
                continue;
            }
            boolean finite = SnIsOiLoss.isFiniteCap(sn.cap.get(ist));
            for (int r : rpos) {
                finite |= SnIsOiLoss.isFiniteCap(sn.classcap.get(ist, r));
            }
            if (finite) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                        "getCdfRespT: station '%s' has a finite buffer, which drops or blocks jobs and breaks the "
                                + "product form.%s", name, USE));
            }
            double c = sn.nservers.get(ist);
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            if (s == SchedStrategy.INF) {
                for (int r : rpos) {
                    needPh(sn, ist, r, name);
                    laws[ist][r] = proc(sn, ist, r);
                    means[ist][r] = Map_mean.map_mean(laws[ist][r]);
                }
            } else if (s == SchedStrategy.FCFS) {
                double mumin = Double.POSITIVE_INFINITY;
                double mumax = 0;
                for (int r : rpos) {
                    MatrixCell p = proc(sn, ist, r);
                    if (p == null || p.get(0).getNumRows() != 1) {
                        throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                                "getCdfRespT: FCFS station '%s' serves class '%s' with a non-exponential law, which "
                                        + "breaks the product form.%s", name, sn.classnames.get(r), USE));
                    }
                    mumin = Math.min(mumin, sn.rates.get(ist, r));
                    mumax = Math.max(mumax, sn.rates.get(ist, r));
                }
                if (mumax - mumin > 1e-9 * mumax) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "getCdfRespT: FCFS station '%s' has class-dependent service rates, which break the "
                                    + "product form.%s", name, USE));
                }
                double mu = sn.rates.get(ist, rpos.get(0));
                if (!Double.isFinite(c) || c <= 0) {
                    c = 1;
                }
                int ci = (int) Math.round(c);
                double lsum = 0;
                for (int r : rpos) lsum += L.get(ist, r);
                double a = lsum / mu;
                if (a >= ci) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), String.format(
                            "getCdfRespT: station '%s' is unstable, so it has no stationary response time.", name));
                }
                double PC = Solver_oi_open_cdfrespt.erlangC(a, ci);
                Matrix D0 = new Matrix(2, 2);
                D0.set(0, 0, -(ci * mu - a * mu));
                D0.set(0, 1, ci * mu - a * mu);
                D0.set(1, 1, -mu);
                double[] alpha = new double[]{PC, 1 - PC};
                Matrix D1 = new Matrix(2, 2);
                for (int i = 0; i < 2; i++) {
                    double ex = -(D0.get(i, 0) + D0.get(i, 1));
                    for (int j = 0; j < 2; j++) D1.set(i, j, ex * alpha[j]);
                }
                MatrixCell law = new MatrixCell(D0, D1);
                for (int r : rpos) {
                    laws[ist][r] = law;
                    means[ist][r] = Map_mean.map_mean(law);
                }
            } else if (s == SchedStrategy.PS || s == SchedStrategy.LCFSPR) {
                String disc = SchedStrategy.toText(s);
                if (c != 1) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "getCdfRespT: %s station '%s' has %d servers; the exact sojourn law is known for a single "
                                    + "server only.%s", disc, name, (int) c, USE));
                }
                if (fb[ist]) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "getCdfRespT: jobs can return to %s station '%s'; its sojourn depends on the arrivals "
                                    + "after the tagged job, which feedback makes correlated with the state it found, so "
                                    + "no exact law is known.%s", disc, name, USE));
                }
                double lam = 0;
                double rho = 0;
                for (int r : rpos) {
                    needPh(sn, ist, r, name);
                    lam += L.get(ist, r);
                    rho += L.get(ist, r) * Map_mean.map_mean(proc(sn, ist, r));
                }
                if (rho >= 1) {
                    throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), String.format(
                            "getCdfRespT: station '%s' is unstable, so it has no stationary response time.", name));
                }
                for (int r : rpos) {
                    means[ist][r] = Map_mean.map_mean(proc(sn, ist, r)) / (1 - rho);
                }
                if (s == SchedStrategy.PS) {
                    // one M/PH/1-PS queue whose requirement is the traffic mix
                    int n = 0;
                    int[] off = new int[K];
                    for (int r : rpos) {
                        off[r] = n;
                        n += proc(sn, ist, r).get(0).getNumRows();
                    }
                    final double[] alpha = new double[n];
                    final double[][] T = new double[n][n];
                    for (int r : rpos) {
                        MatrixCell p = proc(sn, ist, r);
                        Matrix pie = Map_pie.map_pie(p);
                        int nk = p.get(0).getNumRows();
                        for (int i = 0; i < nk; i++) {
                            alpha[off[r] + i] = (L.get(ist, r) / lam) * pie.get(i);
                            for (int j = 0; j < nk; j++) T[off[r] + i][off[r] + j] = p.get(0).get(i, j);
                        }
                    }
                    final double lamf = lam;
                    for (int r : rpos) {
                        MatrixCell p = proc(sn, ist, r);
                        Matrix pie = Map_pie.map_pie(p);
                        final double[] tag = new double[n];
                        for (int i = 0; i < p.get(0).getNumRows(); i++) tag[off[r] + i] = pie.get(i);
                        tabs[ist][r] = new Tab() {
                            public double[] eval(double[] t) {
                                QsysMg1PsResult res = Qsys_mg1_ps.qsys_mg1_ps(lamf, alpha, T, null, null, t, 41, tag);
                                return res.cdfUncond;
                            }
                        };
                    }
                } else {
                    // MMAP[K]/G[K]/1 LCFS-PR with K independent Poisson streams
                    final MatrixCell D = new MatrixCell();
                    D.set(0, Matrix.singleton(-lam));
                    D.set(1, Matrix.singleton(lam));
                    final List<Object> svc = new ArrayList<Object>();
                    for (int j = 0; j < rpos.size(); j++) {
                        D.set(2 + j, Matrix.singleton(L.get(ist, rpos.get(j))));
                        svc.add(proc(sn, ist, rpos.get(j)));
                    }
                    for (int j = 0; j < rpos.size(); j++) {
                        final int jj = j;
                        tabs[ist][rpos.get(j)] = new Tab() {
                            public double[] eval(double[] t) {
                                Matrix w = new Matrix(1, t.length);
                                for (int i = 0; i < t.length; i++) w.set(0, i, t[i]);
                                QsysMmapGk1LcfsprResult res = Qsys_mmapgk1_lcfspr.qsys_mmapgk1_lcfspr(D, svc, -1, w,
                                        Qsys_mmapgk1.DEFAULT_QUAD_NODES, 1e-12);
                                double[] F = new double[t.length];
                                for (int i = 0; i < t.length; i++) F[i] = res.getRespCDF().get(jj, i);
                                return F;
                            }
                        };
                    }
                }
            } else {
                throw new LineUnsupportedException(ErrorId.unsupported("Scheduling"), String.format(
                        "getCdfRespT on an open network supports FCFS, INF, PS and LCFS-PR stations; station '%s' is "
                                + "%s, whose per-visit sojourn law is not known in product form.%s",
                        name, SchedStrategy.toText(s), USE));
            }
        }

        List<List<Matrix>> RD = new ArrayList<List<Matrix>>();
        for (int ist = 0; ist < M; ist++) {
            List<Matrix> row = new ArrayList<Matrix>();
            for (int r = 0; r < K; r++) row.add(null);
            RD.add(row);
        }
        double Tm = 0;
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) Tm = Math.max(Tm, means[ist][r]);
        }
        if (!(Tm > 0)) {
            return RD;
        }
        // The top of the grid is the first decade above Tm by which EVERY law holds
        // 1 - FineTol: a slow service phase gives a PS or LCFS-PR sojourn a tail far
        // beyond ten means.
        double[] tend = new double[4];
        double[] Fend = new double[4];
        for (int j = 0; j < 4; j++) {
            tend[j] = Tm * Math.pow(10, j + 1);
            Fend[j] = 1.0;
        }
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                double[] Fe = evalLaw(laws[ist][r], tabs[ist][r], tend);
                if (Fe == null) continue;
                for (int j = 0; j < 4; j++) Fend[j] = Math.min(Fend[j], Fe[j]);
            }
        }
        int iend = -1;
        for (int j = 0; j < 4; j++) {
            if (1 - Fend[j] <= GlobalConstants.FineTol) { iend = j; break; }
        }
        if (iend < 0) {
            iend = 3;
            InputOutput.line_warning(InputOutput.mfilename(new Object()), String.format(
                    "The response time CDFs hold only %.6f of their mass on the computed support.", Fend[3]));
        }
        double[] tset = new double[100];
        double lo = Math.log10(Tm) - 2.0;
        double hi = Math.log10(tend[iend]);
        for (int i = 0; i < 100; i++) tset[i] = Math.pow(10, lo + (hi - lo) * i / 99.0);
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                double[] F = evalLaw(laws[ist][r], tabs[ist][r], tset);
                if (F == null) continue;
                Matrix cdf = new Matrix(tset.length, 2);
                for (int t = 0; t < tset.length; t++) {
                    cdf.set(t, 0, F[t]);
                    cdf.set(t, 1, tset[t]);
                }
                RD.get(ist).set(r, cdf);
            }
        }
        return RD;
    }

    private static double[] evalLaw(MatrixCell law, Tab tab, double[] t) {
        if (law != null) {
            Matrix points = new Matrix(1, t.length);
            for (int i = 0; i < t.length; i++) points.set(0, i, t[i]);
            Matrix F = Map_cdf.map_cdf(law, points, Solver_oi_open_cdfrespt.CDF_TOL);
            double[] out = new double[t.length];
            for (int i = 0; i < t.length; i++) out[i] = F.get(0, i);
            return out;
        }
        if (tab != null) {
            return tab.eval(t);
        }
        return null;
    }

    private static MatrixCell proc(NetworkStruct sn, int ist, int r) {
        Station st = sn.stations.get(ist);
        if (sn.proc == null || sn.proc.get(st) == null) return null;
        return sn.proc.get(st).get(sn.jobclasses.get(r));
    }

    /**
     * The sojourn laws here are phase-type computations on a RENEWAL service law:
     * sn.proc holds a fitted approximation for a non-Markovian law, and a MAP's
     * correlation between successive services is not a per-job law.
     */
    private static void needPh(NetworkStruct sn, int ist, int r, String name) {
        Station st = sn.stations.get(ist);
        JobClass jc = sn.jobclasses.get(r);
        ProcessType pt = sn.procid.get(st).get(jc);
        boolean ok = pt == ProcessType.EXP || pt == ProcessType.ERLANG || pt == ProcessType.HYPEREXP
                || pt == ProcessType.PH || pt == ProcessType.APH || pt == ProcessType.COXIAN
                || pt == ProcessType.COX2;
        if (!ok || proc(sn, ist, r) == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                    "getCdfRespT: station '%s' serves class '%s' with a %s law, which is not phase-type.%s",
                    name, sn.classnames.get(r), pt, USE));
        }
    }

    /**
     * L(i,r): class-r traffic offered to station i, the chain's exogenous rate times the
     * class visits normalized to the chain's reference station.
     */
    static Matrix traffic(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix L = new Matrix(M, K);
        Matrix refstatchain = jline.api.sn.SnGetRefstatChain.snGetRefstatChain(sn);
        for (int c = 0; c < sn.nchains; c++) {
            List<Integer> inchain = new ArrayList<Integer>();
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) inchain.add(r);
            }
            if (inchain.isEmpty()) continue;
            int ref = (int) refstatchain.get(c, 0);
            double lamc = 0;
            for (int r : inchain) {
                double v = sn.rates.get(ref, r);
                if (Double.isFinite(v)) lamc += v;
            }
            if (!(lamc > 0)) continue;
            Matrix vis = sn.visits.get(c);
            int refsf = (int) sn.stationToStateful.get(ref);
            double vref = 0;
            for (int r : inchain) vref += vis.get(refsf, r);
            if (!(vref > 0)) continue;
            for (int ist = 0; ist < M; ist++) {
                int isf = (int) sn.stationToStateful.get(ist);
                for (int r : inchain) L.set(ist, r, lamc * vis.get(isf, r) / vref);
            }
        }
        return L;
    }

    /** fb[i]: some route leads from station i back to station i, in any class. */
    static boolean[] feedback(NetworkStruct sn) {
        int K = sn.nclasses;
        int nsf = sn.rt.getNumRows() / K;
        boolean[][] A = new boolean[nsf][nsf];
        for (int i = 0; i < nsf; i++) {
            for (int j = 0; j < nsf; j++) {
                boolean any = false;
                for (int r = 0; r < K && !any; r++) {
                    for (int s = 0; s < K && !any; s++) {
                        any = sn.rt.get(i * K + r, j * K + s) > 0;
                    }
                }
                A[i][j] = any;
            }
        }
        // sn.rt closes an open network by sending departing jobs back to the Source;
        // that edge is a departure, not a route, so no path may pass through a Source
        for (int ist = 0; ist < sn.nstations; ist++) {
            if (sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source) {
                int isf = (int) sn.stationToStateful.get(ist);
                for (int i = 0; i < nsf; i++) A[i][isf] = false;
            }
        }
        for (int k = 0; k < nsf; k++) {
            for (int i = 0; i < nsf; i++) {
                if (!A[i][k]) continue;
                for (int j = 0; j < nsf; j++) {
                    if (A[k][j]) A[i][j] = true;
                }
            }
        }
        boolean[] fb = new boolean[sn.nstations];
        for (int ist = 0; ist < sn.nstations; ist++) {
            int isf = (int) sn.stationToStateful.get(ist);
            fb[ist] = A[isf][isf];
        }
        return fb;
    }
}

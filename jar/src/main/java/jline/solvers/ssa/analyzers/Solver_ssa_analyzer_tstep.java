/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ssa.analyzers;

import jline.api.sn.SnGetStateAggr;
import jline.api.sn.SnRtStations;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.lang.FeatureSet;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.StatefulNode;
import jline.solvers.SolverOptions;
import jline.solvers.ssa.SSAResult;
import jline.util.Maths;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.special.Gamma;

import java.util.Map;

/**
 * Fixed-increment (time-stepped) approximate simulation of a Markovian queueing
 * network: SolverSSA method {@code tstep}. Port of MATLAB
 * {@code solver_ssa_analyzer_tstep}, {@code ssa_tstep_feature_set} and
 * {@code ssa_tstep_refusal}.
 *
 * <p>Reference: T. Wang, Y. Song and L. J. Hong, "Fast approximation to
 * discrete-event simulation of Markovian queueing networks", Proc. 2023 Winter
 * Simulation Conference, pp. 3613-3624 (WanSH23), Algorithm 1.</p>
 *
 * <p>The horizon is cut into steps of length h and the per-(station, class) job
 * counts are advanced once per step from the events of that step; arrivals
 * (external and routed) are applied at the END of the step:</p>
 * <ul>
 *   <li>Delay: d ~ Bin(n, 1-exp(-mu h));</li>
 *   <li>single-class FCFS/SIRO/PS with c servers: b = min(n,c),
 *       m1 ~ Bin(b, p1), m2 ~ Bin(min(m1, n-b), p2), d = m1 + m2, with
 *       x = mu h, p1 = 1-e^-x, p2 = (1-e^-x (1+x))/(1-e^-x);</li>
 *   <li>multiclass PS (extension): d_r ~ Bin(n_r, 1-exp(-mu_r min(n,c)/n h));</li>
 *   <li>Source: a_r ~ Poisson(lambda_r h).</li>
 * </ul>
 * <p>Departures are routed by one multinomial per (station, class) row over the
 * station routing matrix ({@link SnRtStations}), drawn as conditional binomials;
 * mass routed to the Source exits. QN averages the counts at the step starts
 * after warmup, TN counts departures per unit time, UN = QN at Delays and
 * TN/(mu c) elsewhere, RN = QN/TN, XN = TN at the reference station, CN = N/XN.
 * The method is an APPROXIMATION with O(h) bias; it records no sample path.</p>
 *
 * <p>Random numbers come from {@link Maths#rand()}, the generator every SSA engine
 * of the JAR draws from and that {@code SolverSSA.runAnalyzer} reseeds from
 * {@code options.seed}. Binomial variates use inversion when n*min(p,1-p) &lt; 10 and
 * Hormann's BTRS otherwise; Poisson variates inversion below a mean of 10 and
 * Hormann's PTRS otherwise, so a step costs O(1) per row whatever the counts.</p>
 */
public final class Solver_ssa_analyzer_tstep {
    private Solver_ssa_analyzer_tstep() {}

    /** Feature envelope of the tstep method (MATLAB ssa_tstep_feature_set). */
    public static final String[] ALLOWED = {"Source", "Sink", "JobSink", "Queue", "Delay", "DelayStation", "Exp",
            "Disabled", "ClassSwitch", "StatelessClassSwitcher", "Router", "InfiniteServer", "SharedServer",
            "Server", "Buffer", "Dispatcher", "RandomSource", "ServiceTunnel",
            "SchedStrategy_EXT", "SchedStrategy_INF", "SchedStrategy_PS",
            "SchedStrategy_FCFS", "SchedStrategy_SIRO",
            "RoutingStrategy_PROB", "RoutingStrategy_RAND",
            "OpenClass", "ClosedClass", "SelfLoopingClass", "MultiServer"};

    /** @return the tstep feature set */
    public static FeatureSet featureSet() {
        FeatureSet f = new FeatureSet();
        f.setTrue(ALLOWED);
        return f;
    }

    private static boolean isSource(NetworkStruct sn, int ist) {
        return sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Source;
    }

    /**
     * Structural rules the feature set cannot state (MATLAB ssa_tstep_refusal):
     * one class per FCFS/SIRO station, finite positive rates at every visited
     * (station, class), finite server counts at FCFS/SIRO/PS stations.
     *
     * @param sn network structure
     * @return empty string if accepted, else the reason
     */
    public static String refusal(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix Vst = SnRtStations.snRtStations(sn).getRight();
        for (int ist = 0; ist < M; ist++) {
            if (isSource(sn, ist)) {
                continue;
            }
            int ind = (int) sn.stationToNode.get(ist);
            SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
            // the engine knows Delay, PS, FCFS and SIRO only; refuse the rest here too,
            // so a direct call that skipped the featset gate cannot misread them
            if (sched != SchedStrategy.INF && sched != SchedStrategy.PS
                    && sched != SchedStrategy.FCFS && sched != SchedStrategy.SIRO) {
                return String.format("The 'tstep' method supports INF, PS, FCFS and SIRO stations only; "
                        + "station %s uses %s.", sn.nodenames.get(ind),
                        sched == null ? "null" : SchedStrategy.toText(sched));
            }
            int nactive = 0;
            for (int r = 0; r < K; r++) {
                if (Vst.get(ist, r) > 0) {
                    nactive++;
                    if (sn.phases != null && !sn.phases.isEmpty() && sn.phases.get(ist, r) > 1) {
                        return String.format("The 'tstep' method needs exponential service; station %s, "
                                + "class %s has a %d-phase distribution.", sn.nodenames.get(ind),
                                sn.classnames.get(r), (int) sn.phases.get(ist, r));
                    }
                    double rate = sn.rates.get(ist, r);
                    if (!(Double.isFinite(rate) && rate > 0)) {
                        return String.format("The 'tstep' method needs a finite positive exponential rate "
                                + "for every visited station and class; station %s, class %s has %s.",
                                sn.nodenames.get(ind), sn.classnames.get(r), fmt(rate));
                    }
                }
            }
            if (sched == SchedStrategy.FCFS || sched == SchedStrategy.SIRO) {
                if (nactive > 1) {
                    return String.format("The 'tstep' method keeps per-class job counts only, so a %s "
                            + "station must serve a single class; station %s serves %d classes. "
                            + "Use PS or another SSA method.", SchedStrategy.toText(sched),
                            sn.nodenames.get(ind), nactive);
                }
            }
            if (sched == SchedStrategy.FCFS || sched == SchedStrategy.SIRO || sched == SchedStrategy.PS) {
                if (!Double.isFinite(sn.nservers.get(ist))) {
                    return String.format("The 'tstep' method needs a finite server count at station %s.",
                            sn.nodenames.get(ind));
                }
            }
        }
        return "";
    }

    private static String fmt(double v) {
        if (Double.isNaN(v)) return "NaN";
        if (Double.isInfinite(v)) return v > 0 ? "Inf" : "-Inf";
        return String.format("%g", v);
    }

    /**
     * Runs the time-stepped approximation.
     *
     * @param sn      network structure (after the SSA analyzer's PH/MAP preprocessing)
     * @param options solver options; {@code config.warmupfrac} must already be resolved
     * @return SSAResult with QN, UN, RN, TN, CN, XN (no sample path)
     */
    public static SSAResult solver_ssa_analyzer_tstep(NetworkStruct sn, SolverOptions options) {
        String why = refusal(sn);
        if (!why.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), why);
        }
        final int M = sn.nstations;
        final int K = sn.nclasses;
        final int MK = M * K;
        Pair<Matrix, Matrix> rtst = SnRtStations.snRtStations(sn);
        Matrix P = rtst.getLeft();
        Matrix Vst = rtst.getRight();

        boolean[] isSrc = new boolean[M];
        double[] c = new double[M];
        for (int ist = 0; ist < M; ist++) {
            isSrc[ist] = isSource(sn, ist);
            c[ist] = sn.nservers.get(ist);
        }
        boolean[][] active = new boolean[M][K];
        double[][] mu = new double[M][K];
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                double rate = sn.rates.get(ist, r);
                mu[ist][r] = Double.isFinite(rate) ? rate : 0.0;
                active[ist][r] = !isSrc[ist] && Vst.get(ist, r) > 0;
                if (!isSrc[ist] && !active[ist][r]) {
                    mu[ist][r] = 0.0;
                }
            }
        }

        // station kinds
        boolean[] kindInf = new boolean[M];
        boolean[] kindAlg1 = new boolean[M];
        boolean[] kindPS = new boolean[M];
        for (int ist = 0; ist < M; ist++) {
            if (isSrc[ist]) continue;
            int nact = 0;
            for (int r = 0; r < K; r++) if (active[ist][r]) nact++;
            if (sn.sched.get(sn.stations.get(ist)) == SchedStrategy.INF) {
                kindInf[ist] = true;
            } else if (nact <= 1) {
                kindAlg1[ist] = true;   // FCFS, SIRO or PS serving one class
            } else {
                kindPS[ist] = true;     // PS serving several classes
            }
        }

        // time step
        double h;
        if (options.timestep != null) {
            h = options.timestep;
            if (!(Double.isFinite(h) && h > 0)) {
                throw new LineInputException(ErrorId.input("InvalidOption"),
                        "options.timestep must be a finite positive scalar for the 'tstep' method.");
            }
        } else {
            h = defaultStep(mu, active, c, isSrc, kindInf);
        }
        final long nsteps = Math.max(1L, (long) options.samples);
        double wf = 0.0;
        if (options.config != null && options.config.warmupfrac != null) {
            wf = Math.max(0.0, Math.min(0.99, options.config.warmupfrac));
        }
        final long nwarm = (long) Math.floor(wf * nsteps);

        // routing rows: destinations and conditional probabilities; row (ist*K + r)
        final int exitIdx = MK;
        int nr = 0;
        int[] rowsTmp = new int[MK];
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                double rate = sn.rates.get(ist, r);
                boolean srcRow = isSrc[ist] && Double.isFinite(rate) && rate > 0;
                if (active[ist][r] || srcRow) {
                    rowsTmp[nr++] = ist * K + r;
                }
            }
        }
        final int[] rowsAll = java.util.Arrays.copyOf(rowsTmp, nr);
        final int[][] D = new int[nr][];
        final double[][] Qc = new double[nr][];
        for (int q = 0; q < nr; q++) {
            int row = rowsAll[q];
            int[] dj = new int[MK + 1];
            double[] pj = new double[MK + 1];
            int deg = 0;
            double pex = 0.0;
            boolean anyEx = false;
            for (int j = 0; j < MK; j++) {
                double v = P.get(row, j);
                if (v > 0) {
                    if (isSrc[j / K]) {
                        pex += v;
                        anyEx = true;
                    } else {
                        dj[deg] = j;
                        pj[deg] = v;
                        deg++;
                    }
                }
            }
            if (anyEx) {
                dj[deg] = exitIdx;
                pj[deg] = pex;
                deg++;
            }
            if (deg == 0) {
                // no outgoing mass (cannot happen on a stochastic rt): everything exits
                dj[0] = exitIdx;
                pj[0] = 1.0;
                deg = 1;
            }
            double tot = 0.0;
            for (int t = 0; t < deg; t++) tot += pj[t];
            D[q] = java.util.Arrays.copyOf(dj, deg);
            Qc[q] = new double[deg];
            double rem = 1.0;
            for (int t = 0; t < deg; t++) {
                double p = pj[t] / tot;
                Qc[q][t] = (t == deg - 1) ? 1.0 : Math.min(1.0, Math.max(0.0, p / rem));
                rem -= p;
            }
        }

        // per-row service parameters
        final int[] rowSt = new int[nr];
        final int[] rowCl = new int[nr];
        final double[] rowMu = new double[nr];
        final double[] p1 = new double[nr];
        final double[] p2 = new double[nr];
        final double[] lamh = new double[nr];
        for (int q = 0; q < nr; q++) {
            rowSt[q] = rowsAll[q] / K;
            rowCl[q] = rowsAll[q] % K;
            rowMu[q] = mu[rowSt[q]][rowCl[q]];
            double x = rowMu[q] * h;
            p1[q] = -Math.expm1(-x);
            // P(s>=2 | s>=1) for s ~ Poisson(x): (1 - e^-x (1+x)) / (1 - e^-x)
            p2[q] = x > 0 ? (-Math.expm1(-x) - x * Math.exp(-x)) / p1[q] : 0.0;
            lamh[q] = rowMu[q] * h;
        }

        // initial state
        long[] Nv = new long[MK];
        Map<StatefulNode, Matrix> aggr = SnGetStateAggr.snGetStateAggr(sn);
        for (int ist = 0; ist < M; ist++) {
            if (isSrc[ist]) continue;
            int isf = (int) sn.stationToStateful.get(ist);
            Matrix a = aggr.get(sn.stateful.get(isf));
            if (a == null) continue;
            for (int r = 0; r < K; r++) {
                Nv[ist * K + r] = Math.round(a.get(0, r));
            }
        }

        // main loop
        double[] Qacc = new double[MK];
        double[] Tacc = new double[nr];
        long[] d = new long[nr];
        long[] inflow = new long[MK + 1];
        long[] ntotSt = new long[M];
        for (long tau = 1; tau <= nsteps; tau++) {
            boolean obs = tau > nwarm;
            if (obs) {
                for (int i = 0; i < MK; i++) Qacc[i] += Nv[i];
            }
            boolean anyPS = false;
            for (int q = 0; q < nr; q++) {
                int ist = rowSt[q];
                long n = Nv[rowsAll[q]];
                if (isSrc[ist]) {
                    d[q] = poisson(lamh[q]);
                } else if (kindInf[ist]) {
                    d[q] = binomial(n, p1[q]);
                } else if (kindAlg1[ist]) {
                    long b = (long) Math.min((double) n, c[ist]);
                    long m1 = binomial(b, p1[q]);
                    long m2 = binomial(Math.min(m1, n - b), p2[q]);
                    d[q] = m1 + m2;
                } else {
                    anyPS = true;
                }
            }
            if (anyPS) {
                // multiclass PS: frozen share over the step, from the counts at the step start
                java.util.Arrays.fill(ntotSt, 0L);
                for (int ist = 0; ist < M; ist++) {
                    if (!kindPS[ist]) continue;
                    long s = 0;
                    for (int r = 0; r < K; r++) s += Nv[ist * K + r];
                    ntotSt[ist] = s;
                }
                for (int q = 0; q < nr; q++) {
                    int ist = rowSt[q];
                    if (!kindPS[ist]) continue;
                    long nt = ntotSt[ist];
                    double share = nt > 0 ? Math.min((double) nt, c[ist]) / nt : 0.0;
                    double pps = -Math.expm1(-rowMu[q] * share * h);
                    d[q] = binomial(Nv[rowsAll[q]], pps);
                }
            }
            // route
            java.util.Arrays.fill(inflow, 0L);
            for (int q = 0; q < nr; q++) {
                long dq = d[q];
                if (obs) Tacc[q] += dq;
                long rem = dq;
                int[] Dq = D[q];
                double[] Qq = Qc[q];
                for (int t = 0; t < Dq.length && rem > 0; t++) {
                    long xt = (t == Dq.length - 1) ? rem : binomial(rem, Qq[t]);
                    inflow[Dq[t]] += xt;
                    rem -= xt;
                }
            }
            for (int q = 0; q < nr; q++) {
                if (!isSrc[rowSt[q]]) {
                    Nv[rowsAll[q]] -= d[q];
                }
            }
            for (int i = 0; i < MK; i++) Nv[i] += inflow[i];
        }

        // estimators
        double nobs = (double) (nsteps - nwarm);
        double Ttot = nobs * h;
        Matrix QN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        Matrix XN = new Matrix(1, K);
        Matrix CN = new Matrix(1, K);
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                QN.set(ist, r, isSrc[ist] ? 0.0 : Qacc[ist * K + r] / nobs);
            }
        }
        for (int q = 0; q < nr; q++) {
            TN.set(rowSt[q], rowCl[q], Tacc[q] / Ttot);
        }
        for (int ist = 0; ist < M; ist++) {
            if (isSrc[ist]) continue;
            for (int r = 0; r < K; r++) {
                if (kindInf[ist]) {
                    UN.set(ist, r, QN.get(ist, r));
                } else if (mu[ist][r] > 0) {
                    UN.set(ist, r, TN.get(ist, r) / mu[ist][r] / c[ist]);
                }
                if (TN.get(ist, r) > 0) {
                    RN.set(ist, r, QN.get(ist, r) / TN.get(ist, r));
                }
            }
        }
        for (int r = 0; r < K; r++) {
            int ref = (int) sn.refstat.get(r);
            double x = (ref >= 0 && ref < M) ? TN.get(ref, r) : 0.0;
            XN.set(0, r, x);
            if (x > 0) {
                CN.set(0, r, sn.njobs.get(r) / x);
            }
        }
        cleanNaN(QN); cleanNaN(UN); cleanNaN(RN); cleanNaN(TN); cleanNaN(XN); cleanNaN(CN);

        SSAResult res = new SSAResult();
        res.QN = QN;
        res.UN = UN;
        res.RN = RN;
        res.TN = TN;
        res.XN = XN;
        res.CN = CN;
        res.sn = sn;
        res.tranSysState = null;
        res.tranSync = null;
        return res;
    }

    private static void cleanNaN(Matrix A) {
        for (int i = 0; i < A.getNumRows(); i++) {
            for (int j = 0; j < A.getNumCols(); j++) {
                if (Double.isNaN(A.get(i, j))) A.set(i, j, 0.0);
            }
        }
    }

    /**
     * Default step min(0.1, 1/sqrt(cmax ln cmax)) / mumax: the paper's
     * h = 1/sqrt(m log m) in units of the mean service time, capped at a tenth of
     * the fastest service time.
     */
    static double defaultStep(double[][] mu, boolean[][] active, double[] c, boolean[] isSrc, boolean[] isInf) {
        double mumax = 0.0;
        boolean any = false;
        double cmax = 1.0;
        for (int ist = 0; ist < mu.length; ist++) {
            if (isSrc[ist]) continue;
            for (int r = 0; r < mu[ist].length; r++) {
                if (active[ist][r]) {
                    any = true;
                    mumax = Math.max(mumax, mu[ist][r]);
                }
            }
            if (!isInf[ist] && Double.isFinite(c[ist])) {
                cmax = Math.max(cmax, c[ist]);
            }
        }
        if (!any || !(mumax > 0)) {
            return 0.1;
        }
        double scale = cmax > 1 ? Math.min(0.1, 1.0 / Math.sqrt(cmax * Math.log(cmax))) : 0.1;
        return scale / mumax;
    }

    // ---------------------------------------------------------------------
    // Samplers
    // ---------------------------------------------------------------------

    /**
     * Binomial(n, p) variate: inversion when n*min(p,1-p) &lt; 10, else BTRS
     * (Hormann 1993, "The generation of binomial random variates").
     */
    public static long binomial(long n, double p) {
        if (n <= 0 || !(p > 0)) return 0L;
        if (p >= 1.0) return n;
        boolean flip = p > 0.5;
        double pp = flip ? 1.0 - p : p;
        long x = (n * pp < 10.0) ? binomialInversion(n, pp) : binomialBTRS(n, pp);
        return flip ? n - x : x;
    }

    private static long binomialInversion(long n, double p) {
        double q = 1.0 - p;
        double s = p / q;
        double a = (n + 1) * s;
        double r0 = Math.exp(n * Math.log1p(-p));
        while (true) {
            double u = Maths.rand();
            double r = r0;
            long x = 0;
            boolean ok = true;
            while (u > r) {
                u -= r;
                x++;
                r *= (a / x - s);
                if (x > n || r < 1e-300) {
                    ok = false;   // round-off tail: redraw
                    break;
                }
            }
            if (ok) return x;
        }
    }

    private static long binomialBTRS(long n, double p) {
        double q = 1.0 - p;
        double spq = Math.sqrt(n * p * q);
        double b = 1.15 + 2.53 * spq;
        double a = -0.0873 + 0.0248 * b + 0.01 * p;
        double c = n * p + 0.5;
        double vr = 0.92 - 4.2 / b;
        double alpha = (2.83 + 5.1 / b) * spq;
        double lpq = Math.log(p / q);
        long m = (long) Math.floor((n + 1) * p);
        double hh = Gamma.logGamma(m + 1.0) + Gamma.logGamma(n - m + 1.0);
        while (true) {
            double u = Maths.rand() - 0.5;
            double v = Maths.rand();
            double us = 0.5 - Math.abs(u);
            long k = (long) Math.floor((2.0 * a / us + b) * u + c);
            if (k < 0 || k > n) continue;
            if (us >= 0.07 && v <= vr) return k;
            v = Math.log(v * alpha / (a / (us * us) + b));
            if (v <= hh - Gamma.logGamma(k + 1.0) - Gamma.logGamma(n - k + 1.0) + (k - m) * lpq) {
                return k;
            }
        }
    }

    /**
     * Poisson(lambda) variate: inversion when lambda &lt; 10, else PTRS
     * (Hormann 1993, "The transformed rejection method for generating Poisson
     * random variables").
     */
    public static long poisson(double lambda) {
        if (!(lambda > 0)) return 0L;
        if (lambda < 10.0) {
            double e = Math.exp(-lambda);
            while (true) {
                double u = Maths.rand();
                double p = e;
                double s = p;
                long x = 0;
                boolean ok = true;
                while (u > s) {
                    x++;
                    p *= lambda / x;
                    s += p;
                    if (p < 1e-300 && x > lambda) {
                        ok = false;
                        break;
                    }
                }
                if (ok) return x;
            }
        }
        double slam = Math.sqrt(lambda);
        double loglam = Math.log(lambda);
        double b = 0.931 + 2.53 * slam;
        double a = -0.059 + 0.02483 * b;
        double invalpha = 1.1239 + 1.1328 / (b - 3.4);
        double vr = 0.9277 - 3.6224 / (b - 2.0);
        while (true) {
            double u = Maths.rand() - 0.5;
            double v = Maths.rand();
            double us = 0.5 - Math.abs(u);
            long k = (long) Math.floor((2.0 * a / us + b) * u + lambda + 0.43);
            if (us >= 0.07 && v <= vr) return k;
            if (k < 0 || (us < 0.013 && v > us)) continue;
            if (Math.log(v) + Math.log(invalpha) - Math.log(a / (us * us) + b)
                    <= -lambda + k * loglam - Gamma.logGamma(k + 1.0)) {
                return k;
            }
        }
    }
}

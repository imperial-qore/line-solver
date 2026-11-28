package jline.solvers.mva.handlers;

import jline.api.pfqn.mva.Pfqn_oqnrc;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Handler for OQNRC, the approximate MVA of Buitenhek, van Houtum and Zijm (1997) for an
 * open network whose stations sit in one finite capacity region. Ports of MATLAB
 * {@code oqnrc_scope_reason.m} and {@code solver_oqnrc.m}.
 *
 * <p>Station rows follow the LINE FCR convention: a WAITQ arrival blocked at the region waits
 * outside every station, so station QLen excludes it. The region row (1 x K) carries
 * QNfcr = jobs in the region plus those waiting to enter it, TNfcr = carried throughput,
 * RNfcr = QNfcr ./ TNfcr and DropRateNfcr = rate of lost arrivals (DROP rule).</p>
 */
public final class Solver_oqnrc {
    private Solver_oqnrc() {}

    private static final int WAITQ = -1;
    private static final int DROP = 1;

    /** Scope of a model inside OQNRC: token pool of each class, tokens per pool, drop rule. */
    public static final class Scope {
        public int[] pool;
        public int[] Ncap;
        public boolean waitq;
    }

    /** Region pseudo-row (each 1 x K) and the run's station metrics. */
    public static final class Out {
        public MVAResult ret;
        public Matrix QNfcr, TNfcr, RNfcr, DropRateNfcr, Ploss, Qext;
    }

    private static String stationName(NetworkStruct sn, int i) {
        return sn.nodenames.get((int) sn.stationToNode.get(i));
    }

    private static boolean[] isSource(NetworkStruct sn) {
        boolean[] out = new boolean[sn.nstations];
        for (int i = 0; i < sn.nstations; i++) {
            out[i] = sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Source;
        }
        return out;
    }

    /**
     * Why method 'oqnrc' cannot solve sn, or null when it can: {reason, kind}, kind being the
     * error kind of the refusal (LINE:unsupported:&lt;kind&gt;).
     */
    public static String[] scopeReason(NetworkStruct sn) {
        Object o = scope(sn);
        return o instanceof String[] ? (String[]) o : null;
    }

    /** The scope of sn (pool, Ncap, waitq), or a {reason, kind} refusal. */
    public static Object scope(NetworkStruct sn) {
        String alt = " Use SolverCTMC, SolverLDES or SolverJMT instead.";
        int K = sn.nclasses;
        int F = sn.nregions;
        if (F == 0) {
            return new String[]{"OQNRC needs a finite capacity region (addRegion) holding the inner system." + alt, "Region"};
        }
        if (F != 1) {
            return new String[]{"OQNRC supports a single finite capacity region; this model has " + F + "." + alt, "Region"};
        }
        for (int r = 0; r < K; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                return new String[]{"OQNRC is defined for open networks only; this model has a closed class." + alt,
                        "ClosedClass"};
            }
        }
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Fork || t == NodeType.Join) {
                return new String[]{"OQNRC does not support fork-join." + alt, "Fork"};
            }
        }
        if (sn.nstateful != sn.nstations) {
            return new String[]{"OQNRC supports networks whose stateful nodes are all stations (Source, queues and delays)."
                    + alt, "Node"};
        }
        if ((sn.lldscaling != null && sn.lldscaling.getNumElements() > 0)
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty())) {
            return new String[]{"OQNRC does not support load-, class- or joint-dependent service." + alt, "LoadDependence"};
        }
        int M = sn.nstations;
        boolean[] issource = isSource(sn);
        Matrix members = sn.regionmembers.get(0);
        for (int i = 0; i < M; i++) {
            if (issource[i]) {
                continue;
            }
            SchedStrategy sch = sn.sched.get(sn.stations.get(i));
            if (sch != SchedStrategy.FCFS && sch != SchedStrategy.PS && sch != SchedStrategy.INF) {
                return new String[]{"OQNRC supports FCFS, PS and INF stations; station " + stationName(sn, i) + " is "
                        + sch + "." + alt, "Scheduling"};
            }
            // a negative entry is the JAR's unbounded sentinel (open chains), as in Station.hasFiniteCap
            double cp = sn.cap.get(i);
            if (cp >= 0 && Double.isFinite(cp) && cp < Integer.MAX_VALUE && sch != SchedStrategy.INF) {
                return new String[]{"OQNRC models the region cap only; station " + stationName(sn, i)
                        + " also has a finite buffer (setCapacity)." + alt, "FiniteCapacity"};
            }
            if (members.get(i, 0) == 0) {
                return new String[]{"OQNRC needs the region to hold every station but the Source; station "
                        + stationName(sn, i) + " is outside it." + alt, "Region"};
            }
        }
        int src = -1;
        for (int i = 0; i < M; i++) {
            if (issource[i]) {
                if (members.get(i, 0) != 0) {
                    return new String[]{"OQNRC cannot place the Source inside the region." + alt, "Region"};
                }
                if (src < 0) {
                    src = i;
                }
            }
        }
        if (sn.regionmaxmem != null && sn.regionmaxmem.size() > 0 && sn.regionmaxmem.get(0) != null) {
            Matrix mm = sn.regionmaxmem.get(0);
            for (int i = 0; i < Math.min(M, mm.getNumRows()); i++) {
                if (members.get(i, 0) != 0 && mm.get(i, 0) != -1) {
                    return new String[]{"OQNRC does not support a region memory budget (setGlobalMaxMemory)." + alt,
                            "Region"};
                }
            }
        }
        boolean allW = true, allD = true;
        for (int r = 0; r < K; r++) {
            int rule = (int) sn.regionrule.get(0, r);
            allW &= rule == WAITQ;
            allD &= rule == DROP;
        }
        if (!allW && !allD) {
            return new String[]{"OQNRC needs the same drop rule on every class of the region, either WAITQ (the paper's "
                    + "external queue) or DROP (loss)." + alt, "Region"};
        }
        Matrix reg = sn.region.get(0);
        int firstMember = -1;
        for (int i = 0; i < M && firstMember < 0; i++) {
            if (members.get(i, 0) != 0) {
                firstMember = i;
            }
        }
        double gcap = reg.get(firstMember, K);
        boolean allCcapUnset = true, allCcapPos = true;
        for (int r = 0; r < K; r++) {
            double cc = reg.get(firstMember, r);
            allCcapUnset &= cc == -1;
            allCcapPos &= cc > 0;
        }
        Scope sc = new Scope();
        sc.waitq = allW;
        MatrixCell lc = sn.regionlincon == null ? null : sn.regionlincon.get(0);
        boolean lincon = lc != null && lc.size() > 0 && lc.get(0) != null && lc.get(0).getNumElements() > 0;
        if (lincon) {
            Matrix Acon = lc.get(0);
            Matrix bcon = lc.get(1);
            if (gcap != -1 || !allCcapUnset) {
                return new String[]{"OQNRC supports linear constraints only without a global or per-class cap on the "
                        + "same region." + alt, "Region"};
            }
            int C = Acon.getNumRows();
            boolean ok = Acon.getNumCols() == K;
            sc.pool = new int[K];
            for (int r = 0; ok && r < K; r++) {
                double colsum = 0;
                for (int cIdx = 0; cIdx < C; cIdx++) {
                    double a = Acon.get(cIdx, r);
                    ok &= a == 0 || a == 1;
                    colsum += a;
                    if (a == 1) {
                        sc.pool[r] = cIdx;
                    }
                }
                ok &= colsum == 1;
            }
            sc.Ncap = new int[C];
            for (int cIdx = 0; ok && cIdx < C; cIdx++) {
                double rowsum = 0;
                for (int r = 0; r < K; r++) {
                    rowsum += Acon.get(cIdx, r);
                }
                double b = bcon.get(cIdx);
                ok &= rowsum > 0 && b >= 1 && b == Math.rint(b);
                sc.Ncap[cIdx] = (int) b;
            }
            if (!ok) {
                return new String[]{"OQNRC supports linear constraints only as a partition of the classes into groups with "
                        + "unit weights and a positive integer cap per group (dedicated token pools)." + alt, "Region"};
            }
        } else if (gcap > 0 && allCcapUnset) {
            sc.pool = new int[K];
            sc.Ncap = new int[]{(int) gcap};
        } else if (gcap == -1 && allCcapPos) {
            sc.pool = new int[K];
            sc.Ncap = new int[K];
            for (int r = 0; r < K; r++) {
                sc.pool[r] = r;
                sc.Ncap[r] = (int) reg.get(firstMember, r);
            }
        } else {
            return new String[]{"OQNRC needs either a global cap alone (setGlobalMaxJobs) or a per-class cap on every class "
                    + "(setClassMaxJobs), not both and not a partial set." + alt, "Region"};
        }
        for (int c = 0; c < sn.nchains; c++) {
            int p = -1;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    if (p >= 0 && sc.pool[r] != p) {
                        return new String[]{"OQNRC needs class switching to stay within one token pool; a chain here "
                                + "switches between classes with separate caps." + alt, "ClassSwitch"};
                    }
                    p = sc.pool[r];
                }
            }
        }
        for (int g = 0; g < sc.Ncap.length; g++) {
            double lam = 0;
            for (int r = 0; r < K; r++) {
                double v = src >= 0 ? sn.rates.get(src, r) : 0;
                if (sc.pool[r] == g && !Double.isNaN(v)) {
                    lam += v;
                }
            }
            if (lam <= 0) {
                return new String[]{"OQNRC needs a positive arrival rate into every token pool; pool " + (g + 1)
                        + " has none." + alt, "Structure"};
            }
        }
        return sc;
    }

    /** Runs pfqn_oqnrc on sn and maps the result to station rows and the region row. */
    public static Out solver_oqnrc(NetworkStruct sn, SolverOptions options) {
        long t0 = System.nanoTime();
        Object o = scope(sn);
        if (o instanceof String[]) {
            String[] why = (String[]) o;
            throw new LineUnsupportedException(ErrorId.unsupported(why[1]), "solver_oqnrc: " + why[0]);
        }
        Scope sc = (Scope) o;
        int M = sn.nstations;
        int K = sn.nclasses;
        boolean[] issource = isSource(sn);
        int src = -1;
        int nin = 0;
        for (int i = 0; i < M; i++) {
            if (issource[i] && src < 0) {
                src = i;
            }
            if (!issource[i]) {
                nin++;
            }
        }
        int[] inner = new int[nin];
        for (int i = 0, k = 0; i < M; i++) {
            if (!issource[i]) {
                inner[k++] = i;
            }
        }
        double[] lam = new double[K];
        for (int r = 0; r < K; r++) {
            double v = sn.rates.get(src, r);
            lam[r] = Double.isNaN(v) ? 0.0 : v;
        }
        Matrix A = new Matrix(nin, K);
        int srcSf = (int) sn.stationToStateful.get(src);
        for (int c = 0; c < sn.nchains; c++) {
            Matrix Vc = sn.visits.get(c);
            double vref = 0, lamc = 0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    vref += Vc.get(srcSf, r);
                    lamc += lam[r];
                }
            }
            if (vref <= 0) {
                continue;
            }
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    for (int k = 0; k < nin; k++) {
                        A.set(k, r, lamc * Vc.get((int) sn.stationToStateful.get(inner[k]), r) / vref);
                    }
                }
            }
        }
        Matrix S = new Matrix(nin, K);
        Matrix SCV = new Matrix(nin, K);
        double[] nservers = new double[nin];
        boolean[] isps = new boolean[nin];
        for (int k = 0; k < nin; k++) {
            int i = inner[k];
            for (int r = 0; r < K; r++) {
                double s = 1.0 / sn.rates.get(i, r);
                S.set(k, r, Double.isFinite(s) ? s : 0.0);
                double v = sn.scv.get(i, r);
                SCV.set(k, r, Double.isFinite(v) ? v : 1.0);
            }
            SchedStrategy sch = sn.sched.get(sn.stations.get(i));
            nservers[k] = sch == SchedStrategy.INF ? Double.POSITIVE_INFINITY : sn.nservers.get(i);
            isps[k] = sch == SchedStrategy.PS;
        }
        Pfqn_oqnrc.Result res = Pfqn_oqnrc.pfqn_oqnrc(lam, A, S, SCV, nservers, isps, sc.pool, sc.Ncap, sc.waitq,
                options.tol, options.iter_max);
        MVAResult ret = new MVAResult();
        ret.QN = new Matrix(M, K);
        ret.UN = new Matrix(M, K);
        ret.RN = new Matrix(M, K);
        ret.TN = new Matrix(M, K);
        for (int k = 0; k < nin; k++) {
            for (int r = 0; r < K; r++) {
                ret.QN.set(inner[k], r, res.Q.get(k, r));
                ret.UN.set(inner[k], r, res.U.get(k, r));
                ret.RN.set(inner[k], r, res.R.get(k, r));
                ret.TN.set(inner[k], r, res.T.get(k, r));
            }
        }
        for (int r = 0; r < K; r++) {
            ret.TN.set(src, r, lam[r]);
        }
        ret.XN = new Matrix(1, sn.nchains);
        ret.CN = new Matrix(1, sn.nchains);
        for (int c = 0; c < sn.nchains; c++) {
            double x = 0, qsum = 0;
            for (int r = 0; r < K; r++) {
                if (sn.chains.get(c, r) > 0) {
                    x += res.X.get(0, r);
                    for (int i = 0; i < M; i++) {
                        qsum += ret.QN.get(i, r);
                    }
                }
            }
            ret.XN.set(0, c, x);
            ret.CN.set(0, c, x > 0 ? qsum / x : 0.0);
        }
        ret.logNormConstAggr = Double.NaN;
        ret.iter = res.iter;
        ret.converged = Boolean.TRUE;
        ret.method = "oqnrc";
        ret.runtime = (System.nanoTime() - t0) / 1e9;
        Out out = new Out();
        out.ret = ret;
        out.QNfcr = new Matrix(1, K);
        out.TNfcr = res.X.copy();
        out.RNfcr = new Matrix(1, K);
        out.DropRateNfcr = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            double qs = res.Qext.get(0, r);
            for (int k = 0; k < nin; k++) {
                qs += res.Q.get(k, r);
            }
            out.QNfcr.set(0, r, qs);
            double x = res.X.get(0, r);
            out.RNfcr.set(0, r, x > 0 ? qs / x : 0.0);
            out.DropRateNfcr.set(0, r, lam[r] * res.Ploss.get(0, r));
        }
        out.Ploss = res.Ploss;
        out.Qext = res.Qext;
        return out;
    }
}

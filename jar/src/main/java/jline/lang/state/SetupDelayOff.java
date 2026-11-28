package jline.lang.state;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.io.Ret;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.EventType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.nodeparam.ServiceNodeParam;
import jline.lang.nodes.Station;
import jline.lang.processes.Distribution;
import jline.lang.processes.Markovian;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/**
 * Server setup and delay-off at a CTMC station ({@code Queue.setDelayOff}),
 * port of Python {@code api/state/setup_delayoff.py}.
 *
 * <p>Semantics (LDES): every server is ACTIVE, OFF, in SETUP or in DELAYOFF.
 * An arrival takes an idle ACTIVE server; failing that, a server in DELAYOFF,
 * whose timer is cancelled and which serves the job at once (chosen uniformly
 * among the DELAYOFF servers); failing that, an OFF server starts its setup
 * under the ARRIVING class's setup law and the job waits; failing that the job
 * waits. A departure that leaves the buffer empty starts the freed server's
 * delay-off under the DEPARTING class's delay-off law. A setup that completes
 * makes its server ACTIVE, taking the head-of-line job or idling. A delay-off
 * that expires turns its server OFF. All servers start ACTIVE.
 *
 * <p>The station's local state carries a block of server counts
 * {@code [off, setup(r,k)..., delayoff(r,k)...]} in the shared controller
 * column of {@code sn.nvars} ({@code 2R}); ACTIVE is the remainder of the
 * server count. The block is declared per solve by
 * {@link #prepare(NetworkStruct)} on a private copy of the struct, so a station
 * is treated here only once its controller column holds the block width. The
 * synchronous-call (REPLY) counters of columns {@code 2R+1..3R} stay the tail
 * of the local variables, after the block: a held server is neither ACTIVE
 * idle nor in the block, a REPLY arrival wakes nobody, a REPLY departure
 * follows the CALLING class's delay-off law, and a calling departure keeps its
 * server and starts no delay-off. Only
 * FCFS is served, the laws must be Markovian, every served class needs both
 * laws, and the block is exclusive with breakdowns, true BAS blocking, server
 * pools, retrials and a MAP service: each refused by name
 * ({@code LINE:unsupported:SetupDelayOff}).
 */
public final class SetupDelayOff {

    private SetupDelayOff() {
    }

    private static final String ERR = "SetupDelayOff";

    /** Re-entrancy guard: the wrapped ordinary handler must not be wrapped again. */
    private static final ThreadLocal<Boolean> INNER = new ThreadLocal<Boolean>() {
        @Override
        protected Boolean initialValue() {
            return Boolean.FALSE;
        }
    };

    /** One phase-type law of the block: initial vector, subgenerator, exit vector and block offset. */
    public static final class Law {
        public final double[] alpha;
        public final Matrix T;
        public final double[] t;
        public final int off;

        Law(double[] alpha, Matrix T, double[] t, int off) {
            this.alpha = alpha;
            this.T = T;
            this.t = t;
            this.off = off;
        }

        int order() {
            return T.getNumRows();
        }
    }

    /** The block layout of a station. */
    public static final class Info {
        public final int ist;
        public final int c;
        public final Map<Integer, Law> setup;
        public final Map<Integer, Law> delay;
        public final int width;

        Info(int ist, int c, Map<Integer, Law> setup, Map<Integer, Law> delay, int width) {
            this.ist = ist;
            this.c = c;
            this.setup = setup;
            this.delay = delay;
            this.width = width;
        }
    }

    private static QueueNodeParam param(NetworkStruct sn, int ind) {
        if (sn.nodeparam == null || sn.isstation.get(ind, 0) != 1.0) {
            return null;
        }
        Object p = sn.nodeparam.get(sn.nodes.get(ind));
        return p instanceof QueueNodeParam ? (QueueNodeParam) p : null;
    }

    /** True when node {@code ind} declares setup and delay-off laws. */
    public static boolean hasLaws(NetworkStruct sn, int ind) {
        QueueNodeParam qp = param(sn, ind);
        if (qp == null || qp.setupTime == null || qp.delayoffTime == null) {
            return false;
        }
        for (JobClass jc : qp.setupTime.keySet()) {
            if (qp.setupTime.get(jc) != null && qp.delayoffTime.get(jc) != null) {
                return true;
            }
        }
        return false;
    }

    /** The prepared layout of node {@code ind}, or null when it has none or the struct is not prepared. */
    public static Info info(NetworkStruct sn, int ind) {
        if (!hasLaws(sn, ind)) {
            return null;
        }
        int R = sn.nclasses;
        if (sn.nvars == null || sn.nvars.getNumCols() <= 2 * R) {
            return null;
        }
        Info info = layout(sn, ind, false);
        if (info == null || (int) sn.nvars.get(ind, 2 * R) != info.width) {
            return null;
        }
        return info;
    }

    private static Law ph(Distribution d, String what, String node, String cls, int off) {
        if (!(d instanceof Markovian)) {
            throw new LineUnsupportedException(ErrorId.unsupported(ERR), "SolverCTMC needs a Markovian " + what
                    + " law at " + node + " for class " + cls + "; " + d.getClass().getSimpleName()
                    + " has no phase-type form. Use SolverLDES.");
        }
        Markovian m = (Markovian) d;
        MatrixCell proc = m.getProcess();
        Matrix T = proc.get(0).copy();
        int n = T.getNumRows();
        Matrix pie = m.getInitProb();
        double[] alpha = new double[n];
        double[] t = new double[n];
        for (int k = 0; k < n; k++) {
            alpha[k] = pie.get(k);
            double s = 0;
            for (int j = 0; j < n; j++) s += T.get(k, j);
            t[k] = -s;
        }
        return new Law(alpha, T, t, off);
    }

    /**
     * The block layout of node {@code ind} (Python {@code _build_info}); with
     * {@code validate} the structural refusals are raised.
     */
    static Info layout(NetworkStruct sn, int ind, boolean validate) {
        QueueNodeParam qp = param(sn, ind);
        if (qp == null) {
            return null;
        }
        int R = sn.nclasses;
        TreeMap<Integer, Distribution[]> laws = new TreeMap<Integer, Distribution[]>();
        for (int r = 0; r < R; r++) {
            JobClass jc = sn.jobclasses.get(r);
            Distribution s = qp.setupTime == null ? null : qp.setupTime.get(jc);
            Distribution d = qp.delayoffTime == null ? null : qp.delayoffTime.get(jc);
            if (s != null && d != null) laws.put(r, new Distribution[]{s, d});
        }
        if (laws.isEmpty()) {
            return null;
        }
        int ist = (int) sn.nodeToStation.get(ind);
        Station st = sn.stations.get(ist);
        String node = sn.nodenames.get(ind);
        double c = sn.nservers.get(ist);
        if (validate) {
            if (sn.sched.get(st) != SchedStrategy.FCFS) {
                throw new LineUnsupportedException(ErrorId.unsupported(ERR),
                        "SolverCTMC serves setup and delay-off only under FCFS; " + node + " is "
                                + SchedStrategy.toText(sn.sched.get(st)) + ". Use SolverLDES.");
            }
            if (Double.isInfinite(c) || c >= Integer.MAX_VALUE) {
                throw new LineUnsupportedException(ErrorId.unsupported(ERR),
                        "Setup and delay-off need a finite number of servers at " + node + ".");
            }
            // A REPLY answering a call held here needs no law of its own: it brings
            // back the server its call held, and that server follows the CALLING
            // class's delay-off law (departureVariants).
            for (int r = 0; r < R; r++) {
                if (served(sn, st, sn.jobclasses.get(r)) && !laws.containsKey(r)
                        && callingClass(sn, ind, r) < 0) {
                    throw new LineUnsupportedException(ErrorId.unsupported(ERR), "Class " + sn.classnames.get(r)
                            + " is served at " + node + " without a setup and delay-off law, while other classes "
                            + "have one; SolverCTMC needs one per served class.");
                }
            }
            assertExclusive(sn, ind, ist, node);
        }
        Map<Integer, Law> setup = new TreeMap<Integer, Law>();
        Map<Integer, Law> delay = new TreeMap<Integer, Law>();
        int off = 1;
        for (Map.Entry<Integer, Distribution[]> e : laws.entrySet()) {
            Law l = ph(e.getValue()[0], "setup", node, sn.classnames.get(e.getKey()), off);
            setup.put(e.getKey(), l);
            off += l.order();
        }
        for (Map.Entry<Integer, Distribution[]> e : laws.entrySet()) {
            Law l = ph(e.getValue()[1], "delay-off", node, sn.classnames.get(e.getKey()), off);
            delay.put(e.getKey(), l);
            off += l.order();
        }
        return new Info(ist, (int) c, setup, delay, off);
    }

    private static boolean served(NetworkStruct sn, Station st, JobClass jc) {
        if (sn.proc == null || sn.proc.get(st) == null) return false;
        MatrixCell p = sn.proc.get(st).get(jc);
        return p != null && p.size() > 0 && p.get(0) != null && !p.get(0).isEmpty() && !p.get(0).hasNaN();
    }

    private static void assertExclusive(NetworkStruct sn, int ind, int ist, String node) {
        String clash = null;
        Station st = sn.stations.get(ist);
        if (sn.hasbreakdown != null && ind < sn.hasbreakdown.length() && sn.hasbreakdown.get(ind) == 1) {
            clash = "server breakdowns";
        } else if (sn.isbasblocking != null && !sn.isbasblocking.isEmpty() && ind < sn.isbasblocking.getNumRows()
                && sn.isbasblocking.get(ind, 0) == 1) {
            clash = "true BAS blocking";
        } else if ((sn.ctmcpool != null && sn.ctmcpool.containsKey(ind))
                || (sn.getServiceParam(st) != null && sn.getServiceParam(st).nservertypes > 0)) {
            clash = "heterogeneous server pools";
        } else if (sn.retrialProc != null && sn.retrialProc.get(st) != null && hasAny(sn.retrialProc.get(st))) {
            clash = "retrials";
        } else if (sn.procid != null && sn.procid.get(st) != null) {
            for (ProcessType pt : sn.procid.get(st).values()) {
                if (pt == ProcessType.MAP || pt == ProcessType.MMPP2 || pt == ProcessType.BMAP) {
                    clash = "a non-renewal (MAP) service";
                    break;
                }
            }
        }
        if (clash != null) {
            throw new LineUnsupportedException(ErrorId.unsupported(ERR), "SolverCTMC does not combine setup and "
                    + "delay-off with " + clash + " at " + node + ". Use SolverLDES.");
        }
    }

    private static boolean hasAny(Map<JobClass, MatrixCell> m) {
        for (MatrixCell c : m.values()) {
            if (c != null && c.size() > 0) return true;
        }
        return false;
    }

    /**
     * Validated layouts of the setup/delay-off stations of {@code sn}, by node
     * (Python {@code ctmc_setup} without the struct edits, which the caller
     * applies to its private copy).
     */
    public static Map<Integer, Info> layouts(NetworkStruct sn) {
        Map<Integer, Info> out = new TreeMap<Integer, Info>();
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.isstation.get(ind, 0) != 1.0 || !hasLaws(sn, ind)) continue;
            Info info = layout(sn, ind, true);
            if (info != null) out.put(ind, info);
        }
        return out;
    }

    /** First column of the block in a full station row of length {@code n}. */
    static int blockStart(NetworkStruct sn, int ind, int n) {
        int R = sn.nclasses;
        int V = (int) Matrix.extractRows(sn.nvars, ind, ind + 1, null).elementSum();
        int before = 0;
        for (int c = 0; c < 2 * R; c++) before += (int) sn.nvars.get(ind, c);
        return n - V + before;
    }

    /** First column of the block within the station's local-variable part. */
    static int varBlockStart(NetworkStruct sn, int ind) {
        int before = 0;
        for (int c = 0; c < 2 * sn.nclasses; c++) before += (int) sn.nvars.get(ind, c);
        return before;
    }

    /**
     * Servers OFF, in SETUP or in DELAYOFF in row {@code row} of the local
     * variables {@code spaceVar}; 0 at a station without a block.
     */
    public static double unavailable(NetworkStruct sn, int ind, Matrix spaceVar, int row) {
        Info info = info(sn, ind);
        if (info == null || spaceVar == null || spaceVar.isEmpty()) {
            return 0.0;
        }
        int b0 = varBlockStart(sn, ind);
        double s = 0;
        for (int j = 0; j < info.width && b0 + j < spaceVar.getNumCols(); j++) {
            s += spaceVar.get(Math.min(row, spaceVar.getNumRows() - 1), b0 + j);
        }
        return s;
    }

    private static int sumK(NetworkStruct sn, int ist) {
        return (int) Matrix.extractRows(sn.phasessz, ist, ist + 1, null).elementSum();
    }

    private static int nvarSum(NetworkStruct sn, int ind) {
        return (int) Matrix.extractRows(sn.nvars, ind, ind + 1, null).elementSum();
    }

    private static double srvCount(NetworkStruct sn, int ind, Info info, double[] row) {
        int n = row.length;
        int V = nvarSum(sn, ind);
        int sk = sumK(sn, info.ist);
        double s = 0;
        for (int j = n - V - sk; j < n - V; j++) s += row[j];
        return s;
    }

    private static boolean bufferEmpty(NetworkStruct sn, int ind, Info info, double[] row) {
        int nbuf = row.length - nvarSum(sn, ind) - sumK(sn, info.ist);
        for (int j = 0; j < nbuf; j++) if (row[j] > 0) return false;
        return true;
    }

    /**
     * Servers held at {@code ind} by synchronous calls awaiting a REPLY in
     * {@code row} (0 without a reply block). A held server is neither idle nor
     * in the block: it finished a job and waits for the reply, so an arrival
     * cannot take it and a departure cannot start its delay-off. The REPLY
     * counters stay the tail of the local variables, after the block.
     */
    private static double held(NetworkStruct sn, int ind, double[] row) {
        int V = nvarSum(sn, ind);
        if (V <= 0 || !ReplyBlock.holds(sn, ind)) {
            return 0.0;
        }
        Matrix var = new Matrix(1, V);
        for (int j = 0; j < V; j++) var.set(0, j, row[row.length - V + j]);
        return ReplyBlock.blockedTotal(sn, ind, var).get(0, 0);
    }

    /**
     * The calling class (0-based) whose held server a REPLY of {@code jobClass}
     * releases at {@code ind}, or -1 when {@code jobClass} answers no call held
     * there. {@code sn.syncreply} is stored 0-based.
     */
    private static int callingClass(NetworkStruct sn, int ind, int jobClass) {
        if (sn.syncreply == null || sn.syncreply.isEmpty() || sn.replyblock == null || sn.replyblock.isEmpty()
                || ind >= sn.replyblock.getNumRows()) {
            return -1;
        }
        int nk = Math.min(sn.syncreply.getNumRows(), sn.replyblock.getNumCols());
        for (int r = 0; r < nk; r++) {
            if ((int) sn.syncreply.get(r, 0) == jobClass && sn.replyblock.get(ind, r) > 0) {
                return r;
            }
        }
        return -1;
    }

    /**
     * True when a class-{@code jobClass} departure from {@code ind} keeps its
     * server for a synchronous call (it has a blocked-server counter there).
     */
    private static boolean holdsCall(NetworkStruct sn, int ind, int jobClass) {
        return sn.replyblock != null && !sn.replyblock.isEmpty() && ind < sn.replyblock.getNumRows()
                && jobClass < sn.replyblock.getNumCols() && sn.replyblock.get(ind, jobClass) > 0;
    }

    private static double blockSum(Info info, double[] row, int b0) {
        double s = 0;
        for (int j = 0; j < info.width; j++) s += row[b0 + j];
        return s;
    }

    /** Pre-arrival moves of the block: {@code [row, prob]} pairs to hand to the FCFS arrival. */
    static List<Object[]> arrivalVariants(NetworkStruct sn, int ind, Info info, double[] row, int jobClass) {
        List<Object[]> out = new ArrayList<Object[]>();
        if (callingClass(sn, ind, jobClass) >= 0) {
            // a REPLY brings back the server its call held: it wakes nobody
            out.add(new Object[]{row, 1.0});
            return out;
        }
        int b0 = blockStart(sn, ind, row.length);
        double active = info.c - blockSum(info, row, b0) - held(sn, ind, row);
        if (srvCount(sn, ind, info, row) < active) {
            out.add(new Object[]{row, 1.0});
            return out;
        }
        double nd = 0;
        for (Law l : info.delay.values()) {
            for (int k = 0; k < l.order(); k++) nd += row[b0 + l.off + k];
        }
        if (nd > 0) {
            for (Law l : info.delay.values()) {
                for (int k = 0; k < l.order(); k++) {
                    double n = row[b0 + l.off + k];
                    if (n > 0) {
                        double[] nw = row.clone();
                        nw[b0 + l.off + k] -= 1;
                        out.add(new Object[]{nw, n / nd});
                    }
                }
            }
            return out;
        }
        Law s = info.setup.get(jobClass);
        if (row[b0] > 0 && s != null) {
            for (int k = 0; k < s.order(); k++) {
                if (s.alpha[k] > 0) {
                    double[] nw = row.clone();
                    nw[b0] -= 1;
                    nw[b0 + s.off + k] += 1;
                    out.add(new Object[]{nw, s.alpha[k]});
                }
            }
            return out;
        }
        out.add(new Object[]{row, 1.0});
        return out;
    }

    /** Post-departure moves: a server freed onto an empty buffer starts its delay-off. */
    static List<Object[]> departureVariants(NetworkStruct sn, int ind, Info info, double[] row, int jobClass) {
        List<Object[]> out = new ArrayList<Object[]>();
        // A REPLY leaving releases the server its call held, and that server
        // finished a job of the CALLING class, whose delay-off law it follows.
        int caller = callingClass(sn, ind, jobClass);
        if (caller >= 0) {
            jobClass = caller;
        } else if (holdsCall(sn, ind, jobClass)) {
            // a synchronous call keeps its server until the reply comes back, so
            // this departure frees none (another idle server is not its own)
            out.add(new Object[]{row, 1.0});
            return out;
        }
        Law d = info.delay.get(jobClass);
        if (!bufferEmpty(sn, ind, info, row) || d == null) {
            out.add(new Object[]{row, 1.0});
            return out;
        }
        int b0 = blockStart(sn, ind, row.length);
        if (srvCount(sn, ind, info, row) >= info.c - blockSum(info, row, b0) - held(sn, ind, row)) {
            // no idle ACTIVE server: the freed one took a waiting job, or is held for a reply
            out.add(new Object[]{row, 1.0});
            return out;
        }
        for (int k = 0; k < d.order(); k++) {
            if (d.alpha[k] > 0) {
                double[] nw = row.clone();
                nw[b0 + d.off + k] += 1;
                out.add(new Object[]{nw, d.alpha[k]});
            }
        }
        return out;
    }

    /** Accumulates successor rows with their rate, probability and START class (1-based, 0 none). */
    private static final class Acc {
        final List<double[]> rows = new ArrayList<double[]>();
        final List<Double> rates = new ArrayList<Double>();
        final List<Double> probs = new ArrayList<Double>();
        final List<double[]> starts = new ArrayList<double[]>();
        final List<double[]> preempts = new ArrayList<double[]>();

        void add(double[] row, double rate, double prob, double[] start, double[] preempt) {
            rows.add(row);
            rates.add(rate);
            probs.add(prob);
            starts.add(start);
            preempts.add(preempt);
        }

        Ret.EventResult result(int R) {
            int n = rows.size();
            if (n == 0) {
                return new Ret.EventResult(new Matrix(0, 0), new Matrix(0, 1), new Matrix(0, 1));
            }
            int w = rows.get(0).length;
            Matrix os = new Matrix(n, w);
            Matrix or = new Matrix(n, 1);
            Matrix op = new Matrix(n, 1);
            Matrix st = new Matrix(n, R);
            Matrix pe = new Matrix(n, R);
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < w; j++) os.set(i, j, rows.get(i)[j]);
                or.set(i, 0, rates.get(i));
                op.set(i, 0, probs.get(i));
                for (int r = 0; r < R; r++) {
                    st.set(i, r, starts.get(i)[r]);
                    pe.set(i, r, preempts.get(i)[r]);
                }
            }
            return new Ret.EventResult(os, or, op, st, pe);
        }
    }

    static double[] rowOf(Matrix m, int i) {
        double[] r = new double[m.getNumCols()];
        for (int j = 0; j < r.length; j++) r[j] = m.get(i, j);
        return r;
    }

    static Matrix asRow(double[] r) {
        Matrix m = new Matrix(1, r.length);
        for (int j = 0; j < r.length; j++) m.set(0, j, r[j]);
        return m;
    }

    static double[] tagRow(Ret.EventResult res, int i, boolean start, int R) {
        double[] out = new double[R];
        for (int r = 0; r < R; r++) out[r] = start ? res.startOf(i, r) : res.preemptOf(i, r);
        return out;
    }

    /**
     * {@code State.afterEvent} at a prepared setup/delay-off station, for the
     * ARV, DEP, SETUP and DELAYOFF events; null when the event is not handled
     * here (the ordinary handler then runs).
     */
    static Ret.EventResult afterEvent(NetworkStruct sn, int ind, Matrix inspace, EventType event, int jobClass,
                                      boolean isSimulation, EventCache eventCache, AfterEventContext ctx,
                                      boolean noPromote) {
        if (INNER.get() || isSimulation) {
            return null;
        }
        if (event != EventType.ARV && event != EventType.DEP && event != EventType.SETUP
                && event != EventType.DELAYOFF) {
            return null;
        }
        Info info = info(sn, ind);
        if (info == null) {
            return null;
        }
        int R = sn.nclasses;
        Acc acc = new Acc();
        if (event == EventType.SETUP || event == EventType.DELAYOFF) {
            localEvent(sn, ind, info, inspace, event, jobClass, acc);
            return acc.result(R);
        }
        for (int i = 0; i < inspace.getNumRows(); i++) {
            double[] row = rowOf(inspace, i);
            if (event == EventType.ARV) {
                for (Object[] v : arrivalVariants(sn, ind, info, row, jobClass)) {
                    Ret.EventResult res = inner(sn, ind, asRow((double[]) v[0]), event, jobClass, eventCache, ctx, noPromote);
                    collect(res, (Double) v[1], null, sn, ind, info, jobClass, acc, R);
                }
            } else {
                Ret.EventResult res = inner(sn, ind, asRow(row), event, jobClass, eventCache, ctx, noPromote);
                collect(res, 1.0, Boolean.TRUE, sn, ind, info, jobClass, acc, R);
            }
        }
        return acc.result(R);
    }

    private static Ret.EventResult inner(NetworkStruct sn, int ind, Matrix row, EventType event, int jobClass,
                                         EventCache eventCache, AfterEventContext ctx, boolean noPromote) {
        INNER.set(Boolean.TRUE);
        try {
            return State.afterEvent(sn, ind, row, event, jobClass, false, eventCache, ctx, noPromote);
        } finally {
            INNER.set(Boolean.FALSE);
        }
    }

    private static void collect(Ret.EventResult res, double weight, Boolean departure, NetworkStruct sn, int ind,
                                Info info, int jobClass, Acc acc, int R) {
        if (res == null || res.outspace == null || res.outspace.isEmpty()) {
            return;
        }
        Matrix o = res.outspace;
        for (int i = 0; i < o.getNumRows(); i++) {
            double rt = res.outrate.getNumElements() == 0 ? 0
                    : res.outrate.get(Math.min(i, res.outrate.getNumElements() - 1));
            double pr = res.outprob == null || i >= res.outprob.getNumElements() ? 1.0 : res.outprob.get(i);
            double[] st = tagRow(res, i, true, R);
            double[] pe = tagRow(res, i, false, R);
            double[] row = rowOf(o, i);
            if (departure == null) {
                acc.add(row, rt, weight * pr, st, pe);
            } else {
                // A DEPARTURE is the active half of its synchronization, and the
                // generator reads an active event's branching from its RATE only
                // (it multiplies in the passive outprob, not the active one), so
                // the delay-off phase split goes into the rate. In the probability
                // every phase got the full departure rate: a two-phase delay-off
                // law turned each departure into two.
                for (Object[] v : departureVariants(sn, ind, info, row, jobClass)) {
                    acc.add((double[]) v[0], rt * (Double) v[1], weight * pr, st, pe);
                }
            }
        }
    }

    /** SETUP and DELAYOFF clock moves of class {@code jobClass} (Python {@code setup_local_event}). */
    private static void localEvent(NetworkStruct sn, int ind, Info info, Matrix inspace, EventType event, int jobClass,
                                   Acc acc) {
        int R = sn.nclasses;
        Law l = (event == EventType.SETUP ? info.setup : info.delay).get(jobClass);
        if (l == null) {
            return;
        }
        double[] none = new double[R];
        for (int i = 0; i < inspace.getNumRows(); i++) {
            double[] row = rowOf(inspace, i);
            int base = blockStart(sn, ind, row.length);
            for (int k = 0; k < l.order(); k++) {
                double n = row[base + l.off + k];
                if (n <= 0) continue;
                for (int j = 0; j < l.order(); j++) {
                    if (j != k && l.T.get(k, j) > 0) {
                        double[] nw = row.clone();
                        nw[base + l.off + k] -= 1;
                        nw[base + l.off + j] += 1;
                        acc.add(nw, n * l.T.get(k, j), 1.0, none, none);
                    }
                }
                if (l.t[k] > 0) {
                    double[] nw = row.clone();
                    nw[base + l.off + k] -= 1;
                    if (event == EventType.SETUP) {
                        for (Object[] pv : promote(sn, ind, info, nw)) {
                            double[] st = new double[R];
                            int scls = (Integer) pv[2];
                            if (scls > 0) st[scls - 1] = 1;
                            // a local (active) event: the entry-phase split goes into the rate
                            acc.add((double[]) pv[0], n * l.t[k] * (Double) pv[1], 1.0, st, none);
                        }
                    } else {
                        nw[base] += 1; // the delay-off expires: the server turns OFF
                        acc.add(nw, n * l.t[k], 1.0, none, none);
                    }
                }
            }
        }
    }

    /** The server that finished its setup takes the head-of-line job: {@code [row, prob, start class (1-based)]}. */
    private static List<Object[]> promote(NetworkStruct sn, int ind, Info info, double[] row) {
        List<Object[]> out = new ArrayList<Object[]>();
        int ist = info.ist;
        Matrix K = Matrix.extractRows(sn.phasessz, ist, ist + 1, null);
        Matrix Ks = Matrix.extractRows(sn.phaseshift, ist, ist + 1, null);
        int n = row.length;
        int nbuf = n - (int) K.elementSum() - nvarSum(sn, ind);
        boolean any = false;
        for (int j = 0; j < nbuf; j++) if (row[j] > 0) any = true;
        if (nbuf <= 0 || !any) {
            out.add(new Object[]{row, 1.0, 0});
            return out;
        }
        int cls = (int) row[nbuf - 1] - 1;
        Matrix pie = sn.pie.get(sn.stations.get(ist)).get(sn.jobclasses.get(cls));
        for (int k = 0; k < (int) K.get(cls); k++) {
            double p = k < pie.getNumElements() ? pie.get(k) : 0.0;
            if (p <= 0) continue;
            double[] nw = row.clone();
            for (int j = nbuf - 1; j >= 1; j--) nw[j] = row[j - 1];
            nw[0] = 0;
            nw[nbuf + (int) Ks.get(cls) + k] += 1;
            out.add(new Object[]{nw, p, cls + 1});
        }
        return out;
    }

    /** Local sync action of a setup/delay-off clock (passive LOCAL). */
    public static jline.lang.Sync clockSync(EventType event, int ind, int r, int local) {
        jline.lang.Sync s = new jline.lang.Sync();
        s.active.put(0, new jline.lang.Event(event, ind, r, Double.NaN, new Matrix(0, 0), Double.NaN, Double.NaN));
        s.passive.put(0, new jline.lang.Event(EventType.LOCAL, local, r, 1.0, new Matrix(0, 0), Double.NaN, Double.NaN));
        return s;
    }
}

/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.io;

import jline.GlobalConstants;
import jline.lang.ClosedClass;
import jline.lang.JobClass;
import jline.lang.Mode;
import jline.lang.Network;
import jline.lang.OpenClass;
import jline.lang.RoutingMatrix;
import jline.lang.constant.ActivityPrecedenceType;
import jline.lang.constant.CallType;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.TimingStrategy;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.layered.SetupTask;
import jline.lang.layered.Task;
import jline.lang.nodes.Node;
import jline.lang.nodes.Place;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.Transition;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.processes.Markovian;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

import static jline.io.InputOutput.line_warning;
import static jline.io.InputOutput.mfilename;

/**
 * LayeredNetwork to Petri net (GSPN) translator.
 *
 * <p>JAR port of {@code python/line_solver/io/lqn2pn.py} and
 * {@code matlab/src/io/LQN2PN.m}; the three must stay in step and build the
 * same net: the same nodes, classes, populations and transition modes, in the
 * same order. See {@code _kb/06-solver-catalog.md} (LQN2PN) for the
 * construction and its caveats.</p>
 *
 * <p>The result is a {@link Network} of {@link Place} and {@link Transition}
 * nodes that keeps every layer of the model at once, so it can be solved
 * without SolverLN's layer decomposition.</p>
 *
 * <p>Construction:</p>
 * <ul>
 * <li>Every request travels as a token. A reference task replica is a closed
 * class whose population is the task multiplicity, waiting in the place
 * {@code <T>_think} and leaving it through a timed, infinite-server transition
 * with the think-time law. An entry with an open arrival process is an open
 * class fed by a Source and absorbed by a Sink at the reply.</li>
 * <li>A finite thread pool (a non-reference task of finite multiplicity) is a
 * closed class of thread tokens held in {@code <T>_free}. An immediate mode
 * {@code <E>_acq} takes one together with the request and parks it in
 * {@code <T>_busy}; the reply returns it.</li>
 * <li>An FCFS or SIRO processor is a closed class of processor tokens in
 * {@code <P>_free}. An immediate {@code <A>_get} mode takes one and the timed,
 * infinite-server {@code <A>_run} mode, with the host-demand law, returns it. A
 * PS processor has no tokens: its run modes are infinite-server with the
 * marking-dependent rate {@code g = min(1, c/n)}, n the jobs at the processor.
 * A phase-type demand (alpha, S) on a PS processor is expanded into one place
 * {@code <A>_ph<k>} per phase, entered by alpha through {@code <A>_start} and
 * left through exponential modes {@code <A>_run<k>} with rates S(k,j) and the
 * exit rates, all scaled by g, which is exact PS with phase-type service. Under
 * FCFS, SIRO and INF the run mode carries the demand law itself, of any family.
 * An infinite-server processor is the timed run mode alone.</li>
 * <li>An activity is its host demand, then its think time (thread kept,
 * processor released), then its call stages. Sequence and OR precedences are
 * place merges and weighted immediate modes, an AND-fork is one immediate mode
 * putting a token on every branch, an AND-join one immediate mode taking one
 * token from every branch.</li>
 * <li>A synchronous call moves the caller's token into the callee, whose
 * subgraph is copied per call site as in LQN2QN, so that the reply returns the
 * token to the right continuation. Its mean is unrolled into floor(m) stages
 * plus one Bernoulli stage.</li>
 * <li>An asynchronous call mints a token of a class of its own (population 0)
 * that walks the callee copy and is destroyed at its reply, while the caller
 * goes on.</li>
 * <li>Forwarding hands the request, with its continuation, to the target entry
 * and releases the forwarder's thread.</li>
 * <li>Phase 2: at the reply the request returns to the caller and the task's
 * thread token itself walks the phase-2 activities back to {@code <T>_free}; a
 * task without a thread pool mints a token for it instead.</li>
 * <li>Replication is materialised (one set of places and classes per replica,
 * with the fan-out block rule of LQN2QN) or pooled (r times the tokens).</li>
 * </ul>
 *
 * <p>Documented semantics: a contended thread pool or FCFS processor serves the
 * waiting requests in random order, which is exact where one call path queues
 * there; tokens are uncoloured within a class, so an AND-join in a task with
 * several threads may pair branches of different requests.</p>
 *
 * <p>Refused by name ({@link LineUnsupportedException}): cache tasks, setup and
 * function tasks, an AND-join quorum below its branch count, scheduling other
 * than FCFS, SIRO, PS and INF (reference tasks aside), admission constraints,
 * load and class dependence, server pools, and a host demand on a PS processor
 * that is not a renewal phase-type law ({@code PSNonPhaseType}: MAP, ME, RAP,
 * Det, Uniform, Gamma, ...).</p>
 *
 * <p>Usage: {@code Network pn = LQN2PN.convert(lqn);} or, to also read the
 * result map,</p>
 * <pre>
 *   LQN2PN t = new LQN2PN(lqn, "auto");
 *   Network pn = t.build();
 *   LQN2PN.ResultMap map = t.getMap();
 * </pre>
 */
public class LQN2PN {

    private static final int MAXCALLSTAGES = 20;
    private static final int MAXREPLINSTANCES = 128;
    /** Renewal phase-type laws a PS processor expands into one place per phase. */
    private static final List<String> PS_PHASE_TYPES = Arrays.asList("Exp", "Erlang", "HyperExp", "PH", "APH",
            "Coxian", "Cox2");
    /** Reply target meaning "absorb the token in the Sink". */
    private static final int SINK = -1;
    /** Reply target meaning "destroy the token" (asynchronous request). */
    private static final int NONE = -2;

    // ------------------------------------------------------------ result map

    /** A (place name, class name) pair naming where to read a measure. */
    public static final class Cell {
        public final String place;
        public final String jobClass;

        public Cell(String place, String jobClass) {
            this.place = place;
            this.jobClass = jobClass;
        }

        @Override
        public boolean equals(Object o) {
            if (!(o instanceof Cell)) {
                return false;
            }
            Cell c = (Cell) o;
            return place.equals(c.place) && jobClass.equals(c.jobClass);
        }

        @Override
        public int hashCode() {
            return place.hashCode() * 31 + jobClass.hashCode();
        }

        @Override
        public String toString() {
            return "(" + place + ", " + jobClass + ")";
        }
    }

    /**
     * Where to read a processor (replica). For FCFS and SIRO {@code busy} holds
     * the single busy cell and the utilisation is {@code QLen(busy)/mult}; for
     * PS and INF {@code run} lists the run cells and the utilisation is the sum
     * of their {@code QLen} divided by {@code mult}. The cell not used is null.
     * {@code mult} is infinite for an infinite-server processor.
     */
    public static final class ProcessorMap {
        public final String sched;
        public final double mult;
        public final List<Cell> busy;
        public final List<Cell> run;

        ProcessorMap(String sched, double mult, List<Cell> busy, List<Cell> run) {
            this.sched = sched;
            this.mult = mult;
            this.busy = busy;
            this.run = run;
        }
    }

    /**
     * Where to read a task (replica). A task with a thread pool has
     * {@code free} and {@code busy} cells (busy threads are
     * {@code mult - QLen(free)}); a reference task has a {@code think} cell
     * (think place, reference class). The cells not used are null.
     */
    public static final class TaskMap {
        public final double mult;
        public final Cell free;
        public final Cell busy;
        public final Cell think;

        TaskMap(double mult, Cell free, Cell busy, Cell think) {
            this.mult = mult;
            this.free = free;
            this.busy = busy;
            this.think = think;
        }
    }

    /**
     * Result map, keyed by LQN element name (replica-suffixed {@code _r<k>} for
     * k &gt; 1). The throughput of an entry or an activity is the sum of
     * {@code Tput} over its (place, class) cells.
     */
    public static final class ResultMap {
        public final Map<String, ProcessorMap> processors = new LinkedHashMap<String, ProcessorMap>();
        public final Map<String, TaskMap> tasks = new LinkedHashMap<String, TaskMap>();
        public final Map<String, List<Cell>> entries = new LinkedHashMap<String, List<Cell>>();
        public final Map<String, List<Cell>> activities = new LinkedHashMap<String, List<Cell>>();
    }

    // ------------------------------------------------------- internal records

    /** A pair key: (host index, replica), (task index, replica), (entry, replica). */
    private static final class Key {
        final int a;
        final int b;

        Key(int a, int b) {
            this.a = a;
            this.b = b;
        }

        @Override
        public boolean equals(Object o) {
            if (!(o instanceof Key)) {
                return false;
            }
            Key k = (Key) o;
            return a == k.a && b == k.b;
        }

        @Override
        public int hashCode() {
            return a * 1000003 + b;
        }
    }

    private static final class Arc {
        final int place;
        final int cls;
        final int n;

        Arc(int place, int cls, int n) {
            this.place = place;
            this.cls = cls;
            this.n = n;
        }
    }

    private static final class ModeRec {
        final String name;
        final List<Arc> ins;
        final List<Arc> outs;
        final Distribution dist;
        final double weight;
        List<Arc> inh;
        final Key ps;
        Mode k;

        ModeRec(String name, List<Arc> ins, List<Arc> outs, Distribution dist, double weight,
                List<Arc> inh, Key ps) {
            this.name = name;
            this.ins = ins;
            this.outs = outs;
            this.dist = dist;
            this.weight = weight;
            this.inh = inh;
            this.ps = ps;
        }
    }

    private static final class ClassRec {
        final String name;
        final boolean open;
        final int pop;
        Integer ref;
        final Distribution arrival;

        ClassRec(String name, boolean open, int pop, Integer ref, Distribution arrival) {
            this.name = name;
            this.open = open;
            this.pop = pop;
            this.ref = ref;
            this.arrival = arrival;
        }
    }

    /** A processor or thread pool: token class, free and busy places, size. */
    private static final class Res {
        final int cls;
        final int free;
        final int busy;
        final int mult;

        Res(int cls, int free, int busy, int mult) {
            this.cls = cls;
            this.free = free;
            this.busy = busy;
            this.mult = mult;
        }
    }

    /** A weighted option of a choice: its weight and the outputs it fires. */
    private static final class Opt {
        final double w;
        final List<Arc> outs;

        Opt(double w, List<Arc> outs) {
            this.w = w;
            this.outs = outs;
        }
    }

    /** A forwarding option: its weight and the request place of the target. */
    private static final class FwdOpt {
        final double w;
        final int req;

        FwdOpt(double w, int req) {
            this.w = w;
            this.req = req;
        }
    }

    private static final class Stage {
        final int target;
        final double prob;
        final boolean isasync;

        Stage(int target, double prob, boolean isasync) {
            this.target = target;
            this.prob = prob;
            this.isasync = isasync;
        }
    }

    /** The marking-dependent PS rate g = min(1, cap/n) over a processor's run cells. */
    private static final class PsRate implements SerializableFunction<Matrix, Double> {
        private static final long serialVersionUID = 1L;
        private final int[] rows;
        private final int[] cols;
        private final double cap;

        PsRate(int[] rows, int[] cols, double cap) {
            this.rows = rows;
            this.cols = cols;
            this.cap = cap;
        }

        @Override
        public Double apply(Matrix mk) {
            double n = 0.0;
            for (int i = 0; i < rows.length; i++) {
                n += mk.get(rows[i], cols[i]);
            }
            return n <= cap ? 1.0 : cap / n;
        }
    }

    // ------------------------------------------------------------------ state

    private final LayeredNetwork lqn;
    private final String replication;
    private LayeredNetworkStruct lsn;
    private Map<Integer, String> names;

    private int[] replRaw;
    private boolean materialize;

    private final Map<String, Integer> usedNode = new HashMap<String, Integer>();
    private final Map<String, Integer> usedClass = new HashMap<String, Integer>();

    private final List<String> placeName = new ArrayList<String>();
    private final List<Boolean> placePinned = new ArrayList<Boolean>();
    private final List<Integer> uf = new ArrayList<Integer>();

    private final List<ClassRec> classes = new ArrayList<ClassRec>();
    private final LinkedHashMap<String, List<ModeRec>> transitions = new LinkedHashMap<String, List<ModeRec>>();
    /** Initial marking as rows {place, class, tokens}; each (place, class) appears once. */
    private final List<int[]> marking = new ArrayList<int[]>();

    private final LinkedHashMap<Key, Res> cpu = new LinkedHashMap<Key, Res>();
    private final LinkedHashMap<Key, List<int[]>> psPos = new LinkedHashMap<Key, List<int[]>>();
    private final LinkedHashMap<Key, List<String>> psModes = new LinkedHashMap<Key, List<String>>();
    private final LinkedHashMap<Key, List<int[]>> runPos = new LinkedHashMap<Key, List<int[]>>();
    private final LinkedHashMap<Key, Res> thr = new LinkedHashMap<Key, Res>();
    private final LinkedHashMap<Key, Integer> ph2cls = new LinkedHashMap<Key, Integer>();
    private final LinkedHashMap<String, List<int[]>> actMap = new LinkedHashMap<String, List<int[]>>();
    private final LinkedHashMap<String, List<int[]>> entryMap = new LinkedHashMap<String, List<int[]>>();
    private final LinkedHashMap<Key, Integer> thinkPlace = new LinkedHashMap<Key, Integer>();
    private final List<Key> entryStack = new ArrayList<Key>();

    private Network model;
    private ResultMap resultMap;

    // -------------------------------------------------------------- public API

    /**
     * Converts a LayeredNetwork into a Petri net with automatic replication
     * handling (materialised up to 128 task instantiations, pooled beyond).
     *
     * @param lqn the layered network
     * @return the Petri net
     */
    public static Network convert(LayeredNetwork lqn) {
        return new LQN2PN(lqn, "auto").build();
    }

    /**
     * Converts a LayeredNetwork into a Petri net.
     *
     * @param lqn         the layered network
     * @param replication {@code "auto"}, {@code "materialize"} or {@code "pool"}, as in LQN2QN
     * @return the Petri net
     */
    public static Network convert(LayeredNetwork lqn, String replication) {
        return new LQN2PN(lqn, replication).build();
    }

    /**
     * @param lqn         the layered network
     * @param replication {@code "auto"}, {@code "materialize"} or {@code "pool"}
     * @throws LineInputException ({@code LINE:input:Argument}) on any other replication value
     */
    public LQN2PN(LayeredNetwork lqn, String replication) {
        if (!"auto".equals(replication) && !"materialize".equals(replication) && !"pool".equals(replication)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "LQN2PN: replication must be 'auto', 'materialize' or 'pool'.");
        }
        this.lqn = lqn;
        this.replication = replication;
    }

    /**
     * Builds the Petri net on the first call and returns the same Network on
     * every later call.
     *
     * @return the Petri net, named {@code <lqn name>-PN}
     */
    public Network build() {
        if (model == null) {
            construct();
        }
        return model;
    }

    /**
     * Returns the result map, building the net first if needed. It has four
     * maps keyed by LQN element name:
     * <ul>
     * <li>{@code processors}: name to {@link ProcessorMap} (sched, mult, and the
     * {@code busy} cell for FCFS/SIRO or the {@code run} cells for PS/INF);</li>
     * <li>{@code tasks}: name to {@link TaskMap} (the thread-pool {@code free}
     * and {@code busy} cells, or the reference task {@code think} cell);</li>
     * <li>{@code entries}: name to the (request place, class) cells of every
     * copy of the entry;</li>
     * <li>{@code activities}: name to the (entry place, class) cells of every
     * copy of the activity.</li>
     * </ul>
     *
     * @return the result map
     */
    public ResultMap getMap() {
        build();
        return resultMap;
    }

    // ---------------------------------------------------------- construction

    private void construct() {
        lsn = lqn.getStruct();
        names = lsn.names;

        // ------------------------------------------------------- refusals
        Map<Integer, Task> tasksObj = lqn.getTasks();
        for (int t = 0; t < lsn.ntasks; t++) {
            int tidx = lsn.tshift + t;
            if (lsn.iscache != null && tidx < lsn.iscache.getNumElements() && lsn.iscache.get(tidx) != 0) {
                throw unsupported("cache task " + names.get(tidx) + " has no Petri net image.", "CacheTask");
            }
            Task tobj = tasksObj == null ? null : tasksObj.get(t);
            boolean setup = tobj instanceof SetupTask;
            if (setup || (lsn.hassetup != null && lsn.hassetup.getNumElements() > tidx
                    && lsn.hassetup.get(tidx) != 0)) {
                throw unsupported("setup or function task " + names.get(tidx) + " is not represented.",
                        "SetupTask");
            }
        }
        if (lsn.lincon != null && !lsn.lincon.isEmpty()) {
            throw unsupported("admission constraints are not represented.", "AdmissionConstraint");
        }
        if ((lsn.lldscaling != null && !lsn.lldscaling.isEmpty())
                || (lsn.cdscaling != null && !lsn.cdscaling.isEmpty())
                || (lsn.jdscaling != null && !lsn.jdscaling.isEmpty())) {
            throw unsupported("load, class or joint dependence is not represented.", "LoadDependence");
        }
        if (lsn.pools != null && !lsn.pools.isEmpty()) {
            throw unsupported("heterogeneous server pools are not represented.", "ServerPools");
        }
        for (int h = 0; h < lsn.nhosts; h++) {
            SchedStrategy s = schedOf(h);
            if (s != SchedStrategy.FCFS && s != SchedStrategy.SIRO && s != SchedStrategy.PS
                    && s != SchedStrategy.INF) {
                throw unsupported("processor " + names.get(h) + " has scheduling " + s.name()
                        + "; only FCFS, SIRO, PS and INF are represented.", "SchedStrategy");
            }
        }
        for (int t = 0; t < lsn.ntasks; t++) {
            int tidx = lsn.tshift + t;
            SchedStrategy s = schedOf(tidx);
            if (s != SchedStrategy.FCFS && s != SchedStrategy.SIRO && s != SchedStrategy.PS
                    && s != SchedStrategy.INF && s != SchedStrategy.REF) {
                throw unsupported("task " + names.get(tidx) + " has scheduling " + s.name()
                        + "; only FCFS, SIRO, PS, INF and REF are represented.", "SchedStrategy");
            }
        }
        if (lsn.actquorum != null) {
            for (int j = lsn.ashift; j < lsn.ashift + lsn.nacts; j++) {
                if (j >= lsn.actquorum.getNumElements()) {
                    continue;
                }
                int q = (int) lsn.actquorum.get(j);
                int nb = countAndJoinBranches(j);
                if (1 <= q && q < nb) {
                    throw unsupported("AND-join " + names.get(j) + " has quorum " + q + " of " + nb
                            + " branches.", "AndJoinQuorum");
                }
            }
        }

        List<Integer> refTaskIndices = new ArrayList<Integer>();
        for (int t = 0; t < lsn.ntasks; t++) {
            int tidx = lsn.tshift + t;
            if (lsn.isref.get(tidx) == 1) {
                refTaskIndices.add(tidx);
            }
        }
        Map<Integer, Distribution> arrivalMap = lsn.arrival != null ? lsn.arrival
                : new HashMap<Integer, Distribution>();
        List<Integer> openEntries = new ArrayList<Integer>();
        for (int e = lsn.eshift; e < lsn.eshift + lsn.nentries; e++) {
            Distribution arv = arrivalMap.get(e);
            if (arv != null && arv.getMean() > GlobalConstants.FineTol
                    && arv.getMean() != Double.POSITIVE_INFINITY) {
                openEntries.add(e);
            }
        }
        if (refTaskIndices.isEmpty() && openEntries.isEmpty()) {
            throw new LineInputException(ErrorId.input("Model"),
                    "LQN2PN: the LQN has no reference task and no open arrival.");
        }

        // ---------------------------------------------------- replication
        replRaw = new int[lsn.nhosts + lsn.ntasks + 1];
        java.util.Arrays.fill(replRaw, 1);
        if (lsn.repl != null) {
            int nraw = Math.min(lsn.repl.getNumElements(), lsn.nhosts + lsn.ntasks);
            for (int i = 0; i < nraw; i++) {
                replRaw[i] = Math.max(1, (int) lsn.repl.get(i));
            }
        }
        List<Integer> replicated = new ArrayList<Integer>();
        for (int i = 0; i < lsn.nhosts + lsn.ntasks; i++) {
            if (replRaw[i] > 1) {
                replicated.add(i);
            }
        }
        materialize = !replicated.isEmpty() && ("materialize".equals(replication)
                || ("auto".equals(replication)
                && replInstantiations(refTaskIndices, openEntries) <= MAXREPLINSTANCES));
        if (!replicated.isEmpty() && !materialize) {
            warn("LQN2PN: replication of " + names.get(replicated.get(0)) + " is pooled: its replicas become r "
                    + "times the tokens of one processor, thread pool or reference population.");
        }

        // ------------------------------------------ reference tasks, open
        for (int refTidx : refTaskIndices) {
            for (int rep = 0; rep < nrep(refTidx); rep++) {
                String tname = suffixed(names.get(refTidx), rep);
                int tp = newPlace(tname + "_think", true);
                int pop = (int) multOf(refTidx) * poolFactor(refTidx);
                int cls = newClass(tname, false, pop, tp, null);
                marking.add(new int[]{tp, cls, pop});
                thinkPlace.put(new Key(refTidx, rep), tp);
                List<Integer> reqs = new ArrayList<Integer>();
                for (int eidx : listOf(lsn.entriesof, refTidx)) {
                    Integer r = expandEntry(eidx, rep, cls, tp);
                    if (r != null) {
                        reqs.add(r);
                    }
                }
                if (reqs.isEmpty()) {
                    continue;
                }
                Distribution dist = thinkOf(refTidx);
                int post = tp;
                if (dist != null) {
                    post = newPlace(tname + "_ready", false);
                    String tt = newTransition(tname + "_thinking");
                    addMode(tt, arcs(new Arc(tp, cls, 1)), arcs(new Arc(post, cls, 1)), dist, 1.0, null);
                }
                if (reqs.size() == 1) {
                    alias(post, reqs.get(0));
                } else {
                    String tc = newTransition(tname + "_entry");
                    for (int r : reqs) {
                        addMode(tc, arcs(new Arc(post, cls, 1)), arcs(new Arc(r, cls, 1)), null, 1.0, null);
                    }
                }
            }
        }

        List<int[]> openSrc = new ArrayList<int[]>();
        for (int eidx : openEntries) {
            int etidx = (int) lsn.parent.get(eidx);
            for (int rep = 0; rep < nrep(etidx); rep++) {
                int cls = newClass(suffixed(names.get(eidx) + "_arrival", rep), true, 0, null,
                        arrivalMap.get(eidx));
                Integer r = expandEntry(eidx, rep, cls, SINK);
                if (r == null) {
                    warn("LQN2PN: open arrival entry " + names.get(eidx) + " has no bound activity; ignored.");
                    continue;
                }
                classes.get(cls).ref = r;
                openSrc.add(new int[]{cls, r});
            }
        }

        // PS run modes read the jobs at every run place of their processor through
        // never-binding inhibitor arcs, so the rate function sees them in all codebases.
        // 1e9, not MaxInt: Matrix.set(int, int, int) reads Integer.MAX_VALUE as +Inf,
        // so a MaxInt threshold silently drops the arc and n counts the own place only.
        int big = 1000000000;
        for (List<ModeRec> tlist : transitions.values()) {
            for (ModeRec md : tlist) {
                if (md.ps != null) {
                    int ownPlace = find(md.ins.get(0).place);
                    int ownCls = md.ins.get(0).cls;
                    List<Arc> inh = new ArrayList<Arc>();
                    for (int[] pc : psPos.get(md.ps)) {
                        if (!(find(pc[0]) == ownPlace && pc[1] == ownCls)) {
                            inh.add(new Arc(pc[0], pc[1], big));
                        }
                    }
                    md.inh = inh;
                }
            }
        }

        // ------------------------------------------------------- emission
        model = new Network(lqn.getName() + "-PN");
        Set<Integer> usedPlaces = new TreeSet<Integer>();
        boolean needsSink = false;
        for (List<ModeRec> tlist : transitions.values()) {
            for (ModeRec md : tlist) {
                for (Arc a : md.ins) {
                    if (a.place != SINK) {
                        usedPlaces.add(find(a.place));
                    }
                }
                for (Arc a : md.outs) {
                    if (a.place != SINK) {
                        usedPlaces.add(find(a.place));
                    } else {
                        needsSink = true;
                    }
                }
                for (Arc a : md.inh) {
                    if (a.place != SINK) {
                        usedPlaces.add(find(a.place));
                    }
                }
            }
        }
        for (ClassRec c : classes) {
            if (c.ref != null) {
                usedPlaces.add(find(c.ref));
            }
        }
        for (int[] mk : marking) {
            usedPlaces.add(find(mk[0]));
        }
        Source source = openSrc.isEmpty() ? null : new Source(model, "Source");
        Sink sink = (needsSink || !openSrc.isEmpty()) ? new Sink(model, "Sink") : null;
        TreeMap<Integer, Place> pnode = new TreeMap<Integer, Place>();
        for (int p : usedPlaces) {
            pnode.put(p, new Place(model, placeName.get(p)));
        }
        LinkedHashMap<String, Transition> tnode = new LinkedHashMap<String, Transition>();
        for (Map.Entry<String, List<ModeRec>> en : transitions.entrySet()) {
            if (!en.getValue().isEmpty()) {
                tnode.put(en.getKey(), new Transition(model, en.getKey()));
            }
        }

        List<JobClass> cobj = new ArrayList<JobClass>();
        for (ClassRec c : classes) {
            JobClass jc;
            if (c.open) {
                jc = new OpenClass(model, c.name, 0);
                if (source != null) {
                    source.setArrival(jc, c.arrival);
                }
            } else {
                jc = new ClosedClass(model, c.name, c.pop, (Place) nodeOf(c.ref, pnode, sink), 0);
            }
            cobj.add(jc);
        }

        RoutingMatrix rm = model.initRoutingMatrix();
        for (Map.Entry<String, List<ModeRec>> en : transitions.entrySet()) {
            if (en.getValue().isEmpty()) {
                continue;
            }
            Transition tr = tnode.get(en.getKey());
            for (ModeRec md : en.getValue()) {
                Mode k = tr.addMode(md.name);
                if (md.dist == null) {
                    tr.setTimingStrategy(k, TimingStrategy.IMMEDIATE);
                    tr.setFiringWeights(k, md.weight);
                } else {
                    tr.setDistribution(k, md.dist);
                    tr.setNumberOfServers(k, GlobalConstants.MaxInt);
                }
                for (Arc a : md.ins) {
                    Node pn = nodeOf(a.place, pnode, sink);
                    tr.setEnablingConditions(k, cobj.get(a.cls), (Place) pn, a.n);
                    rm.set(cobj.get(a.cls), cobj.get(a.cls), pn, tr, 1.0);
                }
                for (Arc a : md.outs) {
                    Node pn = nodeOf(a.place, pnode, sink);
                    tr.setFiringOutcome(k, cobj.get(a.cls), pn, a.n);
                    rm.set(cobj.get(a.cls), cobj.get(a.cls), tr, pn, 1.0);
                }
                for (Arc a : md.inh) {
                    tr.setInhibitingConditions(k, cobj.get(a.cls), (Place) nodeOf(a.place, pnode, sink), a.n);
                }
                md.k = k;
            }
        }
        for (int[] cr : openSrc) {
            rm.set(cobj.get(cr[0]), cobj.get(cr[0]), source, nodeOf(cr[1], pnode, sink), 1.0);
        }
        model.link(rm);

        // Rate functions need node and class indices, fixed once the net is linked.
        for (Map.Entry<Key, List<String>> en : psModes.entrySet()) {
            Key hkey = en.getKey();
            if (cpu.containsKey(hkey)) {
                continue;
            }
            int h = hkey.a;
            double cap = (double) ((int) multOf(h) * poolFactor(h));
            TreeSet<Long> cellSet = new TreeSet<Long>();
            for (int[] pc : psPos.get(hkey)) {
                long ni = nodeOf(pc[0], pnode, sink).getNodeIndex();
                long ci = cobj.get(pc[1]).getIndex() - 1;
                cellSet.add((ni << 32) | ci);
            }
            int[] rows = new int[cellSet.size()];
            int[] cols = new int[cellSet.size()];
            int i = 0;
            for (long cell : cellSet) {
                rows[i] = (int) (cell >>> 32);
                cols[i] = (int) (cell & 0xffffffffL);
                i++;
            }
            PsRate g = new PsRate(rows, cols, cap);
            for (String tname : en.getValue()) {
                for (ModeRec md : transitions.get(tname)) {
                    tnode.get(tname).setFiringRateDependence(md.k, g);
                }
            }
        }

        int nK = cobj.size();
        for (Map.Entry<Integer, Place> en : pnode.entrySet()) {
            Matrix st = new Matrix(1, nK);
            for (int[] mk : marking) {
                if (find(mk[0]) == en.getKey()) {
                    st.set(0, mk[1], st.get(0, mk[1]) + mk[2]);
                }
            }
            en.getValue().setState(st);
        }

        buildMap(pnode, sink, cobj);
    }

    private void buildMap(TreeMap<Integer, Place> pnode, Sink sink, List<JobClass> cobj) {
        ResultMap m = new ResultMap();
        for (int h = 0; h < lsn.nhosts; h++) {
            for (int rep = 0; rep < nrep(h); rep++) {
                Key hkey = new Key(h, rep);
                String name = suffixed(names.get(h), rep);
                if (cpu.containsKey(hkey)) {
                    Res r = cpu.get(hkey);
                    List<Cell> busy = new ArrayList<Cell>();
                    busy.add(new Cell(nodeOf(r.busy, pnode, sink).getName(), cobj.get(r.cls).getName()));
                    m.processors.put(name, new ProcessorMap(schedOf(h).name(), r.mult, busy, null));
                } else if (runPos.containsKey(hkey)) {
                    double mm = multOf(h) * poolFactor(h);
                    m.processors.put(name, new ProcessorMap(schedOf(h).name(),
                            mm >= 1e9 ? Double.POSITIVE_INFINITY : mm, null,
                            cells(runPos.get(hkey), pnode, sink, cobj)));
                }
            }
        }
        for (Map.Entry<Key, Res> en : thr.entrySet()) {
            Key tkey = en.getKey();
            Res r = en.getValue();
            String cname = cobj.get(r.cls).getName();
            m.tasks.put(suffixed(names.get(tkey.a), tkey.b), new TaskMap(r.mult,
                    new Cell(nodeOf(r.free, pnode, sink).getName(), cname),
                    new Cell(nodeOf(r.busy, pnode, sink).getName(), cname), null));
        }
        for (Map.Entry<Key, Integer> en : thinkPlace.entrySet()) {
            int t = en.getKey().a;
            int rep = en.getKey().b;
            String tn = suffixed(names.get(t), rep);
            m.tasks.put(tn, new TaskMap((int) multOf(t) * poolFactor(t), null, null,
                    new Cell(nodeOf(en.getValue(), pnode, sink).getName(), tn)));
        }
        for (Map.Entry<String, List<int[]>> en : entryMap.entrySet()) {
            m.entries.put(en.getKey(), cells(en.getValue(), pnode, sink, cobj));
        }
        for (Map.Entry<String, List<int[]>> en : actMap.entrySet()) {
            m.activities.put(en.getKey(), cells(en.getValue(), pnode, sink, cobj));
        }
        resultMap = m;
    }

    private List<Cell> cells(List<int[]> lst, TreeMap<Integer, Place> pnode, Sink sink, List<JobClass> cobj) {
        List<Cell> out = new ArrayList<Cell>();
        for (int[] pc : lst) {
            Cell item = new Cell(nodeOf(pc[0], pnode, sink).getName(), cobj.get(pc[1]).getName());
            if (!out.contains(item)) {
                out.add(item);
            }
        }
        return out;
    }

    private Node nodeOf(int p, TreeMap<Integer, Place> pnode, Sink sink) {
        return p == SINK ? sink : pnode.get(find(p));
    }

    // ---------------------------------------------------------- net records

    private int newPlace(String base, boolean pinned) {
        placeName.add(unique(base, usedNode));
        placePinned.add(pinned);
        uf.add(uf.size());
        return placeName.size() - 1;
    }

    private int find(int p) {
        while (uf.get(p) != p) {
            uf.set(p, uf.get(uf.get(p)));
            p = uf.get(p);
        }
        return p;
    }

    /**
     * The two places are one position: keep the pinned (named resource) one,
     * else the one created first.
     */
    private void alias(int a, int b) {
        int ra = find(a);
        int rb = find(b);
        if (ra == rb) {
            return;
        }
        boolean pa = placePinned.get(ra);
        boolean pb = placePinned.get(rb);
        if (pa && pb) {
            throw new LineInternalException(ErrorId.internal("Invariant"),
                    "LQN2PN: internal error, two resource places merged (" + placeName.get(ra) + ", "
                            + placeName.get(rb) + ").");
        }
        int keep;
        int drop;
        if (pa || (!pb && ra < rb)) {
            keep = ra;
            drop = rb;
        } else {
            keep = rb;
            drop = ra;
        }
        uf.set(drop, keep);
    }

    private int newClass(String base, boolean open, int pop, Integer ref, Distribution arrival) {
        classes.add(new ClassRec(unique(base, usedClass), open, pop, ref, arrival));
        return classes.size() - 1;
    }

    private String newTransition(String base) {
        String tname = unique(base, usedNode);
        transitions.put(tname, new ArrayList<ModeRec>());
        return tname;
    }

    /** dist null is an immediate mode; a timed mode is infinite-server. */
    private void addMode(String tname, List<Arc> ins, List<Arc> outs, Distribution dist, double weight, Key ps) {
        List<ModeRec> lst = transitions.get(tname);
        String name = lst.isEmpty() ? tname : tname + "_" + (lst.size() + 1);
        lst.add(new ModeRec(name, new ArrayList<Arc>(ins), new ArrayList<Arc>(outs), dist, weight,
                new ArrayList<Arc>(), ps));
    }

    /**
     * Token tok at place src takes one of options, each (weight, outputs). A
     * single certain option without side outputs is a place merge.
     */
    private void choice(String tbase, int src, int tok, List<Opt> options) {
        List<Opt> kept = new ArrayList<Opt>();
        for (Opt o : options) {
            if (o.w > GlobalConstants.FineTol) {
                kept.add(o);
            }
        }
        if (kept.isEmpty()) {
            return;
        }
        if (kept.size() == 1 && kept.get(0).outs.size() == 1 && kept.get(0).outs.get(0).cls == tok
                && kept.get(0).outs.get(0).place != SINK) {
            alias(src, kept.get(0).outs.get(0).place);
            return;
        }
        String tname = newTransition(tbase);
        for (Opt o : kept) {
            addMode(tname, arcs(new Arc(src, tok, 1)), o.outs, null, o.w, null);
        }
    }

    // ------------------------------------------------------------ resources

    private Res cpuOf(Key hkey) {
        Res r = cpu.get(hkey);
        if (r == null) {
            int h = hkey.a;
            int m = hkey.b;
            int c = (int) multOf(h) * poolFactor(h);
            int free = newPlace(suffixed(names.get(h) + "_free", m), true);
            int busy = newPlace(suffixed(names.get(h) + "_busy", m), true);
            int cls = newClass(suffixed(names.get(h) + "_cpu", m), false, c, free, null);
            marking.add(new int[]{free, cls, c});
            r = new Res(cls, free, busy, c);
            cpu.put(hkey, r);
        }
        return r;
    }

    private boolean hasPool(int tidx) {
        return lsn.isref.get(tidx) == 0 && multOf(tidx) < 1e9 && schedOf(tidx) != SchedStrategy.INF;
    }

    private Res thrOf(Key tkey) {
        Res r = thr.get(tkey);
        if (r == null) {
            int t = tkey.a;
            int m = tkey.b;
            int c = (int) multOf(t) * poolFactor(t);
            int free = newPlace(suffixed(names.get(t) + "_free", m), true);
            int busy = newPlace(suffixed(names.get(t) + "_busy", m), true);
            int cls = newClass(suffixed(names.get(t) + "_thread", m), false, c, free, null);
            marking.add(new int[]{free, cls, c});
            r = new Res(cls, free, busy, c);
            thr.put(tkey, r);
        }
        return r;
    }

    private int ph2Of(Key tkey, int refPlace) {
        Integer c = ph2cls.get(tkey);
        if (c == null) {
            c = newClass(suffixed(names.get(tkey.a) + "_ph2", tkey.b), false, 0, refPlace, null);
            ph2cls.put(tkey, c);
        }
        return c;
    }

    private void demandSeg(int aidx, int tidx, int trep, int tok, int cur, int nxt, Distribution dist) {
        Key hkey = hostKey(tidx, trep);
        int h = hkey.a;
        SchedStrategy s = schedOf(h);
        String aname = suffixed(names.get(aidx), trep);
        if (multOf(h) >= 1e9 || s == SchedStrategy.INF) {
            String tname = newTransition(aname + "_run");
            addMode(tname, arcs(new Arc(cur, tok, 1)), arcs(new Arc(nxt, tok, 1)), dist, 1.0, null);
            listIn(runPos, hkey).add(new int[]{cur, tok});
        } else if (s == SchedStrategy.PS) {
            if (!PS_PHASE_TYPES.contains(dist.getClass().getSimpleName())) {
                throw unsupported("activity " + names.get(aidx) + " has a " + dist.getClass().getSimpleName()
                        + " host demand on PS processor " + names.get(h) + "; only phase-type demands ("
                        + String.join(", ", PS_PHASE_TYPES) + ") have an exact image in the net, fit one first "
                        + "(e.g. APH.fitMeanAndSCV).", "PSNonPhaseType");
            }
            Markovian mk = (Markovian) dist;
            Matrix alpha = mk.getInitProb();
            Matrix S = mk.getSubgenerator();
            int K = alpha.length();
            List<String> pm = psModes.get(hkey);
            if (pm == null) {
                pm = new ArrayList<String>();
                psModes.put(hkey, pm);
            }
            listIn(psPos, hkey);
            if (K == 1) {
                // One phase: the run mode itself, scaled by min(1, c/n).
                Distribution d1 = dist instanceof Exp ? dist : new Exp(-S.get(0, 0));
                String tname = newTransition(aname + "_run");
                addMode(tname, arcs(new Arc(cur, tok, 1)), arcs(new Arc(nxt, tok, 1)), d1, 1.0, hkey);
                listIn(psPos, hkey).add(new int[]{cur, tok});
                pm.add(tname);
                listIn(runPos, hkey).add(new int[]{cur, tok});
                return;
            }
            // Phase-type demand (alpha, S): one place per phase, entered by alpha
            // through immediate modes, and one exponential mode per phase move and
            // per exit, each scaled by min(1, c/n) with n counted over every phase
            // place of the processor. Each job's phase then advances at rate
            // S(j,k)*min(1,c/n), which is the PS queue with phase-type service.
            int[] ph = new int[K];
            for (int k = 0; k < K; k++) {
                ph[k] = newPlace(aname + "_ph" + (k + 1), false);
            }
            List<Opt> opts = new ArrayList<Opt>();
            double asum = 0.0;
            for (int k = 0; k < K; k++) {
                opts.add(new Opt(alpha.get(k), arcs(new Arc(ph[k], tok, 1))));
                asum += alpha.get(k);
            }
            if (1.0 - asum > GlobalConstants.FineTol) {
                opts.add(new Opt(1.0 - asum, arcs(new Arc(nxt, tok, 1))));
            }
            choice(aname + "_start", cur, tok, opts);
            for (int j = 0; j < K; j++) {
                String tname = newTransition(aname + "_run" + (j + 1));
                double ext = 0.0;
                for (int k = 0; k < K; k++) {
                    ext -= S.get(j, k);
                }
                for (int k = 0; k < K; k++) {
                    if (k != j && S.get(j, k) > GlobalConstants.FineTol) {
                        addMode(tname, arcs(new Arc(ph[j], tok, 1)), arcs(new Arc(ph[k], tok, 1)),
                                new Exp(S.get(j, k)), 1.0, hkey);
                    }
                }
                if (ext > GlobalConstants.FineTol) {
                    addMode(tname, arcs(new Arc(ph[j], tok, 1)), arcs(new Arc(nxt, tok, 1)), new Exp(ext), 1.0, hkey);
                }
                pm.add(tname);
            }
            for (int k = 0; k < K; k++) {
                listIn(psPos, hkey).add(new int[]{ph[k], tok});
                listIn(runPos, hkey).add(new int[]{ph[k], tok});
            }
        } else {
            Res r = cpuOf(hkey);
            int srv = newPlace(aname + "_srv", false);
            String tg = newTransition(aname + "_get");
            addMode(tg, arcs(new Arc(cur, tok, 1), new Arc(r.free, r.cls, 1)),
                    arcs(new Arc(srv, tok, 1), new Arc(r.busy, r.cls, 1)), null, 1.0, null);
            String tr = newTransition(aname + "_run");
            addMode(tr, arcs(new Arc(srv, tok, 1), new Arc(r.busy, r.cls, 1)),
                    arcs(new Arc(nxt, tok, 1), new Arc(r.free, r.cls, 1)), dist, 1.0, null);
        }
    }

    /**
     * Copy of the subgraph of entry eidx (replica trep of its task) walked by
     * token class tok, which goes to ret at the reply: a place, SINK, or NONE to
     * destroy it. Returns the request place, or null if not expandable.
     */
    private Integer expandEntry(int eidx, int trep, int tok, int ret) {
        Key key = new Key(eidx, trep);
        if (entryStack.contains(key)) {
            warn("LQN2PN: recursive call cycle at entry " + names.get(eidx) + " truncated.");
            return null;
        }
        List<Integer> localActs = listOf(lsn.actsof, eidx);
        Integer bound = null;
        for (int a : localActs) {
            if (lsn.graph.get(eidx, a) != 0) {
                bound = a;
                break;
            }
        }
        if (bound == null) {
            return null;
        }
        entryStack.add(key);
        try {
            return new Expansion(eidx, trep, tok, ret, localActs).run(bound);
        } finally {
            entryStack.remove(entryStack.size() - 1);
        }
    }

    /** One AND-join met while expanding an entry. */
    private static final class JoinRec {
        final int owner;
        /** predecessor aidx to {place, class, phase}, in arrival order. */
        final LinkedHashMap<Integer, int[]> inputs = new LinkedHashMap<Integer, int[]>();
        boolean done;

        JoinRec(int owner) {
            this.owner = owner;
        }
    }

    /** The per-call-site state of expand_entry and its nested helpers. */
    private final class Expansion {
        final int eidx;
        final int trep;
        final int tok;
        final int ret;
        final List<Integer> localActs;
        final int tidx;
        final Key tkey;
        final Res pool;
        final Map<Long, Integer> visited = new HashMap<Long, Integer>();
        final LinkedHashMap<Integer, JoinRec> joins = new LinkedHashMap<Integer, JoinRec>();
        final List<Integer> forkStack = new ArrayList<Integer>();
        List<FwdOpt> fwdCache;

        Expansion(int eidx, int trep, int tok, int ret, List<Integer> localActs) {
            this.eidx = eidx;
            this.trep = trep;
            this.tok = tok;
            this.ret = ret;
            this.localActs = localActs;
            this.tidx = (int) lsn.parent.get(eidx);
            this.tkey = new Key(tidx, trep);
            String ename = suffixed(names.get(eidx), trep);
            this.ename = ename;
            this.req = newPlace(ename + "_req", false);
            listIn(entryMap, trep == 0 ? names.get(eidx) : ename).add(new int[]{req, tok});
            this.pool = hasPool(tidx) ? thrOf(tkey) : null;
        }

        final String ename;
        final int req;

        Integer run(int bound) {
            int start = walk(bound, 1, null);
            if (pool != null) {
                String tname = newTransition(ename + "_acq");
                addMode(tname, arcs(new Arc(req, tok, 1), new Arc(pool.free, pool.cls, 1)),
                        arcs(new Arc(start, tok, 1), new Arc(pool.busy, pool.cls, 1)), null, 1.0, null);
            } else {
                alias(req, start);
            }
            return req;
        }

        boolean repliesHere(int aidx) {
            if (lsn.replygraph == null) {
                return false;
            }
            int a = aidx - lsn.ashift;
            int e = eidx - lsn.eshift;
            if (a < 0 || a >= lsn.replygraph.getNumRows() || e < 0 || e >= lsn.replygraph.getNumCols()) {
                return false;
            }
            return lsn.replygraph.get(a, e) != 0;
        }

        int tokOf(int phase, int refPlace) {
            if (phase == 1) {
                return tok;
            }
            return pool != null ? pool.cls : ph2Of(tkey, refPlace);
        }

        List<Arc> retOuts() {
            List<Arc> out = new ArrayList<Arc>();
            if (ret != NONE) {
                out.add(new Arc(ret, tok, 1));
            }
            return out;
        }

        List<FwdOpt> forwards() {
            if (fwdCache == null) {
                List<FwdOpt> opts = new ArrayList<FwdOpt>();
                for (double[] f : forwardingOf(eidx)) {
                    int target = (int) f[0];
                    double p = f[1];
                    int[] reps = targetReplicas(tidx, trep, (int) lsn.parent.get(target));
                    for (int m : reps) {
                        Integer r2 = expandEntry(target, m, tok, ret);
                        if (r2 != null) {
                            opts.add(new FwdOpt(p / reps.length, r2));
                        }
                    }
                }
                fwdCache = opts;
            }
            return fwdCache;
        }

        /** Reply of the token at x. d2 is the phase-2 place, or null. */
        void emitReply(String aname, int x, Integer d2) {
            List<Arc> ins = arcs(new Arc(x, tok, 1));
            List<Arc> tail = new ArrayList<Arc>();
            if (pool != null) {
                ins.add(new Arc(pool.busy, pool.cls, 1));
                tail.add(new Arc(d2 != null ? d2 : pool.free, pool.cls, 1));
            } else if (d2 != null) {
                tail.add(new Arc(d2, ph2Of(tkey, d2), 1));
            }
            List<FwdOpt> fw = forwards();
            double pf = 0.0;
            for (FwdOpt f : fw) {
                pf += f.w;
            }
            List<Opt> own = new ArrayList<Opt>();
            List<Arc> first = retOuts();
            first.addAll(tail);
            own.add(new Opt(Math.max(0.0, 1.0 - pf), first));
            for (FwdOpt f : fw) {
                List<Arc> o = arcs(new Arc(f.req, tok, 1));
                o.addAll(tail);
                own.add(new Opt(f.w, o));
            }
            List<Opt> kept = new ArrayList<Opt>();
            for (Opt o : own) {
                if (o.w > GlobalConstants.FineTol) {
                    kept.add(o);
                }
            }
            if (kept.size() == 1 && ins.size() == 1 && ret != NONE && ret != SINK && tail.isEmpty()) {
                alias(x, ret);
                return;
            }
            String tname = newTransition(aname + "_reply");
            for (Opt o : kept) {
                addMode(tname, ins, o.outs, null, o.w, null);
            }
        }

        void emitEnd(String aname, int x, int phaseTok) {
            if (pool != null) {
                alias(x, pool.free);
            } else {
                String tname = newTransition(aname + "_end");
                addMode(tname, arcs(new Arc(x, phaseTok, 1)), new ArrayList<Arc>(), null, 1.0, null);
            }
        }

        void body(int aidx, int t, int cur, int out) {
            String aname = suffixed(names.get(aidx), trep);
            // segment kinds: 0 demand, 1 think, 2 call
            List<Object[]> segs = new ArrayList<Object[]>();
            Distribution d = nonTrivial(lsn.hostdem == null ? null : lsn.hostdem.get(aidx));
            if (d != null) {
                segs.add(new Object[]{0, d});
            }
            Distribution th = nonTrivial(lsn.actthink == null ? null : lsn.actthink.get(aidx));
            if (th != null) {
                segs.add(new Object[]{1, th});
            }
            List<Stage> stages = callStages(aidx);
            for (int k = 0; k < stages.size(); k++) {
                segs.add(new Object[]{2, stages.get(k), k + 1});
            }
            if (segs.isEmpty()) {
                alias(cur, out);
                return;
            }
            for (int i = 0; i < segs.size(); i++) {
                Object[] seg = segs.get(i);
                int kind = (Integer) seg[0];
                int nxt = (i == segs.size() - 1) ? out : newPlace(aname + "_s" + (i + 1), false);
                if (kind == 0) {
                    demandSeg(aidx, tidx, trep, t, cur, nxt, (Distribution) seg[1]);
                } else if (kind == 1) {
                    String tname = newTransition(aname + "_think");
                    addMode(tname, arcs(new Arc(cur, t, 1)), arcs(new Arc(nxt, t, 1)), (Distribution) seg[1],
                            1.0, null);
                } else {
                    Stage st = (Stage) seg[1];
                    int k = (Integer) seg[2];
                    int[] reps = targetReplicas(tidx, trep, (int) lsn.parent.get(st.target));
                    List<Opt> opts = new ArrayList<Opt>();
                    for (int m : reps) {
                        if (st.isasync) {
                            int acls = newClass(aname + "_async" + k, false, 0, null, null);
                            Integer r2 = expandEntry(st.target, m, acls, NONE);
                            if (r2 == null) {
                                classes.get(acls).ref = nxt;
                                continue;
                            }
                            classes.get(acls).ref = r2;
                            opts.add(new Opt(st.prob / reps.length, arcs(new Arc(nxt, t, 1), new Arc(r2, acls, 1))));
                        } else {
                            Integer r2 = expandEntry(st.target, m, t, nxt);
                            if (r2 == null) {
                                continue;
                            }
                            opts.add(new Opt(st.prob / reps.length, arcs(new Arc(r2, t, 1))));
                        }
                    }
                    if (opts.isEmpty()) {
                        alias(cur, nxt);
                    } else {
                        double sum = 0.0;
                        for (Opt o : opts) {
                            sum += o.w;
                        }
                        double pin = 1.0 - sum;
                        if (pin > GlobalConstants.FineTol) {
                            opts.add(new Opt(pin, arcs(new Arc(nxt, t, 1))));
                        }
                        choice(aname + "_call" + k, cur, t, opts);
                    }
                }
                cur = nxt;
            }
        }

        List<Integer> successors(int aidx) {
            List<Integer> succ = new ArrayList<Integer>();
            for (int s : localActs) {
                if (lsn.graph.get(aidx, s) != 0) {
                    succ.add(s);
                }
            }
            return succ;
        }

        int walk(int aidx, int phase, Integer refPlace) {
            long k = ((long) aidx) * 3L + phase;
            Integer seen = visited.get(k);
            if (seen != null) {
                return seen;
            }
            String aname = suffixed(names.get(aidx), trep);
            int inP = newPlace(aname, false);
            visited.put(k, inP);
            int t = tokOf(phase, refPlace == null ? inP : refPlace);
            listIn(actMap, trep == 0 ? names.get(aidx) : aname).add(new int[]{inP, t});
            int out = newPlace(aname + "_out", false);
            body(aidx, t, inP, out);
            List<Integer> succ = successors(aidx);
            if (phase == 1 && (repliesHere(aidx) || succ.isEmpty())) {
                if (!forkStack.isEmpty() && succ.isEmpty()) {
                    throw unsupported("activity " + names.get(aidx) + " ends an AND-fork branch without an "
                            + "AND-join.", "Structure");
                }
                if (!succ.isEmpty()) {
                    int d2 = newPlace(aname + "_ph2", false);
                    emitReply(aname, out, d2);
                    dispatch(aidx, succ, d2, 2);
                } else {
                    emitReply(aname, out, null);
                }
                return inP;
            }
            if (succ.isEmpty()) {
                if (!forkStack.isEmpty()) {
                    throw unsupported("activity " + names.get(aidx) + " ends an AND-fork branch without an "
                            + "AND-join.", "Structure");
                }
                emitEnd(aname, out, t);
                return inP;
            }
            dispatch(aidx, succ, out, phase);
            return inP;
        }

        void dispatch(int aidx, List<Integer> succ, int d, int phase) {
            String aname = suffixed(names.get(aidx), trep);
            int t = tokOf(phase, d);
            if (isAndJoinPre(aidx)) {
                int j = succ.get(0);
                if (forkStack.isEmpty()) {
                    warn("LQN2PN: AND-join at " + names.get(j) + " has no enclosing AND-fork; branches are "
                            + "serialised.");
                    alias(d, walk(j, phase, null));
                    return;
                }
                int owner = forkStack.get(forkStack.size() - 1);
                JoinRec rec = joins.get(j);
                if (rec == null) {
                    rec = new JoinRec(owner);
                    joins.put(j, rec);
                } else if (rec.owner != owner) {
                    throw unsupported("AND-join at " + names.get(j) + " merges branches of different AND-forks.",
                            "Structure");
                }
                if (!rec.inputs.containsKey(aidx)) {
                    int jp = newPlace(suffixed(names.get(j), trep) + "_join" + (rec.inputs.size() + 1), false);
                    rec.inputs.put(aidx, new int[]{jp, t, phase});
                }
                alias(d, rec.inputs.get(aidx)[0]);
                return;
            }
            if (isAndFork(succ)) {
                forkStack.add(aidx);
                List<Arc> outs = new ArrayList<Arc>();
                for (int s : succ) {
                    outs.add(new Arc(walk(s, phase, d), t, 1));
                }
                forkStack.remove(forkStack.size() - 1);
                String tname = newTransition(aname + "_fork");
                addMode(tname, arcs(new Arc(d, t, 1)), outs, null, 1.0, null);
                List<Integer> pending = new ArrayList<Integer>();
                for (Map.Entry<Integer, JoinRec> en : joins.entrySet()) {
                    if (en.getValue().owner == aidx && !en.getValue().done) {
                        pending.add(en.getKey());
                    }
                }
                for (int j : pending) {
                    finishJoin(j);
                }
                return;
            }
            List<double[]> opts = new ArrayList<double[]>();
            for (int s : succ) {
                double w = lsn.graph.get(aidx, s);
                if (w > 0) {
                    opts.add(new double[]{w, s});
                }
            }
            if (opts.size() == 1) {
                alias(d, walk((int) opts.get(0)[1], phase, d));
                return;
            }
            String tname = newTransition(aname + "_or");
            for (double[] o : opts) {
                int ws = walk((int) o[1], phase, d);
                addMode(tname, arcs(new Arc(d, t, 1)), arcs(new Arc(ws, t, 1)), null, o[0], null);
            }
        }

        void finishJoin(int j) {
            JoinRec rec = joins.get(j);
            rec.done = true;
            int nb = countAndJoinBranches(j);
            if (rec.inputs.size() != nb) {
                throw unsupported("AND-join at " + names.get(j) + " is reached by " + rec.inputs.size()
                        + " of its " + nb + " branches.", "Structure");
            }
            List<Arc> ins = new ArrayList<Arc>();
            int nph2 = 0;
            for (int[] in : rec.inputs.values()) {
                ins.add(new Arc(in[0], in[1], 1));
                if (in[2] == 2) {
                    nph2++;
                }
            }
            if (nph2 > 1) {
                throw unsupported("more than one branch of the AND-fork closed at " + names.get(j) + " replies.",
                        "Structure");
            }
            int phase = nph2 > 0 ? 2 : 1;
            int ref = -1;
            for (int[] in : rec.inputs.values()) {
                if (in[2] == phase) {
                    ref = in[0];
                    break;
                }
            }
            int inJ = walk(j, phase, ref);
            String tname = newTransition(suffixed(names.get(j), trep) + "_join");
            addMode(tname, ins, arcs(new Arc(inJ, tokOf(phase, ref), 1)), null, 1.0, null);
        }
    }

    // --------------------------------------------------------------- helpers

    private SchedStrategy schedOf(int idx) {
        SchedStrategy s = lsn.sched == null ? null : lsn.sched.get(idx);
        return s == null ? SchedStrategy.FCFS : s;
    }

    private double multOf(int idx) {
        return lsn.mult.get(idx);
    }

    private int nrep(int idx) {
        return materialize ? replRaw[idx] : 1;
    }

    private int poolFactor(int idx) {
        return materialize ? 1 : replRaw[idx];
    }

    private static Distribution nonTrivial(Distribution d) {
        return (d != null && !(d instanceof Immediate) && d.getMean() > GlobalConstants.FineTol) ? d : null;
    }

    private Distribution thinkOf(int tidx) {
        return nonTrivial(lsn.think == null ? null : lsn.think.get(tidx));
    }

    private double callMean(int cidx) {
        if (lsn.callproc_mean != null) {
            Double m = lsn.callproc_mean.get(cidx);
            if (m != null && !Double.isNaN(m)) {
                return m;
            }
        }
        if (lsn.callproc != null) {
            Distribution d = lsn.callproc.get(cidx);
            if (d != null) {
                return d.getMean();
            }
        }
        return 1.0;
    }

    private List<Stage> callStages(int aidx) {
        List<Stage> stages = new ArrayList<Stage>();
        for (int cidx : listOf(lsn.callsof, aidx)) {
            CallType ct = lsn.calltype == null ? null : lsn.calltype.get(cidx);
            if (ct != CallType.SYNC && ct != CallType.ASYNC) {
                continue;
            }
            double m = callMean(cidx);
            int nfull = (int) (m + GlobalConstants.FineTol);
            double frac = m - nfull;
            if (nfull > MAXCALLSTAGES) {
                warn("LQN2PN: call multiplicity " + formatG(m) + " truncated to " + MAXCALLSTAGES + " stages.");
                nfull = MAXCALLSTAGES;
                frac = 0.0;
            }
            int target = (int) lsn.callpair.get(cidx, 1);
            boolean isasync = ct == CallType.ASYNC;
            for (int k = 0; k < nfull; k++) {
                stages.add(new Stage(target, 1.0, isasync));
            }
            if (frac > GlobalConstants.FineTol) {
                stages.add(new Stage(target, frac, isasync));
            }
        }
        return stages;
    }

    /** Rows [targetEidx, probability] of the forwarding calls of an entry. */
    private List<double[]> forwardingOf(int eidx) {
        List<double[]> fwd = new ArrayList<double[]>();
        if (lsn.calltype == null) {
            return fwd;
        }
        for (int cidx = 0; cidx < lsn.ncalls; cidx++) {
            CallType ct = lsn.calltype.get(cidx);
            if (ct != CallType.FWD || (int) lsn.callpair.get(cidx, 0) != eidx) {
                continue;
            }
            double p = Math.min(Math.max(callMean(cidx), 0.0), 1.0);
            if (p > GlobalConstants.FineTol) {
                fwd.add(new double[]{lsn.callpair.get(cidx, 1), p});
            }
        }
        return fwd;
    }

    private boolean isAndFork(List<Integer> succ) {
        if (succ.size() < 2 || lsn.actposttype == null) {
            return false;
        }
        for (int s : succ) {
            if (s >= lsn.actposttype.getNumElements()
                    || (int) lsn.actposttype.get(s) != ActivityPrecedenceType.ID_POST_AND) {
                return false;
            }
        }
        return true;
    }

    private boolean isAndJoinPre(int aidx) {
        if (lsn.actpretype == null) {
            return false;
        }
        return 0 < aidx && aidx < lsn.actpretype.getNumElements()
                && (int) lsn.actpretype.get(aidx) == ActivityPrecedenceType.ID_PRE_AND;
    }

    /** Branch tails feeding an AND-join, i.e. its PRE_AND predecessors. */
    private int countAndJoinBranches(int joinAidx) {
        if (lsn.actpretype == null) {
            return 0;
        }
        int n = 0;
        for (int p = 0; p < lsn.graph.getNumRows(); p++) {
            if (p != joinAidx && lsn.graph.get(p, joinAidx) != 0 && isAndJoinPre(p)) {
                n++;
            }
        }
        return n;
    }

    private int fanOutOf(int aTidx, int bTidx, int rb) {
        if (rb <= 1) {
            return 1;
        }
        int f = 0;
        if (lsn.fanout != null && aTidx < lsn.fanout.getNumRows() && bTidx < lsn.fanout.getNumCols()) {
            f = (int) lsn.fanout.get(aTidx, bTidx);
        }
        if (f <= 0) {
            int ra = replRaw[aTidx];
            f = rb > ra ? Math.max(1, rb / ra) : 1;
        }
        return Math.min(Math.max(1, f), rb);
    }

    private int[] targetReplicas(int aTidx, int aRep, int bTidx) {
        int rb = nrep(bTidx);
        if (rb <= 1) {
            return new int[]{0};
        }
        int f = fanOutOf(aTidx, bTidx, rb);
        int[] reps = new int[f];
        for (int k = 0; k < f; k++) {
            reps[k] = (aRep * f + k) % rb;
        }
        return reps;
    }

    private Key hostKey(int tidx, int trep) {
        int hidx = (int) lsn.parent.get(tidx);
        return new Key(hidx, trep % nrep(hidx));
    }

    private int replInstantiations(List<Integer> refTaskIndices, List<Integer> openEntries) {
        Set<Integer> seeds = new HashSet<Integer>(refTaskIndices);
        for (int e : openEntries) {
            seeds.add((int) lsn.parent.get(e));
        }
        Map<Integer, Integer> memo = new HashMap<Integer, Integer>();
        int total = 0;
        for (int t : seeds) {
            total += replRaw[t] * taskCost(t, new HashSet<Integer>(), memo);
        }
        return total;
    }

    private int taskCost(int tidx, Set<Integer> stack, Map<Integer, Integer> memo) {
        if (stack.contains(tidx)) {
            return 1;
        }
        Integer cached = memo.get(tidx);
        if (cached != null) {
            return cached;
        }
        Set<Integer> deeper = new HashSet<Integer>(stack);
        deeper.add(tidx);
        int total = 1;
        for (int eidx : listOf(lsn.entriesof, tidx)) {
            List<Integer> targets = new ArrayList<Integer>();
            for (int a : listOf(lsn.actsof, eidx)) {
                for (int c : listOf(lsn.callsof, a)) {
                    CallType ct = lsn.calltype == null ? null : lsn.calltype.get(c);
                    if (ct == CallType.SYNC || ct == CallType.ASYNC) {
                        targets.add((int) lsn.callpair.get(c, 1));
                    }
                }
            }
            for (double[] f : forwardingOf(eidx)) {
                targets.add((int) f[0]);
            }
            for (int targetEidx : targets) {
                int b = (int) lsn.parent.get(targetEidx);
                total += fanOutOf(tidx, b, replRaw[b]) * taskCost(b, deeper, memo);
            }
        }
        memo.put(tidx, total);
        return total;
    }

    private static String suffixed(String name, int rep) {
        return rep == 0 ? name : name + "_r" + (rep + 1);
    }

    private static String unique(String base, Map<String, Integer> used) {
        Integer prev = used.get(base);
        int n = prev == null ? 1 : prev + 1;
        used.put(base, n);
        return n == 1 ? base : base + "_d" + n;
    }

    private static List<Integer> listOf(Map<Integer, List<Integer>> map, int key) {
        if (map == null) {
            return new ArrayList<Integer>();
        }
        List<Integer> l = map.get(key);
        return l == null ? new ArrayList<Integer>() : l;
    }

    private static <K> List<int[]> listIn(Map<K, List<int[]>> map, K key) {
        List<int[]> l = map.get(key);
        if (l == null) {
            l = new ArrayList<int[]>();
            map.put(key, l);
        }
        return l;
    }

    private static List<Arc> arcs(Arc... a) {
        List<Arc> l = new ArrayList<Arc>();
        for (Arc x : a) {
            l.add(x);
        }
        return l;
    }

    private static LineUnsupportedException unsupported(String msg, String kind) {
        return new LineUnsupportedException(ErrorId.unsupported(kind), "LQN2PN: " + msg);
    }

    private static void warn(String msg) {
        line_warning(mfilename(new Object() {}), "%s", msg);
    }

    /** Python's {@code %g}: six significant digits, trailing zeros dropped. */
    private static String formatG(double v) {
        if (Double.isNaN(v)) {
            return "nan";
        }
        if (Double.isInfinite(v)) {
            return v > 0 ? "inf" : "-inf";
        }
        if (v == 0.0) {
            return "0";
        }
        BigDecimal bd = new BigDecimal(v).round(new MathContext(6));
        int exp = bd.precision() - bd.scale() - 1;
        if (exp < -4 || exp >= 6) {
            String s = String.format(Locale.ROOT, "%.5e", v);
            int e = s.indexOf('e');
            String mant = s.substring(0, e);
            if (mant.indexOf('.') >= 0) {
                mant = mant.replaceAll("0+$", "");
                if (mant.endsWith(".")) {
                    mant = mant.substring(0, mant.length() - 1);
                }
            }
            return mant + s.substring(e);
        }
        return bd.stripTrailingZeros().toPlainString();
    }
}

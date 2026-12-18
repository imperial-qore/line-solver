/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ssa;

import jline.solvers.MethodRegistry;

import jline.io.LineUnsupportedException;
import jline.io.LineException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.lang.Event;
import jline.lang.FeatureSet;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SolverType;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.nodes.Cache;
import jline.lang.nodes.StatefulNode;
import jline.lang.state.State;
import jline.lang.state.EventCache;
import jline.solvers.AvgHandle;
import jline.solvers.NetworkSolver;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.SampleResult;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

import javax.xml.parsers.ParserConfigurationException;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;

import jline.streaming.Collector;
import jline.streaming.StreamingOptions;

import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.io.InputOutput.line_debug;
import static jline.solvers.ssa.analyzers.Solver_ssa_analyzer.solver_ssa_analyzer;

public class SolverSSA extends NetworkSolver {

    private final int DEFAULT_THREADS = (int) FastMath.ceil(Runtime.getRuntime().availableProcessors() / 2.0);
    public ExecutorService threadPool;
    public int numThreads = DEFAULT_THREADS;
    public EventCache eventCache;
    private Collector streamingCollector;
    // Last serial trajectory, the key and the struct it was simulated under; see trajectory()
    private SSAResult trajCache;
    private List<Object> trajCacheKey;
    private NetworkStruct trajCacheSn;

    public SolverSSA(Network model) {
        // If no options provided, use default options
        this(model, new SSAOptions());
        this.result = new SSAResult();
    }

    public SolverSSA(Network model, Object... args) {
        super(model, "SolverSSA");
        this.setOptions(Solver.parseOptions(new SolverOptions(SolverType.SSA), args));
        this.result = new SSAResult();
    }

    /**
     * Creates a new SolverSSA that warm-starts the simulated trajectory from
     * the steady-state solution of an auxiliary solver (see
     * {@link jline.solvers.NetworkSolver#initFromSolver}).
     *
     * @param model The network model to analyze
     * @param initSolver auxiliary solver used to compute the steady-state distribution
     * @param args Variable arguments for solver options
     */
    public SolverSSA(Network model, NetworkSolver initSolver, Object... args) {
        this(model, args);
        this.initFromSolver(initSolver);
    }

    public SolverSSA(Network model, String method) {
        super(model, "SolverSSA", SolverSSA.defaultOptions().method(method));
        this.result = new SSAResult();
    }

    public SolverSSA(Network model, SolverOptions options) {
        super(model, "SolverSSA", options);
        this.result = new SSAResult();
    }

    /** LAL composition simulated by this solver, null for a Network. */
    private jline.lang.lal.Composition lalComposition;

    /** Last LAL simulation, null until run or after {@link #reset()}. */
    private jline.lang.lal.LalSsa.Result lalResult;

    /** Cache key of {@link #lalResult}: snapshot, truncation and every option. */
    private String lalSignature;

    /**
     * Simulates a LAL composition by serial SSA ({@code serial}, {@code ssa},
     * {@code default}) or the next-reaction method ({@code nrm}), with an
     * optional {@code ssa.} prefix. The event budget is {@code events} when
     * positive, else {@code samples}; {@code seed} and
     * {@code config.warmupfrac} (key {@code warmupfrac}) control the run.
     * Results are read with {@link #getLALAvgTable()} and {@link #getActTable()}.
     *
     * @param model the composition
     * @param args  solver options in key-value form
     */
    public SolverSSA(jline.lang.lal.Composition model, Object... args) {
        super(null, "SolverSSA", Solver.parseOptions(new SolverOptions(SolverType.SSA), args));
        if (model == null) {
            throw new jline.io.LineInputException(ErrorId.input("Model"), "SolverSSA requires a non-null LAL composition.");
        }
        this.lalComposition = model;
        this.result = new SSAResult();
    }

    /** @return true when the solver was built from a LAL composition */
    public boolean isLALComposition() {
        return this.lalComposition != null;
    }

    /** Every finite LAL composition is accepted; method support is checked by {@link #supportsModelMethod}. */
    public boolean supports(jline.lang.lal.Composition model) {
        return model != null;
    }

    private String lalCacheKey(jline.lang.lal.LalModel snapshot) {
        return snapshot.signature() + "|" + jline.lang.lal.LalSolverSupport.truncated(this.lalComposition)
                + "|" + jline.lang.lal.LalSolverSupport.optionsKey(this.options);
    }

    private void lalEnsureAnalyzed() {
        if (this.lalResult == null || !lalCacheKey(this.lalComposition.getModel()).equals(this.lalSignature)) {
            lalRunAnalyzer();
        }
    }

    private void lalRunAnalyzer() {
        long T0 = System.nanoTime();
        String reason = supportsModelMethod(this.options.method);
        if (!reason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), reason);
        }
        if (this.options.lang != null && !"java".equals(this.options.lang)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Language"),
                    "LAL SSA requires lang=\"java\" in the JAR.");
        }
        double[] ts = this.options.timespan;
        boolean timespanSet = ts == null || ts.length != 2 || ts[0] != 0.0
                || !(Double.isInfinite(ts[1]) && ts[1] > 0);
        boolean cutoffSet = false;
        if (this.options.cutoff != null) {
            for (int i = 0; i < this.options.cutoff.getNumElements(); i++) {
                if (!Double.isInfinite(this.options.cutoff.get(i))) {
                    cutoffSet = true;
                }
            }
        }
        if (timespanSet
                || jline.lang.lal.LalSolverSupport.configIsSet(this.options, SolverType.SSA,
                        java.util.Collections.singleton("warmupfrac"))
                || this.options.timestep != null || !Double.isInfinite(this.options.timeout) || cutoffSet) {
            throw new LineUnsupportedException(ErrorId.unsupported("Option"),
                    "LAL SSA does not yet support finite timespan, config, timestep, path recording, "
                            + "timeout or cutoff options.");
        }
        jline.lang.lal.LalModel snapshot = this.lalComposition.getModel();
        double warmupfrac = this.options.config == null || this.options.config.warmupfrac == null
                ? 0.0 : this.options.config.warmupfrac;
        int count = this.options.events > 0 ? this.options.events : this.options.samples;
        String method = String.valueOf(this.options.method).toLowerCase();
        if (method.startsWith("ssa.")) {
            method = method.substring(4);
        }
        jline.lang.lal.LalSsa.Result res = jline.lang.lal.LalSsa.simulate(snapshot, count, this.options.seed,
                warmupfrac, "nrm".equals(method) ? "nrm" : "ssa");
        boolean truncated = jline.lang.lal.LalSolverSupport.truncated(this.lalComposition);
        for (jline.lang.lal.LalTable table : new jline.lang.lal.LalTable[]{res.stateTable, res.actionTable}) {
            table.setAttr("method", res.method);
            table.setAttr("statistical", true);
            table.setAttr("exact", false);
            table.setAttr("seed", this.options.seed);
            table.setAttr("events", res.events);
            table.setAttr("duration", res.duration);
            table.setAttr("absorbed", res.absorbed);
            table.setAttr("warmupfrac", warmupfrac);
            table.setAttr("truncated", truncated);
        }
        this.lalResult = res;
        this.lalSignature = lalCacheKey(snapshot);
        this.result.runtime = (System.nanoTime() - T0) / 1000000000.0;
    }

    private void assertNotLALComposition(String caller) {
        assertNetworkModel(caller);
    }

    /** Python SolverSSA's wording ({@code _require_network_metrics}). */
    @Override
    protected String lalNetworkRefusal(String caller) {
        return caller + " requires queueing-network station and class metrics; use the LAL state and action tables.";
    }

    /**
     * State table of a LAL composition (Python {@code getAvgTable} on a
     * composition): estimated probability of each agent's local states. Its
     * attributes record the method, seed, measured events, duration, absorption
     * and warmup fraction.
     */
    public jline.lang.lal.LalTable getLALAvgTable() {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), "getLALAvgTable requires a LAL composition.");
        }
        lalEnsureAnalyzed();
        return this.lalResult.stateTable.copy();
    }

    /** Throughput estimate of one LAL action, named as in {@code SolverCTMC.getAvgAct}. */
    public double getAvgAct(Object... action) {
        return jline.lang.lal.LalTables.actValue(this.lalComposition, getActTable(), null, action);
    }

    /** Throughput estimate of a Petri-net mode action {@code (transition, ENABLE|FIRE, mode)}. */
    public double getAvgActMode(Object node, jline.lang.constant.EventType event, String mode) {
        return jline.lang.lal.LalTables.actValue(this.lalComposition, getActTable(), mode, node, event);
    }

    /** Throughput estimates of several actions, each a name or an {@code Object[]} of {@link #getAvgAct} arguments. */
    public List<Double> getActAvg(List<?> actions) {
        return jline.lang.lal.LalTables.actValues(this.lalComposition, getActTable(), actions);
    }

    /** Estimates of the rewards declared with {@code Composition.setReward}, by name. */
    public Map<String, Double> getAvgReward() {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"), "SolverSSA.getAvgReward evaluates LAL "
                    + "composition rewards; for a Network use the reward of the CTMC solver.");
        }
        lalEnsureAnalyzed();
        return new java.util.LinkedHashMap<String, Double>(this.lalResult.rewards);
    }

    /** Estimated labelled action throughputs of a LAL composition. */
    public jline.lang.lal.LalTable getActTable() {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), "getActTable requires a LAL composition.");
        }
        lalEnsureAnalyzed();
        return this.lalResult.actionTable.copy();
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code getActT}). */
    public jline.lang.lal.LalTable getActT() {
        return getActTable();
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code actT}). */
    public jline.lang.lal.LalTable actT() {
        return getActTable();
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code getActionTable}). */
    public jline.lang.lal.LalTable getActionTable() {
        return getActTable();
    }

    /**
     * Simulated time of the LAL SSA run over which its estimates were measured
     * (the run's horizon after the warmup is discarded; infinite when the run
     * absorbed). Python {@code getTotalSimulatedTime} on a composition.
     *
     * @return the measured simulated time
     */
    public double getTotalSimulatedTime() {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "getTotalSimulatedTime requires a LAL composition; a Network run does not record its "
                            + "simulated horizon.");
        }
        lalEnsureAnalyzed();
        return this.lalResult.duration;
    }

    /**
     * Number of events of the LAL SSA run over which its estimates were
     * measured (the event budget less the warmup, fewer when the run absorbed),
     * the {@code events} attribute of its tables. Python {@code getSampleCount}
     * on a composition.
     *
     * @return the measured event count
     */
    public int getSampleCount() {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "getSampleCount requires a LAL composition; a Network run is sized by options.samples.");
        }
        lalEnsureAnalyzed();
        return this.lalResult.events;
    }

    /**
     * Refuses a getter that reads the chains, nodes or transient station
     * metrics of a LINE Network on a LAL composition, with
     * {@code LINE:unsupported:Language} and the wording of Python SolverSSA
     * ({@code _require_network_model}) and MATLAB {@code lal_ssa_refuse_network}.
     */
    private void assertNetworkLanguage(String caller) {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Language"), caller
                    + " requires a LINE Network model; SolverSSA on a LAL composition reports the state and action "
                    + "tables (getLALAvgTable, getActTable).");
        }
    }

    @Override
    public void getTranAvg() {
        assertNetworkLanguage("getTranAvg");
        double[] span = options.timespan;
        if (span == null || span.length != 2 || !Double.isFinite(span[0])
                || !Double.isFinite(span[1]) || span[0] < 0 || span[1] <= span[0]) {
            throw new jline.io.LineInputException(ErrorId.input("Option"),
                    "SSA getTranAvg requires a finite timespan [t0, t1] with 0 <= t0 < t1.");
        }
        String method = options.method.toLowerCase(java.util.Locale.ROOT).replaceFirst("^ssa\\.", "");
        if ("tstep".equals(method) || "mlmc".equals(method)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                    "SSA getTranAvg requires an event-driven method.");
        }
        this.sn = model.getStruct(true);
        if (sn.nodetype.contains(jline.lang.constant.NodeType.Fork)
                || sn.nodetype.contains(jline.lang.constant.NodeType.Join)
                || !jline.solvers.ssa.analyzers.Solver_ssa_analyzer.fluidRefusal(sn, "serial").isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "SSA getTranAvg requires a serial trajectory without fork-join or fluid places.");
        }
        if (options.config.nreplicas < 1) {
            throw new jline.io.LineInputException(ErrorId.input("Option"), "nreplicas must be positive.");
        }
        double width = span[1] - span[0];
        Double step = options.timestep;
        List<Double> times = new ArrayList<Double>();
        if (step != null && Double.isFinite(step) && step > 0) {
            for (int i = 0; span[0] + i * step < span[1]; i++) {
                times.add(span[0] + i * step);
            }
        } else {
            for (int i = 0; i < 100; i++) {
                times.add(span[0] + width * (i / 100.0));
            }
        }
        times.add(span[1]);
        Matrix t = new Matrix(times.size(), 1);
        for (int i = 0; i < times.size(); i++) {
            t.set(i, 0, times.get(i));
        }
        SolverOptions run = options.copy();
        run.method = "serial";
        run.config.warmupfrac = 0.0;
        run.confint = 0;
        run.samples = options.events > 0 ? options.events : options.samples;
        Matrix[][][] means = new Matrix[3][sn.nstations][sn.nclasses];
        for (Matrix[][] metric : means) {
            for (Matrix[] row : metric) {
                for (int k = 0; k < row.length; k++) {
                    row[k] = new Matrix(times.size(), 2);
                    for (int j = 0; j < times.size(); j++) {
                        row[k].set(j, 1, times.get(j));
                    }
                }
            }
        }
        long start = System.nanoTime();
        try (jline.util.LineTimeout.Scope scope = jline.util.LineTimeout.arm(options.timeout)) {
            for (int r = 0; r < options.config.nreplicas; r++) {
                run.seed = options.seed + r;
                resetRandomGeneratorSeed(Integer.toUnsignedLong(run.seed));
                solver_ssa_analyzer(sn, run.copy(), this, t, means);
            }
        }
        this.tranHandles = model.getTranHandles();
        setTranAvgResults(means[0], means[1], null, means[2], null, null,
                (System.nanoTime() - start) / 1e9);
        this.result.t = t;
    }

    @Override
    public jline.solvers.SolverResult getAvgChain() {
        assertNetworkLanguage("getAvgChain");
        return super.getAvgChain();
    }

    @Override
    public jline.solvers.SolverResult getAvgNode() {
        assertNetworkLanguage("getAvgNode");
        return super.getAvgNode();
    }

    @Override
    public jline.solvers.SolverResult getAvg() {
        assertNotLALComposition("getAvg");
        return super.getAvg();
    }

    @Override
    public jline.solvers.NetworkAvgTable getAvgTable() {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"), "getAvgTable requires queueing-network "
                    + "station and class metrics; use getLALAvgTable() for the state table of a LAL composition.");
        }
        return super.getAvgTable();
    }

    /**
     * Returns the feature set supported by the SSA solver
     *
     * @return - the feature set supported by the SSA solver
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink", "Source", "Router",
                "ClassSwitch", "Delay", "DelayStation", "Queue",
                "Cache", "CacheClassSwitcher", "CacheRetrieval",
                // see _kb/06-solver-catalog.md for rationale
                "Place", "Transition", "Linkage", "Enabling", "Inhibiting", "Timing", "Firing", "Storage",
                // Fluid places, flows, guards, impulses and level-dependent rates: a PDMP on the NRM Petri
                // runner only (SsaFluidRefusal).
                "FluidPlace",
                "MAP", "MMPP2", "MMAP", "MPH", "APH", "PH", "Replayer",
                "Coxian", "Erlang", "Exp", "HyperExp",
                "Det", "Gamma", "Lognormal", "Pareto", "Uniform", "Weibull", "LogLogistic", "MassAtOrigin",  // converted via snNonmarkovToPh
                "StatelessClassSwitcher", "InfiniteServer",
                "SharedServer", "Buffer", "Dispatcher",
                // Finite capacity regions: the NRM sample path honours them.
                "Region",
                "Server", "JobSink", "RandomSource", "ServiceTunnel",
                "SchedStrategy_INF", "SchedStrategy_PS",
                "SchedStrategy_DPS", "SchedStrategy_FCFS",
                "SchedStrategy_GPS", "SchedStrategy_LPS", "SchedStrategy_SIRO",
                "SchedStrategy_HOL", "SchedStrategy_LCFS", "SchedStrategy_LCFSPRIO",
                "SchedStrategy_SEPT", "SchedStrategy_LEPT",
                "SchedStrategy_LCFSPR", "SchedStrategy_PSPRIO",
                "SchedStrategy_DPSPRIO", "SchedStrategy_GPSPRIO",
                "SchedStrategy_LCFSPRPRIO", "SchedStrategy_FCFSPRPRIO",
                "SchedStrategy_PAS", "SchedStrategy_OI", "SchedStrategy_POLLING", "SchedStrategy_RR",
                "SchedStrategy_FCFM",
                "PollingTable", "PollingOrder", "PollingTimer", // serial method only; NRM refuses them
                // Preemptive resume/restart families, as in MATLAB: the serial engine walks the
                // same State.afterEventStation arms as SolverCTMC; the NRM refuses them by name.
                "SchedStrategy_FCFSPR", "SchedStrategy_FCFSPI", "SchedStrategy_LCFSPI",
                "SchedStrategy_FCFSPIPRIO", "SchedStrategy_LCFSPIPRIO",
                "RoutingStrategy_RROBIN",
                "RoutingStrategy_WRROBIN",
                "RoutingStrategy_JSQ",
                "RoutingStrategy_SQ",
                "RoutingStrategy_SDR",
                "RoutingStrategy_PROB", "RoutingStrategy_RAND",
                "ReplacementStrategy_RR", "ReplacementStrategy_FIFO", "ReplacementStrategy_SFIFO", "ReplacementStrategy_LRU",
                "ReplacementStrategy_HLRU", "ReplacementStrategy_CLIMB", "ReplacementStrategy_QLRU",
                "SchedStrategy_EXT", "ClosedClass", "SelfLoopingClass", "OpenClass",
                "OpenSignal", "ClosedSignal",
                "SignalType_NEGATIVE", "SignalType_CATASTROPHE",
                // Synchronous calls: the serial engine drives the same REPLY arms of
                // State.afterEventStation as SolverCTMC; the NRM has none (replyNrmOK).
                "SignalType_REPLY",
                "SignalBatchRemoval", "SignalRemovalPolicy",
                "Fork", "Join", "Forker", "Joiner",
                "Balking", "Reneging", "Retrial",
                "RetrialNonPersistent", "OrbitalSearch",
                "LoadDependence", "ClassDependence", "JointDependence", "GlobalDependence",
                // c-server stations and binding buffers: the serial engine walks
                // the same State arms SolverCTMC declares and the NRM honours both
                "MultiServer", "FiniteCapacity"
        });
        return featSupported;
    }

    public EventCache getEventCache() {
        return eventCache;
    }

    public void setEventCache(EventCache eventCache) {
        this.eventCache = eventCache;
    }

    public int getNumThreads() {
        return numThreads;
    }

    public void setNumThreads(int numThreads) {
        this.numThreads = numThreads;
    }

    public NetworkStruct getStruct() {
        assertNetworkModel("getStruct");
        return this.model.getStruct(true);
    }

    public ExecutorService getThreadPool() {
        return threadPool;
    }

    public void setThreadPool(ExecutorService threadPool) {
        this.threadPool = threadPool;
    }

    /** Refusal of every sample-path getter under the 'tstep' method (MATLAB sample*.m). */
    private static final String TSTEP_NO_PATH =
            "SSA 'tstep' returns steady-state averages only; it records no sample path.";

    @Override public FeatureSet getMethodFeatureSet(String method) {
        if ("mlmc".equalsIgnoreCase(method) || "ssa.mlmc".equalsIgnoreCase(method)) {
            FeatureSet allowed = new FeatureSet(); allowed.setTrue(MLMCNetwork.ALLOWED);
            return allowed;
        }
        if ("tstep".equalsIgnoreCase(method) || "ssa.tstep".equalsIgnoreCase(method)) {
            return jline.solvers.ssa.analyzers.Solver_ssa_analyzer_tstep.featureSet();
        }
        return super.getMethodFeatureSet(method);
    }

    /** One result per observation time; intervals are pointwise, not simultaneous. */
    public List<MLMC.Result> getTranReward(String rewardName, double[] times, MLMC.Options control) {
        assertNetworkModel("getTranReward");
        if (!"mlmc".equals(options.method))
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getTranReward requires SSA method mlmc");
        if (times.length == 0) throw new IllegalArgumentException("Observation times must be nonempty");
        MLMCNetwork.Compiled compiled = MLMCNetwork.compile(model, rewardName);
        List<MLMC.Result> out = new ArrayList<MLMC.Result>();
        for (double t : times) {
            // Copy user controls: solver method/seed do not mutate a reusable options object.
            MLMC.Options o = new MLMC.Options();
            o.absTol = control.absTol.clone(); o.confidenceLevel = control.confidenceLevel;
            o.levels = control.levels; o.baseSteps = control.baseSteps; o.refinementFactor = control.refinementFactor;
            o.pilotPaths = control.pilotPaths; o.minPaths = control.minPaths; o.maxPaths = control.maxPaths;
            o.maxEvents = control.maxEvents; o.seed = options.seed;
            MLMC.Result result = MLMC.estimate(compiled.problem, t, o);
            result.names = compiled.names; result.method = options.method;
            out.add(result);
        }
        return out;
    }

    public List<String> listValidMethods() {
        return listValidMethods(null);
    }

    public List<String> listValidMethods(Network model) {
        // The names and their order are this solver's row of the method registry
        // (doc/line-methods.json, MethodRegistry).
        return MethodRegistry.methods("SSA");
    }

    @Override
    public void runAnalyzer() throws IllegalAccessException, ParserConfigurationException, IOException {
        if (isLALComposition()) {
            lalRunAnalyzer();
            return;
        }
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() throws IllegalAccessException, ParserConfigurationException, IOException {
        if ("mlmc".equals(options.method))
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "SSA MLMC estimates finite-horizon rewards; use getTranReward");
        threadPool = Executors.newFixedThreadPool(this.numThreads);

        String origmethod = options.method;
        long T0 = java.lang.System.nanoTime();
        if (this.options == null) {
            this.options = new SolverOptions(SolverType.SSA);
        }
        // options.events (DES event budget) overrides options.samples when set;
        // samples remains accepted as a deprecated alias for the event budget.
        if (this.options.events > 0) {
            this.options.samples = this.options.events;
        }
        // Propagate solver verbose level to global
        GlobalConstants.Verbose = options.verbose;
        if (this.enableChecks && !supports(this.model)) {
            throw new LineUnsupportedException(unsupportedRefusalId(options.method, null), "This model is not supported by the SSA solver.");
        }
        // see _kb/06-solver-catalog.md for rationale
        this.resetRandomGeneratorSeed(options.seed);

        // Native fork-join support: simulate the tag-augmented copy and fold
        // the auxiliary sibling classes back into the original classes
        boolean isFJ = false;
        for (jline.lang.constant.NodeType nt : this.sn.nodetype) {
            if (nt == jline.lang.constant.NodeType.Fork || nt == jline.lang.constant.NodeType.Join) {
                isFJ = true;
                break;
            }
        }
        jline.solvers.tr.FJTagTransform.Context fjctx = null;
        if (isFJ) {
            if ("parallel".equals(options.method) || "ssa.parallel".equals(options.method) || "nrm".equals(options.method)) {
                jline.io.InputOutput.line_warning(jline.io.InputOutput.mfilename(new Object(){}), "The " + options.method + " method does not support fork-join models, switching to the serial method.");
            }
            options.method = "serial";
            fjctx = jline.solvers.tr.FJTagTransform.expand(this.model, this.sn, options.verbose, "SSA");
            this.sn = fjctx.fjsn;
        }

        String method = options.method;
        line_debug(options.verbose, String.format("SSA solver starting: method=%s, samples=%d, seed=%d",
            method, options.samples, options.seed));
        line_debug(options.verbose, "Running SSA simulation, calling solver_ssa_analyzer");
        SSAResult result;
        try {
            result = solver_ssa_analyzer(this.sn, this.options, this);
        } catch (RuntimeException e) {
            // carry the reason in the message: the getAvg boundary reports only
            // getMessage(), so a bare wrapper hides why the model was refused
            throw LineException.create(LineException.errorIdOf(e), "SSA simulation failed: " + e.getMessage(), e);
        }
        
        // Validate that the analyzer returned valid results
        Matrix QN = result.QN;
        Matrix UN = result.UN;
        Matrix RN = result.RN;
        Matrix TN = result.TN;
        Matrix CN = result.CN;
        Matrix XN = result.XN;
        
        // Validate that essential result matrices are not null or empty
        Map<Integer, Matrix> tranSysState = result.tranSysState;
        Matrix tranSync = result.tranSync;
        NetworkStruct sn = result.sn;

        // see _kb/06-solver-catalog.md for rationale
        Matrix rtOrig = sn.rt.copy();
        if (!isFJ) {
            // (skipped on fork-join models: the analyzed struct is the
            // tag-augmented copy, whose stateful set does not fit the original model)
            for (int isf = 0; isf < sn.nstateful; isf++) {
                StatefulNode statefulNode = this.model.getStatefulNodes().get(isf);
                if (statefulNode instanceof Cache) {
                    Cache cache = (Cache) statefulNode;
                    CacheNodeParam _cnp = (CacheNodeParam) sn.nodeparam.get(statefulNode);
                    cache.setResultHitProb(_cnp.actualhitprob);
                    cache.setResultMissProb(_cnp.actualmissprob);
                    if (_cnp.actualdelayedhitprob != null) {
                        cache.setResultDelayedHitProb(_cnp.actualdelayedhitprob);
                    }
                    cache.setResultResidT(_cnp.actualresidt);
                    this.model.refreshChains(true);
                }
            }
        }
        double runtime = result.runtime;
        int M = sn.nstations;
        int R = sn.nclasses;
        AvgHandle T = getAvgTputHandles();
        Matrix AN;
        if (isFJ) {
            // fold the auxiliary sibling classes back into the original
            // classes and report the Join per-sibling waiting time
            jline.solvers.tr.FJTagTransform.Lifted lifted =
                    jline.solvers.tr.FJTagTransform.lift(fjctx, QN, UN, RN, TN, CN, XN, T);
            QN = lifted.QN;
            UN = lifted.UN;
            RN = lifted.RN;
            TN = lifted.TN;
            CN = lifted.CN;
            XN = lifted.XN;
            AN = lifted.AN;
            // restore the original struct: downstream consumers (tables,
            // handles) index the folded matrices by the original classes
            this.sn = fjctx.snOrig;
        } else {
            Matrix rtRefreshed = sn.rt;
            sn.rt = rtOrig;
            jline.api.sn.SnPnAvgRates.snPnAvgRates(sn, QN, TN, null, RN);
            AN = snGetArvRFromTput(sn, TN, T);
            if (rtRefreshed != null) {
                sn.rt = rtRefreshed;
            }
        }
        Matrix WN = new Matrix(0, 0);

        // The analyzer already handles the "default/" convention, so just use the result
        this.result.method = result.method;
        // see _kb/06-solver-catalog.md for rationale
        ((SSAResult) this.result).tranSysState = result.tranSysState;
        ((SSAResult) this.result).tranSync = result.tranSync;
        ((SSAResult) this.result).sn = result.sn;
        this.setAvgResults(QN, UN, RN, TN, AN, WN, CN, XN, runtime, this.result.method, options.samples);

        // Transfer confidence interval data if available
        if (result instanceof SSAResult) {
            SSAResult ssaResult = (SSAResult) result;
            ((SSAResult) this.result).QNCI = ssaResult.QNCI;
            ((SSAResult) this.result).UNCI = ssaResult.UNCI;
            ((SSAResult) this.result).RNCI = ssaResult.RNCI;
            ((SSAResult) this.result).TNCI = ssaResult.TNCI;
            ((SSAResult) this.result).ANCI = ssaResult.ANCI;
            ((SSAResult) this.result).WNCI = ssaResult.WNCI;
            // Derived START/PREEMPT rates and the per-step tags. Kept in their
            // own fields: they are annotations on transitions the engine already
            // fires, not metrics, so they add no getAvgTable column.
            ((SSAResult) this.result).startRate = ssaResult.startRate;
            ((SSAResult) this.result).preemptRate = ssaResult.preemptRate;
            ((SSAResult) this.result).tranTags = ssaResult.tranTags;
            // HOW LONG THE RUN SHOULD HAVE BEEN, when the caller asked. The
            // batch-means half-width at the run's confidence level pins the
            // ASYMPTOTIC variance, which is the quantity a run length is planned
            // from -- not the stationary variance, which on M/M/1 differs from
            // it by a factor blowing up like (1-rho)^-2.
            this.result.runLengthPlan = planRunLength(options, this.result.QN,
                    ssaResult.QNCI, options.samples);
        }
    }

    /**
     * runAnalyzer with its checked exceptions wrapped: the two accessors below
     * are plain getters and a caller of getStartRate has no separate recovery
     * for a failure of the analyzer itself.
     */
    private void runAnalyzerChecked() {
        try {
            this.runAnalyzer();
        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * (stations x classes) rate at which a class-r job BEGINS or RESUMES
     * holding a server at station i, estimated over the simulated path exactly
     * as the throughput is.
     *
     * <p>At a lossless station with no in-service abandonment
     * getStartRate == getAvgTput + getPreemptRate up to simulation error; the
     * CTMC accessor of the same name reports the exact value.</p>
     */
    public Matrix getStartRate() {
        assertNetworkModel("getStartRate");
        if (this.result == null || ((SSAResult) this.result).startRate == null) {
            runAnalyzerChecked();
        }
        Matrix startRate = ((SSAResult) this.result).startRate;
        if (startRate == null) {
            throw new RuntimeException("This solver run produced no START rates.");
        }
        return startRate;
    }

    /**
     * (stations x classes) rate at which a class-r job HOLDING A SERVER at
     * station i is pushed back into the buffer. Zero at a non-preemptive station.
     */
    public Matrix getPreemptRate() {
        assertNetworkModel("getPreemptRate");
        if (this.result == null || ((SSAResult) this.result).preemptRate == null) {
            runAnalyzerChecked();
        }
        Matrix preemptRate = ((SSAResult) this.result).preemptRate;
        if (preemptRate == null) {
            throw new RuntimeException("This solver run produced no PREEMPT rates.");
        }
        return preemptRate;
    }

    // set the number of threads for para SolverSSA
    public void setParallelism(int numThreads) {
        this.numThreads = numThreads;
    }

    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverSSA.getFeatureSet();
        return FeatureSet.supports(featSupported, featUsed);
    }

    /**
     * All SSA methods are stochastic simulation.
     *
     * @param method the method name to classify
     * @return true always
     */
    @Override
    public boolean isStochasticMethod(String method) {
        return true;
    }

    /**
     * The fork-join model class, which EVERY SSA method has to clear.
     *
     * <p>runAnalyzer tag-augments a fork-join model through
     * {@code ModelAdapter.fjtag}, whose first act is {@code fjValidate}, so a
     * model that validator refuses is refused whichever method was asked for.
     * The feature set cannot state it -- Fork and Join are declared, and the
     * rules are about how they are WIRED (the pairing, the join strategy, the
     * tasks per link, whether an open class is routed through the fork) -- so it
     * is structural, and it is the validator's own body of rules rather than a
     * copy of them.</p>
     *
     * <p>Without it the report offered every ssa.* row on a fork-join model
     * whose Join names no fork, and each one then threw; SolverCTMC gates on the
     * same predicate for the same reason.</p>
     *
     * @param method the concrete method name
     * @return empty string if supported, else the offending reason
     */
    @Override
    public String supportsModelMethod(String method) {
        if (isLALComposition()) {
            String m = String.valueOf(method).toLowerCase();
            if (m.startsWith("ssa.")) {
                m = m.substring(4);
            }
            jline.lang.lal.LalModel snapshot = this.lalComposition.getModel();
            if (snapshot.hasDiscreteAgent()) {
                return "SolverSSA simulates continuous time; a discrete-time composition (MarkovChain) "
                        + "has no holding times to sample.";
            }
            if ("nrm".equals(m)) {
                java.util.SortedSet<String> features = jline.lang.lal.LalCore.modelFeatures(snapshot);
                if (!features.isEmpty()) {
                    return "the next-reaction method supports timed hand-declared agents only; the composition uses "
                            + jline.lang.lal.LalCore.joinFeatures(features) + " actions (use serial).";
                }
            }
            if ("default".equals(m) || "serial".equals(m) || "ssa".equals(m) || "nrm".equals(m)) {
                return "";
            }
            return "LAL compositions support serial SSA and NRM only.";
        }
        if ("mlmc".equalsIgnoreCase(method) || "ssa.mlmc".equalsIgnoreCase(method)) {
            try { MLMCNetwork.compile(model, null); return ""; }
            catch (IllegalArgumentException ex) { return ex.getMessage(); }
        }
        String reason = super.supportsModelMethod(method);
        if (!reason.isEmpty() || this.model == null) {
            return reason;
        }
        String fj = jline.lang.ModelAdapter.fjSupportsReason(this.model.getStruct(false));
        if (!fj.isEmpty()) {
            return fj;
        }
        String stateReason = jline.solvers.ctmc.CtmcStateSupports.reason(this.model.getStruct(false), "SolverSSA");
        if (!stateReason.isEmpty()) {
            return stateReason;
        }
        // 'nrm' is the one SSA method with a model class of its own, and the test
        // for it already existed: the dispatch consulted it to PREFER the NRM
        // while nothing consulted it to decide whether the name could be OFFERED,
        // so the report listed ssa.nrm on every model and an explicit request then
        // raised from Solver_ssa_analyzer_nrm.
        if ("nrm".equalsIgnoreCase(method) || "ssa.nrm".equalsIgnoreCase(method)) {
            String nrmWhy = jline.solvers.ssa.analyzers.Solver_ssa_analyzer.nrmMethodRefusal(
                    this.model.getStruct(false));
            if (!nrmWhy.isEmpty()) {
                return nrmWhy;
            }
        }
        // The 'tstep' rules the feature set cannot state (one class per FCFS/SIRO station, finite rates and
        // server counts), MATLAB ssa_tstep_refusal.
        if ("tstep".equalsIgnoreCase(method) || "ssa.tstep".equalsIgnoreCase(method)) {
            String tsWhy = jline.solvers.ssa.analyzers.Solver_ssa_analyzer_tstep.refusal(this.model.getStruct(false));
            if (!tsWhy.isEmpty()) {
                return tsWhy;
            }
        }
        // A fluid Petri net has one engine, the NRM Petri runner, so 'serial' is withdrawn and every other method
        // is bound by that runner's reach.
        String m = method == null ? "" : method.toLowerCase();
        if (m.startsWith("ssa.")) {
            m = m.substring(4);
        }
        return jline.solvers.ssa.analyzers.Solver_ssa_analyzer.fluidRefusal(this.model.getStruct(false), m);
    }

    /**
     * Sample node state evolution using SSA simulation
     *
     * @param node The node to sample from
     * @param numEvents Number of samples to generate (overrides solver options if provided)
     * @param markActivePassive Whether to mark events as active/passive
     * @return SampleNodeState containing the sampling results
     * @throws Exception if sampling fails
     */
    /**
     * The options a sample path runs under: a copy of {@link #options} whose UNSET warmup
     * discard is pinned to 0, so the path keeps its initial transient. An explicit
     * {@code config.warmupfrac} is left as given (see {@link jline.solvers.ssa.analyzers.Solver_ssa_analyzer#ssaWarmupFrac}).
     */
    private SolverOptions samplePathOptions() {
        SolverOptions o = this.options.copy();
        if (o.config != null && o.config.warmupfrac == null) {
            o.config.warmupfrac = 0.0;
        }
        return o;
    }

    /**
     * Clears the stored results, the cached trajectory and reseeds the generator.
     */
    @Override
    public void reset() {
        if (isLALComposition()) {
            this.lalResult = null;
            this.lalSignature = null;
            return;
        }
        super.reset();
        this.trajCache = null;
        this.trajCacheKey = null;
    }

    /**
     * Serial SSA trajectory under {@code o}, simulated once and reused, as in MATLAB
     * {@code @SolverSSA/trajectory.m}.
     *
     * <p>Every run is reseeded from {@code o.seed}, so two calls with the same options on the same model
     * return the same path, and a reused solver answers exactly as a fresh one: the probability and sample
     * getters used to call the analyzer without reseeding, so a second getter on one instance continued the
     * first one's random stream. The key is every option that reaches the engine, with the warmup fraction
     * resolved as the analyzer resolves it, together with the struct object and its node states; verbose and
     * force are left out, as they cannot change the path. A run under a wall-clock budget is not cached,
     * since its length depends on the clock. The caller receives copies of the path, so it cannot alter the
     * cached one.</p>
     */
    private SSAResult trajectory(SolverOptions o) {
        List<Object> key = trajectoryKey(o);
        if (this.trajCache == null || this.sn != this.trajCacheSn || !key.equals(this.trajCacheKey)) {
            this.resetRandomGeneratorSeed(o.seed);
            // The sample and probability getters reach the analyzer without
            // runAnalyzer, so the budget is armed here; it also inherits a
            // caller's deadline, which makes the run budgeted as well.
            SSAResult r;
            boolean budgeted;
            try (jline.util.LineTimeout.Scope tmo = jline.util.LineTimeout.arm(o.timeout)) {
                budgeted = tmo.isArmed();
                r = solver_ssa_analyzer(this.sn, o, this);
            }
            // keyed after the run: a Cache node's results refresh the chains
            this.trajCache = budgeted ? null : r;
            this.trajCacheKey = budgeted ? null : trajectoryKey(o);
            this.trajCacheSn = this.sn;
            if (budgeted) {
                return r;
            }
        }
        SSAResult view = new SSAResult();
        if (this.trajCache.tranSysState != null) {
            view.tranSysState = new java.util.HashMap<Integer, Matrix>();
            for (Map.Entry<Integer, Matrix> e : this.trajCache.tranSysState.entrySet()) {
                view.tranSysState.put(e.getKey(), e.getValue() == null ? null : e.getValue().copy());
            }
        }
        view.tranSync = this.trajCache.tranSync == null ? null : this.trajCache.tranSync.copy();
        view.tranTags = this.trajCache.tranTags;
        view.sn = this.trajCache.sn;
        view.method = this.trajCache.method;
        return view;
    }

    private List<Object> trajectoryKey(SolverOptions o) {
        SolverOptions k = o.copy();
        k.config.warmupfrac = jline.solvers.ssa.analyzers.Solver_ssa_analyzer.ssaWarmupFrac(this.sn, o);
        List<Object> key = new ArrayList<Object>();
        for (StatefulNode n : this.model.getStatefulNodes()) {
            Matrix st = this.sn.state.get(n);
            key.add(st == null ? null : st.copy());
        }
        key.add(fieldValues(k, Arrays.asList("verbose", "force", "odesolvers", "config")));
        key.add(fieldValues(k.config, new ArrayList<String>()));
        key.add(k.config == null ? null : configExtras(k.config));
        return key;
    }

    /** The keys set through {@code Config.put}, which live outside the public fields. */
    private static Object configExtras(SolverOptions.Config c) {
        try {
            java.lang.reflect.Field f = SolverOptions.Config.class.getDeclaredField("additionalParams");
            f.setAccessible(true);
            return f.get(c);
        } catch (ReflectiveOperationException e) {
            throw new RuntimeException(e);
        }
    }

    /** Public instance fields of {@code obj} not in {@code skip}, by name, with arrays turned into comparable text. */
    private static List<Object> fieldValues(Object obj, List<String> skip) {
        List<Object> values = new ArrayList<Object>();
        if (obj == null) {
            return values;
        }
        java.lang.reflect.Field[] fields = obj.getClass().getFields();
        Arrays.sort(fields, new java.util.Comparator<java.lang.reflect.Field>() {
            public int compare(java.lang.reflect.Field a, java.lang.reflect.Field b) {
                return a.getName().compareTo(b.getName());
            }
        });
        for (java.lang.reflect.Field f : fields) {
            if (java.lang.reflect.Modifier.isStatic(f.getModifiers()) || skip.contains(f.getName())) {
                continue;
            }
            Object v;
            try {
                v = f.get(obj);
            } catch (IllegalAccessException e) {
                throw new RuntimeException(e);
            }
            if (v != null && v.getClass().isArray()) {
                v = Arrays.deepToString(new Object[]{v});
            } else if (v instanceof Matrix) {
                v = ((Matrix) v).copy();
            }
            values.add(f.getName());
            values.add(v);
        }
        return values;
    }

    /**
     * Sample path of one node: {@code numEvents} rows, row k holding the LINE State of the node
     * OCCUPIED UNTIL {@code t(k)}, and the node's OWN events in the six-column layout
     * {@code [t, node, code, class, jobId, phase]} of {@link SampleResult#getEvent}, the type as a
     * wire code. SSA tracks no job identity, so jobId is -1; phase is the phase a PHASE event
     * enters (1-based), 0 elsewhere. See {@link #samplePath}.
     *
     * @param node the node to sample
     * @param numEvents number of rows (steps); null takes {@code options.samples}
     * @param markActivePassive order each step's events active, passive, PREEMPT, START
     * @return the node's state rows, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sample(jline.lang.nodes.Node node, Integer numEvents, boolean markActivePassive) throws Exception {
        return samplePath(node, numEvents, false, markActivePassive);
    }

    /**
     * Sample path of one node, see {@link #sample(jline.lang.nodes.Node, Integer, boolean)}.
     *
     * @param node The node to sample from
     * @param numEvents Number of rows (steps)
     * @return the node's state rows, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sample(jline.lang.nodes.Node node, int numEvents) throws Exception {
        return sample(node, numEvents, false);
    }

    /**
     * Sample path of one node with {@code options.samples} rows.
     *
     * @param node The node to sample from
     * @return the node's state rows, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sample(jline.lang.nodes.Node node) throws Exception {
        return sample(node, null, false);
    }

    /**
     * Sample path of one node as per-class job counts, with the node's own events, see
     * {@link #sample(jline.lang.nodes.Node, Integer, boolean)}.
     *
     * @param node The node to sample from
     * @param numEvents number of rows (steps); null takes {@code options.samples}
     * @param markActivePassive order each step's events active, passive, PREEMPT, START
     * @return the node's per-class counts, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sampleAggr(jline.lang.nodes.Node node, Integer numEvents, boolean markActivePassive) throws Exception {
        return samplePath(node, numEvents, true, markActivePassive);
    }

    /**
     * Aggregated sample path of one node.
     *
     * @param node The node to sample from
     * @param numEvents Number of rows (steps)
     * @return the node's per-class counts, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sampleAggr(jline.lang.nodes.Node node, int numEvents) throws Exception {
        return sampleAggr(node, numEvents, false);
    }

    /**
     * Aggregated sample path of one node with {@code options.samples} rows.
     *
     * @param node The node to sample from
     * @return the node's per-class counts, times and events
     * @throws Exception if sampling fails
     */
    public SampleResult sampleAggr(jline.lang.nodes.Node node) throws Exception {
        return sampleAggr(node, null, false);
    }

    /**
     * The {@code sample*} contract shared with SolverLDES (see {@code _kb/07-cross-language-parity.md}).
     *
     * <p>EXACTLY {@code numEvents} rows. The path is drawn one step longer and cut, which leaves the
     * first {@code numEvents} rows exactly those of a run of that length (the draws are sequential)
     * and gives the last step a successor state, which the phase and DROP fill below need. A
     * wall-clock budget can stop the run earlier, and then the path is shorter.</p>
     *
     * <p>EVENTS: per step, the active and passive events of the synchronization that fired, then its
     * PREEMPT and START tags. A passive ARV at a station whose drop rule for the class is DROP, that
     * leaves the station's count of that class unchanged and is not a self-loop, is a LOSS and is
     * reported as DROP. A PHASE event carries the phase it enters. A node argument keeps only that
     * node's events.</p>
     *
     * @param node      the node, or null for the whole system
     * @param numEvents the number of rows, null for {@code options.samples}
     * @param aggregate per-class counts instead of LINE State rows
     * @param markActivePassive order each step's events active, passive, PREEMPT, START
     * @return the sample path
     */
    private SampleResult samplePath(jline.lang.nodes.Node node, Integer numEvents, boolean aggregate,
                                    boolean markActivePassive) throws Exception {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "LAL SSA sample paths are not yet exposed.");
        }
        if ("mlmc".equals(options.method))
            throw new IllegalArgumentException("SSA MLMC estimates rewards; use getTranReward");
        if ("tstep".equals(options.method))
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), TSTEP_NO_PATH);
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        try {
            int rows = numEvents != null ? numEvents : this.options.samples;
            this.options.samples = rows + 1;
            // only the serial engine records a path, as in MATLAB
            this.options.method = "serial";
            this.options.force = true;
            SSAResult result = trajectory(samplePathOptions());
            if (result.tranSysState == null || result.tranSync == null) {
                throw new RuntimeException("Transient state data not available from SSA analyzer");
            }
            NetworkStruct sn = this.getStruct();
            Matrix tFull = result.tranSysState.get(0);
            int n = Math.min(rows, tFull.getNumRows());
            Matrix t = firstRows(tFull, n);

            Map<Event, Integer> phaseOf = new java.util.IdentityHashMap<Event, Integer>();
            List<Event> events = sampleEvents(result, sn, t);
            refineEvents(events, result, sn, t, phaseOf);
            if (markActivePassive) {
                events = markActivePassive(events, t);
            }
            int nodeFilter = node == null ? -1 : node.getNodeIndex();
            Matrix eventMatrix = eventMatrix(events, nodeFilter, phaseOf);

            if (node != null) {
                int isf = (int) sn.nodeToStateful.get(nodeFilter);
                Matrix st = firstRows(result.tranSysState.get(1 + isf), n);
                if (aggregate) {
                    st = jline.lang.state.ToMarginal.toMarginal(sn, nodeFilter, st, null, null, null, null, null).nir;
                }
                return new SampleResult("ssa", t, st, eventMatrix, aggregate, nodeFilter, n);
            }
            List<Matrix> states = new ArrayList<Matrix>();
            for (int isf = 0; isf < sn.nstateful; isf++) {
                Matrix st = firstRows(result.tranSysState.get(1 + isf), n);
                if (aggregate) {
                    int ind = (int) sn.statefulToNode.get(isf);
                    st = jline.lang.state.ToMarginal.toMarginal(sn, ind, st, null, null, null, null, null).nir;
                }
                states.add(st);
            }
            return new SampleResult("ssa", t, states, eventMatrix, aggregate, n);
        } finally {
            this.options = originalOptions;
        }
    }

    private static Matrix firstRows(Matrix m, int n) {
        if (m.getNumRows() == n) {
            return m;
        }
        Matrix out = new Matrix(n, m.getNumCols());
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m.getNumCols(); j++) {
                out.set(i, j, m.get(i, j));
            }
        }
        return out;
    }

    /**
     * Fills what a synchronization alone does not say, from the step's successor state: the phase a
     * PHASE event enters, and whether a passive ARV was a loss (DROP). An event of the last step whose
     * successor was not drawn (a budget stop) is left as the synchronization names it.
     */
    private static void refineEvents(List<Event> events, SSAResult result, NetworkStruct sn, Matrix t,
                                     Map<Event, Integer> phaseOf) {
        int nsteps = t.getNumRows();
        int ev = 0;
        Matrix tFull = result.tranSysState.get(0);
        while (ev < events.size()) {
            double te = events.get(ev).getT();
            int k = ev;
            while (k < events.size() && events.get(k).getT() == te) {
                k++;
            }
            int step = stepOf(t, te);
            if (step >= 0 && step + 1 < tFull.getNumRows()) {
                int activeNode = -1;
                for (int i = ev; i < k; i++) {
                    jline.lang.constant.EventType ty = events.get(i).getEvent();
                    if (ty != jline.lang.constant.EventType.ARV && ty != jline.lang.constant.EventType.START
                            && ty != jline.lang.constant.EventType.PREEMPT) {
                        activeNode = events.get(i).getNode();
                        break;
                    }
                }
                for (int i = ev; i < k; i++) {
                    Event e = events.get(i);
                    // only a PHASE or an ARV is refined; a LOCAL event names no node
                    // (its node index is nnodes), so the type is checked first
                    if (e.getEvent() != jline.lang.constant.EventType.PHASE
                            && e.getEvent() != jline.lang.constant.EventType.ARV) {
                        continue;
                    }
                    int ind = e.getNode();
                    if (sn.isstateful.get(ind) == 0 || sn.isstation.get(ind) == 0) {
                        continue;
                    }
                    int r = e.getJobClass();
                    Matrix st = result.tranSysState.get(1 + (int) sn.nodeToStateful.get(ind));
                    Matrix pair = new Matrix(2, st.getNumCols());
                    for (int j = 0; j < st.getNumCols(); j++) {
                        pair.set(0, j, st.get(step, j));
                        pair.set(1, j, st.get(step + 1, j));
                    }
                    State.StateMarginalStatistics mg =
                            jline.lang.state.ToMarginal.toMarginal(sn, ind, pair, null, null, null, null, null);
                    if (e.getEvent() == jline.lang.constant.EventType.PHASE) {
                        phaseOf.put(e, enteredPhase(mg, r));
                    } else if (e.getEvent() == jline.lang.constant.EventType.ARV && ind != activeNode
                            && isDropRule(sn, ind, r) && mg.nir.get(1, r) == mg.nir.get(0, r)) {
                        Event d = new Event(jline.lang.constant.EventType.DROP, ind, r);
                        d.setT(te);
                        d.setJob(e.getJob());
                        events.set(i, d);
                    }
                }
            }
            ev = k;
        }
    }

    private static int stepOf(Matrix t, double te) {
        for (int i = 0; i < t.getNumRows(); i++) {
            if (t.get(i) == te) {
                return i;
            }
        }
        return -1;
    }

    /** The 1-based phase of class r whose occupancy rose over the step, 0 when no single phase did. */
    private static int enteredPhase(State.StateMarginalStatistics mg, int r) {
        int found = 0;
        if (mg.kir == null) {
            return 0;
        }
        for (int k = 0; k < mg.kir.size(); k++) {
            Matrix kk = mg.kir.get(k);
            if (kk == null || kk.getNumCols() <= r || kk.getNumRows() < 2) {
                continue;
            }
            if (kk.get(1, r) > kk.get(0, r)) {
                if (found != 0) {
                    return 0;
                }
                found = k + 1;
            }
        }
        return found;
    }

    private static boolean isDropRule(NetworkStruct sn, int ind, int r) {
        if (sn.droprule == null) {
            return false;
        }
        int ist = (int) sn.nodeToStation.get(ind);
        Map<jline.lang.JobClass, jline.lang.constant.DropStrategy> m = sn.droprule.get(sn.stations.get(ist));
        return m != null && m.get(sn.jobclasses.get(r)) == jline.lang.constant.DropStrategy.Drop;
    }

    /** The six-column event matrix {@code [t, node, code, class, jobId, phase]}, kept to one node unless nodeFilter < 0. */
    private static Matrix eventMatrix(List<Event> events, int nodeFilter, Map<Event, Integer> phaseOf) {
        int n = 0;
        for (Event e : events) {
            if (nodeFilter < 0 || e.getNode() == nodeFilter) {
                n++;
            }
        }
        Matrix m = new Matrix(new org.ejml.data.DMatrixRMaj(n, 6));
        int i = 0;
        for (Event e : events) {
            if (nodeFilter >= 0 && e.getNode() != nodeFilter) {
                continue;
            }
            Integer ph = phaseOf.get(e);
            m.set(i, 0, e.getT());
            m.set(i, 1, e.getNode());
            m.set(i, 2, SampleResult.codeOf(e.getEvent()));
            m.set(i, 3, e.getJobClass());
            m.set(i, 4, Double.isNaN(e.getJob()) ? -1 : e.getJob());
            m.set(i, 5, ph == null ? 0 : ph);
            i++;
        }
        return m;
    }

    /**
     * Sample node state with real-time streaming to OTLP receiver.
     * Streams phase-detailed state information during simulation.
     *
     * @param node The node to sample from
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return the sample path, as {@link #sample(jline.lang.nodes.Node, Integer, boolean)}
     * @throws Exception if sampling fails
     */
    public SampleResult stream(jline.lang.nodes.Node node, StreamingOptions streamingOptions) throws Exception {
        return stream(node, null, streamingOptions);
    }

    /**
     * Sample node state with real-time streaming to OTLP receiver.
     * Streams phase-detailed state information during simulation.
     *
     * @param node The node to sample from
     * @param numEvents Number of rows (steps)
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return the sample path, as {@link #sample(jline.lang.nodes.Node, Integer, boolean)}
     * @throws Exception if sampling fails
     */
    public SampleResult stream(jline.lang.nodes.Node node, Integer numEvents, StreamingOptions streamingOptions) throws Exception {
        return streamed(node, numEvents, streamingOptions, false);
    }

    /**
     * Sample aggregated node state with real-time streaming to OTLP receiver.
     * Streams state information aggregated by job class during simulation.
     *
     * @param node The node to sample from
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return the aggregated sample path, as {@link #sampleAggr(jline.lang.nodes.Node, Integer, boolean)}
     * @throws Exception if sampling fails
     */
    public SampleResult streamAggr(jline.lang.nodes.Node node, StreamingOptions streamingOptions) throws Exception {
        return streamAggr(node, null, streamingOptions);
    }

    /**
     * Sample aggregated node state with real-time streaming to OTLP receiver.
     * Streams state information aggregated by job class during simulation.
     *
     * @param node The node to sample from
     * @param numEvents Number of rows (steps)
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return the aggregated sample path, as {@link #sampleAggr(jline.lang.nodes.Node, Integer, boolean)}
     * @throws Exception if sampling fails
     */
    public SampleResult streamAggr(jline.lang.nodes.Node node, Integer numEvents, StreamingOptions streamingOptions) throws Exception {
        return streamed(node, numEvents, streamingOptions, true);
    }

    private SampleResult streamed(jline.lang.nodes.Node node, Integer numEvents, StreamingOptions streamingOptions,
                                  boolean aggregate) throws Exception {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "LAL SSA sample paths are not yet exposed.");
        }
        // Try to create collector, but proceed without streaming if it fails (e.g., gRPC issues)
        try {
            this.streamingCollector = new Collector(streamingOptions, this.sn);
        } catch (Throwable e) {
            // Collector creation failed (likely gRPC/OTLP issue) - proceed without streaming
            java.util.logging.Logger.getLogger(SolverSSA.class.getName())
                .log(java.util.logging.Level.WARNING,
                    "Streaming disabled due to initialization error: " + e.getMessage());
            this.streamingCollector = null;
        }

        try {
            SampleResult result = aggregate ? sampleAggr(node, numEvents, false) : sample(node, numEvents, false);
            if (this.streamingCollector != null && result.t != null && result.t.length() > 0) {
                double finalTime = result.t.get(result.t.length() - 1);
                this.streamingCollector.flush(finalTime);
            }
            return result;
        } finally {
            if (this.streamingCollector != null) {
                this.streamingCollector.shutdown();
                this.streamingCollector = null;
            }
        }
    }

    /**
     * Get the active streaming collector (for use by Solver_ssa.kt).
     * Returns null if streaming is not active.
     *
     * @return The active Collector, or null
     */
    public Collector getStreamingCollector() {
        return this.streamingCollector;
    }

    /**
     * Sample system-wide state evolution using SSA simulation
     *
     * @param numEvents Number of samples to generate (overrides solver options if provided)
     * @param markActivePassive Whether to mark events as active/passive
     * @return SampleSysState containing the system-wide sampling results
     * @throws Exception if sampling fails
     */
    private SampleSysState sampleSysInternal(Integer numEvents, boolean markActivePassive) throws Exception {
        if ("mlmc".equals(options.method))
            throw new IllegalArgumentException("SSA MLMC estimates rewards; use getTranReward");
        if ("tstep".equals(options.method))
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), TSTEP_NO_PATH);
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        
        try {
            // Set number of samples if provided
            if (numEvents != null) {
                this.options.samples = numEvents;
            } else {
                numEvents = this.options.samples;
            }
            
            // Only support serial method for sampling (as in MATLAB)
            if (!this.options.method.equals("serial")) {
                this.options.method = "serial";
            }
            
            // Force reanalysis 
            this.options.force = true;
            
            // Run the analyzer to get transient state information
            SSAResult result = trajectory(samplePathOptions());
            
            if (result.tranSysState == null || result.tranSync == null) {
                throw new RuntimeException("Transient state data not available from SSA analyzer");
            }
            
            NetworkStruct sn = this.getStruct();
            
            // Create the sample result
            SampleSysState sampleResult = new SampleSysState();
            sampleResult.handle = new ArrayList<>(this.model.getStatefulNodes());
            sampleResult.isaggregate = false;
            
            // Get time points (index 0 in tranSysState)
            sampleResult.t = result.tranSysState.get(0);
            
            // Get state data for all stateful nodes (indices 1 through nstateful+1)
            List<Matrix> stateList = new ArrayList<>();
            for (int i = 1; i <= sn.nstateful; i++) {
                Matrix nodeState = result.tranSysState.get(i);
                
                // Truncate if needed to match numEvents
                if (nodeState.getNumRows() > numEvents) {
                    Matrix truncatedTime = new Matrix(numEvents, 1);
                    Matrix truncatedState = new Matrix(numEvents, nodeState.getNumCols());
                    
                    for (int j = 0; j < numEvents; j++) {
                        truncatedTime.set(j, 0, sampleResult.t.get(j, 0));
                        for (int k = 0; k < nodeState.getNumCols(); k++) {
                            truncatedState.set(j, k, nodeState.get(j, k));
                        }
                    }
                    sampleResult.t = truncatedTime;
                    nodeState = truncatedState;
                }
                
                stateList.add(nodeState);
            }
            sampleResult.state = stateList;
            
            // active, passive, then the derived PREEMPT and START tags of each step, as MATLAB sample.m
            List<jline.lang.Event> events = sampleEvents(result, sn, sampleResult.t);
            sampleResult.event = events;
            
            if (markActivePassive) {
                sampleResult.event = markActivePassive(events, sampleResult.t);
            }
            
            return sampleResult;
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }

    /**
     * Sample system-wide state evolution using SSA simulation
     *
     * @param numEvents Number of samples to generate
     * @return SampleSysState containing the system-wide sampling results  
     * @throws Exception if sampling fails
     */
    public SampleResult sampleSys(int numEvents) {
        try {
            return samplePath(null, numEvents, false, false);
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }
    
    private SampleSysState sampleSysInternal(int numEvents, boolean markActivePassive) throws Exception {
        return sampleSysInternal((Integer) numEvents, markActivePassive);
    }

    /**
     * Sample system-wide state evolution using SSA simulation using default sample count
     *
     * @return SampleSysState containing the system-wide sampling results
     * @throws Exception if sampling fails  
     */
    public SampleResult sampleSys() throws Exception {
        return samplePath(null, null, false, false);
    }

    /**
     * Sample aggregated system-wide state evolution using SSA simulation
     *
     * @param numEvents Number of samples to generate (overrides solver options if provided)
     * @param markActivePassive Whether to mark events as active/passive
     * @return SampleSysState containing the aggregated system-wide sampling results
     * @throws Exception if sampling fails
     */
    private SampleSysState sampleSysAggrInternal(Integer numEvents, boolean markActivePassive) throws Exception {
        if ("mlmc".equals(options.method))
            throw new IllegalArgumentException("SSA MLMC estimates rewards; use getTranReward");
        if ("tstep".equals(options.method))
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), TSTEP_NO_PATH);
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        
        try {
            if (numEvents == null) {
                numEvents = this.options.samples;
            } else {
                this.options.samples = numEvents;
            }
            
            // Only support serial method for sampling (as in MATLAB)
            if (!this.options.method.equals("serial")) {
                this.options.method = "serial";
            }
            
            // Force reanalysis 
            this.options.force = true;
            
            NetworkStruct sn = this.getStruct();
            
            // Run the analyzer to get transient state information
            SSAResult result = trajectory(samplePathOptions());
            
            if (result.tranSysState == null || result.tranSync == null) {
                throw new RuntimeException("Transient state data not available from SSA analyzer");
            }
            
            // Create the sample result
            SampleSysState sampleResult = new SampleSysState();
            sampleResult.handle = new ArrayList<>(this.model.getStatefulNodes());
            sampleResult.isaggregate = true;
            
            // Get time points (index 0 in tranSysState)
            sampleResult.t = result.tranSysState.get(0);
            
            // Get and aggregate state data for all stateful nodes
            List<Matrix> stateList = new ArrayList<>();
            for (int isf = 0; isf < sn.nstateful; isf++) {
                Matrix nodeState = result.tranSysState.get(1 + isf);
                
                // Truncate if needed to match numEvents
                if (nodeState.getNumRows() > numEvents) {
                    Matrix truncatedTime = new Matrix(numEvents, 1);
                    Matrix truncatedState = new Matrix(numEvents, nodeState.getNumCols());
                    
                    for (int j = 0; j < numEvents; j++) {
                        truncatedTime.set(j, 0, sampleResult.t.get(j, 0));
                        for (int k = 0; k < nodeState.getNumCols(); k++) {
                            truncatedState.set(j, k, nodeState.get(j, k));
                        }
                    }
                    sampleResult.t = truncatedTime;
                    nodeState = truncatedState;
                }
                
                // Apply marginal aggregation as in MATLAB
                int nodeIndex = ((Double) sn.statefulToNode.get(isf)).intValue();
                jline.lang.state.State.StateMarginalStatistics marginal =
                    jline.lang.state.ToMarginal.toMarginal(sn, nodeIndex, nodeState, null, null, null, null, null);
                Matrix aggregatedState = (marginal != null && marginal.nir != null) ? marginal.nir : nodeState;
                stateList.add(aggregatedState);
            }
            sampleResult.state = stateList;
            
            // active, passive, then the derived PREEMPT and START tags of each step, as MATLAB sample.m
            List<jline.lang.Event> events = sampleEvents(result, sn, sampleResult.t);
            sampleResult.event = events;
            
            if (markActivePassive) {
                sampleResult.event = markActivePassive(events, sampleResult.t);
            }
            
            return sampleResult;
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }

    /**
     * Sample aggregated system-wide state evolution using SSA simulation
     *
     * @param numEvents Number of samples to generate
     * @return SampleSysState containing the aggregated system-wide sampling results  
     * @throws Exception if sampling fails
     */
    public SampleResult sampleSysAggr(int numEvents) {
        try {
            return samplePath(null, numEvents, true, false);
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }

    /**
     * Sample aggregated system-wide state evolution using SSA simulation using default sample count
     *
     * @return SampleSysState containing the aggregated system-wide sampling results
     * @throws Exception if sampling fails  
     */
    public SampleResult sampleSysAggr() throws Exception {
        return samplePath(null, null, true, false);
    }

    /**
     * Get probability for a specific node state
     *
     * @param node The node to get probability for
     * @param state The state vector (optional - uses node's default state if null)
     * @return Probability of being in the specified state
     * @throws Exception if probability calculation fails
     */
    public double getProb(jline.lang.nodes.Node node, Matrix state) throws Exception {
        assertNetworkStateMapping("getProb");
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        
        try {
            // Follow MATLAB behavior - switch to serial for default/nrm methods
            String originalMethod = this.options.method;
            if (this.options.method.equals("default") || this.options.method.equals("nrm")) {
                this.options.method = "serial";
            }
            
            // Force reanalysis
            this.options.force = true;
            
            // Run the analyzer to get transient state information
            SSAResult result = trajectory(this.options);
            
            if (result.tranSysState == null) {
                throw new RuntimeException("Transient state data not available from SSA analyzer");
            }
            
            NetworkStruct sn = this.getStruct();
            int nodeIndex = node.getNodeIndex();
            
            // Get the stateful index for this node (using nodeToStateful like MATLAB)
            int statefulIndex = (int) sn.nodeToStateful.get(nodeIndex);
            
            // Get time points and state data
            Matrix timePoints = result.tranSysState.get(0);
            Matrix nodeState = result.tranSysState.get(1 + statefulIndex);
            
            // Create TSS matrix: [time_diffs, state_data]
            Matrix TSS = new Matrix(timePoints.getNumRows(), 1 + nodeState.getNumCols());
            
            // Calculate time differences (MATLAB: diff operation)
            TSS.set(0, 0, timePoints.get(0));
            for (int i = 1; i < timePoints.getNumRows(); i++) {
                TSS.set(i, 0, timePoints.get(i) - timePoints.get(i - 1));
            }
            
            // Copy state data
            for (int i = 0; i < nodeState.getNumRows(); i++) {
                for (int j = 0; j < nodeState.getNumCols(); j++) {
                    TSS.set(i, j + 1, nodeState.get(i, j));
                }
            }
            
            // Determine the target state
            Matrix targetState;
            if (state == null) {
                // Use default state from sn.state
                StatefulNode statefulNode = this.model.getStatefulNodes().get(statefulIndex);
                Matrix nodeDefaultState = sn.state.get(statefulNode);
                if (nodeDefaultState.getNumRows() > 1) {
                    throw new RuntimeException("There are multiple station states, choose an initial state as a parameter to getProb.");
                }
                targetState = nodeDefaultState;
            } else {
                targetState = state;
            }
            
            // Add padding of zeros for FCFS stations (MATLAB behavior)
            int stateColDiff = TSS.getNumCols() - 1 - targetState.getNumCols();
            if (stateColDiff > 0) {
                Matrix paddedState = new Matrix(1, targetState.getNumCols() + stateColDiff);
                // Fill with zeros first (padding)
                for (int j = 0; j < stateColDiff; j++) {
                    paddedState.set(0, j, 0.0);
                }
                // Copy original state
                for (int j = 0; j < targetState.getNumCols(); j++) {
                    paddedState.set(0, j + stateColDiff, targetState.get(0, j));
                }
                targetState = paddedState;
            }
            
            // Extract state portion of TSS (columns 2 to end)
            Matrix stateData = new Matrix(TSS.getNumRows(), TSS.getNumCols() - 1);
            for (int i = 0; i < stateData.getNumRows(); i++) {
                for (int j = 0; j < stateData.getNumCols(); j++) {
                    stateData.set(i, j, TSS.get(i, j + 1));
                }
            }
            
            // Find matching rows
            List<Integer> matchingRows = Matrix.findRows(stateData, targetState);
            
            if (!matchingRows.isEmpty()) {
                // Calculate probability: sum(time_diffs_of_matching_rows) / sum(all_time_diffs)
                double numerator = 0.0;
                double denominator = 0.0;
                
                for (int i = 0; i < TSS.getNumRows(); i++) {
                    double timeDiff = TSS.get(i, 0);
                    denominator += timeDiff;
                    if (matchingRows.contains(i)) {
                        numerator += timeDiff;
                    }
                }
                
                return numerator / denominator;
            } else {
                // State was not seen during simulation
                line_debug(options.verbose, "The state was not seen during the simulation.");
                return 0.0;
            }
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }

    /**
     * Get probability for a specific node state using the node's default state
     *
     * @param node The node to get probability for
     * @return Probability of being in the node's default state
     * @throws Exception if probability calculation fails
     */
    public double getProb(jline.lang.nodes.Node node) throws Exception {
        return getProb(node, null);
    }

    /**
     * Get marginal probability for a specific node state (by node index).
     * This overrides the base NetworkSolver method to use SSA sampling.
     *
     * @param node The node index to get probability for
     * @param state The state vector (optional - uses node's default state if null)
     * @return Probability result for being in the specified state
     */
    @Override
    public ProbabilityResult getProb(int node, Matrix state) {
        assertNetworkStateMapping("getProb");
        try {
            // Convert node index to Node object
            if (node < 0 || node >= this.model.getNumberOfNodes()) {
                return new ProbabilityResult(Double.NaN);
            }
            jline.lang.nodes.Node nodeObj = this.model.getNodes().get(node);
            double prob = getProb(nodeObj, state);
            return new ProbabilityResult(prob);
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }

    /**
     * Get aggregated probability for a specific node state
     *
     * @param node The node to get probability for
     * @param state The state vector (optional - uses node's default state if null)
     * @return Aggregated probability of being in the specified state
     * @throws Exception if probability calculation fails
     */
    public double getProbAggr(jline.lang.nodes.Node node, Matrix state) throws Exception {
        assertNetworkStateMapping("getProbAggr");
        SolverOptions originalOptions = (SolverOptions) this.options.copy();

        try {
            // Force reanalysis
            this.options.force = true;

            // Get aggregated system state sample
            SampleSysState tranSysStateAggr = this.sampleSysAggrInternal(null, false); // a failed sample propagates, as in MATLAB

            // Validate sample result
            if (tranSysStateAggr == null || tranSysStateAggr.t == null ||
                tranSysStateAggr.state == null || tranSysStateAggr.state.isEmpty()) {
                line_debug(options.verbose, "SSA getProbAggr: no sample data available, returning 0.");
                return 0.0;
            }

            NetworkStruct sn = this.getStruct();
            int nodeIndex = node.getNodeIndex();

            // Get the stateful index for this node (using nodeToStateful like MATLAB)
            int statefulIndex = (int) sn.nodeToStateful.get(nodeIndex);

            // Validate stateful index
            if (statefulIndex < 0 || statefulIndex >= tranSysStateAggr.state.size()) {
                line_debug(options.verbose, "SSA getProbAggr: invalid stateful index, returning 0.");
                return 0.0;
            }

            // Get time points and aggregated state data for this node
            Matrix timePoints = tranSysStateAggr.t;
            Matrix nodeState = tranSysStateAggr.state.get(statefulIndex);

            // Validate time points and node state
            if (timePoints == null || timePoints.getNumRows() == 0 ||
                nodeState == null || nodeState.getNumRows() == 0) {
                line_debug(options.verbose, "SSA getProbAggr: no state samples available for node, returning 0.");
                return 0.0;
            }

            // Create TSS matrix: [time_diffs, state_data]
            Matrix TSS = new Matrix(timePoints.getNumRows(), 1 + nodeState.getNumCols());
            
            // Calculate time differences (MATLAB: diff operation)
            TSS.set(0, 0, timePoints.get(0));
            for (int i = 1; i < timePoints.getNumRows(); i++) {
                TSS.set(i, 0, timePoints.get(i) - timePoints.get(i - 1));
            }
            
            // Copy state data
            for (int i = 0; i < nodeState.getNumRows(); i++) {
                for (int j = 0; j < nodeState.getNumCols(); j++) {
                    TSS.set(i, j + 1, nodeState.get(i, j));
                }
            }
            
            // Extract state portion of TSS (columns 2 to end)
            Matrix stateData = new Matrix(TSS.getNumRows(), TSS.getNumCols() - 1);
            for (int i = 0; i < stateData.getNumRows(); i++) {
                for (int j = 0; j < stateData.getNumCols(); j++) {
                    stateData.set(i, j, TSS.get(i, j + 1));
                }
            }

            // Determine the target state (matching MATLAB: state = sn.state{isf})
            Matrix targetState;
            if (state == null) {
                StatefulNode statefulNode = this.model.getStatefulNodes().get(statefulIndex);
                targetState = sn.state.get(statefulNode);
                if (targetState == null || targetState.isEmpty()) {
                    line_debug(options.verbose, "SSA getProbAggr: state not set for node, returning 0.");
                    return 0.0;
                }
            } else {
                targetState = state;
            }
            // Convert to marginal per-class job counts if dimensions don't match
            // This handles the case where state is in detailed format but stateData is aggregated
            if (targetState.getNumCols() != stateData.getNumCols()) {
                State.StateMarginalStatistics margStats = jline.lang.state.ToMarginal.toMarginal(sn, nodeIndex, targetState, null, null, null, null, null);
                if (margStats != null && margStats.nir != null && !margStats.nir.isEmpty()) {
                    targetState = margStats.nir;
                }
            }

            // Verify dimensions match after conversion, and targetState is valid
            if (targetState.getNumRows() == 0 || targetState.getNumCols() != stateData.getNumCols()) {
                line_debug(options.verbose, "SSA getProbAggr: state dimensions don't match stateData after conversion, returning 0.");
                return 0.0;
            }

            // Find matching rows - ensure both matrices have valid dimensions
            if (stateData.getNumRows() == 0) {
                line_debug(options.verbose, "SSA getProbAggr: no sample state data available, returning 0.");
                return 0.0;
            }

            List<Integer> matchingRows = Matrix.findRows(stateData, targetState);
            
            if (!matchingRows.isEmpty()) {
                // Calculate probability: sum(time_diffs_of_matching_rows) / sum(all_time_diffs)
                double numerator = 0.0;
                double denominator = 0.0;
                
                for (int i = 0; i < TSS.getNumRows(); i++) {
                    double timeDiff = TSS.get(i, 0);
                    denominator += timeDiff;
                    if (matchingRows.contains(i)) {
                        numerator += timeDiff;
                    }
                }
                
                return numerator / denominator;
            } else {
                // State was not seen during simulation
                line_debug(options.verbose, "The state was not seen during the simulation.");
                return 0.0;
            }
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }

    /**
     * Get aggregated probability for a specific node state using the node's default state
     *
     * @param node The node to get probability for
     * @return Aggregated probability of being in the node's default state
     * @throws Exception if probability calculation fails
     */
    public double getProbAggr(jline.lang.nodes.Node node) throws Exception {
        return getProbAggr(node, null);
    }

    /**
     * Aggregated probability for a node state, addressed by NODE INDEX.
     *
     * <p>The Node-typed pair above is the implementation; this overload is what
     * {@link jline.solvers.NetworkSolver#getProbAggr(int, Matrix)} declares and
     * what every index-addressed caller reaches, LineCLI's {@code -a prob-aggr}
     * included. Without it the base class answered "getProbAggr is not supported
     * by SolverSSA" for a solver that implements it, and a delegating client read
     * that refusal as a missing feature.</p>
     *
     * @param node  the node index
     * @param state per-class job counts, or null for the node's own state
     * @return scalar probability in [0,1]
     */
    @Override
    public ProbabilityResult getProbAggr(int node, Matrix state) {
        assertNetworkStateMapping("getProbAggr");
        try {
            if (node < 0 || node >= this.model.getNumberOfNodes()) {
                return new ProbabilityResult(Double.NaN);
            }
            return new ProbabilityResult(getProbAggr(this.model.getNodes().get(node), state));
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }

    /**
     * Get system-wide probability for the current system state
     *
     * @return Probability of being in the system state
     * @throws Exception if probability calculation fails
     */
    public ProbabilityResult getProbSys() {
        assertNetworkStateMapping("getProbSys");
        try {
            double prob = getProbSysInternal();
            return new ProbabilityResult(prob);
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }
    
    private double getProbSysInternal() throws Exception {
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        
        try {
            // Force reanalysis 
            this.options.force = true;
            
            // Get system state sample
            SampleSysState tranSysState = this.sampleSysInternal(null, false);
            
            // Combine time and state data
            List<Matrix> allStateData = new ArrayList<>();
            allStateData.add(tranSysState.t);
            allStateData.addAll(tranSysState.state);
            
            // Create combined matrix with all state information
            int totalCols = 1; // Start with 1 for time column
            for (Matrix stateMatrix : tranSysState.state) {
                totalCols += stateMatrix.getNumCols();
            }
            
            Matrix TSS = new Matrix(tranSysState.t.getNumRows(), totalCols);
            
            // Calculate time differences and copy to first column
            TSS.set(0, 0, tranSysState.t.get(0));
            for (int i = 1; i < tranSysState.t.getNumRows(); i++) {
                TSS.set(i, 0, tranSysState.t.get(i) - tranSysState.t.get(i - 1));
            }
            
            // Copy all state data to remaining columns
            int colOffset = 1;
            for (Matrix stateMatrix : tranSysState.state) {
                for (int i = 0; i < stateMatrix.getNumRows(); i++) {
                    for (int j = 0; j < stateMatrix.getNumCols(); j++) {
                        TSS.set(i, colOffset + j, stateMatrix.get(i, j));
                    }
                }
                colOffset += stateMatrix.getNumCols();
            }
            
            NetworkStruct sn = this.getStruct();
            
            // Build target system state vector from sn.state - follow MATLAB logic
            List<Double> targetStateList = new ArrayList<>();
            
            for (int isf = 0; isf < sn.nstateful; isf++) {
                StatefulNode statefulNode = this.model.getStatefulNodes().get(isf);
                Matrix nodeState = sn.state.get(statefulNode);
                
                if (nodeState.getNumRows() > 1) {
                    throw new RuntimeException("There are multiple station states, choose an initial state as a parameter to getProb.");
                }
                
                Matrix stateMatrix = tranSysState.state.get(isf);
                
                // Add padding of zeros for FCFS stations (MATLAB behavior)
                int paddingSize = stateMatrix.getNumCols() - nodeState.getNumCols();
                for (int p = 0; p < paddingSize; p++) {
                    targetStateList.add(0.0);
                }
                
                // Add the actual state values
                for (int j = 0; j < nodeState.getNumCols(); j++) {
                    targetStateList.add(nodeState.get(0, j));
                }
            }
            
            // Convert target state list to matrix
            Matrix targetState = new Matrix(1, targetStateList.size());
            for (int i = 0; i < targetStateList.size(); i++) {
                targetState.set(0, i, targetStateList.get(i));
            }
            
            // Extract state portion of TSS (columns 2 to end)
            Matrix stateData = new Matrix(TSS.getNumRows(), TSS.getNumCols() - 1);
            for (int i = 0; i < stateData.getNumRows(); i++) {
                for (int j = 0; j < stateData.getNumCols(); j++) {
                    stateData.set(i, j, TSS.get(i, j + 1));
                }
            }
            
            // Find matching rows
            List<Integer> matchingRows = Matrix.findRows(stateData, targetState);
            
            if (!matchingRows.isEmpty()) {
                // Calculate probability: sum(time_diffs_of_matching_rows) / sum(all_time_diffs)
                double numerator = 0.0;
                double denominator = 0.0;
                
                for (int i = 0; i < TSS.getNumRows(); i++) {
                    double timeDiff = TSS.get(i, 0);
                    denominator += timeDiff;
                    if (matchingRows.contains(i)) {
                        numerator += timeDiff;
                    }
                }
                
                return numerator / denominator;
            } else {
                // State was not seen during simulation
                line_debug(options.verbose, "The state was not seen during the simulation.");
                return 0.0;
            }
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }

    /**
     * Get aggregated system-wide probability for the current system state
     *
     * @return Aggregated probability of being in the system state
     * @throws Exception if probability calculation fails
     */
    public ProbabilityResult getProbSysAggr() {
        assertNetworkStateMapping("getProbSysAggr");
        try {
            double prob = getProbSysAggrInternal();
            return new ProbabilityResult(prob);
        } catch (Exception e) {
            throw (e instanceof RuntimeException) ? (RuntimeException) e : new RuntimeException(e); // no MATLAB try: surface it
        }
    }
    
    private double getProbSysAggrInternal() throws Exception {
        SolverOptions originalOptions = (SolverOptions) this.options.copy();
        
        try {
            // Force reanalysis 
            this.options.force = true;
            
            // Get aggregated system state sample
            SampleSysState tranSysStateAggr = this.sampleSysAggrInternal(null, false);
            
            // Combine time and state data
            List<Matrix> allStateData = new ArrayList<>();
            allStateData.add(tranSysStateAggr.t);
            allStateData.addAll(tranSysStateAggr.state);
            
            // Create combined matrix with all state information
            int totalCols = 1; // Start with 1 for time column
            for (Matrix stateMatrix : tranSysStateAggr.state) {
                totalCols += stateMatrix.getNumCols();
            }
            
            Matrix TSS = new Matrix(tranSysStateAggr.t.getNumRows(), totalCols);
            
            // Calculate time differences and copy to first column
            TSS.set(0, 0, tranSysStateAggr.t.get(0));
            for (int i = 1; i < tranSysStateAggr.t.getNumRows(); i++) {
                TSS.set(i, 0, tranSysStateAggr.t.get(i) - tranSysStateAggr.t.get(i - 1));
            }
            
            // Copy all state data to remaining columns
            int colOffset = 1;
            for (Matrix stateMatrix : tranSysStateAggr.state) {
                for (int i = 0; i < stateMatrix.getNumRows(); i++) {
                    for (int j = 0; j < stateMatrix.getNumCols(); j++) {
                        TSS.set(i, colOffset + j, stateMatrix.get(i, j));
                    }
                }
                colOffset += stateMatrix.getNumCols();
            }
            
            NetworkStruct sn = this.getStruct();
            
            // Build aggregated target state using State.toMarginal (following MATLAB logic)
            Matrix nir = new Matrix(sn.nstateful, sn.nclasses);
            
            for (int isf = 0; isf < sn.nstateful; isf++) {
                int ind = ((Double) sn.statefulToNode.get(isf)).intValue();
                StatefulNode statefulNode = this.model.getStatefulNodes().get(isf);
                Matrix nodeState = sn.state.get(statefulNode);
                
                if (nodeState.getNumRows() > 1) {
                    line_debug(options.verbose, String.format("Some states at node %d will be ignored. Please assign the node with a specific state.", ind));
                }
                
                // Use toMarginal to get marginal statistics - get first row if multiple rows
                Matrix stateRow = nodeState.getNumRows() > 1 ? Matrix.extractRows(nodeState, 0, 1) : nodeState;
                jline.lang.state.State.StateMarginalStatistics marginal = 
                    jline.lang.state.ToMarginal.toMarginal(sn, ind, stateRow, null, null, null, null, null);
                
                // Extract nir values (marginal state). toMarginal returns nir as a
                // 1xK ROW, so (r,0) reads past the end for every class after the
                // first and the exception surfaced as a NaN probability.
                for (int r = 0; r < sn.nclasses; r++) {
                    nir.set(isf, r, marginal.nir.get(0, r));
                }
            }
            
            // Transpose nir and flatten to row vector (following MATLAB: nir = nir'; nir(:)').
            // Column-major over the TRANSPOSE walks the classes of one stateful node
            // before moving to the next, which is also the order the sampled columns
            // are concatenated in above. Walking stateful-first instead compares the
            // target against a permutation of itself, so no row ever matched.
            Matrix targetState = new Matrix(1, sn.nstateful * sn.nclasses);
            int idx = 0;
            for (int isf = 0; isf < sn.nstateful; isf++) {
                for (int r = 0; r < sn.nclasses; r++) {
                    targetState.set(0, idx++, nir.get(isf, r));
                }
            }
            
            // Extract state portion of TSS (columns 2 to end)
            Matrix stateData = new Matrix(TSS.getNumRows(), TSS.getNumCols() - 1);
            for (int i = 0; i < stateData.getNumRows(); i++) {
                for (int j = 0; j < stateData.getNumCols(); j++) {
                    stateData.set(i, j, TSS.get(i, j + 1));
                }
            }
            
            // Find matching rows
            List<Integer> matchingRows = Matrix.findRows(stateData, targetState);
            
            if (!matchingRows.isEmpty()) {
                // Calculate probability: sum(time_diffs_of_matching_rows) / sum(all_time_diffs)
                double numerator = 0.0;
                double denominator = 0.0;
                
                for (int i = 0; i < TSS.getNumRows(); i++) {
                    double timeDiff = TSS.get(i, 0);
                    denominator += timeDiff;
                    if (matchingRows.contains(i)) {
                        numerator += timeDiff;
                    }
                }
                
                return numerator / denominator;
            } else {
                // State was not seen during simulation
                line_debug(options.verbose, "The state was not seen during the simulation.");
                return 0.0;
            }
            
        } finally {
            // Restore original options
            this.options = originalOptions;
        }
    }
    
    /**
     * Events of a sampled SSA path, step by step: the active and passive events of
     * the synchronization that fired, then the derived PREEMPT and then START tags of
     * that transition, all stamped with the step epoch {@code t(e)}, as MATLAB
     * {@code @SolverSSA/sample.m}. PREEMPT precedes START because the victim leaves
     * the server before the job that displaced it takes it.
     */
    private static List<jline.lang.Event> sampleEvents(SSAResult result, NetworkStruct sn, Matrix t) {
        List<jline.lang.Event> events = new ArrayList<>();
        Matrix tranSync = result.tranSync;
        int steps = Math.min(tranSync.length(), t.length());
        for (int e = 0; e < steps; e++) {
            double te = t.get(e);
            int syncIndex = (int) tranSync.get(e) - 1; // tranSync stores 1-based indices (MATLAB convention)
            if (syncIndex >= 0 && syncIndex < sn.sync.size() && sn.sync.get(syncIndex) != null) {
                if (sn.sync.get(syncIndex).active != null) {
                    for (jline.lang.Event ev : sn.sync.get(syncIndex).active.values()) {
                        events.add(stampedCopy(ev, te));
                    }
                }
                if (sn.sync.get(syncIndex).passive != null) {
                    for (jline.lang.Event ev : sn.sync.get(syncIndex).passive.values()) {
                        events.add(stampedCopy(ev, te));
                    }
                }
            }
            int[][] tags = result.tranTags == null ? null : result.tranTags.get(e);
            if (tags != null) {
                for (int kind = 1; kind >= 0; kind--) { // PREEMPT (1) before START (0)
                    for (int[] tag : tags) {
                        if (tag[2] != kind) {
                            continue;
                        }
                        int node = (int) sn.statefulToNode.get(tag[0]);
                        jline.lang.Event ev = new jline.lang.Event(
                                kind == 1 ? jline.lang.constant.EventType.PREEMPT : jline.lang.constant.EventType.START,
                                node, tag[1]);
                        ev.setT(te);
                        events.add(ev);
                    }
                }
            }
        }
        return events;
    }

    private static jline.lang.Event stampedCopy(jline.lang.Event src, double t) {
        jline.lang.Event c = new jline.lang.Event(src.getEvent(), src.getNode(), src.getJobClass());
        c.setT(t);
        c.setProb(src.getProb());
        c.setState(src.getState());
        c.setJob(src.getJob());
        return c;
    }

    /**
     * Active/passive view of a sampled path, as MATLAB's {@code markActivePassive}:
     * per step before the last, the active event, then the passive (ARV) event, then
     * the PREEMPT and START tags of that step. MATLAB keeps START and PREEMPT in
     * fields of their own so they never displace the event that actually fired; this
     * flat list keeps them after the active/passive pair for the same reason.
     */
    private static List<jline.lang.Event> markActivePassive(List<jline.lang.Event> events, Matrix t) {
        int numTimePoints = t.length() - 1;
        List<jline.lang.Event[]> ap = new ArrayList<>();
        List<List<jline.lang.Event>> preempt = new ArrayList<>();
        List<List<jline.lang.Event>> start = new ArrayList<>();
        for (int ti = 0; ti < numTimePoints; ti++) {
            ap.add(new jline.lang.Event[]{null, null});
            preempt.add(new ArrayList<jline.lang.Event>());
            start.add(new ArrayList<jline.lang.Event>());
        }
        for (jline.lang.Event event : events) {
            for (int ti = 0; ti < numTimePoints; ti++) {
                if (event.getT() == t.get(ti)) {
                    jline.lang.constant.EventType ty = event.getEvent();
                    if (ty == jline.lang.constant.EventType.ARV) {
                        ap.get(ti)[1] = event;
                    } else if (ty == jline.lang.constant.EventType.START) {
                        start.get(ti).add(event);
                    } else if (ty == jline.lang.constant.EventType.PREEMPT) {
                        preempt.get(ti).add(event);
                    } else {
                        ap.get(ti)[0] = event;
                    }
                    break;
                }
            }
        }
        List<jline.lang.Event> flat = new ArrayList<>();
        for (int ti = 0; ti < numTimePoints; ti++) {
            if (ap.get(ti)[0] != null) flat.add(ap.get(ti)[0]);
            if (ap.get(ti)[1] != null) flat.add(ap.get(ti)[1]);
            flat.addAll(preempt.get(ti));
            flat.addAll(start.get(ti));
        }
        return flat;
    }

    /**
     * Rename existing methods to avoid conflicts
     */
    private SampleSysState sampleSysAggrInternal(int numEvents, boolean markActivePassive) throws Exception {
        return sampleSysAggrInternal((Integer) numEvents, markActivePassive);
    }

    /**
     * Returns the default solver options for the SSA solver.
     *
     * @return Default solver options with SolverType.SSA
     */
    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.SSA);
    }


    /**
     * The run length the caller would need for the precision they asked for.
     *
     * <p>Null unless {@code options.config.runLengthPlan} is set; it is either a
     * Double target RELATIVE precision or a map with keys {@code relprecision}
     * and {@code confidence}.
     *
     * @param options     the solver options
     * @param means       the measured means
     * @param ciHalfWidth their confidence-interval half-widths
     * @param samplesUsed the run length those half-widths came from
     * @return the plan, or null
     * @see jline.api.sim.SimRunlength#sim_runlength_plan
     */
    public static java.util.Map<String, Object> planRunLength(SolverOptions options, Matrix means,
                                                              Matrix ciHalfWidth,
                                                              double samplesUsed) {
        if (options == null || options.config == null || options.config.runLengthPlan == null
                || means == null || ciHalfWidth == null || ciHalfWidth.isEmpty()
                || samplesUsed <= 0) {
            return null;
        }
        double relPrecision = 0.05;
        double confidence = 0.95;
        Object spec = options.config.runLengthPlan;
        if (spec instanceof java.util.Map) {
            java.util.Map<?, ?> m = (java.util.Map<?, ?>) spec;
            if (m.get("relprecision") instanceof Number) {
                relPrecision = ((Number) m.get("relprecision")).doubleValue();
            }
            if (m.get("confidence") instanceof Number) {
                confidence = ((Number) m.get("confidence")).doubleValue();
            }
        } else if (spec instanceof Number && ((Number) spec).doubleValue() > 0) {
            relPrecision = ((Number) spec).doubleValue();
        }
        return jline.api.sim.SimRunlength.sim_runlength_plan(means, ciHalfWidth, samplesUsed,
                relPrecision, confidence);
    }

    /**
     * Not available: SolverSSA does not record per-job response times.
     *
     * <p>A simulator must report what it measured. The inherited NetworkSolver
     * implementation fabricates an exponential law with the right mean, which
     * carries no information about the tail and would be indistinguishable, to
     * the caller, from a measured distribution. SSA samples state trajectories,
     * not per-job sojourn times, so there is nothing to build an empirical CDF
     * from -- the reference {@code @SolverSSA/getCdfRespT.m} refuses by name
     * and so does this port.</p>
     */
    @Override
    public jline.io.Ret.DistributionResult getCdfRespT() {
        return getCdfRespT((AvgHandle) null);
    }

    @Override
    public jline.io.Ret.DistributionResult getCdfRespT(AvgHandle R) {
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "SolverSSA does not record per-job response times, so it cannot "
                + "return an empirical response time CDF. Use SolverJMT for a measured CDF, or "
                + "getPerctRespT(...,'forktail') for the analytical fork-join tail.");
    }
}

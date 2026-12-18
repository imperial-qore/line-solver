/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.mam;

import jline.io.LineUnsupportedException;
import jline.io.LineException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.lang.FeatureSet;
import jline.lang.Network;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ProcessType;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.nodes.Source;
import jline.lang.nodes.Station;
import jline.solvers.*;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.DistributionResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.Arrays;
import java.util.List;
import java.util.Map;

import jline.api.qsys.Qsys_is_retrial;
import jline.api.qsys.RetrialInfo;
import jline.api.sn.SnGetBufferSize;
import jline.api.sn.SnHasForkJoin;
import jline.api.sn.SnIsOpenModel;

import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT;
import static jline.io.InputOutput.*;
import static jline.solvers.mam.analyzers.Solver_mam_analyzer.solver_mam_analyzer;
import static jline.solvers.mam.handlers.Solver_mam_passage_time.solver_mam_passage_time;
import static jline.api.fj.FJValidation.isHomogeneous;
import static jline.solvers.mam.handlers.Solver_mam_fj.solver_mam_fj;
import static jline.solvers.mam.handlers.Solver_mam_fj.interpolatePercentile;
import static jline.solvers.mam.handlers.Solver_mam_ldqbd_transient.solver_mam_ldqbd_transient;
import static jline.api.sn.SnNonmarkovToPh.snNonmarkovToPh;
import jline.solvers.mam.handlers.TransientResult;
import jline.solvers.mam.handlers.Solver_mam_transient_qbd;

import jline.api.fj.FJInfo;
import jline.lib.fjcodes.MainFJ.FJPercentileResult;
import jline.lib.butools.MMAPPH1FCFS;
import jline.lang.constant.NodeType;
import jline.util.Pair;
import java.util.HashMap;


/**
 * Solver for Matrix Analytic Methods (MAM) applied to queueing networks.
 * 
 * <p>SolverMAM implements matrix-analytic techniques for analyzing queueing networks
 * with Markovian arrival processes (MAP), phase-type service distributions, and
 * other non-exponential characteristics that go beyond product-form assumptions.</p>
 * 
 * <p>Key MAM solver capabilities:
 * <ul>
 *   <li>Markovian Arrival Process (MAP) modeling</li>
 *   <li>Phase-type (PH) service distribution analysis</li>
 *   <li>Matrix-geometric solution methods</li>
 *   <li>Quasi-Birth-Death (QBD) process analysis</li>
 *   <li>Non-product-form queueing network solutions</li>
 *   <li>Passage time distribution computation</li>
 * </ul>
 * </p>
 * 
 * <p>This solver is particularly useful for networks with correlated arrivals,
 * general service times, and complex dependency structures that cannot be
 * analyzed using traditional product-form methods.</p>
 * 
 * @see jline.api.mam
 * @see MAMResult
 * @see MAMOptions
 * @since 1.0
 */
public class SolverMAM extends NetworkSolver {

    private List<FJPercentileResult> percentileResults = null;

    public SolverMAM(Network model) {
        super(model, "SolverMAM", new SolverOptions(SolverType.MAM));
        this.result = new MAMResult();
    }

    public SolverMAM(Network model, String method) {
        super(model, "SolverMAM", defaultOptions().method(method));
        this.result = new MAMResult();
    }

    public SolverMAM(Network model, Object... varargin) {
        this(model, defaultOptions());
        Solver.parseOptions(this.options, varargin);
        this.result = new MAMResult();
    }


    public SolverMAM(Network model, SolverOptions options) {
        super(model, "SolverMAM", options);
        this.result = new MAMResult();
    }

    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.MAM);
    }

    /** LAL composition analyzed by this solver (lowered when it embeds a network), null for a Network. */
    private jline.lang.lal.Composition lalComposition;

    /** The composition as given, when it embeds LINE networks lowered for the MAM methods, else null. */
    private jline.lang.lal.Composition lalOriginal;

    /** Why the embedded networks could not be lowered, or null. */
    private String lalLoweringReason;

    /** LAL options (Python {@code SolverMAMOptions} lal_* fields plus method, tol, max_iter, verbose). */
    private jline.solvers.mam.lal.LalMamAnalyzer.Options lalOptions;

    /** Last LAL result, null until analyzed. */
    private jline.solvers.mam.lal.LalMamResult lalResult;

    /** Cache key of {@link #lalResult}. */
    private String lalSignature;

    private static final List<String> LAL_OPTION_KEYS = Arrays.asList("method", "tol", "max_iter", "verbose",
            "lal_max_phases", "lal_max_states", "lal_level_agent", "lal_traffic_method", "lal_compress_method",
            "lal_fit_time", "lal_fit_tolerance");

    /**
     * Solves a LAL composition by matrix-analytic lowerings: finite and
     * reachable QBDs, the infinite matrix-geometric QBD of one unbounded queue,
     * and the Jackson, MAP-network ({@code dec.source}), parallel-QBD and
     * marked-thinning lowerings of several unbounded queues. Options are
     * key-value pairs: {@code method}, {@code tol}, {@code max_iter},
     * {@code verbose}, {@code lal_max_phases} (64), {@code lal_max_states}
     * (50000), {@code lal_level_agent}, {@code lal_traffic_method} ("auto"),
     * {@code lal_compress_method} ("exponential"), {@code lal_fit_time} (1.0)
     * and {@code lal_fit_tolerance} (0.05); any other key is refused. Results are
     * read with {@link #getLALAvgTable()}, {@link #getActTable()},
     * {@link #getQueueTable()} and {@link #getLALMAMResult()}.
     *
     * @param model the composition
     * @param args  solver options in key-value form
     */
    public SolverMAM(jline.lang.lal.Composition model, Object... args) {
        super(null, "SolverMAM", defaultOptions());
        if (model == null) {
            throw new jline.io.LineInputException(ErrorId.input("Model"), "SolverMAM requires a non-null LAL composition.");
        }
        if (args != null && args.length % 2 != 0) {
            throw new jline.io.LineInputException(ErrorId.input("Option"), "LAL MAM options must be key-value pairs.");
        }
        java.util.TreeSet<String> unknown = new java.util.TreeSet<String>();
        int n = args == null ? 0 : args.length;
        for (int i = 0; i < n; i += 2) {
            String key = String.valueOf(args[i]);
            if (!LAL_OPTION_KEYS.contains(key)) unknown.add(key);
        }
        if (!unknown.isEmpty()) {
            StringBuilder sb = new StringBuilder();
            for (String k : unknown) { if (sb.length() > 0) sb.append(", "); sb.append(k); }
            throw new LineUnsupportedException(ErrorId.unsupported("Option"), "Unsupported LAL MAM option(s): " + sb);
        }
        jline.solvers.mam.lal.LalMamAnalyzer.Options o = new jline.solvers.mam.lal.LalMamAnalyzer.Options();
        for (int i = 0; i < n; i += 2) {
            String key = String.valueOf(args[i]);
            Object v = args[i + 1];
            if ("method".equals(key)) o.method = (String) v;
            else if ("tol".equals(key)) o.tol = ((Number) v).doubleValue();
            else if ("max_iter".equals(key)) o.maxIter = lalInteger(key, v).intValue();
            else if ("verbose".equals(key)) o.verbose = Boolean.TRUE.equals(v);
            else if ("lal_max_phases".equals(key)) o.maxPhases = lalInteger(key, v);
            else if ("lal_max_states".equals(key)) o.maxStates = lalInteger(key, v);
            else if ("lal_level_agent".equals(key)) o.levelAgent = (String) v;
            else if ("lal_traffic_method".equals(key)) o.trafficMethod = (String) v;
            else if ("lal_compress_method".equals(key)) o.compressMethod = (String) v;
            else if ("lal_fit_time".equals(key)) o.fitTime = ((Number) v).doubleValue();
            else if ("lal_fit_tolerance".equals(key)) o.fitTolerance = ((Number) v).doubleValue();
        }
        this.lalComposition = model;
        if (!model.getEmbedded().isEmpty()) {
            // embedded LINE networks are lowered to the level and source agents
            // the LAL methods recognize (LalMamLowering); a network outside that
            // structure is refused by supportsModelMethod
            this.lalOriginal = model;
            try {
                this.lalComposition = jline.lang.lal.LalMamLowering.lower(model);
            } catch (LineUnsupportedException exc) {
                this.lalLoweringReason = exc.getMessage();
            }
        }
        this.lalOptions = o;
        this.options.method = o.method;
        this.options.tol = o.tol;
        this.options.iter_max = o.maxIter;
        this.options.verbose(o.verbose);
        this.result = new MAMResult();
    }

    private static Long lalInteger(String key, Object v) {
        if (v instanceof Integer || v instanceof Long || v instanceof Short || v instanceof Byte) return ((Number) v).longValue();
        throw new jline.io.LineInputException(ErrorId.input("Option"), key + " must be an integer.");
    }

    /** @return true when the solver was built from a LAL composition */
    public boolean isLALComposition() {
        return this.lalComposition != null;
    }

    private jline.solvers.mam.lal.LalMamAnalyzer.Options lalCurrentOptions() {
        jline.solvers.mam.lal.LalMamAnalyzer.Options o = this.lalOptions.copy();
        o.method = this.options.method == null ? "default" : this.options.method;
        return o;
    }

    /** Methods that analyze only a LAL composition (Python {@code _LAL_METHODS}). */
    private static final java.util.Set<String> LAL_ONLY_METHODS = new java.util.HashSet<String>(java.util.Arrays.asList(
            "finiteqbd", "reachableqbd", "infiniteqbd", "jackson", "parallelqbd", "marked.thinning"));

    private static boolean isLALOnlyMethod(String method) {
        return method != null && LAL_ONLY_METHODS.contains(method);
    }

    private void assertLALComposition(String what, String kind) {
        if (!isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported(kind), what);
        }
    }

    private void lalEnsureAnalyzed() {
        String signature = jline.solvers.mam.lal.LalMamAnalyzer.signature(this.lalComposition, lalCurrentOptions());
        if (this.lalResult == null || !signature.equals(this.lalSignature)) {
            runAnalyzer();
        }
    }

    /** TEST-ONLY: the cached LAL result, without analysing (Python {@code solver.result}). */
    jline.solvers.mam.lal.LalMamResult lalCachedResultForTesting() {
        return this.lalResult;
    }

    private void lalRunAnalyzer() {
        if (this.lalLoweringReason != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), this.lalLoweringReason);
        }
        jline.solvers.mam.lal.LalMamAnalyzer.Options o = lalCurrentOptions();
        this.lalResult = null;
        long start = System.nanoTime();
        jline.solvers.mam.lal.LalMamResult r = jline.solvers.mam.lal.LalMamAnalyzer.run(this.lalComposition, o);
        this.lalResult = r;
        this.lalSignature = jline.solvers.mam.lal.LalMamAnalyzer.signature(this.lalComposition, o);
        this.result.runtime = (System.nanoTime() - start) / 1e9;
    }

    /** Agent-state probability table of a LAL composition (Python {@code getAvgTable}). */
    public jline.lang.lal.LalTable getLALAvgTable() {
        assertLALComposition("getLALAvgTable requires a LAL composition.", "Model");
        lalEnsureAnalyzed();
        return this.lalResult.stateTable.copy();
    }

    /** Labelled action throughput table of a LAL composition (Python {@code getActTable}). */
    public jline.lang.lal.LalTable getActTable() {
        assertLALComposition("getActTable requires a LAL composition.", "Model");
        lalEnsureAnalyzed();
        return this.lalResult.actionTable.copy();
    }

    /** Throughput of one LAL action, named as in {@code SolverCTMC.getAvgAct}. */
    public double getAvgAct(Object... action) {
        return jline.lang.lal.LalTables.actValue(this.lalOriginal != null ? this.lalOriginal : this.lalComposition,
                getActTable(), null, action);
    }

    /** Throughput of a Petri-net mode action {@code (transition, ENABLE|FIRE, mode)}. */
    public double getAvgActMode(Object node, jline.lang.constant.EventType event, String mode) {
        return jline.lang.lal.LalTables.actValue(this.lalOriginal != null ? this.lalOriginal : this.lalComposition,
                getActTable(), mode, node, event);
    }

    /** Throughputs of several actions, each a name or an {@code Object[]} of {@link #getAvgAct} arguments. */
    public List<Double> getActAvg(List<?> actions) {
        return jline.lang.lal.LalTables.actValues(this.lalOriginal != null ? this.lalOriginal : this.lalComposition,
                getActTable(), actions);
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
     * Methods available for a LAL Composition, in MATLAB's order
     * ({@code SolverMAM.listLALMethods}): {@code default} selects among the
     * seven lowerings that follow it.
     *
     * @return a fresh list of method names
     */
    public static List<String> listLALMethods() {
        return new java.util.ArrayList<String>(Arrays.asList("default", "finiteqbd", "reachableqbd", "infiniteqbd",
                "jackson", "dec.source", "parallelqbd", "marked.thinning"));
    }

    /** Queue measures only for unchanged structured LAL queue declarations (Python {@code getQueueTable}). */
    public jline.lang.lal.LalTable getQueueTable() {
        assertLALComposition("getQueueTable requires a LAL composition.", "Model");
        lalEnsureAnalyzed();
        return jline.solvers.mam.lal.LalMamAnalyzer.queueTable(this.lalComposition, this.lalResult);
    }

    /** The Composition-mode MAM result (Python {@code getMAMResult} on a composition). */
    public jline.solvers.mam.lal.LalMamResult getLALMAMResult() {
        assertLALComposition("getLALMAMResult requires a LAL composition.", "Model");
        lalEnsureAnalyzed();
        return this.lalResult;
    }

    /** Describe the LAL binding before solving, including runtime conditions. */
    public Map<String, Object> getCompositionCapabilities() {
        assertLALComposition("Composition capabilities require a LAL composition.", "Model");
        jline.solvers.mam.lal.LalMamAnalyzer.Options o = lalCurrentOptions();
        boolean current = this.lalResult != null
                && jline.solvers.mam.lal.LalMamAnalyzer.signature(this.lalComposition, o).equals(this.lalSignature);
        return jline.solvers.mam.lal.LalMamAnalyzer.capabilities(this.lalComposition, o, this.lalResult, current);
    }

    /** LAL MAM diagnostics without the CTMC comparison. */
    public Map<String, Object> getMAMDiagnostics() {
        return getMAMDiagnostics(false, 1000);
    }

    /** LAL MAM diagnostics, optionally compared with the finite CTMC of the composition. */
    public Map<String, Object> getMAMDiagnostics(boolean compareCtmc, long maxStates) {
        assertLALComposition("MAM composition diagnostics require a LAL composition.", "Model");
        lalEnsureAnalyzed();
        return jline.solvers.mam.lal.LalMamAnalyzer.diagnostics(this.lalComposition, this.lalResult, compareCtmc, maxStates);
    }

    @Override
    public NetworkAvgTable getAvgTable() {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"),
                    "Use getLALAvgTable(), getActTable() and getQueueTable() for LAL composition results.");
        }
        return super.getAvgTable();
    }

    @Override
    public SolverResult getAvg() {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"),
                    "Use getAvgTable() and getActTable() for LAL composition results.");
        }
        return super.getAvg();
    }

    @Override
    public void reset() {
        super.reset();
        if (isLALComposition()) {
            this.lalResult = null;
            this.lalSignature = null;
        }
    }

    /**
     * Intermediate quantities of the matrix-analytic analysis of a single-queue
     * model, in addition to the mean performance measures returned by getAvg.
     *
     * <p>Mean values alone hide the objects the method is actually built on, so a
     * matrix-analytic result cannot be inspected, taught, or checked against a
     * published derivation. This accessor returns them.</p>
     *
     * <p>For a BMAP (or MAP) arrival stream feeding an exponential single server the
     * result is that of {@link jline.api.qsys.Qsys_bmapm1} and carries the
     * M/G/1-type quantities: the phase-process stationary vectors theta and alpha,
     * the randomized blocks A0, A1, B0 and Bk, the matrix G, the drift, the measured
     * decay rate and the level probabilities. For a retrial station the result is
     * that of {@link jline.api.qsys.Qsys_bmapphnn_retrial} and carries the
     * orbit-level stationary distribution together with the truncation level and its
     * residual.</p>
     *
     * @return the matrix-analytic internals
     */
    public MAMInternals getMAMResult() {
        if (isLALComposition()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "Use getLALMAMResult() for the MAM result of a LAL composition.");
        }
        refusePlace("getMAMResult");
        NetworkStruct snl = this.model.getStruct(true);

        // A retrial station carries its own engine, whose result object already
        // exposes the orbit-level internals.
        jline.api.qsys.RetrialInfo retInfo = jline.api.qsys.Qsys_is_retrial.qsys_is_retrial(snl);
        if (retInfo.isRetrial()) {
            // The accessor reports internals; the engine's progress trace is noise here.
            SolverOptions opts = this.options;
            jline.VerboseLevel savedVerbose = opts.verbose;
            opts.verbose = jline.VerboseLevel.SILENT;
            MAMResult res;
            try {
                res = jline.solvers.mam.handlers.Solver_mam_retrial.solver_mam_retrial(snl, opts);
            } finally {
                opts.verbose = savedVerbose;
            }
            return new MAMInternals(null, res.retrialInternals);
        }

        // Otherwise: BMAP/MAP arrivals into a single exponential server.
        int sourceIdx = -1;
        int queueIdx = -1;
        for (int ist = 0; ist < snl.nstations; ist++) {
            int nodeIdx = (int) snl.stationToNode.get(ist);
            if (snl.nodetype.get(nodeIdx) == jline.lang.constant.NodeType.Source) {
                sourceIdx = ist;
            } else if (snl.nodetype.get(nodeIdx) == jline.lang.constant.NodeType.Queue) {
                if (queueIdx < 0) {
                    queueIdx = ist;
                } else {
                    throw new RuntimeException(
                            "getMAMResult exposes the matrix-analytic internals of a single-queue model only.");
                }
            }
        }
        if (sourceIdx < 0 || queueIdx < 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "getMAMResult requires an open model with one Source and one Queue.");
        }
        if (snl.nclasses > 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("MultiClass"),
                    "getMAMResult exposes the matrix-analytic internals of a single-class model only.");
        }
        if (snl.nservers.get(queueIdx) != 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("MultiServer"), "getMAMResult requires a single-server queue.");
        }

        Station sourceStation = snl.stations.get(sourceIdx);
        Station queueStation = snl.stations.get(queueIdx);
        JobClass jobclass = snl.jobclasses.get(0);
        MatrixCell arrivalProc = snl.proc.get(sourceStation).get(jobclass);
        if (arrivalProc == null || arrivalProc.size() < 2) {
            throw new RuntimeException(
                    "The arrival process has no Markovian (D0,D1,...) representation.");
        }
        MatrixCell serviceProc = snl.proc.get(queueStation).get(jobclass);
        if (serviceProc == null || serviceProc.size() < 1 || serviceProc.get(0).getNumRows() != 1) {
            throw new RuntimeException("getMAMResult exposes the M/G/1-type internals for exponential "
                    + "service only; the queue has a multi-phase service process.");
        }
        double mu = -serviceProc.get(0).get(0, 0);

        Matrix[] D = new Matrix[arrivalProc.size()];
        for (int k = 0; k < D.length; k++) {
            D[k] = arrivalProc.get(k);
        }
        return new MAMInternals(jline.api.qsys.Qsys_bmapm1.qsys_bmapm1(D, mu), null);
    }

    /**
     * Returns the feature set supported by the MAM solver
     *
     * @return - the feature set supported by the MAM solver
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink", "Source",
                "Fork", "Join", "Forker", "Joiner",  // Fork-Join support (via Solver_mam_fj)
                "Delay", "DelayStation", "Queue",
                // Geometric and DiscreteUniform are the lattice laws of the
                // discrete-time path, solved by the Q-MAM discrete-time queues
                "Geometric", "DiscreteUniform",
                "APH", "Coxian", "Erlang", "Exp", "HyperExp", "MMPP2", "MAP", "MMAP", "MPH", "DMAP", "ME", "RAP",
                "PH", "BMAP",  // BMAP/PH/N/N retrial queue (Solver_mam_retrial)
                "Det", "Gamma", "Lognormal", "Pareto", "Uniform", "Weibull", "LogLogistic", "MassAtOrigin",
                "StatelessClassSwitcher", "InfiniteServer",
                "ClassSwitch",
                "SharedServer", "Buffer", "Dispatcher",
                "Server", "JobSink", "RandomSource", "ServiceTunnel",
                "SchedStrategy_INF", "SchedStrategy_PS", "SchedStrategy_HOL",
                "SchedStrategy_FCFSPRPRIO",  // Solver_mam_basic: MMAPPH1PRPR
                "SchedStrategy_FCFS",
                "SchedStrategy_LCFSPR",  // Solver_mam_basic: Takine's MMAP[K]/G[K]/1 LCFS-PR
                "RoutingStrategy_PROB", "RoutingStrategy_RAND",
                "ClosedClass", "SelfLoopingClass",
                "OpenClass",
                // "Retrial" is kept by the names that route to Solver_mam_retrial
                // only; methodFeatureSet withdraws it from the rest.
                "Retrial",
                // see _kb/06-solver-catalog.md for rationale
                "SetupDelayOff",
                // c-server stations (every analyzer reads sn.nservers; the slotted
                // path's single-server rule stays structural) and finite buffers as
                // LOSS buffers, see methodFeatureSet and bufferRefusal for the
                // closed-class refusal.
                "MultiServer", "FiniteCapacity"
        });
        return featSupported;
    }

    /**
     * Per-method feature deltas on the base MAM envelope. Only 'mna' resolves a
     * round-robin split (Npfqn_traffic_split_rr in Solver_mna_open); the closed
     * branch has no counterpart and is rejected in supportsModelMethod.
     * Mirrors the MATLAB/Python SolverMAM.getMethodFeatureSet.
     *
     * @param method the concrete method name
     * @return the per-method FeatureSet
     */
    public static FeatureSet methodFeatureSet(String method) {
        FeatureSet featSupported = SolverMAM.getFeatureSet();
        if ("mna".equals(method)) {
            featSupported.setTrue(new String[]{"RoutingStrategy_RROBIN"});
            // The flow sweep updates INF, PS and FCFS stations only: a priority
            // station would keep a zero queue length (as MATLAB 'mna').
            featSupported.setFalse(new String[]{"SchedStrategy_HOL", "SchedStrategy_FCFSPRPRIO"});
        }
        // dec.mmap (Solver_mam) is an OPEN-network departure-process fixed
        // point: it iterates on arrival streams a closed population does not
        // have, and its station ladder serves EXT, FCFS, HOL, FCFSPRPRIO and PS
        // only. Both restrictions are things the model HAS, so both belong here
        // rather than in supportsModelMethod; Solver_mam raises the matching
        // message when the method is named by hand. Without this delta the gate
        // would offer dec.mmap on every closed model and the analyzer would
        // answer with a table of zeros.
        if ("dec.mmap".equals(method)) {
            // Fork-join goes too: the sweep uses Solver_mam_traffic, the plain
            // traffic step, which has no synchronization -- which is why
            // Solver_mam_analyzer routes a fork-join topology from
            // 'default'/'dec.source' to Solver_mam_fj and never here. Left
            // declared, the gate would offer dec.mmap on an open fork-join model
            // and the departure process it built would have no recurrent state.
            featSupported.setFalse(new String[]{
                    "ClosedClass", "SelfLoopingClass", "SchedStrategy_INF",
                    "Fork", "Join", "Forker", "Joiner"});
        }
        // Solver_mam_ldqbd is the only MAM algorithm that reads sn.lldscaling: it
        // applies the level-dependent factor in each departure block. 'default'
        // declares it because the single-class closed Delay+Queue shape routes
        // there, and supportsModelMethod refuses a load-dependent model outside
        // that shape -- a featset cannot see topology, and the dec.source
        // decomposition would otherwise solve every level at the nominal rate.
        if ("default".equals(method) || "ldqbd".equals(method)) {
            featSupported.setTrue(new String[]{"LoadDependence"});
        }
        // Solver_mam_censor solves SolverCTMC's chain of the network, so it reads
        // sn.lldscaling as that chain does; the chain has no setup/delay-off
        // clock, and the method stays off fork-join. Whether the chain is a
        // system of connected LDQBDs is structural and decided by the analyzer,
        // which refuses by name (MATLAB getMethodFeatureSet 'censor').
        if ("censor".equals(method)) {
            featSupported.setTrue(new String[]{"LoadDependence"});
            featSupported.setFalse(new String[]{"SetupDelayOff", "Fork", "Join", "Forker", "Joiner"});
        }
        // Reneging reaches 'default' and 'retrial' through the MAP/M/s+G analyzer
        // (Solver_mam_reneging) and nowhere else; outside its shape
        // supportsModelMethod refuses by name (MATLAB getMethodFeatureSet).
        if ("default".equals(method) || "retrial".equals(method)) {
            featSupported.setTrue(new String[]{"Reneging"});
        }
        // one M/G/c/K station; the shape is Solver_mam_sync.applicable's
        if ("sync.faster".equals(method) || "sync.slower".equals(method)) {
            featSupported.setFalse(new String[]{"SetupDelayOff", "SchedStrategy_HOL",
                    "SchedStrategy_FCFSPRPRIO", "Fork", "Join", "Forker", "Joiner"});
        }
        // RETRIAL is served by Solver_mam_retrial alone, which "default" and
        // "dec.source" route to on the BMAP/PH/N/N shape and "retrial" names.
        // Every other algorithm reads no sn.retrial* field and would answer with
        // the refused jobs lost, so the base grant is withdrawn there;
        // supportsModelMethod refuses an orbit OUTSIDE that shape for the two
        // routing names, the same way it refuses reneging outside it.
        if (!"default".equals(method) && !"dec.source".equals(method)
                && !"retrial".equals(method)) {
            featSupported.setFalse(new String[]{"Retrial"});
        }
        // FINITECAPACITY: the open-network analyzers carry a finite buffer as a
        // LOSS buffer (Solver_mam_basic M/M/c/K and MMAP[K]/G/1/K, Solver_mam and
        // Solver_mna_open truncate-and-renormalize, Solver_mam_retrial's
        // bufferless N/N station), so the base envelope declares it. The two
        // chains that read no sn.cap withdraw it: the LD-QBD levels run to the
        // population or the cutoff, and the background chain to the state cap. A
        // buffer a CLOSED class can fill is refused for every method by
        // bufferRefusal (a closed job blocks, a loss formula does not).
        if ("ldqbd".equals(method) || "bgchain".equals(method)) {
            featSupported.setFalse(new String[]{"FiniteCapacity"});
        }
        // LCFS-PR is served by Solver_mam_basic alone (Takine's matrix product
        // form), which 'default', 'dec.source' and 'dec.poisson' reach; every other
        // algorithm would serve the station FCFS or refuse it, so the base grant is
        // withdrawn there.
        if (!"default".equals(method) && !"dec.source".equals(method)
                && !"dec.poisson".equals(method)) {
            featSupported.setFalse(new String[]{"SchedStrategy_LCFSPR"});
        }
        // the iSPN analyzer (Solver_mam_ispn); the net's shape is ispnRefusal's
        if ("default".equals(method) || "ispn".equals(method)) {
            featSupported.setTrue(SPN_FEATURES);
        }
        return featSupported;
    }

    /** The language features of a stochastic Petri net, served by 'default' and 'ispn'. */
    private static final String[] SPN_FEATURES = {"Place", "Transition", "Linkage", "Enabling",
            "Inhibiting", "Timing", "Firing", "Storage"};

    /**
     * Refuses ENTRY on a stochastic Petri net model with LINE:unsupported:Place.
     * The ispn route returns steady-state averages only, so no state
     * probability, response time distribution, transient or MAM result entry
     * point can answer on a Place model. Mirrors solver_mam_ispn_refuse.m.
     */
    private void refusePlace(String entry) {
        if (hasPlace(this.model.getStruct(false))) {
            throw new LineUnsupportedException(ErrorId.unsupported("Place"), "SolverMAM: " + entry
                    + " has no stochastic Petri net analysis; the ispn method reports steady-state averages only");
        }
    }

    /** True when the model holds a Place node. */
    public static boolean hasPlace(NetworkStruct sn) {
        if (sn == null || sn.nodetype == null) {
            return false;
        }
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Place) {
                return true;
            }
        }
        return false;
    }

    /**
     * Why the iSPN route cannot take this model under METHOD, or "". 'ispn'
     * needs a Place model; a Place model under 'default' or 'ispn' must be a
     * pure net (Place, Transition, Source, Sink); any other method on a Place
     * model is refused, since no queueing analyzer of SolverMAM reads a Place.
     * Mirrors MATLAB SolverMAM.supportsModelMethod.
     */
    public static String ispnRefusal(NetworkStruct sn, String method) {
        boolean hp = hasPlace(sn);
        if ("ispn".equals(method) && !hp) {
            return "The ispn method solves stochastic Petri nets and the model holds no Place node. "
                    + "Use the 'default' method of SolverMAM for a queueing network.";
        }
        if (!hp) {
            return "";
        }
        if (!"default".equals(method) && !"ispn".equals(method)) {
            return "The " + method + " method does not support Place nodes: on a stochastic Petri net "
                    + "SolverMAM offers only the 'ispn' method, which 'default' selects.";
        }
        for (int i = 0; i < sn.nodetype.size(); i++) {
            NodeType t = sn.nodetype.get(i);
            if (t != NodeType.Place && t != NodeType.Transition && t != NodeType.Source && t != NodeType.Sink) {
                return "Node " + sn.nodenames.get(i) + " is neither a Place, a Transition, a Source nor a Sink; "
                        + "the ispn method of SolverMAM solves pure stochastic Petri nets. Use SolverCTMC for a "
                        + "mixed queueing and Petri net model.";
            }
        }
        return "";
    }

    /**
     * Why no MAM method can answer a model whose finite buffer a CLOSED class
     * can fill, or "" when every binding buffer is reached by open classes only.
     *
     * <p>A MAM analyzer represents a finite buffer as a LOSS buffer:
     * Solver_mam_basic (default, dec.source, dec.poisson) solves an M/M/c/K or
     * an MMAP[K]/G/1/K, and Solver_mam (dec.mmap), Solver_mam_basic_mmap
     * (dec.source.mmap) and Solver_mna_open (mna) truncate and renormalize the
     * same way. That is the right model for an OPEN class, whose refused arrival
     * is lost. A closed job that finds no room BLOCKS instead -- LINE disables
     * the upstream departure and holds the job where it is -- and no MAM
     * analyzer blocks: the loss formulas answer a different system, and the
     * closed routes of "default" (Solver_mam_ldqbd, Solver_mam_bgchain,
     * Solver_mna_closed) read no sn.cap or sn.classcap at all. So the pair is
     * refused rather than answered.
     *
     * <p>ONE PREDICATE, TWO CALLERS: {@link #supportsModelMethod} reports it and
     * Solver_mam_analyzer raises it. Only a buffer that can BIND counts, which
     * is what {@link SnGetBufferSize} decides: refreshCapacity derives a finite
     * classcap (the chain population) at every station of every closed model, so
     * a plain finiteness test would refuse every closed model. A Cache builds
     * its own capped retrieval queues and is exempt, as in SnHasBlocking.
     * Mirrors MATLAB {@code mam_buffer_refusal}.
     *
     * @param sn the network structure
     * @return empty string when no closed class can fill a binding buffer
     */
    public static String bufferRefusal(NetworkStruct sn) {
        if (sn == null || sn.classcap == null || sn.nodetype == null) {
            return "";
        }
        for (int a = 0; a < sn.nodetype.size(); a++) {
            if (sn.nodetype.get(a) == NodeType.Cache) {
                return "";
            }
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            if (!Double.isFinite(SnGetBufferSize.snGetBufferSize(sn, ist))) {
                continue;
            }
            for (int r = 0; r < sn.nclasses && r < sn.classcap.getNumCols(); r++) {
                if (!Double.isFinite(sn.njobs.get(r)) || sn.classcap.get(ist, r) <= 0) {
                    continue;
                }
                return "Station " + sn.nodenames.get((int) sn.stationToNode.get(ist))
                        + " carries a finite capacity that binds for the closed class "
                        + sn.classnames.get(r) + ". SolverMAM represents a finite buffer as a "
                        + "LOSS buffer (M/M/c/K, MMAP[K]/G/1/K, truncate-and-renormalize), which "
                        + "is the open-class model: a closed job that finds no room blocks "
                        + "instead, and no MAM analyzer blocks, while the closed routes of the "
                        + "default method (ldqbd, bgchain, mna) read no capacity at all. Use "
                        + "SolverCTMC, SolverSSA or SolverLDES, or SolverMVA with method 'sqd' "
                        + "for blocking after service.";
            }
        }
        return "";
    }

    @Override
    public FeatureSet getMethodFeatureSet(String method) {
        return SolverMAM.methodFeatureSet(method);
    }

    public NetworkStruct getStruct() {
        assertNetworkModel("getStruct");
        return model.getStruct(true);
    }

    public List<String> listValidMethods(Network model) {
        // The names and their order are this solver's row of the method registry
        // (doc/line-methods.json, MethodRegistry).
        return MethodRegistry.methods("MAM");
    }

    public List<String> listValidMethods() {
        return listValidMethods(null);
    }

    @Override
    public void getTranAvg() {
        assertNetworkModel("getTranAvg");
        refusePlace("getTranAvg");
        String savedMethod = options.method;
        options.method = "ldqbd";
        super.getTranAvg();
        options.method = savedMethod;
    }

    @Override
    public void runAnalyzer() {
        if (isLALComposition()) {
            lalRunAnalyzer();
            return;
        }
        if (this.options != null && isLALOnlyMethod(this.options.method)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "This MAM method requires a LAL Composition.");
        }
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() {
        // Propagate solver verbose level to global
        if (this.options != null) {
            GlobalConstants.Verbose = options.verbose;
        }
        // see _kb/06-solver-catalog.md for rationale
        if (this.enableChecks) {
            String reason = this.supportsModelMethod(this.options.method);
            if (!reason.isEmpty()) {
                line_error(unsupportedRefusalId(this.options.method, reason), mfilename(new Object() {
                }), "This model contains features not supported by the solver. " + reason);
                return;
            }
        }

        // Finite Capacity Region: MAM does not enforce the aggregate per-region
        // job limit and would silently return the unconstrained answer.
        if (this.model.getStruct(false).nregions > 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Region"), "This model uses a Finite Capacity Region (addRegion), "
                    + "which is not supported by SolverMAM (the region's aggregate job limit "
                    + "is not enforced). Use SolverCTMC, SolverJMT, SolverSSA or SolverLDES, "
                    + "or setCapacity for a single-station limit.");
        }

        double start = System.nanoTime();
        NetworkStruct sn = getStruct();

        // A stochastic Petri net: 'default' routes it to the iSPN analyzer, as
        // solver_mam_analyzer.m does.
        if (hasPlace(sn) || "ispn".equals(options.method)) {
            String ispnWhy = ispnRefusal(sn, options.method);
            if (!ispnWhy.isEmpty()) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), ispnWhy);
            }
            MAMResult res = jline.solvers.mam.analyzers.Solver_mam_ispn.solver_mam_ispn(sn, options);
            AvgHandle T = getAvgTputHandles();
            Matrix AN = snGetArvRFromTput(sn, res.TN, T);
            AvgHandle W = getAvgResidTHandles();
            Matrix WN = snGetResidTFromRespT(sn, res.RN, W);
            res.runtime = (System.nanoTime() - start) / 1000000000.0;
            String methodName = options.method.equals("default") ? "default/ispn" : "ispn";
            this.setAvgResults(res.QN, res.UN, res.RN, res.TN, AN, WN, res.CN, res.XN, res.runtime, methodName, res.iter);
            return;
        }

        // Check if transient analysis is requested
        boolean isTran = options.timespan != null && options.timespan.length >= 2
                && !Double.isInfinite(options.timespan[1]);
        if (isTran && options.method.equals("ldqbd")) {
            TransientResult tranRes;
            if (Solver_mam_transient_qbd.applicable(sn)) {
                // Correlated MAP arrival/service or non-Poisson arrival: use the
                // Laplace-domain transient QBD solver on the true MAP blocks.
                line_debug(options.verbose, "MAM: transient analysis via Laplace transient QBD");
                tranRes = Solver_mam_transient_qbd.solver_mam_transient_qbd(sn, options);
            } else {
                line_debug(options.verbose, "MAM: transient analysis via standard QBD");
                NetworkStruct snPh = snNonmarkovToPh(sn, options);
                tranRes = solver_mam_ldqbd_transient(snPh, options);
            }
            int M = sn.nstations;
            int K = sn.nclasses;
            Matrix[][] Qt = tranRes.getQt();
            Matrix[][] Ut = tranRes.getUt();
            Matrix[][] Tt = tranRes.getTt();
            Matrix[][] Rt = new Matrix[M][K];
            Matrix[][] Ct = new Matrix[1][K];
            Matrix[][] Xt = new Matrix[1][K];
            double finish = System.nanoTime();
            double runtime = (finish - start) / 1000000000.0;
            setTranAvgResults(Qt, Ut, Rt, Tt, Ct, Xt, runtime);
            return;
        }

        // see _kb/06-solver-catalog.md for rationale
        Pair<Boolean, FJInfo> fjCheck = isHomogeneous(sn);
        boolean fjRouted = "default".equals(options.method) || "dec.source".equals(options.method);
        if (fjCheck.getFirst() && fjRouted) {
            line_debug(options.verbose, String.format("Detected Fork-Join topology with K=%d parallel queues", fjCheck.getSecond().getK()));
            line_debug(options.verbose, "Using FJ_codes algorithm for percentile analysis");

            try {
                // Use FJ solver
                jline.solvers.mam.MAMFJResult fjResult = solver_mam_fj(
                    sn,
                    new double[]{0.50, 0.90, 0.95, 0.99},  // Default percentiles (0-1 probability scale)
                    0,       // C=0: auto-select QBD truncation from utilization (was hardcoded 100)
                    "NARE"   // T-matrix method
                );

                // Store percentile results
                this.percentileResults = fjResult.getPercentileResults();

                // Through setAvgResults like every other path, so ArvR/ResidT are derived and the banner prints; assigning
                // this.result directly left ArvR at 0 on the branches and no banner (F62).
                double finish = System.nanoTime();
                double runtime = (finish - start) / 1000000000.0;
                AvgHandle Tfj = getAvgTputHandles();
                Matrix ANfj = snGetArvRFromTput(sn, fjResult.getTN(), Tfj);
                AvgHandle Wfj = getAvgResidTHandles();
                Matrix WNfj = snGetResidTFromRespT(sn, fjResult.getRN(), Wfj);
                Matrix CNfj = new Matrix(1, sn.nclasses);
                this.setAvgResults(fjResult.getQN(), fjResult.getUN(), fjResult.getRN(), fjResult.getTN(), ANfj, WNfj,
                        CNfj, fjResult.getXN(), runtime, options.method.equals("default") ? "default/qiu" : "qiu", 0);
                line_debug(options.verbose, String.format("FJ_codes solution completed in %.3f seconds", runtime));
                return;

            } catch (Exception e) {
                line_warning(mfilename(new Object() {}), "FJ_codes solver failed: " + e.getMessage());
                line_warning(mfilename(new Object() {}), "Falling back to standard MAM solver");
                // Fall through to standard MAM solver
            }
        }

        line_debug(options.verbose, String.format("MAM solver starting: method=%s, nstations=%d, nclasses=%d",
                options.method, sn.nstations, sn.nclasses));
        if (true) { // ~snHasMultipleClosedClasses(sn)
            line_debug(options.verbose, "Running MAM analysis, calling solver_mam_analyzer");
            MAMResult res = solver_mam_analyzer(sn, options);

            AvgHandle T = getAvgTputHandles();
            Matrix AN = snGetArvRFromTput(sn, res.TN, T);
            AvgHandle W = getAvgResidTHandles();
            Matrix WN = snGetResidTFromRespT(sn, res.RN, W);

            double finish = System.nanoTime();
            res.runtime = (finish - start) / 1000000000.0;
            String methodName;
            if (options.method.equals("default")) {
                methodName = "default/" + res.method;
            } else {
                methodName = options.method;
            }
            this.setAvgResults(res.QN, res.UN, res.RN, res.TN, AN, WN, res.CN, res.XN, res.runtime, methodName, res.iter);
        } else {
            line_warning(mfilename(new Object() {
            }), "SolverMAM supports at most a single closed class.");
        }
    }

    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverMAM.getFeatureSet();
        return FeatureSet.supports(featSupported, featUsed);
    }

    /**
     * Method-aware gate for the genuine per-method restrictions of the MAM
     * analyzer (mirrors the guards in Solver_mam_analyzer and the MATLAB
     * SolverMAM.supportsModelMethod): 'mna' does not support mixed open/closed
     * models, and 'ldqbd' requires the shape of ldqbdRefusal. All other methods rely
     * on the coarse MAM feature set and the analyzer's topology-based routing
     * (a Fork-Join model is routed to the FJ solver, not rejected). Returns an
     * empty string when supported, otherwise the reason.
     */
    /**
     * The censor size screen ({@link jline.solvers.mam.handlers.Solver_mam_censor#applicable})
     * refuses with {@code LINE:unsupported:StateSpace}, the id the analyzer raises
     * for the same cap on the generated chain; any other refusal is the base rule.
     * Mirrors MATLAB SolverMAM.unsupportedRefusalId.
     */
    @Override
    public jline.io.ErrorId unsupportedRefusalId(String method, String reason) {
        if ("censor".equals(method) && reason != null && reason.contains("censor_states_max")) {
            return jline.io.ErrorId.unsupported("StateSpace");
        }
        return super.unsupportedRefusalId(method, reason);
    }

    @Override
    public String supportsModelMethod(String method) {
        if (isLALComposition()) {
            if (this.lalLoweringReason != null) {
                return this.lalLoweringReason;
            }
            jline.solvers.mam.lal.LalMamAnalyzer.Options o = lalCurrentOptions();
            String why = jline.solvers.mam.lal.LalMamAnalyzer.supports(this.lalComposition, o, method);
            return why == null ? "" : why;
        }
        if (isLALOnlyMethod(method)) {
            return "This MAM method requires a LAL Composition.";
        }
        // The RCAT methods moved to SolverAG. Name them here rather than letting
        // listValidMethods report an unknown method, so a caller carrying an old
        // options.method is told where they went. The text comes from
        // unsupportedMethodReason, which checkDeclaredMethod also asks, so the
        // gate above the dispatcher and this one cannot drift into two answers.
        String moved = unsupportedMethodReason(method);
        if (!moved.isEmpty()) {
            return moved;
        }
        // A stochastic Petri net goes to the iSPN analyzer; the queueing gates
        // below read no Place field.
        String ispnWhy = ispnRefusal(getStruct(), method);
        if (!ispnWhy.isEmpty()) {
            return ispnWhy;
        }
        if (hasPlace(getStruct())) {
            return super.supportsModelMethod(method);
        }
        // G-network signals belong to the RCAT analyzer alone: no MAM algorithm
        // reads sn.issignal, so every one of them would solve the model with the
        // signals turned into ordinary customers and report that as the answer.
        if (hasSignalClass(getStruct())) {
            return "The " + method + " method does not support G-network signals: no MAM "
                    + "algorithm reads sn.issignal, so this method would solve the model with "
                    + "every signal turned into an ordinary customer. Use SolverAG, whose RCAT "
                    + "methods are the only ones that model signals.";
        }
        // A finite buffer a closed class can fill: no MAM analyzer blocks, so
        // every method refuses it (the open loss case is the one the envelope
        // declares). Same predicate Solver_mam_analyzer raises.
        String bufferWhy = bufferRefusal(getStruct());
        if (!bufferWhy.isEmpty()) {
            return bufferWhy;
        }
        // A retrial orbit reaches 'default' and 'dec.source' only through the
        // BMAP/PH/N/N shape their shared arm routes to Solver_mam_retrial on;
        // outside it the arm falls through to Solver_mam_basic, which reads no
        // sn.retrial* field and would answer with the refused jobs lost.
        // A BMAP SERVICE is a BULK SERVER (one firing completes several jobs). No
        // MAM analyzer reads the batch blocks: every route took the BMAP as the
        // MAP of its firing epochs, one job per firing, and answered a saturated
        // queue (QLen Inf at a stable station). Refused by name, as in MATLAB.
        {
            NetworkStruct snb = getStruct();
            for (int ist = 0; ist < snb.nstations; ist++) {
                jline.lang.nodes.Station st = snb.stations.get(ist);
                if (snb.sched != null && snb.sched.get(st) == jline.lang.constant.SchedStrategy.EXT) {
                    continue;
                }
                for (int r = 0; r < snb.nclasses; r++) {
                    jline.lang.JobClass jc = snb.jobclasses.get(r);
                    jline.lang.constant.ProcessType pt = (snb.procid != null && snb.procid.get(st) != null)
                            ? snb.procid.get(st).get(jc) : null;
                    if (pt == jline.lang.constant.ProcessType.BMAP || pt == jline.lang.constant.ProcessType.BMMAPT) {
                        return "Station " + snb.nodenames.get((int) snb.stationToNode.get(ist)) + " serves class "
                                + snb.classnames.get(r) + " with a batch (BMAP) process, i.e. a bulk server whose "
                                + "firing completes several jobs. SolverMAM has no bulk-server analysis and would "
                                + "read it as a one-job-per-firing MAP. Use SolverLDES.";
                    }
                }
            }
            // A BMAP SOURCE with batches larger than one is read by the batch
            // blocks only on the BMAP/PH/N/N retrial route; every other route took
            // it as the MAP of its batch epochs, one job per batch, and answered
            // the batch rate as the throughput. sn.proc holds
            // {D0, D1_total, D_1, ..., D_B}, so B > 1 iff it has more than three
            // blocks. Mirrors SolverMAM.m.
            boolean onRetrialRoute = ("default".equals(method) || "dec.source".equals(method)
                    || "retrial".equals(method))
                    && mamHasRetrial(snb) && mamRetrialRefusal(snb).isEmpty();
            if (!onRetrialRoute) {
                for (int ist = 0; ist < snb.nstations; ist++) {
                    jline.lang.nodes.Station st = snb.stations.get(ist);
                    if (snb.sched == null || snb.sched.get(st) != jline.lang.constant.SchedStrategy.EXT) {
                        continue;
                    }
                    for (int r = 0; r < snb.nclasses; r++) {
                        jline.lang.JobClass jc = snb.jobclasses.get(r);
                        jline.lang.constant.ProcessType pt = (snb.procid != null && snb.procid.get(st) != null)
                                ? snb.procid.get(st).get(jc) : null;
                        if (pt != jline.lang.constant.ProcessType.BMAP && pt != jline.lang.constant.ProcessType.BMMAPT) {
                            continue;
                        }
                        jline.util.matrix.MatrixCell D = (snb.proc != null && snb.proc.get(st) != null)
                                ? snb.proc.get(st).get(jc) : null;
                        if (D != null && D.size() > 3) {
                            return "Source " + snb.nodenames.get((int) snb.stationToNode.get(ist)) + " emits class "
                                    + snb.classnames.get(r) + " as batches (BMAP). SolverMAM reads the batch blocks "
                                    + "only on the BMAP/PH/N/N retrial route; elsewhere it would count one job per "
                                    + "batch. Use SolverMVA (M^X/G/1, 'mxg1'), SolverLDES, or SolverJMT.";
                        }
                    }
                }
            }
        }
        if (("default".equals(method) || "dec.source".equals(method))
                && mamHasRetrial(getStruct())) {
            String retrialShape = mamRetrialRefusal(getStruct());
            if (!retrialShape.isEmpty()) {
                return "This model declares a retrial orbit outside the BMAP/PH/N/N bufferless "
                        + "shape (one open class, one bufferless Queue with a RETRIAL drop rule, "
                        + "exponential retrial and orbit abandonment, unlimited attempts) "
                        + "that the " + method + " method solves through the retrial analyzer; "
                        + "dec.source would ignore the orbit. " + retrialShape + " Use SolverLDES "
                        + "for any retrial law, or SolverCTMC/SolverSSA for an exponential retrial "
                        + "delay with unlimited attempts and no orbit abandonment.";
            }
        }
        // Reneging reaches 'default' through the MAP/M/s+G analyzer of
        // Solver_mam_retrial and nowhere else: dec.source would serve the
        // patience as if it were absent. Same predicate the analyzer decides on.
        if ("default".equals(method)
                && jline.solvers.mam.handlers.Solver_mam_reneging.declaresReneging(getStruct())) {
            jline.solvers.mam.handlers.Solver_mam_reneging.RenegingInfo renInfo =
                    jline.solvers.mam.handlers.Solver_mam_reneging.renegingApplicable(getStruct());
            if (!renInfo.ok) {
                return "This model declares a reneging patience outside the MAP/M/s+G shape (one Source, "
                        + "one FCFS Queue with exponential service, one open class) that the default method "
                        + "solves through the reneging analyzer; dec.source would ignore the patience. "
                        + renInfo.errorMsg + " Use SolverCTMC, SolverSSA, SolverJMT or SolverLDES.";
            }
            // The reneging analyzer reads no setup/delay-off time (MATLAB supportsModelMethod).
            NetworkStruct snSetup = getStruct();
            if (snSetup.hassetup != null) {
                for (int i = 0; i < snSetup.hassetup.getNumRows(); i++) {
                    if (snSetup.hassetup.get(i, 0) == 1.0) {
                        return "This model combines setup/delay-off times with a reneging topology; only the "
                                + "dec.source decomposition honours setup times, and the default method routes "
                                + "such a topology to an analyzer that does not read them. Use SolverJMT or "
                                + "SolverLDES.";
                    }
                }
            }
        }
        // methodFeatureSet declares LoadDependence for 'default' because the
        // single-class closed Delay+Queue shape routes to Solver_mam_ldqbd, which
        // reads sn.lldscaling. Outside that shape 'default' falls through to the
        // dec.source decomposition, which never reads the field and would solve
        // every level at the nominal rate, so refuse by name here.
        if ("default".equals(method) && hasNonTrivialLoadDependence(getStruct())
                && !isClosedDelayQueue(getStruct())) {
            return "This model uses load-dependent service rates outside the single-class closed "
                    + "Delay+Queue shape that the default method routes to the level-dependent QBD "
                    + "(Solver_mam_ldqbd); the dec.source decomposition it would otherwise use does "
                    + "not read the scaling and would solve every level at the nominal rate. Call "
                    + "method 'ldqbd' directly, which refuses by name if the shape still does not fit.";
        }
        if ("mna".equals(method)
                && this.model.hasOpenClasses() && this.model.hasClosedClasses()) {
            return "The mna method does not support mixed open/closed models.";
        }
        if ("mna".equals(method)) {
            // the deterministic split is carried by the open traffic equations
            // only; Solver_mna_closed has no counterpart
            if (!this.model.hasOpenClasses() && hasRoundRobin(getStruct())) {
                return "The mna method supports round-robin routing in open models only.";
            }
            // see _kb/06-solver-catalog.md for rationale
            NetworkStruct snMna = getStruct();
            Matrix Vmna = snMna.visits.get(0);
            for (int c = 1; c < snMna.nchains; c++) {
                Vmna = Vmna.add(1.0, snMna.visits.get(c));
            }
            for (int k = 0; k < snMna.nclasses; k++) {
                // see _kb/06-solver-catalog.md for rationale
                if (Double.isInfinite(snMna.njobs.get(k))) {
                    continue;
                }
                int visited = -1;
                boolean multiple = false;
                for (int i = 0; i < snMna.nstations; i++) {
                    if (Vmna.get(i, k) > GlobalConstants.FineTol) {
                        if (visited >= 0) { multiple = true; break; }
                        visited = i;
                    }
                }
                if (!multiple && visited >= 0) {
                    SchedStrategy sc = snMna.sched.get(snMna.stations.get(visited));
                    if (sc != SchedStrategy.INF && sc != SchedStrategy.EXT) {
                        return "The mna method does not support self-looping classes (class "
                                + (k + 1) + " is confined to station " + (visited + 1)
                                + " with no inter-station flow to decompose). Use the dec.source method.";
                    }
                }
            }
        }
        if ("ldqbd".equals(method)) {
            // As in SolverMAM.m, a transient run the transient QBD can take is
            // exempt: that engine is not bound to the steady-state LD-QBD shape.
            boolean isTran = options.timespan != null && options.timespan.length >= 2
                    && !Double.isInfinite(options.timespan[1]);
            if (!(isTran && Solver_mam_transient_qbd.applicable(getStruct()))) {
                String ldWhy = ldqbdRefusal(getStruct());
                if (!ldWhy.isEmpty()) {
                    return ldWhy;
                }
            }
        }
        if ("retrial".equals(method)) {
            // A "must be present" rule, which a feature set cannot state: it
            // says which constructs are ACCEPTED, so it can refuse a model for
            // having something and never for lacking it. Solver_mam_retrial
            // needs the BMAP/PH/N/N bufferless retrial topology to analyze, and
            // mamRetrialRefusal is the same predicate Solver_mam_analyzer asks
            // before running it.
            String retrialWhy = mamRetrialRefusal(getStruct());
            if (!retrialWhy.isEmpty()) {
                return retrialWhy;
            }
        }
        if ("sync.faster".equals(method) || "sync.slower".equals(method)) {
            // One M/G/c/K station of a deterministic or phase-type law: the
            // predicate the analyzer arm also asks.
            jline.solvers.mam.handlers.Solver_mam_sync.Applicability syncPar =
                    jline.solvers.mam.handlers.Solver_mam_sync.applicable(getStruct(), options);
            if (!syncPar.ok()) {
                return syncPar.reason;
            }
        }
        if ("bgchain".equals(method)) {
            NetworkStruct snBg = getStruct();
            // The closed classes ARE the background chain, so a purely open model has
            // nothing to build it from. A purely CLOSED one is accepted: it is the
            // degenerate case where the chain answers alone, with no open work to
            // modulate it.
            if (SnIsOpenModel.snIsOpenModel(snBg)) {
                return "The bgchain method requires at least one closed class: the background chain IS "
                        + "the closed population vector, which a purely open model does not have. "
                        + "Use the dec.source method.";
            }
            // Priority disciplines need the per-class QBD of MMAPPH1PRPR, which has
            // no counterpart in the modulated level-dependent QBD this method builds.
            boolean prioSched = false;
            for (int i = 0; i < snBg.nstations; i++) {
                SchedStrategy sc = snBg.sched.get(snBg.stations.get(i));
                if (sc == SchedStrategy.HOL || sc == SchedStrategy.FCFSPRPRIO) {
                    prioSched = true;
                }
            }
            boolean mixedPrio = false;
            for (int k = 1; k < snBg.nclasses; k++) {
                if (snBg.classprio.get(0, k) != snBg.classprio.get(0, 0)) mixedPrio = true;
            }
            if (prioSched && mixedPrio) {
                return "The bgchain method does not support class priorities: it aggregates the open "
                        + "classes into one phase-type mixture per station, which cannot express a "
                        + "priority order. Use the dec.source method.";
            }
            for (int i = 0; i < snBg.nstations; i++) {
                if (snBg.sched.get(snBg.stations.get(i)) == SchedStrategy.LCFSPR) {
                    return "The bgchain method does not support LCFS-PR stations: it serves every non-PS "
                            + "queue in arrival order. Use the dec.source method, which solves an LCFS-PR "
                            + "station by its matrix product form.";
                }
            }
            if (SnHasForkJoin.snHasForkJoin(snBg)) {
                return "The bgchain method does not support fork-join: the background chain conserves "
                        + "the closed population per station, which a fork violates. Use the dec.source "
                        + "method.";
            }
        }
        if ("censor".equals(method)) {
            // dense level blocks: the worst-case chain must fit
            // options.config.censor_states_max, the cap the analyzer applies to
            // the generated chain (MATLAB mam_censor_applicable)
            String censorWhy = jline.solvers.mam.handlers.Solver_mam_censor.applicable(getStruct(), options);
            if (censorWhy != null) {
                return censorWhy;
            }
        }
        return super.supportsModelMethod(method);
    }

    /** True for the RCAT family, which moved to SolverAG. Kept to redirect callers. */
    private static boolean isRcatMethod(String method) {
        return "inap".equals(method) || "inaprc".equals(method)
                || "inapinf".equals(method) || "exact".equals(method);
    }

    /**
     * The forwarding address for the RCAT names, which are SolverAG's now.
     *
     * <p>Asks nothing of the model, so {@code checkDeclaredMethod} can call it
     * before the struct is built; {@link #supportsModelMethod(String)} returns
     * the same string, so a caller gets one answer whichever gate it meets
     * first.
     */
    @Override
    protected String unsupportedMethodReason(String method) {
        if (!isRcatMethod(method)) {
            return "";
        }
        return "The " + method + " method moved to SolverAG: RCAT decomposes the model "
                + "into cooperating agents rather than decomposing traffic, and no MAM "
                + "algorithm shares its machinery. Use new SolverAG(model, \"" + method
                + "\").";
    }

    /**
     * Port of MATLAB mam_ldqbd_applicable: why the 'ldqbd' method cannot answer
     * this model, or "" when it can. The rule is a shape: one class, and either
     * one Source plus one FCFS Queue fed by a Poisson stream (open) or one Delay
     * plus one FCFS Queue with a positive population (closed). Checking only the
     * class count let the AUTO report offer mam.ldqbd on a closed FCFS tandem
     * (BUG-105).
     *
     * @param sn the model struct
     * @return empty string when applicable, otherwise the refusal
     */
    public static String ldqbdRefusal(NetworkStruct sn) {
        if (sn.nclasses != 1) {
            return "The ldqbd method requires a single-class model.";
        }
        int nDelay = 0, nQueue = 0, nSource = 0, srcIdx = -1;
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy sc = sn.sched.get(sn.stations.get(i));
            if (sc == SchedStrategy.INF) {
                nDelay++;
            } else if (sc == SchedStrategy.FCFS) {
                nQueue++;
            } else if (sc == SchedStrategy.EXT) {
                if (srcIdx < 0) {
                    srcIdx = i;
                }
                nSource++;
            }
        }
        double pop = sn.njobs.get(0);
        if (Double.isInfinite(pop)) {
            if (nSource != 1 || nQueue != 1 || sn.nstations != 2) {
                return "Open LDQBD method requires exactly one Source and one Queue station.";
            }
            Station src = sn.stations.get(srcIdx);
            JobClass jc = sn.jobclasses.get(0);
            if (sn.procid.get(src).get(jc) != ProcessType.EXP || sn.phases.get(srcIdx, 0) > 1) {
                return "Open LDQBD method currently supports Poisson (exponential) arrivals only; "
                        + "the Source uses a MAP/MMPP process.";
            }
            return "";
        }
        if (!(pop > 0)) {
            return "Closed LDQBD method requires a positive population.";
        }
        if (nDelay != 1 || nQueue != 1 || sn.nstations != 2) {
            return "Closed LDQBD method requires exactly one Delay and one Queue station.";
        }
        return "";
    }

    /**
     * Can the 'retrial' method answer this model? Empty string when it can.
     *
     * <p>THE RULE IS A "MUST BE PRESENT" ONE, which is why it cannot live in a
     * feature set: a FeatureSet says "I accept this construct", so it can refuse
     * a model for HAVING something and never for LACKING it.
     * Solver_mam_retrial needs the BMAP/PH/N/N bufferless retrial topology of
     * Dudin et al. (Mathematics 13(9), 2025) to analyze, and a model without one
     * is not a smaller retrial model, it is a different one.
     *
     * <p>ONE PREDICATE, TWO CALLERS: supportsModelMethod asks it so the method
     * is not offered by findSolver or SolverAUTO on a model it cannot answer,
     * and Solver_mam_analyzer's 'retrial' arm asks it so a caller naming the
     * method by hand gets the identical sentence.
     *
     * <p>As in MATLAB {@code mam_retrial_applicable}, the MAP/M/s+G reneging
     * shape (Solver_mam_reneging) makes the method applicable as well: it is a
     * SHAPE, not a presence, so a patience on a two-queue model is still refused.
     *
     * @param sn the model struct
     * @return empty string when applicable, otherwise the refusal
     */
    public static String mamRetrialRefusal(NetworkStruct sn) {
        // qsys_is_retrial reports a non-retrial shape in RetrialInfo; it throws only on a fault (no MATLAB try)
        RetrialInfo retInfo = Qsys_is_retrial.qsys_is_retrial(sn);
        jline.solvers.mam.handlers.Solver_mam_reneging.RenegingInfo renInfo =
                jline.solvers.mam.handlers.Solver_mam_reneging.renegingApplicable(sn);
        if (retInfo.isRetrial() || renInfo.ok) {
            return "";
        }
        // A model that DOES declare a patience gets the reneging analyzer's own reason.
        if (jline.solvers.mam.handlers.Solver_mam_reneging.declaresReneging(sn)) {
            return "The 'retrial' method needs a BMAP/PH/N/N bufferless retrial topology or a MAP/M/s+G "
                    + "reneging shape (one Source, one FCFS Queue with exponential service, one open class, "
                    + "a patience distribution); this model has neither. " + renInfo.errorMsg
                    + " Use options.method='default'.";
        }
        // qsys_is_retrial reports WHICH requirement the model missed (open
        // model, single class, a bufferless station, a retrial drop rule);
        // carrying it through is the difference between a bare no and a usable
        // answer. The wording is Solver_mam_retrial's own, so the gate and the
        // run agree.
        String detail = retInfo.getErrorMsg() == null ? "" : retInfo.getErrorMsg();
        return "No valid retrial configuration detected: " + detail;
    }

    /**
     * True when some station-class pair configures a retrial orbit
     * (Queue.setRetrial / setOrbit), read off sn.retrialProc, which the refresh
     * fills only for a configured delay that is not the Disabled placeholder.
     * retrialProc is the ambiguity-free test: retrialType is 0 both for "none"
     * and, in MATLAB, for an exponential delay (see CLAUDE.md).
     *
     * <p>{@link #mamRetrialRefusal} answers about the SHAPE Solver_mam_retrial
     * needs, not about whether an orbit EXISTS, and a model with an orbit
     * outside that shape falls through to Solver_mam_basic, which reads no
     * sn.retrial* field and answers with the refused jobs simply lost.
     * Mirrors MATLAB {@code mam_has_retrial}.
     *
     * @param sn the network structure
     * @return true when any station-class pair carries an orbit delay
     */
    public static boolean mamHasRetrial(NetworkStruct sn) {
        if (sn == null || sn.retrialProc == null) {
            return false;
        }
        for (Map<JobClass, MatrixCell> byClass : sn.retrialProc.values()) {
            if (byClass == null) {
                continue;
            }
            for (MatrixCell proc : byClass.values()) {
                if (proc != null) {
                    return true;
                }
            }
        }
        return false;
    }

    /** True when the model declares at least one G-network signal class. */
    private static boolean hasSignalClass(NetworkStruct sn) {
        if (sn.issignal == null || sn.issignal.isEmpty()) {
            return false;
        }
        for (int r = 0; r < sn.issignal.getNumRows(); r++) {
            if (sn.issignal.get(r, 0) > 0) {
                return true;
            }
        }
        return false;
    }

    /** True when some station declares a load-dependent scaling other than alpha == 1. */
    private static boolean hasNonTrivialLoadDependence(NetworkStruct sn) {
        if (sn.lldscaling == null || sn.lldscaling.isEmpty()) {
            return false;
        }
        for (int i = 0; i < sn.lldscaling.getNumRows(); i++) {
            for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                if (sn.lldscaling.get(i, j) != 1.0) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * The exact regime Solver_mam_analyzer routes to Solver_mam_ldqbd on 'default':
     * one class, finite population, exactly two stations, one INF (Delay) and one
     * FCFS (Queue).
     */
    private static boolean isClosedDelayQueue(NetworkStruct sn) {
        if (sn.nclasses != 1 || sn.nstations != 2) {
            return false;
        }
        for (int k = 0; k < sn.njobs.length(); k++) {
            if (!Double.isFinite(sn.njobs.get(k))) {
                return false;
            }
        }
        int nDelay = 0, nQueue = 0;
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy s = sn.sched.get(sn.stations.get(i));
            if (s == SchedStrategy.INF) {
                nDelay++;
            } else if (s == SchedStrategy.FCFS) {
                nQueue++;
            }
        }
        return nDelay == 1 && nQueue == 1;
    }

    /** True when any node dispatches round-robin for some class. */
    private static boolean hasRoundRobin(NetworkStruct sn) {
        if (sn.routing == null) {
            return false;
        }
        for (Map<JobClass, RoutingStrategy> perClass : sn.routing.values()) {
            for (RoutingStrategy rs : perClass.values()) {
                if (rs == RoutingStrategy.RROBIN) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Returns cumulative distribution functions of response times at steady-state.
     * Computes response time distributions using matrix-analytic methods.
     *
     * @param R response time handles (optional)
     * @return result containing CDFs for response times
     */
    @Override
    public DistributionResult getCdfRespT(AvgHandle R) {
        assertNetworkModel("getCdfRespT");
        refusePlace("getCdfRespT");
        long startTime = System.nanoTime();

        // Use default handles if not provided
        if (R == null) {
            R = getAvgRespTHandles();
        }

        NetworkStruct sn = getStruct();

        // Get steady-state solution first
        getAvg();

        // Call solver_mam_passage_time with sn.proc, matching MATLAB implementation
        // MATLAB: RD = solver_mam_passage_time(sn, sn.proc, options)
        Map<Integer, MatrixCell> RD = solver_mam_passage_time(sn, sn.proc, options);

        double runtime = (System.nanoTime() - startTime) / 1000000000.0;

        // Convert RD to Matrix for setDistribResults (Java requirement)
        Matrix rdMatrix = new Matrix(sn.nstations, sn.nclasses);
        setDistribResults(rdMatrix, runtime);

        // Create DistributionResult for return value
        DistributionResult result = new DistributionResult(sn.nstations, sn.nclasses, "response_time");

        // Convert RD to DistributionResult format
        for (Integer stationIdx : RD.keySet()) {
            MatrixCell stationDistrs = RD.get(stationIdx);
            if (stationDistrs != null) {
                for (int k = 0; k < sn.nclasses; k++) {
                    Matrix cdfData = stationDistrs.get(k);
                    if (cdfData != null && !cdfData.isEmpty()) {
                        result.setCdf(stationIdx, k, cdfData);
                    }
                }
            }
        }

        return result;
    }

    /**
     * Returns cumulative distribution functions of response times at steady-state.
     * Uses default response time handles.
     *
     * @return result containing CDFs for response times
     */
    @Override
    public DistributionResult getCdfRespT() {
        return getCdfRespT(null);
    }

    /**
     * Returns cumulative distribution functions of passage times at steady-state.
     *
     * @param R response time handles (optional)
     * @return result containing CDFs for passage times
     */
    @Override
    public DistributionResult getCdfPassT(AvgHandle R) {
        assertNetworkModel("getCdfPassT");
        refusePlace("getCdfPassT");
        NetworkStruct sn = getStruct();

        // Call solver_mam_passage_time with sn.proc, same as getCdfRespT
        Map<Integer, MatrixCell> RD = solver_mam_passage_time(sn, sn.proc, options);

        // Create DistributionResult for passage times
        DistributionResult result = new DistributionResult(sn.nstations, sn.nclasses, "passage_time");

        // Convert RD to DistributionResult format
        for (Integer stationIdx : RD.keySet()) {
            MatrixCell stationDistrs = RD.get(stationIdx);
            if (stationDistrs != null) {
                for (int k = 0; k < sn.nclasses; k++) {
                    Matrix cdfData = stationDistrs.get(k);
                    if (cdfData != null && !cdfData.isEmpty()) {
                        result.setCdf(stationIdx, k, cdfData);
                    }
                }
            }
        }

        return result;
    }

    /**
     * Returns cumulative distribution functions of passage times at steady-state.
     * Uses default response time handles.
     *
     * @return result containing CDFs for passage times
     */
    @Override
    public DistributionResult getCdfPassT() {
        return getCdfPassT(null);
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     *
     * @param R response time handles (optional)
     * @return result containing transient CDFs for passage times
     */
    @Override
    public DistributionResult getTranCdfPassT(AvgHandle R) {
        // SolverMAM has no transient passage-time analysis, so it refuses by name
        // as MATLAB's NetworkSolver default does. An EMPTY result here read as
        // an answer, so SolverAUTO never moved on to a solver that has one.
        throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                "getTranCdfPassT is not supported by SolverMAM");
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     * Uses default response time handles.
     *
     * @return result containing transient CDFs for passage times
     */
    @Override
    public DistributionResult getTranCdfPassT() {
        return getTranCdfPassT(null);
    }

    /**
     * Per-class phase-type service (sigma, S) at a station, read from sn.proc.
     *
     * <p>sn.proc holds the (D0, D1) MAP of the service process, so the PH pair
     * is sigma = map_pie(D0, D1) and S = D0. Do not synthesize a 1-phase
     * exponential from sn.rates instead: that silently discards every
     * non-exponential service law. Mirrors @SolverMAM/getProb.m, which reads
     * sn.proc directly.</p>
     *
     * @param sn network struct
     * @param ist station index (0-based)
     * @param K number of classes
     * @param sigma out: per-class initial vectors
     * @param S out: per-class transient generators
     */
    private void mamServicePh(NetworkStruct sn, int ist, int K,
                              Map<Integer, Matrix> sigma, Map<Integer, Matrix> S) {
        Station station = sn.stations.get(ist);
        // The QBD models a c-server station as one server c times as fast: MATLAB getProb.m and
        // getProbMarg.m rescale the service MAP to mean 1/(rate*nservers) (map_scale). With one
        // server that rescaling is the identity, so it is applied only when c != 1.
        double c = (sn.nservers != null) ? sn.nservers.get(ist, 0) : 1.0;
        boolean scaleServers = c != 1.0 && c > 0 && !Double.isInfinite(c) && !Double.isNaN(c);
        for (int k = 0; k < K; k++) {
            JobClass jobClass = sn.jobclasses.get(k);
            MatrixCell proc = (sn.proc != null && sn.proc.get(station) != null)
                    ? sn.proc.get(station).get(jobClass) : null;
            if (proc != null && proc.size() >= 2 && proc.get(0) != null
                    && proc.get(0).getNumRows() > 0) {
                Matrix D0 = proc.get(0);
                Matrix D1 = proc.get(1);
                if (D0.hasNaN()) {
                    // A class with no service here (Disabled, e.g. a closed class
                    // of a MIXED model that never visits the queue) stores NaN
                    // matrices. MATLAB getProb.m and getProbMarg.m serve it as an
                    // immediate phase (D0 = -Immediate, pie = 1); map_pie of the
                    // NaN pair raised "Matrix is singular" here instead.
                    Matrix sigmaK = new Matrix(1, 1);
                    sigmaK.set(0, 0, 1.0);
                    sigma.put(k, sigmaK);
                    Matrix Sk = new Matrix(1, 1);
                    Sk.set(0, 0, -GlobalConstants.Immediate);
                    S.put(k, Sk);
                    continue;
                }
                if (scaleServers) {
                    MatrixCell scaled = jline.api.mam.Map_scale.map_scale(D0, D1, 1.0 / sn.rates.get(ist, k) / c);
                    D0 = scaled.get(0);
                    D1 = scaled.get(1);
                }
                sigma.put(k, jline.api.mam.Map_pie.map_pie(D0, D1));
                S.put(k, D0);
                continue;
            }
            // No MAP stored: fall back to the exponential implied by sn.rates.
            double rate = sn.rates.get(ist, k);
            if (Double.isNaN(rate) || rate <= 0) rate = 1.0;
            if (scaleServers) rate = rate * c;
            Matrix sigmaK = new Matrix(1, 1);
            sigmaK.set(0, 0, 1.0);
            sigma.put(k, sigmaK);
            Matrix Sk = new Matrix(1, 1);
            Sk.set(0, 0, -rate);
            S.put(k, Sk);
        }
    }

    /**
     * Joint (level, phase) state probability, port of @SolverMAM/getProb.m.
     *
     * <p>The level marginal comes from MMAPPH1FCFS over an aggregate MMAP built
     * from the class throughputs; the phase factor is the arrival-weighted
     * TIME-STATIONARY phase distribution map_prob, not map_pie. map_pie is the
     * embedded equilibrium at departure instants -- the phase a service STARTS
     * in -- so for an Erlang-2 it is [1 0] and the joint gave P(phase 2) = 0 at
     * every level for a server spending half its busy time in phase 2.</p>
     *
     * <p>Phases are taken independent of level, where an exact QBD would have
     * pi_n = pi_1 R^(n-1). That approximation is the reference's and is
     * reproduced rather than improved.</p>
     *
     * @param node node index (0-based)
     * @param state [level, phase] pair, or null for the whole matrix
     * @return probability of the state, or the (levels x phases) matrix
     */
    @Override
    public ProbabilityResult getProb(int node, Matrix state) {
        assertNetworkModel("getProb");
        refusePlace("getProb");
        NetworkStruct sn = getStruct();
        if (node >= sn.nnodes) {
            throw new IllegalArgumentException(
                    "Node number exceeds the number of nodes in the model.");
        }
        int ist = (int) sn.nodeToStation.get(node);
        if (ist < 0) {
            throw new IllegalArgumentException("Specified node is not a station.");
        }
        int queueStations = 0;
        for (int i = 0; i < sn.nstations; i++) {
            if (sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Queue) queueStations++;
        }
        if (queueStations > 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getProb is not supported for networks with multiple queues in SolverMAM. "
                    + "The MAM solver uses QBD (quasi-birth-death) analysis, which is fundamentally "
                    + "a single-queue method. Use SolverCTMC or SolverSSA for state probabilities in "
                    + "networks with multiple queues.");
        }
        if (queueStations == 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Model does not contain any queue stations.");
        }
        // The QBD describes the one queue of the model, so any other station (e.g. a Delay) is refused by name
        if (sn.nodetype.get((int) sn.stationToNode.get(ist)) != NodeType.Queue) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getProb in SolverMAM analyzes the queue station of the model; station "
                    + sn.nodenames.get((int) sn.stationToNode.get(ist)) + " is not a queue. Use SolverCTMC or SolverSSA for its probabilities.");
        }
        if (result == null || ((SolverResult) result).QN == null) {
            runAnalyzer();
        }

        int K = sn.nclasses;
        SolverResult res = (SolverResult) result;
        double lambdaTotal = 0;
        for (int k = 0; k < K; k++) lambdaTotal += res.TN.get(ist, k);
        if (lambdaTotal < 1e-10) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getProb: the station carries no throughput, so no QBD exists.");
        }

        int totalPop = 0;
        for (int k = 0; k < K; k++) {
            double nk = sn.njobs.get(k);
            if (!Double.isInfinite(nk)) totalPop += (int) nk;
        }
        int maxLevel = totalPop > 0 ? totalPop + 1 : 100;

        MatrixCell D = new MatrixCell(K + 1);
        Matrix Dagg = new Matrix(1, 1);
        Dagg.set(0, 0, -lambdaTotal);
        D.set(0, Dagg);
        for (int k = 0; k < K; k++) {
            Matrix Dk = new Matrix(1, 1);
            Dk.set(0, 0, res.TN.get(ist, k));
            D.set(k + 1, Dk);
        }

        Map<Integer, Matrix> sigma = new HashMap<>();
        Map<Integer, Matrix> S = new HashMap<>();
        mamServicePh(sn, ist, K, sigma, S);

        Map<String, java.util.Map<Integer, Matrix>> mmapResult = MMAPPH1FCFS.MMAPPH1FCFS(
                D, sigma, S, null, maxLevel, null, null, false, false, 1e-14, null);

        Matrix pdistr = null;
        if (mmapResult.containsKey("ncDistr")) {
            for (int k = 0; k < K && pdistr == null; k++) {
                if (mmapResult.get("ncDistr").containsKey(k)) pdistr = mmapResult.get("ncDistr").get(k);
            }
        }
        if (pdistr == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                    "getProb: MMAPPH1FCFS returned no queue-length distribution for this model.");
        }
        int levels = Math.max(pdistr.getNumRows(), pdistr.getNumCols());
        double[] p = new double[levels];
        double psum = 0;
        for (int n = 0; n < levels; n++) {
            double v = Math.abs(pdistr.getNumRows() == 1 ? pdistr.get(0, n) : pdistr.get(n, 0));
            p[n] = v;
            psum += v;
        }
        if (psum > 0) for (int n = 0; n < levels; n++) p[n] /= psum;

        int nPhases = 1;
        for (int k = 0; k < K; k++) nPhases = Math.max(nPhases, S.get(k).getNumRows());
        double[] avgPie = new double[nPhases];
        for (int k = 0; k < K; k++) {
            Matrix Sk = S.get(k);
            int m = Sk.getNumRows();
            Matrix D1k = new Matrix(m, m);
            Matrix sigK = sigma.get(k);
            for (int i = 0; i < m; i++) {
                double exit = 0;
                for (int j = 0; j < m; j++) exit -= Sk.get(i, j);
                for (int j = 0; j < m; j++) {
                    double sj = sigK.getNumRows() == 1 ? sigK.get(0, j) : sigK.get(j, 0);
                    D1k.set(i, j, exit * sj);
                }
            }
            Matrix piq = jline.api.mam.Map_prob.map_prob(Sk, D1k);
            for (int i = 0; i < m && i < nPhases; i++) {
                double v = piq.getNumRows() == 1 ? piq.get(0, i) : piq.get(i, 0);
                avgPie[i] += v * res.TN.get(ist, k) / lambdaTotal;
            }
        }
        double asum = 0;
        for (int i = 0; i < nPhases; i++) asum += avgPie[i];
        if (!(asum > 0) || Double.isNaN(asum)) {
            for (int i = 0; i < nPhases; i++) avgPie[i] = 1.0 / nPhases;
        } else {
            for (int i = 0; i < nPhases; i++) avgPie[i] /= asum;
        }

        if (state != null && state.getNumRows() * state.getNumCols() >= 2) {
            int level = (int) (state.getNumRows() == 1 ? state.get(0, 0) : state.get(0, 0));
            int phase = (int) (state.getNumRows() == 1 ? state.get(0, 1) : state.get(1, 0));
            if (level < 0 || phase < 1 || level >= levels || phase > nPhases) {
                return new ProbabilityResult(0.0);
            }
            double pv = p[level] * avgPie[phase - 1];
            return new ProbabilityResult(pv);
        }
        Matrix joint = new Matrix(levels, nPhases);
        for (int n = 0; n < levels; n++) {
            for (int i = 0; i < nPhases; i++) joint.set(n, i, p[n] * avgPie[i]);
        }
        ProbabilityResult out = new ProbabilityResult(joint);
        out.nodeIndex = node;
        return out;
    }

    /**
     * Get marginal queue-length probability distribution for a job class.
     *
     * <p>Computes the probability distribution P(n jobs of class r) for n=0,1,...,N(r)
     * using MMAPPH1FCFS from BUTools.</p>
     *
     * <p><strong>Current limitations:</strong></p>
     * <ul>
     *   <li>Only supported for single queue models</li>
     *   <li>Requires Queue station with FCFS scheduling</li>
     * </ul>
     *
     * @param node Station/node index (0-based)
     * @param jobclass Job class index (0-based)
     * @param state_m Optional state levels to query (null for all states, 0-based indexing)
     * @return Probability result containing marginal probabilities
     * @throws IllegalArgumentException if station or class index is invalid
     * @throws UnsupportedOperationException if model structure is not supported
     */
    @Override
    public ProbabilityResult getProbMarg(int node, int jobclass, Matrix state_m) {
        assertNetworkModel("getProbMarg");
        refusePlace("getProbMarg");
        NetworkStruct sn = getStruct();

        // Validate station index
        if (node >= sn.nstations) {
            throw new IllegalArgumentException("Station number exceeds the number of stations in the model.");
        }
        if (jobclass >= sn.nclasses) {
            throw new IllegalArgumentException("Job class index exceeds the number of classes in the model.");
        }

        // Check if this is a network (more than one queue station)
        int queueStations = 0;
        for (int i = 0; i < sn.nstations; i++) {
            int nodeIdx = (int) sn.stationToNode.get(i);
            if (sn.nodetype.get(nodeIdx) == NodeType.Queue) {
                queueStations++;
            }
        }

        if (queueStations > 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                "getProbMarg is not supported for networks with multiple queues in SolverMAM. " +
                "The MAM solver uses QBD (quasi-birth-death) analysis, which is fundamentally a single-queue method. " +
                "Use SolverCTMC or SolverSSA for marginal probabilities in networks with multiple queues.");
        }

        if (queueStations == 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "Model does not contain any queue stations.");
        }
        // The QBD describes the one queue of the model, so any other station (e.g. a Delay) is refused by name
        if (sn.nodetype.get((int) sn.stationToNode.get(node)) != NodeType.Queue) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "getProbMarg in SolverMAM analyzes the queue station of the model; station "
                    + sn.nodenames.get((int) sn.stationToNode.get(node)) + " is not a queue. Use SolverCTMC or SolverSSA for its probabilities.");
        }

        // Ensure results are available
        if (result == null || ((SolverResult) result).QN == null) {
            runAnalyzer();
        }

        int K = sn.nclasses;
        Matrix N = sn.njobs.transpose();

        // Determine max queue length to compute
        int maxLevel = 100;
        if (options.cutoff != null && options.cutoff.length() > 0) {
            double cutoffVal = options.cutoff.get(0, 0);
            if (cutoffVal > 0 && Double.isFinite(cutoffVal)) {
                maxLevel = (int) cutoffVal;
            }
        }

        // Closed model: the levels are bounded by the population, whatever the
        // cutoff (MATLAB getProbMarg.m, maxLevel = sum(N)+1)
        boolean isClosed = true;
        for (int k = 0; k < K; k++) {
            if (!Double.isFinite(N.get(k, 0))) {
                isClosed = false;
                break;
            }
        }

        if (isClosed) {
            int totalPop = 0;
            for (int k = 0; k < K; k++) {
                totalPop += (int) N.get(k, 0);
            }
            maxLevel = totalPop + 1;
        }

        // Build arrival and service processes for MMAPPH1FCFS
        try {
            // Closed model: the reference approximates the arrival stream by a
            // Poisson MMAP at the station throughputs. Open model: it reads the
            // Source's own arrival MAPs and superposes them (MATLAB getProbMarg.m),
            // so a non-Poisson arrival keeps its correlation and variability.
            SolverResult res = (SolverResult) result;
            MatrixCell[] arrMaps = new MatrixCell[K];
            double[] arrLambda = new double[K];
            double lambdaTotal = 0;
            if (isClosed) {
                for (int k = 0; k < K; k++) {
                    lambdaTotal += res.TN.get(node, k);
                }
            } else {
                Station srcStation = null;
                for (int i = 0; i < sn.nstations; i++) {
                    if (sn.nodetype.get((int) sn.stationToNode.get(i)) == NodeType.Source) {
                        srcStation = sn.stations.get(i);
                        break;
                    }
                }
                for (int k = 0; k < K; k++) {
                    MatrixCell proc = (srcStation != null && sn.proc != null && sn.proc.get(srcStation) != null)
                            ? sn.proc.get(srcStation).get(sn.jobclasses.get(k)) : null;
                    if (proc == null || proc.size() < 2 || proc.get(0) == null || proc.get(0).isEmpty()
                            || Double.isNaN(proc.get(0).get(0, 0))) {
                        continue; // class k has no arrivals at the Source
                    }
                    arrMaps[k] = proc;
                    arrLambda[k] = jline.api.mam.Map_lambda.map_lambda(proc.get(0), proc.get(1));
                    lambdaTotal += arrLambda[k];
                }
            }

            if (lambdaTotal < 1e-10) {
                // No traffic - all probability at state 0
                Matrix Pmarg = new Matrix(1, maxLevel);
                Pmarg.set(0, 0, 1.0);

                ProbabilityResult probResult = new ProbabilityResult(filterByState(Pmarg, state_m));
                probResult.nodeIndex = node;
                return probResult;
            }

            MatrixCell D = new MatrixCell(K + 1);
            if (isClosed) {
                // Poisson MMAP at the class throughputs
                Matrix D0 = new Matrix(1, 1);
                D0.set(0, 0, -lambdaTotal);
                D.set(0, D0);  // D0
                for (int k = 0; k < K; k++) {
                    Matrix Dk = new Matrix(1, 1);
                    Dk.set(0, 0, res.TN.get(node, k));
                    D.set(k + 1, Dk);
                }
            } else {
                // Superpose the Source MAPs and mark each arrival with class k in
                // proportion to that class's rate: D_k = (lambda_k / lambda) * D1.
                // A class with no arrivals superposes as the zero-rate MAP, i.e. it
                // leaves the superposition unchanged and gets a zero block.
                MatrixCell superMAP = null;
                for (int k = 0; k < K; k++) {
                    if (arrMaps[k] == null) {
                        continue;
                    }
                    if (superMAP == null) {
                        superMAP = new MatrixCell(2);
                        superMAP.set(0, arrMaps[k].get(0).copy());
                        superMAP.set(1, arrMaps[k].get(1).copy());
                    } else {
                        superMAP = jline.api.mam.Map_super.map_super(superMAP, arrMaps[k]);
                    }
                }
                D.set(0, superMAP.get(0));
                for (int k = 0; k < K; k++) {
                    D.set(k + 1, superMAP.get(1).copy().scale(arrLambda[k] / lambdaTotal));
                }
            }

            // Build service process parameters
            Map<Integer, Matrix> sigma = new HashMap<>();
            Map<Integer, Matrix> S = new HashMap<>();

            // Read the real service law from sn.proc; synthesizing a 1-phase
            // exponential from sn.rates analyzed every Erlang/HyperExp/PH
            // station as M/M/1 and silently discarded its phase structure.
            mamServicePh(sn, node, K, sigma, S);

            // Call MMAPPH1FCFS for the requested class alone, as MATLAB
            // getProbMarg.m does ('classes', jobclass)
            Matrix reqClass = new Matrix(1, 1);
            reqClass.set(0, 0, (double) jobclass);
            Map<String, java.util.Map<Integer, Matrix>> mmapResult = MMAPPH1FCFS.MMAPPH1FCFS(
                D, sigma, S,
                null,           // numOfQLMoms
                maxLevel,       // numOfQLProbs
                null,           // numOfSTMoms
                null,           // stDistr
                false,          // stDistrME
                false,          // stDistrPH
                1e-14,          // prec
                reqClass        // classes
            );

            // Extract the class's queue length distribution: abs, then normalize
            Matrix pdistr = mmapResult.get("ncDistr").get(jobclass);
            double sum = 0;
            for (int i = 0; i < pdistr.length(); i++) {
                sum += Math.abs(pdistr.get(i));
            }
            Matrix Pmarg;
            if (isClosed) {
                // A class never holds more jobs than its population: the
                // reference keeps levels 0..N(r) and renormalizes them
                int Nk = (int) N.get(jobclass, 0);
                if (Nk <= 0) {
                    throw new IllegalArgumentException("Invalid class index or zero population for class.");
                }
                Pmarg = new Matrix(1, Nk + 1);
                double tsum = 0;
                for (int i = 0; i <= Nk && i < pdistr.length(); i++) {
                    double v = Math.abs(pdistr.get(i)) / sum;
                    Pmarg.set(0, i, v);
                    tsum += v;
                }
                for (int i = 0; i <= Nk; i++) {
                    Pmarg.set(0, i, Pmarg.get(0, i) / tsum);
                }
            } else {
                Pmarg = new Matrix(1, (int) pdistr.length());
                for (int i = 0; i < pdistr.length(); i++) {
                    Pmarg.set(0, i, Math.abs(pdistr.get(i)) / sum);
                }
            }

            ProbabilityResult probResult = new ProbabilityResult(filterByState(Pmarg, state_m));
            probResult.nodeIndex = node;
            return probResult;

        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Failed to compute marginal probabilities: " + e.getMessage(), e);
        }
    }

    /**
     * Filter probability distribution by specific states if requested.
     */
    private Matrix filterByState(Matrix Pmarg, Matrix state_m) {
        if (state_m == null) {
            return Pmarg;
        }

        int numStates = (int) state_m.length();
        Matrix filtered = new Matrix(1, numStates);
        for (int i = 0; i < numStates; i++) {
            int stateIdx = (int) state_m.get(0, i);
            if (stateIdx < Pmarg.length()) {
                filtered.set(0, i, Pmarg.get(0, stateIdx));
            }
        }
        return filtered;
    }

    /**
     * Get marginal queue-length probability distribution for a job class (all states).
     *
     * <p>Delegates to {@link #getProbMarg(int, int, Matrix)} with {@code state_m == null}
     * (all levels). Supported for single-queue models via QBD/MMAPPH1FCFS analysis; a
     * network with multiple queue stations is rejected there, matching the MATLAB
     * {@code @SolverMAM/getProbMarg.m} behaviour.</p>
     *
     * @param node Station/node index (0-based)
     * @param jobclass Job class index (0-based)
     * @return Probability result containing the marginal queue-length distribution
     * @throws UnsupportedOperationException if the model has more than one queue station
     * @see #getProbMarg(int, int, Matrix)
     */
    @Override
    public ProbabilityResult getProbMarg(int node, int jobclass) {
        return getProbMarg(node, jobclass, null);
    }

    /**
     * Get response time percentiles from Fork-Join analysis
     *
     * <p>This method retrieves percentile values computed by the FJ_codes algorithm
     * for Fork-Join queueing systems. It automatically detects FJ topology and
     * computes percentiles using the algorithm from "Beyond the Mean in Fork-Join Queues"
     * (IFIP Performance 2015).</p>
     *
     * <p><strong>Requirements:</strong></p>
     * <ul>
     *   <li>Model must have valid Fork-Join topology: Source → Fork → K Queues → Join → Sink</li>
     *   <li>Homogeneous service distributions across parallel queues</li>
     *   <li>The solve runs on first use if no averages are cached yet</li>
     * </ul>
     *
     * @param percentiles Array of percentile levels (0-100 scale, e.g., {50, 90, 95, 99})
     * @return List of FJPercentileResult, one per job class, containing:
     *         - jobClass: class index
     *         - percentiles: requested percentile levels
     *         - values: computed percentile values
     *         - K: number of parallel queues
     *         - method: algorithm used (e.g., "FJ_NARE")
     * @throws jline.io.LineUnsupportedException if the model has a fork-join outside the
     *         FJ_codes class (the message names why; use getPerctRespT(percentiles, "forktail"))
     * @throws IllegalStateException if the model has no fork-join at all
     */
    public List<FJPercentileResult> getPerctRespT(double[] percentiles) {
        assertNetworkModel("getPerctRespT");
        refusePlace("getPerctRespT");
        // Percentiles are a by-product of the solve, so solve first as MATLAB does
        if (percentileResults == null && !this.hasAvgResults()) {
            this.getAvg();
        }
        if (percentileResults == null) {
            NetworkStruct snFj = this.model.getStruct(false);
            if (jline.api.sn.SnHasForkJoin.snHasForkJoin(snFj)) {
                // A fork-join outside the FJ_codes class is refused naming why, as MATLAB getPerctRespT does
                String why = jline.api.fj.FJValidation.isHomogeneous(snFj).getRight().errorMsg;
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Fork"),
                    "SolverMAM computes fork-join response-time percentiles only on the Source->Fork->K identical "
                    + "queues->Join->Sink topology (Qiu-Perez-Harrison FJ_codes): " + why
                    + " Use getPerctRespT(percentiles, \"forktail\") for the topology-driven approximation.");
            }
            throw new IllegalStateException(
                "No percentile results available: the model is not a Fork-Join topology "
                + "(Source -> Fork -> K identical Queues -> Join -> Sink, method default or dec.source) that MAM's FJ "
                + "percentile method accepts. Use getCdfRespT instead."
            );
        }

        // Interpolate stored results to requested percentiles
        List<FJPercentileResult> interpolated = new java.util.ArrayList<>();
        for (FJPercentileResult stored : percentileResults) {
            double[] values = new double[percentiles.length];
            for (int i = 0; i < percentiles.length; i++) {
                // Both requested and stored percentile levels are on the 0-100
                // scale (MainFJ stores pers*100).
                values[i] = interpolatePercentile(
                    stored.percentiles,
                    stored.RTp,
                    percentiles[i]
                );
            }
            interpolated.add(new FJPercentileResult(
                stored.K,
                percentiles,
                values
            ));
        }
        return interpolated;
    }

    /**
     * Get response time percentiles using default values [50, 90, 95, 99]
     *
     * @return List of FJPercentileResult for default percentiles
     * @throws IllegalStateException if model is not Fork-Join or solver not run
     * @see #getPerctRespT(double[])
     */
    public List<FJPercentileResult> getPerctRespT() {
        return getPerctRespT(new double[]{50.0, 90.0, 95.0, 99.0});
    }


    /**
     * Bundled third-party libraries used by the matrix-analytic solver:
     * MAMSolver for the M/G/1 and GI/M/1-type decompositions, Q-MAM for the
     * RCAT-based methods, and BUTools wherever a MAP/PH process is present.
     * Mirrors SolverMAM.getLibrariesUsed in MATLAB.
     */
    @Override
    public java.util.List<String> getLibrariesUsed(NetworkStruct sn, SolverOptions options) {
        java.util.List<String> libs = new java.util.ArrayList<String>();
        String method = (options == null || options.method == null) ? "" : options.method;
        if (method.equals("default") || method.equals("dec.source") || method.equals("dec.mmap")
                || method.equals("dec.poisson") || method.equals("dec.source.mmap")) {
            libs.add("MAMSolver");
        }
        if (method.equals("mna") || method.equals("inap") || method.equals("inaprc")
                || method.equals("inapinf")) {
            libs.add("Q-MAM");
        }
        if (sn != null && sn.proc != null && !sn.proc.isEmpty()) {
            libs.add("BUTools");
        }
        return libs;
    }
}

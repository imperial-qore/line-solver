/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.mva;

import jline.solvers.MethodRegistry;

import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.api.sn.SnHasBurstyArrival;
import jline.api.sn.SnIsMm1kLoss;
import jline.api.sn.SnIsOiLoss;
import jline.api.sn.SnPatienceHandles;
import jline.lang.FeatureSet;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.solvers.NetworkSolver;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.io.Ret.ProbabilityResult;
import jline.solvers.mva.handlers.Solver_mvablo;
import jline.solvers.mva.handlers.Solver_debemva;
import jline.solvers.mva.handlers.Solver_oqnrc;
import jline.solvers.mva.handlers.MVARunner;
import jline.solvers.mva.handlers.Solver_mapqn;
import jline.solvers.mva.analyzers.Solver_mva_analyzer;
import jline.lang.state.ToMarginal;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Source;
import jline.lang.nodes.Station;
import jline.lang.nodes.StatefulNode;
import jline.util.matrix.Matrix;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import java.util.HashSet;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Map;

import static jline.util.Maths.logBinomial;
import static jline.util.Maths.factln;
import static jline.api.sn.SnIsOpenModel.snIsOpenModel;
import static jline.api.sn.SnOpenProbTerms.snOpenProbTerms;
import static jline.api.sn.SnHasClassdepRouting.snHasClassdepRouting;
import static jline.api.sn.SnHasSjn.snHasSjn;
import static jline.api.sn.SnHasOpenClasses.snHasOpenClasses;
import static jline.api.sn.SnHasProductForm.snHasProductForm;
import static jline.api.sn.SnHasProductFormNotHetFCFS.snHasProductFormNotHetFCFS;
import static jline.io.InputOutput.line_debug;
import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.line_warning;
import static jline.io.InputOutput.mfilename;

/**
 * SolverMVA implements Mean Value Analysis (MVA) for queueing networks.
 * MVA is an exact analytical method for computing performance measures
 * of closed queueing networks, particularly effective for networks with
 * product-form solutions.
 */
public class SolverMVA extends NetworkSolver {
    public jline.io.Ret.DistributionResult getPerctRespT() {
        return getPerctRespT(new double[]{10, 25, 50, 75, 90, 95, 99});
    }

    /** Per-station quantiles, in the same [probability, time] layout as getCdfRespT. */
    public jline.io.Ret.DistributionResult getPerctRespT(double[] percentiles) {
        double[] levels = new double[percentiles.length];
        for (int j = 0; j < levels.length; ++j) {
            levels[j] = percentiles[j] / 100.0;
            if (!(levels[j] > 0 && levels[j] < 1))
                throw new IllegalArgumentException("percentiles must lie in (0,100)");
        }
        return defaultResponseQuantiles(levels, false);
    }


    /**
     * MVA differentiates its own recursion: getSensitivityTable uses the analytic
     * branch (pfqn_sens) wherever the model is in scope.
     *
     * @return true
     */
    @Override
    public boolean supportsExactSensitivity() {
        return true;
    }

    /**
     * Cached MMT fork-join transformation, held here rather than on the per-call
     * MVARunner so that it survives across the outer iterations of SolverLN (which
     * keeps one solver per layer alive and re-solves it once per iteration). This
     * avoids re-running the serialisation deep copy of the layer every iteration.
     * <p>
     * The cache carries the NetworkStruct it was derived from; MVARunner reuses it
     * only while that struct is still the model's current one, and re-feeds its
     * rates from the base model before every reuse. It is deliberately not cleared
     * by reset(): correctness lives at the point of use, and clearing it there
     * would discard the transformation on every outer iteration.
     */
    private jline.io.Ret.FJApprox mmtCache = null;

    /**
     * Auxiliary-class arrival rates of the fork-join (MMT) fixed point, retained
     * across runAnalyzer calls so that an outer iteration (e.g. SolverLN) restarts
     * the MMT loop from the previous converged point instead of from
     * GlobalConstants.FineTol. Like options.init_sol it survives reset(); use
     * resetForkWarmStart to discard it.
     */
    private Matrix fjForkLambda = null;

    /**
     * Discards the retained MMT fixed point. Mirrors options.init_sol: the iterate
     * survives reset() and is invalidated explicitly by the caller when the chain
     * basis changes.
     */
    public void resetForkWarmStart() {
        this.fjForkLambda = null;
    }

    /**
     * Returns the retained MMT fixed-point iterate, or null if none is held.
     * Callers that drive this solver across an outer iteration without keeping the
     * instance alive (e.g. the MATLAB lang='java' dispatch, which rebuilds the
     * JLINE solver on every call) can carry it themselves via this accessor and
     * setForkWarmStart.
     */
    public Matrix getForkWarmStart() {
        return this.fjForkLambda;
    }

    /**
     * Seeds the MMT fixed point with a previously retained iterate. Conformance
     * with the current fork topology is checked at the point of use in MVARunner,
     * so a stale iterate is ignored rather than misapplied.
     */
    public void setForkWarmStart(Matrix fjForkLambda) {
        this.fjForkLambda = fjForkLambda;
    }

    /**
     * Creates a new SolverMVA instance with a specific method.
     *
     * @param model The network model to analyze
     * @param method The MVA method to use
     */
    public SolverMVA(Network model, String method) {
        super(model, "SolverMVA", SolverMVA.defaultOptions().method(method));
        this.sn = model.getStruct(false);
        this.result = new MVAResult();
    }

    /**
     * Creates a new SolverMVA instance with specific options.
     *
     * @param model The network model to analyze
     * @param options The solver options to use
     */
    public SolverMVA(Network model, SolverOptions options) {
        super(model, "SolverMVA", options);
        this.sn = model.getStruct(false);
        this.result = new MVAResult();
    }

    /**
     * Creates a new SolverMVA instance with variable arguments for options.
     *
     * @param model The network model to analyze
     * @param varargin Variable arguments for solver options
     */
    public SolverMVA(Network model, Object... varargin) {
        this(model, SolverMVA.defaultOptions());
        this.options = Solver.parseOptions(this.options, varargin);
    }

    /**
     * Creates a new SolverMVA instance with default options.
     *
     * @param model The network model to analyze
     */
    public SolverMVA(Network model) {
        super(model, "SolverMVA", SolverMVA.defaultOptions());
        this.sn = model.getStruct(false);
        this.result = new MVAResult();
    }

    /**
     * Returns the default solver options for the MVA solver.
     *
     * @return Default solver options with SolverType.MVA
     */
    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.MVA);
    }

    /**
     * Returns the feature set supported by the MVA solver
     *
     * @return - the feature set supported by the MVA solver
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink", "Source",
                "ClassSwitch", "Delay", "DelayStation", "Queue",
                "APH", "Coxian", "Erlang", "Exp", "HyperExp", "BMAP",
                "Pareto", "Weibull", "Lognormal", "Uniform", "Det", "LogLogistic", "MassAtOrigin",
                "StatelessClassSwitcher", "InfiniteServer", "SharedServer", "Buffer", "Dispatcher",
                "CacheClassSwitcher", "Cache", "CacheRetrieval",
                "Server", "JobSink", "RandomSource", "ServiceTunnel",
                "SchedStrategy_INF", "SchedStrategy_PS", "SchedStrategy_FCFSPRPRIO",
                "SchedStrategy_DPS", "SchedStrategy_FCFS", "SchedStrategy_SIRO", "SchedStrategy_HOL",
                "SchedStrategy_LCFS", "SchedStrategy_LCFSPR", "SchedStrategy_POLLING",
                // polling tables: exact for exhaustive/gated (Polling_qsys_table);
                // PollingOrder and PollingTimer are not declared, so refused
                "PollingTable",
                "SchedStrategy_OI", "SchedStrategy_PAS",
                // size-based M/G/1 disciplines, served by
                // Solver_mva_qsys_sizebased_analyzer (Wierman and
                // Harchol-Balter, SIGMETRICS 2003)
                "SchedStrategy_SRPT", "SchedStrategy_PSJF", "SchedStrategy_FB",
                "SchedStrategy_LRPT", "SchedStrategy_SETF",
                "SchedStrategy_SJF", // closed models (Solver_mva_sjn_analyzer) and the open M/G/1 (Qsys_mg1_sjf)
                "Fork", "Forker", "Join", "Joiner",
                // quorum join: the MMT fixed point charges the k-th branch completion (fj_ordstat_exp)
                "JoinPartial",
                "RoutingStrategy_PROB", "RoutingStrategy_RAND",
                "ReplacementStrategy_RR", "ReplacementStrategy_FIFO", "ReplacementStrategy_LRU",
                "ReplacementStrategy_HLRU",
                "MMAP", // marked MAP sources (cache LRU via cache_ttl_lrum_map)
                "MPH",  // the renewal marked family, which lowers to the same M3A cell
                "ClosedClass", "SelfLoopingClass", "OpenClass", "Replayer",
                "LoadDependence", "ClassDependence", "JointDependence",
                // c-server stations: the exact recursion, every AMVA kernel,
                // qna/rqt and the M/M/k and G/G/k closed forms carry the count;
                // methodFeatureSet withdraws it from the single-server names.
                // FiniteCapacity is deliberately NOT here (see methodFeatureSet
                // and finiteCapacityReason).
                "MultiServer"
        });
        return featSupported;
    }

    /**
     * Per-method feature deltas applied to the base MVA envelope. QNA is a
     * two-moment open-network method, so it drops closed-class support. The
     * queueing-system and bounds methods are already structurally restricted by
     * listValidMethods and inherit the base envelope. RQNA (open only) natively
     * consumes the non-renewal MAP/MMPP/MMAP/RAP point processes through the
     * index-of-dispersion equations, so it declares them on top of the base
     * envelope; it dispatches from Solver_mva_analyzer to Solver_rqna, and the
     * default method also selects it for bursty single-class open networks.
     * Mirrors the MATLAB/Python SolverMVA.getMethodFeatureSet.
     *
     * @param method the concrete method name
     * @return the per-method FeatureSet
     */
    public static FeatureSet methodFeatureSet(String method) {
        FeatureSet featSupported = SolverMVA.getFeatureSet();
        method = baseMethod(method);
        if (isClosedPopulationMethod(method)) {
            // The closed-population AMVA family estimates the arrival-instant
            // queue length as a function of the population vector N and is handed
            // (L, N, Z) alone, so an open chain gives it nothing to recur on:
            // Solver_amva has no arm for any of these outside its closed
            // product-form branch, and falling through returned the qd-family
            // answer, or a table of zeros, under their name. Strict product form
            // has no registry name and is applied by closedPopulationReason.
            featSupported.setFalse(new String[]{"OpenClass"});
        }
        // Solver_mvald_analyzer serves a load-, class- or joint-dependent model
        // through "exact"/"mva" (load dependence only, it has no class- or
        // joint-dependent recursion) and through the default/amva/qd/lin/qdlin
        // arms, and refuses every other name by name.
        //
        // THE QUEUEING-SYSTEM CLOSED FORMS READ ONE SERVICE RATE. Each takes
        // mu = rates.get(queue_ist) and knows no lattice, so on a station
        // declaring lldscaling, cdscaling or jdscaling they would return the
        // UNSCALED queue under the caller's name. MVARunner stands aside for
        // such a station, so these names have to be refused here; "default" and
        // "exact" are not among them and keep the three features, being general
        // names that reach the load-dependent analyzer.
        if (MVARunner.qsysServesMethod(method)
                && !"default".equals(method) && !"exact".equals(method)) {
            featSupported.setFalse(new String[]{"LoadDependence", "ClassDependence", "JointDependence"});
        }
        List<String> ldRefused = new ArrayList<String>(CLOSED_POPULATION_METHODS);
        ldRefused.addAll(Arrays.asList("sum", "esum", "mvac", "qli", "fli",
                "gflin", "egflin", "qna", "rqna", "rqt", "mvablo", "debemva"));
        if (ldRefused.contains(method)) {
            featSupported.setFalse(new String[]{"LoadDependence", "ClassDependence", "JointDependence"});
        } else if ("mva".equals(method) || "exact".equals(method)) {
            featSupported.setFalse(new String[]{"ClassDependence", "JointDependence"});
        }
        if (!"default".equals(method) && !"exact".equals(method)) {
            // An order-independent or pass-and-swap station is served by
            // Solver_mva_oi_analyzer alone, which MVARunner reaches only under
            // "default" or "exact"; every other name is refused there by name, so
            // it must not be advertised for such a model.
            featSupported.setFalse(new String[]{"SchedStrategy_OI", "SchedStrategy_PAS"});
        }
        if ("sum".equals(method) || "esum".equals(method)) {
            // Solver_mva_sum passes each station to the summation kernel as an
            // INF, PS, LCFS-PR, FCFS or SIRO centre and refuses the rest by name.
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        } else if ("mvac".equals(method)) {
            // pfqn_mvac recurs on the closed chains over single-server fixed-rate
            // (SSFR) and infinite-server centres; Solver_mva refuses every other
            // discipline by name.
            featSupported.setFalse(new String[]{"OpenClass"});
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        }
        if ("qna".equals(method)) {
            // round-robin dispatching enters as a deterministic traffic split
            // (Npfqn_traffic_split_rr), which the exact-MVA paths have no
            // counterpart for
            featSupported.setTrue(new String[]{"RoutingStrategy_RROBIN"});
            featSupported.setFalse(new String[]{"ClosedClass", "SelfLoopingClass"});
            // Solver_qna's station loop has an arm for INF, PS and FCFS and none
            // for anything else, so on a SIRO, LCFS-PR, HOL or priority station it
            // would leave that row of Q, U, R and T at zero and report the table as
            // a solution.
            featSupported.setFalse(new String[]{"SchedStrategy_SIRO", "SchedStrategy_LCFSPR"});
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        } else if ("exact".equals(method)) {
            // the exact cache recursion (cache_mva) is the RR/FIFO one: the cache analyzer refuses
            // LRU and h-LRU by name and the cache-in-network miss callback runs it whatever the
            // policy, so neither may be admitted under "exact"
            featSupported.setFalse(new String[]{"ReplacementStrategy_LRU", "ReplacementStrategy_HLRU"});
        } else if ("marie".equals(method)) {
            // Solver_mva_marie_analyzer folds INF stations into the think time and isolates FCFS,
            // PS and LCFS-PR queues from chain demands and SCVs alone: closed networks, no cache,
            // no fork-join, no scaling.
            featSupported.setFalse(new String[]{"OpenClass", "Source", "Sink", "Fork", "Forker", "Join",
                    "Joiner", "JoinPartial", "Cache", "CacheClassSwitcher", "CacheRetrieval",
                    "SchedStrategy_SIRO"});
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        } else if ("sjn.mva".equals(method) || "sjn.amva".equals(method)) {
            // Solver_mva_sjn_analyzer: a closed model whose SJF station and other single-server
            // BCMP stations enter Kant's recursion through chain demands and SCVs.
            featSupported.setFalse(new String[]{"OpenClass", "Source", "Sink", "Fork", "Forker", "Join",
                    "Joiner", "JoinPartial", "Cache", "CacheClassSwitcher", "CacheRetrieval"});
            List<String> nonBcmpButSjf = new ArrayList<String>(Arrays.asList(NON_BCMP_SCHED_FEATURES));
            nonBcmpButSjf.remove("SchedStrategy_SJF");
            featSupported.setFalse(nonBcmpButSjf.toArray(new String[0]));
        } else if ("rqna".equals(method)) {
            featSupported.setTrue(new String[]{"MAP", "MMPP2", "MMAP", "MPH", "RAP"});
            featSupported.setFalse(new String[]{"ClosedClass", "SelfLoopingClass"});
        } else if ("mapqn".equals(method)) {
            // the horizontal-cut MVA consumes a MAP service natively (a closed
            // delay + FCFS queue model, see Solver_mapqn.mapqnReason); declaring
            // MAP here is what keeps NetworkSolver.needsMapEnv from routing the
            // model through its random-environment image
            featSupported.setTrue(new String[]{"MAP", "MMPP2"});
            featSupported.setFalse(new String[]{"OpenClass", "Source", "Sink", "Fork", "Forker", "Join", "Joiner",
                    "JoinPartial", "ClassSwitch", "StatelessClassSwitcher", "Cache", "CacheClassSwitcher",
                    "CacheRetrieval", "LoadDependence", "ClassDependence", "JointDependence",
                    "SchedStrategy_PS", "SchedStrategy_SIRO", "SchedStrategy_LCFSPR", "SchedStrategy_SRPT",
                    "SchedStrategy_PSJF", "SchedStrategy_FB", "SchedStrategy_LRPT", "SchedStrategy_SETF",
                    "SchedStrategy_OI", "SchedStrategy_PAS"});
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        } else if ("gimc".equals(method)) {
            // GI/M/c reads the interarrival LST and the service mean; the
            // exponential-service and renewal premises are checked by the qsys
            // analyzer. The MX/M/1 branch would preempt it on a BMAP source.
            featSupported.setFalse(new String[]{"BMAP"});
        } else if ("rqt".equals(method)) {
            // robust queueing theory: single-class open networks, the primitives
            // entering the uncertainty sets are two moments
            featSupported.setFalse(new String[]{"ClosedClass", "SelfLoopingClass"});
        } else if ("erlanga".equals(method) || "mgisrgi".equals(method)) {
            // The only analytical methods in LINE that carry an abandonment
            // rate. Reneging stays OUT of the base MVA envelope: every other
            // method here would silently ignore the patience law and report the
            // no-abandonment answer.
            featSupported.setTrue(new String[]{"Reneging"});
            featSupported.setFalse(new String[]{"ClosedClass", "SelfLoopingClass"});
        }
        if ("rqna".equals(method) || "rqt".equals(method)) {
            // A Join is a synchronisation node, not a queue: it carries no service
            // process, so the index-of-dispersion curve these two read off every
            // station does not exist for it, and neither analyzer has a
            // synchronisation term to put in its place. QNA keeps Fork/Join -- its
            // station loop has an explicit Join arm.
            featSupported.setFalse(new String[]{"Fork", "Forker", "Join", "Joiner", "JoinPartial"});
            // Both decompose the network into FCFS queues (GI/G/1 workload for RQNA, the worst-case
            // G/G/k system time for RQT) and read no discipline, and neither has a cache arm.
            featSupported.setFalse(new String[]{"SchedStrategy_PS", "SchedStrategy_SIRO", "SchedStrategy_LCFSPR",
                    "Cache", "CacheClassSwitcher", "CacheRetrieval"});
            featSupported.setFalse(NON_BCMP_SCHED_FEATURES);
        }
        // MULTISERVER (registry name). The single-server
        // recursions: AQL, QSA, Tay and SQNI (closedPopulationReason), MVAC's SSFR
        // chain recursion (mvacReason), RQNA's GI/G/1 workload
        // (singleClassOpenReason), Kant's SJN recursion and the single-server
        // closed forms of the queueing-system analyzer, every M/G/1, G/M/1 and
        // G/G/1 name. Each predicate stays, wording the refusal for the run;
        // the delta is what makes it nameable. RQT, QNA, M/M/k, G/G/k and the
        // rest of the envelope carry a server count.
        if ("aql".equals(method) || "qsa".equals(method) || "tay".equals(method) || "sqni".equals(method)
                || "mvac".equals(method) || "rqna".equals(method)
                || "sjn.mva".equals(method) || "sjn.amva".equals(method)
                || "mm1".equals(method) || "mg1".equals(method) || "mgi1".equals(method)
                || "gm1".equals(method) || "gim1".equals(method)
                || method.startsWith("gig1")) {
            featSupported.setFalse(new String[]{"MultiServer"});
        }
        // FINITECAPACITY (registry name) is NOT in the base
        // envelope: the product-form recursions solve a buffer away, which is
        // what finiteCapacityReason refuses. The names that honour one are
        // granted it here, and the structural predicate keeps the shape half of
        // each rule: "default" and "sqd" reach Solver_sqd, the one
        // Blocking-After-Service arm.
        if ("default".equals(method) || "sqd".equals(method) || "mvablo".equals(method)
                || "debemva".equals(method)) {
            featSupported.setTrue(new String[]{"FiniteCapacity"});
        }
        // BREAKDOWN is NOT in the base envelope either: 'default' and 'exact'
        // reach the M/G/1 breakdown closed form of Solver_mva_qsys_analyzer, and
        // breakdownReason keeps the shape half of the rule.
        if ("default".equals(method) || "exact".equals(method)) {
            featSupported.setTrue(new String[]{"Breakdown"});
        }
        // OQNRC (Buitenhek-van Houtum-Zijm): the one MVA name that honours a
        // finite capacity region; Solver_oqnrc.scopeReason keeps the shape half
        if ("oqnrc".equals(method)) {
            featSupported.setTrue(new String[]{"Region"});
            featSupported.setFalse(new String[]{"LoadDependence", "ClassDependence", "JointDependence"});
        }
        return featSupported;
    }

    /**
     * The per-method envelope plus the one MVA rule that is judged on the MODEL
     * rather than on the name, which is why it cannot live in the static
     * {@link #methodFeatureSet} table.
     *
     * <p>A single-station M/M/1/K with tail drop keeps a closed form under every
     * name but "exact" (the moment-based {@code Qsys_mg1k_loss_mgs} branch of
     * {@code Solver_mva_qsys_analyzer}, exact at scv = 1 only), so the grant is
     * judged on {@link SnIsMm1kLoss}. {@code MVARunner} reaches that branch by
     * SHAPE rather than by name and {@link #finiteCapacityReason} carries the
     * matching exemption, so the report and the run agree on it.
     *
     * @param method the concrete method name
     * @return the per-method FeatureSet for this model
     */
    @Override
    public FeatureSet getMethodFeatureSet(String method) {
        if (!(this.model instanceof Network)) {
            return SolverMVA.methodFeatureSet(method);
        }
        return SolverMVA.methodFeatureSet(((Network) this.model).getStruct(false), method);
    }

    /**
     * The same envelope, asked of a struct rather than of a solver instance, so
     * that the run gate in {@code MVARunner} and the report gate in
     * {@link #getMethodFeatureSet} apply ONE copy of the model-judged rule. The
     * runner reads the static table alone until this exists, and would refuse
     * the M/M/1/K shape under every name its own dispatch claims by shape.
     *
     * @param sn     the network structure, or null to get the name-only envelope
     * @param method the concrete method name
     * @return the per-method FeatureSet for this model
     */
    public static FeatureSet methodFeatureSet(NetworkStruct sn, String method) {
        FeatureSet featSupported = SolverMVA.methodFeatureSet(method);
        if (sn != null && !"exact".equals(baseMethod(method)) && SnIsMm1kLoss.snIsMm1kLoss(sn)) {
            featSupported.setTrue(new String[]{"FiniteCapacity"});
        } else if (sn != null && "exact".equals(baseMethod(method)) && SnIsOiLoss.snIsOiLoss(sn)) {
            // the isolated OI loss queue: Qsys_oi_loss is exact
            featSupported.setTrue(new String[]{"FiniteCapacity"});
        }
        return featSupported;
    }

    /**
     * Feature-driven resolution of {@code options.method="default"}: a bursty
     * single-class open network has a non-renewal (MAP/MMPP) arrival process
     * whose autocorrelation a two-moment method cannot capture, so the default
     * dispatch of Solver_mva_analyzer selects RQNA. Naming that here is what
     * lets the feature gate admit the MAP family on the path that will actually
     * run: without it "default" carried the base envelope, the MAP/MMPP arrival
     * read as unsupported, and the model went to the random-environment
     * approximation instead of the exact-in-IDC analyzer. Mirrors the
     * MATLAB/Python SolverMVA.resolveMethod.
     *
     * @param options the solver options
     * @return the concrete method the analyzer will dispatch
     */
    @Override
    public String resolveMethod(SolverOptions options) {
        String method = (options == null) ? "default" : options.method;
        if (this.model == null) {
            return method;
        }
        return resolveDefault(this.getStruct(), method);
    }

    /**
     * {@link #resolveMethodForStruct} with RQNA treated as a CANDIDATE: when its
     * own gate refuses the model (a multiserver station, whose workload RQNA's
     * GI/G/1 decomposition cannot carry) the resolution falls through to the
     * next candidate of the same order instead of naming a method that cannot
     * run. Mirrors MATLAB/Python SolverMVA.resolveMethod.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return the concrete method name
     */
    private String resolveDefault(NetworkStruct sn, String method) {
        String resolved = resolveMethodForStruct(sn, method);
        if ("rqna".equals(resolved) && "default".equals(method)
                && !supportsModelMethod("rqna").isEmpty()) {
            resolved = resolveMethodForStruct(sn, method, false);
        }
        return resolved;
    }

    /**
     * The same fall-through for a caller holding the model but no solver
     * instance (MVARunner's feature gate): RQNA is selected only when its
     * method feature set admits the model's features and its structural rule
     * ({@link #singleClassOpenReason}) holds; otherwise the next candidate.
     * One rule for the gate and for {@link #resolveMethod}, so the runner does
     * not refuse under 'rqna' a model the solver resolved to 'default'.
     *
     * @param model  the network
     * @param sn     its struct
     * @param method the requested method name
     * @return the concrete method name
     */
    public static String resolveMethodForModel(Network model, NetworkStruct sn, String method) {
        String resolved = resolveMethodForStruct(sn, method);
        if ("rqna".equals(resolved) && "default".equals(method) && model != null) {
            boolean admitted = FeatureSet.supportsReason(methodFeatureSet(sn, "rqna"),
                    model.getUsedLangFeatures()).isEmpty()
                    && singleClassOpenReason(sn, "rqna").isEmpty();
            if (!admitted) {
                resolved = resolveMethodForStruct(sn, method, false);
            }
        }
        return resolved;
    }

    /**
     * The concrete method the MVA analyzer will dispatch, given a struct and a
     * requested name. Static and struct-only so that {@link
     * jline.solvers.mva.handlers.MVARunner} gates on exactly the name this
     * solver resolves: two copies of this rule drift, and a gate that resolves
     * differently from the analyzer either refuses a model the analyzer could
     * solve or admits one it cannot.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return the concrete method name
     */
    public static String resolveMethodForStruct(NetworkStruct sn, String method) {
        return resolveMethodForStruct(sn, method, true);
    }

    /**
     * {@link #resolveMethodForStruct(NetworkStruct, String)} with the RQNA
     * candidate optionally skipped, which is how a caller that has found RQNA
     * refused by its gate reaches the next candidate.
     *
     * @param sn            the network struct
     * @param method        the requested method name
     * @param rqnaCandidate whether RQNA may be selected
     * @return the concrete method name
     */
    public static String resolveMethodForStruct(NetworkStruct sn, String method, boolean rqnaCandidate) {
        if (sn == null || !"default".equals(method)) {
            return method;
        }
        if (sn.nregions > 0 && Solver_oqnrc.scopeReason(sn) == null) {
            return "oqnrc";
        }
        boolean allOpen = true;
        for (int r = 0; r < sn.nclasses; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                allOpen = false;
                break;
            }
        }
        if (rqnaCandidate && sn.nclasses == 1 && allOpen && SnHasBurstyArrival.snHasBurstyArrival(sn)) {
            return "rqna";
        }
        if (sn.nclasses == 1 && allOpen && sn.nstations == 2) {
            // A single-class open station customers ABANDON is a different
            // model, not a correction to a G/G/k one: the resolution has to
            // happen here as well as in the analyzer, because the feature gate
            // runs on the resolved name and Reneging is admitted for these two
            // methods only.
            int qi = queueStationIndex(sn);
            if (qi >= 0) {
                SnPatienceHandles.Handles hpat = SnPatienceHandles.snPatienceHandles(sn, qi, 0);
                if (hpat != null) {
                    return hpat.isExponential ? "erlanga" : "mgisrgi";
                }
            }
        }
        return method;
    }

    /**
     * Station index of the single Queue node, or -1 when the model has none.
     *
     * @param sn the network struct
     * @return the station index of the Queue node
     */
    private static int queueStationIndex(NetworkStruct sn) {
        if (sn == null || sn.nodetype == null) {
            return -1;
        }
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == NodeType.Queue) {
                return (int) sn.nodeToStation.get(i);
            }
        }
        return -1;
    }

    /**
     * Returns the network structure used by this solver.
     * If the structure is not yet initialized, it will be created from the model.
     *
     * @return The network structure
     */
    public NetworkStruct getStruct() {
        if (this.sn == null)
            this.sn = this.model.getStruct(false);
        return this.sn;
    }

    /**
     * Sets the network structure for this solver.
     *
     * @param sn The network structure to use
     */
    public void setStruct(NetworkStruct sn) {
        this.sn = sn;
    }

    /**
     * Runs the MVA analyzer to solve the queueing network.
     * Executes the Mean Value Analysis algorithm and stores
     * the results in the solver's result object.
     *
     * @throws IllegalAccessException if there are access issues during analysis
     */
    @Override
    public void runAnalyzer() throws IllegalAccessException {
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() throws IllegalAccessException {
        if (this.options == null)
            this.options = new SolverOptions(SolverType.MVA);
        // Propagate solver verbose level to global
        GlobalConstants.Verbose = options.verbose;
        if (this.sn == null)
            this.sn = this.model.getStruct(false);

        // see _kb/06-solver-catalog.md for rationale
        // The one exception is method 'oqnrc' (or 'default' resolved to it), the
        // Buitenhek-van Houtum-Zijm approximate MVA for an open network inside one region.
        if (sn.nregions > 0) {
            if (!"oqnrc".equals(resolveMethodForStruct(sn, options.method))) {
                throw new LineUnsupportedException(ErrorId.unsupported("Region"), "This model uses a Finite Capacity Region (addRegion), "
                        + "which SolverMVA supports only through method 'oqnrc' (an open network whose stations all sit "
                        + "in one region). Use SolverCTMC, SolverSSA, SolverLDES or SolverJMT, or setCapacity for a "
                        + "single-station limit.");
            }
            runOqnrc();
            return;
        }
        // a non-Markovian reneging patience is refused by name, also with checks off
        String patWhy = SnPatienceHandles.refusal(sn);
        if (!patWhy.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), patWhy);
        }
        // a closed chain whose (station,class) routing has several closed sets would
        // be normalized over all of them at once; see SnReducibleChain
        String redWhy = jline.api.sn.SnReducibleChain.refusal(sn);
        if (!redWhy.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), redWhy);
        }

        // see _kb/06-solver-catalog.md for rationale
        String capacityReason = finiteCapacityReason(this.model, sn, this.options.method);
        if (capacityReason != null) {
            throw new RuntimeException(capacityReason);
        }

        // SnHasImmfeed and not any(sn.immfeed): the CLASS spelling marks every
        // station, so the raw matrix warns on a model no self-loop can exercise.
        if (jline.api.sn.SnHasImmfeed.snHasImmfeed(sn)) {
            line_warning(mfilename(new Object(){}), "SolverMVA does not handle immediate feedback (immfeed); the solver will treat self-loops as class-switching with re-queueing.");
        }

        line_debug(options.verbose, String.format("MVA solver starting: method=%s, nstations=%d, nclasses=%d",
            options.method, sn.nstations, sn.nclasses));

        String origMethod = options.method;

        // MODEL TRANSFORMATION, opt-in through options.config.transform. The
        // strategy rewrites the model into subproblems, TransformSolve solves
        // each with an instance of THIS solver and maps the metrics back, so a
        // strategy written once serves MVA as well as CTMC. Mirrors the branch
        // MATLAB puts in the shared runAnalyzerPreamble.
        if (jline.solvers.tr.TransformSolve.isRequested(options)) {
            runTransformAnalyzer();
            return;
        }

        // see _kb/06-solver-catalog.md for rationale
        MVARunner runner = new MVARunner(this.model, this.options, this.enableChecks, this.mmtCache,
                this.fjForkLambda);
        MVAResult ret = (MVAResult) runner.runAnalyzer(this.avgHandles);
        this.mmtCache = runner.getMmtCache();
        this.fjForkLambda = runner.getFjForkLambda();
        String resultMethod = ret.method;
        if (origMethod.equals("default") && !resultMethod.equals("default") && !resultMethod.startsWith("default/")) {
            resultMethod = "default/" + resultMethod;
        }
        line_debug(options.verbose, String.format("MVA solver completed: method=%s, iter=%d", resultMethod, ret.iter));
        this.setAvgResults(ret.QN, ret.UN, ret.RN, ret.TN, ret.AN, ret.WN, ret.CN, ret.XN, ret.runtime, resultMethod, ret.iter);
        this.result.fj = ret.fj; // fork-join section metrics, see getAvgFJ
        this.result.TardN = ret.TardN; // exact priority-queue tardiness, see getAvgTard
        this.result.SysTardN = ret.SysTardN;
        // setAvgResults copies only the metrics the base container declares, so the
        // MVA-specific fields have to be carried over explicitly: this.result is a
        // DIFFERENT MVAResult from the analyzer's. Without this the convergence flag
        // never reaches an API caller (the count alone cannot decide it on the
        // amvald route, where it aggregates the nested sweeps), and the normalizing
        // constant stays at the field default 0.0, which getProbNormConstAggr
        // accepts as computed because its guard is !isNaN.
        if (this.result instanceof MVAResult) {
            MVAResult mvaResult = (MVAResult) this.result;
            mvaResult.converged = ret.converged;
            mvaResult.logNormConstAggr = ret.logNormConstAggr;
        }
    }

    /**
     * Solves a finite capacity region model by OQNRC (Solver_oqnrc) and stores the
     * station rows plus the region row (QNfcr, TNfcr, RNfcr, WNfcr, DropRateNfcr).
     */
    private void runOqnrc() {
        Solver_oqnrc.Out out = Solver_oqnrc.solver_oqnrc(sn, this.options);
        MVAResult ret = out.ret;
        ret.AN = jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput(sn, ret.TN, this.avgHandles == null ? null : this.avgHandles.T);
        ret.WN = jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT(sn, ret.RN, this.avgHandles == null ? null : this.avgHandles.W);
        String m = "default".equals(this.options.method) ? "default/oqnrc" : "oqnrc";
        this.setAvgResults(ret.QN, ret.UN, ret.RN, ret.TN, ret.AN, ret.WN, ret.CN, ret.XN, ret.runtime, m, ret.iter);
        int K = sn.nclasses;
        Matrix nan = new Matrix(1, K);
        nan.fill(Double.NaN);
        this.result.QNfcr = out.QNfcr;
        this.result.UNfcr = nan.copy();
        this.result.RNfcr = out.RNfcr;
        this.result.WNfcr = out.RNfcr.copy();
        this.result.TNfcr = out.TNfcr;
        this.result.ANfcr = nan.copy();
        this.result.DropRateNfcr = out.DropRateNfcr;
        if (this.result instanceof MVAResult) {
            ((MVAResult) this.result).converged = Boolean.TRUE;
            ((MVAResult) this.result).logNormConstAggr = Double.NaN;
        }
    }

    /**
     * Checks whether the given model is supported by the MVA solver
     *
     * @param model - the network model
     * @return - true if the model is supported, false otherwise
     */
    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverMVA.getFeatureSet();
        if (!FeatureSet.supports(featSupported, featUsed)) {
            return false;
        }
        // Registry inclusion cannot see finite capacity (there is no feature
        // name for it), so apply the structural gate as well.
        String reason = finiteCapacityReason(model, model.getStruct(false));
        if (reason != null) {
            line_warning(mfilename(new Object() {}), reason);
            return false;
        }
        return true;
    }

    /**
     * Method-level gate. The base gate answers from the feature set; method
     * "exact" additionally requires a product-form solution, which has no
     * registry feature name and so cannot live in getMethodFeatureSet.
     *
     * @param method the concrete method name
     * @return empty string if supported, else the offending reason
     */
    @Override
    public String supportsModelMethod(String method) {
        // A non-Markovian reneging patience is refused by name for every method,
        // ahead of the feature set (which would only say "Reneging"); it is never
        // replaced by an exponential of the same mean.
        if (this.model instanceof Network) {
            String patWhy = SnPatienceHandles.refusal(((Network) this.model).getStruct(false));
            if (!patWhy.isEmpty()) {
                return patWhy;
            }
        }
        // 'default' on a reneging station is not the base envelope: the run resolves
        // it to 'erlanga' or 'mgisrgi' (resolveMethod), so the gate answers for THAT
        // method, offering 'default' where it applies and refusing with its reason
        // otherwise (MATLAB SolverMVA.supportsModelMethod).
        if ("default".equals(method) && this.model instanceof Network) {
            String resolved = resolveDefault(((Network) this.model).getStruct(false), method);
            if ("erlanga".equals(resolved) || "mgisrgi".equals(resolved)) {
                return supportsModelMethod(resolved);
            }
        }
        if ("erlanga".equals(method) && this.model instanceof Network) {
            String why = erlangaPatienceReason(((Network) this.model).getStruct(false));
            if (!why.isEmpty()) {
                return why;
            }
        }
        // MVABLO's scope is judged first so that a model outside it is refused with
        // the reason (and the CTMC/JMT redirect) rather than the generic feature list
        if ("mvablo".equals(method) && this.model instanceof Network) {
            String[] why = Solver_mvablo.scopeReason(((Network) this.model).getStruct(false));
            if (why != null) {
                return why[0];
            }
        }
        if ("debemva".equals(method) && this.model instanceof Network) {
            String[] why = Solver_debemva.scopeReason(((Network) this.model).getStruct(false));
            if (why != null) {
                return why[0];
            }
        }
        if ("oqnrc".equals(method) && this.model instanceof Network) {
            String[] why = Solver_oqnrc.scopeReason(((Network) this.model).getStruct(false));
            if (why != null) {
                return why[0];
            }
        }
        if ("default".equals(method) && this.model instanceof Network
                && "oqnrc".equals(resolveMethodForStruct(((Network) this.model).getStruct(false), method))) {
            return supportsModelMethod("oqnrc");
        }
        String reason = super.supportsModelMethod(method);
        if (!reason.isEmpty()) {
            return reason;
        }
        if (!(this.model instanceof Network)) {
            return "";
        }
        reason = jline.solvers.mva.analyzers.Solver_mva_polling_analyzer
                .pollingReason(((Network) this.model).getStruct(false), method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = exactnessReason((Network) this.model, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        // A binding buffer is a per-model rule the registry can name only in
        // part: methodFeatureSet says WHICH names honour one, this says whether
        // THIS model has one the named route can carry. Same predicate
        // runAnalyzer stops on, so the report and the run cannot disagree.
        String capReason = finiteCapacityReason((Network) this.model,
                ((Network) this.model).getStruct(false), method);
        if (capReason != null) {
            return capReason;
        }
        // Product form, a class count and a server count have no registry feature
        // name, so these three rules cannot live in getMethodFeatureSet. Each is
        // the SAME predicate the analyzer raises on, so a row the report offers is
        // a row that runs.
        NetworkStruct s = ((Network) this.model).getStruct(false);
        reason = closedPopulationReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = singleClassOpenReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = mvacReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = lcfsReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = sizeBasedReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = breakdownReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        reason = orderIndependentReason(s, method);
        if (!reason.isEmpty()) {
            return reason;
        }
        if ("mapqn".equals(baseMethod(method))) {
            reason = Solver_mapqn.mapqnReason(s);
            if (!reason.isEmpty()) {
                return reason;
            }
        }
        return schmidtExtReasonForStruct(s, method);
    }

    /**
     * Why method 'erlanga' cannot answer this model's patience, or "". Erlang A
     * is the M/M/s/r+M chain: it is defined for an EXPONENTIAL patience and reads
     * only its rate, so an Erlang, HyperExp or PH law would be answered as an
     * exponential of the same mean; 'mgisrgi' takes it. The gate and the
     * analyzer ask this same predicate (MATLAB SolverMVA.supportsQueueingSystem).
     *
     * @param sn the network struct
     * @return empty string if 'erlanga' may run, else the refusal
     */
    public static String erlangaPatienceReason(NetworkStruct sn) {
        String why = SnPatienceHandles.expRefusal(sn);
        if (why.isEmpty()) {
            return "";
        }
        return why + " Use method 'mgisrgi', which takes any Markovian patience.";
    }

    /**
     * {@link #schmidtExtReason} asked about a struct: it rebuilds the population
     * vector and per-station discipline that Solver_amva's schmidt-ext arm hands
     * the kernel, so the report and the run ask the same question of the same
     * numbers.
     *
     * <p>That arm recurs on the CHAIN populations under class switching and on the
     * class ones otherwise, which is the vector the kernel is handed; this asks
     * about the same one. All four codebases agree on that basis.</p>
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String schmidtExtReasonForStruct(NetworkStruct sn, String method) {
        if (sn == null || !"schmidt-ext".equals(baseMethod(method))) {
            return "";
        }
        List<Boolean> fcfs = new ArrayList<Boolean>();
        for (int ist = 0; ist < sn.nstations; ist++) {
            fcfs.add(sn.sched.get(sn.stations.get(ist)) == SchedStrategy.FCFS);
        }
        Matrix pop = sn.njobs;
        if (jline.api.sn.SnHasClassSwitching.snHasClassSwitching(sn)) {
            pop = jline.api.sn.SnGetProductFormChainParams.snGetProductFormChainParams(sn).N;
        }
        return schmidtExtReason(pop, fcfs, method);
    }

    /**
     * Refusal reason for the extended Schmidt method, empty when it may run.
     *
     * Schmidt's EXTENSION over plain Schmidt is an alpha correction applied at an
     * FCFS station, and the correction is computed from the network with ONE
     * class-r customer TAGGED, that is at population N - 1_r. A class holding no
     * customer has none to tag: the sub-problem is formed at a negative
     * population, whose state lattice prod(N+1) collapses to zero and the
     * recursion indexes an empty array. Plain "schmidt" forms no such
     * sub-problem, which is why the requirement is the -ext arm's alone.
     *
     * <p>THE TEST IS STATED AT THE FCFS STATION AND NOT AT A CLASS-DEPENDENT ONE,
     * because the four kernels differ on when they form the correction: MATLAB,
     * the C++ port and native python form it only where the station's demands
     * differ by class, while Pfqn_schmidt_amva forms it at EVERY FCFS station.
     * Stating the union is what keeps one rule safe for all four; the case it
     * costs -- an FCFS station whose demands are identical across classes, one of
     * them empty -- is one where the extension reduces to plain "schmidt", which
     * stays offered.</p>
     *
     * @param N      the population vector the kernel recurs on
     * @param fcfs   whether each station row is served FCFS
     * @param method the requested method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String schmidtExtReason(Matrix N, List<Boolean> fcfs, String method) {
        if (!"schmidt-ext".equals(baseMethod(method)) || N == null || fcfs == null) {
            return "";
        }
        boolean anyFcfs = false;
        for (Boolean b : fcfs) {
            if (Boolean.TRUE.equals(b)) {
                anyFcfs = true;
                break;
            }
        }
        if (!anyFcfs) {
            return "";
        }
        for (int r = 0; r < N.getNumElements(); r++) {
            if (Double.isFinite(N.get(r)) && N.get(r) < 1.0) {
                return "the 'schmidt-ext' method corrects an FCFS station from the network "
                        + "with one customer of that class tagged, so it needs every class to "
                        + "hold at least one customer; class " + (r + 1) + " holds none. Use "
                        + "'schmidt' for the uncorrected recursion.";
            }
        }
        return "";
    }

    /**
     * The AMVA algorithms whose recursion is over a CLOSED population vector.
     *
     * Each approximates the arrival-instant queue length E[Q(N-1_r)] from E[Q(N)]
     * and is handed (L, N, Z) alone, with no arrival rate and no rate function, so
     * an open chain gives it nothing to recur on. Canonical spellings only; an
     * "amva." prefix is stripped before the list is consulted, exactly as
     * Solver_amva strips it before it selects an algorithm. ONE list, read by
     * methodFeatureSet (which drops OpenClass for these) and by Solver_amva (which
     * refuses them by name), so the gate and the run cannot drift apart.
     */
    public static final List<String> CLOSED_POPULATION_METHODS =
            Collections.unmodifiableList(Arrays.asList(
                    "bs", "aql", "qsa", "sqni", "tay", "scat", "lcp", "chow",
                    "pamb", "pami", "pamt", "clust", "dmlin", "ab", "schmidt", "schmidt-ext"));

    /**
     * Scheduling feature names OUTSIDE the BCMP set {INF, PS, FCFS, SIRO, LCFS-PR}
     * that the base MVA envelope declares. The chain algorithms that walk the
     * stations one by one (the summation method, MVAC, QNA) accept the BCMP set and
     * refuse the rest, so each drops these from its own envelope.
     */
    public static final String[] NON_BCMP_SCHED_FEATURES = new String[]{
            "SchedStrategy_HOL", "SchedStrategy_DPS", "SchedStrategy_FCFSPRPRIO",
            "SchedStrategy_LCFS", "SchedStrategy_POLLING", "SchedStrategy_SJF",
            "SchedStrategy_SRPT", "SchedStrategy_PSJF", "SchedStrategy_FB",
            "SchedStrategy_LRPT", "SchedStrategy_SETF",
            "SchedStrategy_OI", "SchedStrategy_PAS"};

    /**
     * The method name with any leading "amva." alias stripped.
     *
     * @param method the requested method name
     * @return the canonical spelling
     */
    public static String baseMethod(String method) {
        if (method == null) {
            return "";
        }
        String m = method.toLowerCase();
        return m.startsWith("amva.") ? m.substring(5) : m;
    }

    /**
     * Whether the name, alias stripped, is one of the closed-population algorithms.
     *
     * @param method the requested method name
     * @return true when it belongs to the family
     */
    public static boolean isClosedPopulationMethod(String method) {
        return CLOSED_POPULATION_METHODS.contains(baseMethod(method));
    }

    /**
     * Refusal reason for the closed-population AMVA family, empty when it may run.
     *
     * Open chains are also expressed in the registry (methodFeatureSet drops
     * OpenClass for these), which is what keeps them off the report; they are
     * repeated here because the analyzer must refuse by name with a sentence
     * rather than fall through and answer under a method nobody asked for. Strict
     * product form has no registry name at all, so this is its only home.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String closedPopulationReason(NetworkStruct sn, String method) {
        if (sn == null || !isClosedPopulationMethod(method)) {
            return "";
        }
        String base = baseMethod(method);
        if (snHasOpenClasses(sn)) {
            return "the '" + base + "' method approximates the arrival-instant queue length as a "
                    + "function of the closed population vector N, so it is defined for closed "
                    + "models only; use 'default', 'lin', 'qd' or 'qna' for a model with open classes";
        }
        // Bard-Schweitzer is the one member with an arm OUTSIDE the product-form
        // branch: the arrival-instant estimate Solver_amvald uses when no
        // qd/lin/qli/fli term is asked for is Schweitzer's (N_r-1)/N_r scaling of
        // the own chain (deltaclass), carrying the heterogeneous-FCFS and
        // multiserver corrections. A closed non-product-form model, e.g. an LQN
        // task layer, is therefore solved approximately under its own name.
        // Refusing it (3.0.7 to 3.0.9) took "bs" away from every non-trivial
        // SolverLN layer. Mirrors MATLAB SolverMVA.supportsClosedPopulation.
        if ("bs".equals(base)) {
            return "";
        }
        // ab, schmidt and schmidt-ext ARE the class-dependent FCFS algorithms, so
        // heterogeneous FCFS service means are their subject matter rather than a
        // disqualification.
        boolean checkMeans = !("ab".equals(base) || "schmidt".equals(base) || "schmidt-ext".equals(base));
        if (snHasProductFormNotHetFCFS(sn, checkMeans)) {
            return "";
        }
        return "the '" + base + "' method is defined for strict product-form, load-independent "
                + "models; use 'default', 'lin' or 'qd' for this model";
    }

    /**
     * Refusal reason for RQNA and RQT, empty when the method may run.
     *
     * Both build one uncertainty set per flow out of the first two moments of a
     * SINGLE stream, so a multiclass model has no counterpart in their equations.
     * No registry feature names a class count, so the rule is structural.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String singleClassOpenReason(NetworkStruct sn, String method) {
        String base = baseMethod(method);
        if (sn == null || (!"rqna".equals(base) && !"rqt".equals(base))) {
            return "";
        }
        String label = base.toUpperCase();
        if (sn.nodetype != null) {
            for (NodeType nt : sn.nodetype) {
                if (nt == NodeType.Fork || nt == NodeType.Join) {
                    return label + " decomposes an open network into GI/G/1 queues and has no "
                            + "synchronisation term; a Join carries no service process for its "
                            + "index of dispersion to be read from. Use SolverMVA's 'default' "
                            + "method for a fork-join model.";
                }
            }
        }
        if (sn.nclasses == 1) {
            return "";
        }
        return label + " supports single-class open networks only. Use the 'qna' "
                + "method for multiclass models.";
    }

    /** Station index of the first node of the given type, or -1. */
    private static int firstStationOfType(NetworkStruct sn, NodeType type) {
        for (int i = 0; i < sn.nodetype.size(); i++) {
            if (sn.nodetype.get(i) == type) {
                return (int) sn.nodeToStation.get(i);
            }
        }
        return -1;
    }

    /** True on the single-class open Source -> Queue -> Sink shape. */
    private static boolean isSingleClassOpenQsys(NetworkStruct sn) {
        if (sn == null || sn.nodetype == null || sn.nclasses != 1 || sn.nclosedjobs != 0
                || sn.nodetype.size() != 3) {
            return false;
        }
        boolean src = false, que = false, snk = false;
        for (NodeType nt : sn.nodetype) {
            src |= nt == NodeType.Source;
            que |= nt == NodeType.Queue;
            snk |= nt == NodeType.Sink;
        }
        return src && que && snk;
    }

    private static boolean hasStateDependence(NetworkStruct sn) {
        return (sn.lldscaling != null && !sn.lldscaling.isEmpty())
                || (sn.cdscaling != null && !sn.cdscaling.isEmpty())
                || (sn.jdscaling != null && !sn.jdscaling.isEmpty());
    }

    private static jline.lang.constant.ProcessType procType(NetworkStruct sn, int ist) {
        if (sn.procid == null) {
            return null;
        }
        Map<jline.lang.JobClass, jline.lang.constant.ProcessType> inner = sn.procid.get(sn.stations.get(ist));
        return inner == null ? null : inner.get(sn.jobclasses.get(0));
    }

    private static boolean isOrderOneProc(jline.util.matrix.MatrixCell proc) {
        return proc != null && proc.size() >= 2 && proc.get(0) != null
                && proc.get(0).getNumRows() == 1 && proc.get(0).getNumCols() == 1;
    }

    /**
     * True on the M^X/G/1 queue that Solver_mva_qsys_analyzer answers with
     * Qsys_mxg1 (Haverkort 1998, eq. 5.31): the single-class Source -> Queue ->
     * Sink shape whose source is a batch Poisson stream (a BMAP of order 1) and
     * whose queue is one FCFS server of infinite capacity with a non-exponential
     * service law and no state dependence. Mirrors MATLAB SolverMVA.isMxg1System.
     *
     * @param sn the network struct
     * @return whether the model is that queue
     */
    public static boolean isMxg1System(NetworkStruct sn) {
        if (!isSingleClassOpenQsys(sn)) {
            return false;
        }
        int source_ist = firstStationOfType(sn, NodeType.Source);
        int queue_ist = firstStationOfType(sn, NodeType.Queue);
        if (procType(sn, source_ist) != jline.lang.constant.ProcessType.BMAP
                || procType(sn, queue_ist) == jline.lang.constant.ProcessType.EXP) {
            return false;
        }
        jline.util.matrix.MatrixCell proc = null;
        if (sn.proc != null && sn.proc.get(sn.stations.get(source_ist)) != null) {
            proc = sn.proc.get(sn.stations.get(source_ist)).get(sn.jobclasses.get(0));
        }
        if (proc == null || proc.size() < 3 || proc.get(0).getNumRows() != 1) {
            return false;
        }
        double cap = sn.cap != null ? sn.cap.get(queue_ist) : Double.POSITIVE_INFINITY;
        boolean unbounded = !Double.isFinite(cap) || cap >= Integer.MAX_VALUE;
        return sn.nservers.get(queue_ist) == 1
                && sn.sched.get(sn.stations.get(queue_ist)) == SchedStrategy.FCFS
                && unbounded && !hasStateDependence(sn)
                && SnPatienceHandles.snPatienceHandles(sn, queue_ist, 0) == null;
    }

    /**
     * Why SolverMVA cannot solve this model's non-preemptive LCFS station under
     * METHOD, or "". Such a station is served by one arm alone, the two-station
     * LCFS/LCFS-PR recursion (Solver_mva_lcfsqn) reached under 'exact', 'mva' and
     * the default ladder. No AMVA kernel and no open closed form has an LCFS arm:
     * anywhere else the station kept a zero wait and the table was returned.
     * MVARunner and supportsModelMethod call this same predicate. Mirrors MATLAB
     * SolverMVA.supportsLcfs, rule for rule and in its order.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if supported, else the refusal reason
     */
    public static String lcfsReason(NetworkStruct sn, String method) {
        if (sn == null || sn.sched == null) {
            return "";
        }
        int lcfs = -1, lcfspr = -1, nlcfs = 0, nlcfspr = 0;
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(i));
            if (ss == SchedStrategy.LCFS) {
                lcfs = i;
                nlcfs++;
            } else if (ss == SchedStrategy.LCFSPR) {
                lcfspr = i;
                nlcfspr++;
            }
        }
        if (nlcfs == 0) {
            return "";
        }
        String base = baseMethod(method);
        if (!"default".equals(base) && !"exact".equals(base) && !"mva".equals(base)) {
            return "an LCFS station is served by the exact LCFS/LCFS-PR recursion alone, which the '"
                    + base + "' method does not reach; use 'default', 'exact' or 'mva'";
        }
        if (nlcfs != 1 || nlcfspr != 1 || sn.nstations != 2) {
            return "LCFS MVA requires exactly one LCFS and one LCFS-PR station and no other station.";
        }
        for (int r = 0; r < sn.njobs.length(); r++) {
            if (Double.isInfinite(sn.njobs.get(r))) {
                return "LCFS MVA requires a closed queueing network.";
            }
        }
        if (sn.nservers.get(lcfs) != 1 || sn.nservers.get(lcfspr) != 1) {
            return "LCFS MVA is a single-server recursion at both stations.";
        }
        if (hasStateDependence(sn)) {
            return "LCFS MVA carries no load-, class- or joint-dependent scaling.";
        }
        if ("default".equals(base) && !snHasProductForm(sn)) {
            return "the LCFS recursion is the exact one and this model has no product-form "
                    + "solution; use 'mva' to run it as an approximation";
        }
        int K = sn.nclasses;
        int[] pair = new int[]{lcfs, lcfspr};
        for (int ist : pair) {
            int isf = (int) sn.stationToStateful.get(ist);
            for (int r = 0; r < K; r++) {
                if (sn.rt.get(isf * K + r, isf * K + r) > 0) {
                    return "LCFS MVA does not support self-loops at stations.";
                }
            }
        }
        return "";
    }

    /**
     * Why SolverMVA cannot solve this model's size-based station, or "". SRPT,
     * PSJF, FB, LRPT and SETF are served by Solver_mva_qsys_sizebased_analyzer
     * alone, the M/GI/1 formulas of Wierman and Harchol-Balter for an open
     * single-station system (Source -> Queue -> Sink) with Poisson arrivals and
     * one server, claimed by shape under every method name. Anywhere else such a
     * station reached the AMVA core, which has no size-based arm and left its
     * wait at zero. MVARunner and supportsModelMethod call this same predicate.
     * Mirrors MATLAB SolverMVA.supportsSizeBased.
     *
     * @param sn     the network struct
     * @param method the requested method name (unused: the rule is the shape)
     * @return empty string if supported, else the refusal reason
     */
    public static String sizeBasedReason(NetworkStruct sn, String method) {
        if (sn == null || sn.sched == null) {
            return "";
        }
        boolean sized = false;
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(i));
            sized |= ss == SchedStrategy.SRPT || ss == SchedStrategy.PSJF || ss == SchedStrategy.FB
                    || ss == SchedStrategy.LRPT || ss == SchedStrategy.SETF;
        }
        if (!sized) {
            return "";
        }
        boolean src = false, que = false, snk = false;
        for (NodeType nt : sn.nodetype) {
            src |= nt == NodeType.Source;
            que |= nt == NodeType.Queue;
            snk |= nt == NodeType.Sink;
        }
        if (!(sn.nclosedjobs == 0 && sn.nodetype.size() == 3 && src && que && snk)) {
            return "SolverMVA serves the size-based disciplines (SRPT, PSJF, FB, LRPT, SETF) only as "
                    + "an open single-station M/G/1 system (Source -> Queue -> Sink); use SolverLDES or "
                    + "SolverJMT for this model.";
        }
        int source_ist = firstStationOfType(sn, NodeType.Source);
        int queue_ist = firstStationOfType(sn, NodeType.Queue);
        if (sn.nservers.get(queue_ist) != 1) {
            return "the size-based M/G/1 formulas are single-server ones; use SolverLDES or SolverJMT "
                    + "for a multiserver station.";
        }
        for (int r = 0; r < sn.nclasses; r++) {
            double ca2 = sn.scv.get(source_ist, r);
            if (!(Math.abs(ca2 - 1.0) < 1e-6 || Double.isNaN(ca2) || Double.isInfinite(ca2))) {
                return "the size-based M/G/1 formulas need Poisson arrivals; use SolverLDES or SolverJMT "
                        + "for a non-Poisson source.";
            }
        }
        return "";
    }

    /** Process type of station ist, class r, or null. */
    private static jline.lang.constant.ProcessType procType(NetworkStruct sn, int ist, int r) {
        if (sn.procid == null) {
            return null;
        }
        Map<jline.lang.JobClass, jline.lang.constant.ProcessType> inner = sn.procid.get(sn.stations.get(ist));
        return inner == null ? null : inner.get(sn.jobclasses.get(r));
    }

    /** True when the node types are exactly the given multiset. */
    private static boolean nodeTypesAre(NetworkStruct sn, NodeType... types) {
        if (sn.nodetype == null || sn.nodetype.size() != types.length) {
            return false;
        }
        List<NodeType> a = new ArrayList<NodeType>(sn.nodetype);
        for (NodeType t : types) {
            if (!a.remove(t)) {
                return false;
            }
        }
        return a.isEmpty();
    }

    /**
     * The finite-source closed form Solver_mva_finite_source_analyzer answers
     * under METHOD on a closed single-class model of N jobs cycling between a
     * Delay and one FCFS Queue (one visit each), or "" when there is none:
     * "mg1kk" (exponential Delay, one server with a renewal service law; under
     * 'default'/'exact' only when the service is not exponential), "ddckk"
     * (deterministic Delay and service, c servers) and "mmckk" (exponential
     * Delay and service, c servers, by name). Mirrors MATLAB
     * SolverMVA.finiteSourceVariant.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return the variant name, or ""
     */
    public static String finiteSourceVariant(NetworkStruct sn, String method) {
        return finiteSourceVariant(sn, method, null);
    }

    /**
     * As {@link #finiteSourceVariant(NetworkStruct, String)}, also handing back
     * in {@code lstOut[0]} the renewal LST of the queue's service. The LST is
     * built only when an "mg1kk" answer hinges on it, since it costs a PH fit
     * and a rank test, and the analyzer reuses it instead of building it again.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @param lstOut a one-element holder for the LST, or null; left untouched
     *               unless the LST was built
     * @return the variant name, or ""
     */
    public static String finiteSourceVariant(NetworkStruct sn, String method,
                                             java.util.function.DoubleUnaryOperator[] lstOut) {
        if (sn == null || method == null || !Arrays.asList("default", "exact", "mg1kk", "ddckk", "mmckk").contains(method)) {
            return "";
        }
        if (!(sn.nclasses == 1 && sn.nstations == 2 && sn.nclosedjobs > 0
                && nodeTypesAre(sn, NodeType.Delay, NodeType.Queue))) {
            return "";
        }
        int delay_ist = -1, queue_ist = -1;
        for (int i = 0; i < sn.nstations; i++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(i));
            if (ss == SchedStrategy.INF && delay_ist < 0) {
                delay_ist = i;
            } else if (ss == SchedStrategy.FCFS && queue_ist < 0) {
                queue_ist = i;
            }
        }
        if (delay_ist < 0 || queue_ist < 0 || hasStateDependence(sn)
                || Double.isInfinite(sn.nservers.get(queue_ist))
                || sn.cap.get(queue_ist) < sn.njobs.get(0)
                || SnPatienceHandles.snPatienceHandles(sn, queue_ist, 0) != null) {
            return "";
        }
        Matrix V = sn.visits == null ? null : sn.visits.get(0);
        if (V == null) {
            return "";
        }
        double V1 = V.get((int) sn.stationToStateful.get(delay_ist), 0);
        double V2 = V.get((int) sn.stationToStateful.get(queue_ist), 0);
        if (V1 <= 0 || V2 <= 0 || Math.abs(V1 - V2) > 1e-10 * V1) {
            return "";
        }
        jline.lang.constant.ProcessType pd = procType(sn, delay_ist, 0);
        jline.lang.constant.ProcessType pq = procType(sn, queue_ist, 0);
        boolean dexp = pd == jline.lang.constant.ProcessType.EXP;
        boolean qexp = pq == jline.lang.constant.ProcessType.EXP;
        boolean ddet = pd == jline.lang.constant.ProcessType.DET;
        boolean qdet = pq == jline.lang.constant.ProcessType.DET;
        boolean single = sn.nservers.get(queue_ist) == 1 || sn.njobs.get(0) == 1;
        java.util.function.DoubleUnaryOperator lst = null;
        if (dexp && single && ("mg1kk".equals(method)
                || (!qexp && ("default".equals(method) || "exact".equals(method))))) {
            lst = jline.api.sn.SnRenewalLst.snRenewalLst(sn, queue_ist);
            if (lst != null && lstOut != null) {
                lstOut[0] = lst;
            }
        }
        boolean renewal = lst != null;
        switch (method) {
            case "default":
            case "exact":
                if (dexp && single && !qexp && renewal) {
                    return "mg1kk";
                } else if (ddet && qdet) {
                    return "ddckk";
                }
                return "";
            case "mg1kk":
                return dexp && single && renewal ? "mg1kk" : "";
            case "ddckk":
                return ddet && qdet ? "ddckk" : "";
            case "mmckk":
                return dexp && qexp ? "mmckk" : "";
            default:
                return "";
        }
    }

    /**
     * The exact priority closed form Solver_mva_qsys_prio_analyzer answers on a
     * multiclass open Source -> Queue -> Sink model with Poisson sources, or ""
     * when there is none: "mg1.prio" (HOL, one server; Cobham), "mg1.prio.pr"
     * (FCFSPRPRIO, one server) and "mmc.prio" (HOL, c > 1 servers, exponential
     * service with a common rate for every class). Mirrors MATLAB
     * SolverMVA.qsysPrioVariant.
     *
     * @param sn the network struct
     * @return the variant name, or ""
     */
    public static String qsysPrioVariant(NetworkStruct sn) {
        if (sn == null || !(sn.nclasses > 1 && sn.nclosedjobs == 0
                && nodeTypesAre(sn, NodeType.Source, NodeType.Queue, NodeType.Sink))) {
            return "";
        }
        int queue_ist = firstStationOfType(sn, NodeType.Queue);
        int source_ist = firstStationOfType(sn, NodeType.Source);
        for (int r = 0; r < sn.nclasses; r++) {
            double ca2 = sn.scv.get(source_ist, r);
            if (!(Math.abs(ca2 - 1) < 1e-6 || !Double.isFinite(ca2))) {
                return "";
            }
        }
        double capq = sn.cap.get(queue_ist);
        if (hasStateDependence(sn) || !(Double.isInfinite(capq) || capq >= Integer.MAX_VALUE)) {
            return "";
        }
        double k = sn.nservers.get(queue_ist);
        SchedStrategy ss = sn.sched.get(sn.stations.get(queue_ist));
        if (ss == SchedStrategy.HOL) {
            if (k == 1) {
                return "mg1.prio";
            } else if (Double.isFinite(k)) {
                double mu1 = Double.NaN;
                for (int r = 0; r < sn.nclasses; r++) {
                    if (!(sn.rates.get(source_ist, r) > 0)) {
                        continue;
                    }
                    if (procType(sn, queue_ist, r) != jline.lang.constant.ProcessType.EXP) {
                        return "";
                    }
                    double mu = sn.rates.get(queue_ist, r);
                    if (Double.isNaN(mu1)) {
                        mu1 = mu;
                    } else if (!(Math.abs(mu - mu1) <= 1e-12 * mu1)) {
                        return "";
                    }
                }
                return "mmc.prio";
            }
        } else if (ss == SchedStrategy.FCFSPRPRIO && k == 1) {
            return "mg1.prio.pr";
        }
        return "";
    }

    /**
     * The open shortest-job-next system SolverMVA admits, or "" when admitted:
     * an open SJF station is served only as the M/G/1 non-preemptive SJF queue
     * (Qsys_mg1_sjf), one server fed by Poisson sources on Source -> Queue ->
     * Sink. Mirrors the open branch of MATLAB SolverMVA.supportsSjn.
     *
     * @param sn the network struct
     * @return empty string if admitted, else the refusal reason
     */
    public static String sjnOpenReason(NetworkStruct sn) {
        if (sn.nclosedjobs == 0 && nodeTypesAre(sn, NodeType.Source, NodeType.Queue, NodeType.Sink)) {
            int queue_ist = firstStationOfType(sn, NodeType.Queue);
            int source_ist = firstStationOfType(sn, NodeType.Source);
            boolean poisson = true;
            for (int r = 0; r < sn.nclasses; r++) {
                double ca2 = sn.scv.get(source_ist, r);
                poisson &= Math.abs(ca2 - 1) < 1e-6 || !Double.isFinite(ca2);
            }
            if (sn.nservers.get(queue_ist) == 1 && poisson) {
                return "";
            }
        }
        return "SolverMVA supports shortest-job-next (SJF) scheduling in closed models (a population "
                + "recursion) and in the open single-server M/G/1 system with Poisson sources "
                + "(Source -> Queue -> Sink). Use SolverLDES for this model.";
    }

    /**
     * Why SolverMVA cannot solve this model's server breakdowns under METHOD, or
     * "". A station with Queue.setBreakdown is served by one arm: the M/G/1 FCFS
     * closed form of Solver_mva_qsys_analyzer (Qsys_mg1_breakdown; Gaver 1962,
     * Avi-Itzhak and Naor 1963, Welch 1964) under 'default' or 'exact', on the
     * single-class Source -> Queue -> Sink shape with a Poisson source, one FCFS
     * server of infinite capacity, exponential failures that also strike an idle
     * server, exponential repairs and no service while down. methodFeatureSet
     * grants 'Breakdown' to those two names; this predicate keeps the shape half.
     * Mirrors MATLAB SolverMVA.supportsBreakdown.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if supported, else the refusal reason
     */
    public static String breakdownReason(NetworkStruct sn, String method) {
        if (sn == null || sn.hasbreakdown == null || sn.hasbreakdown.isEmpty()
                || sn.hasbreakdown.elementSum() == 0) {
            return "";
        }
        if (!"default".equals(method) && !"exact".equals(method)) {
            return "a station with breakdowns is solved by the M/G/1 breakdown closed form under "
                    + "method 'default' or 'exact' only, not '" + method + "'; use SolverCTMC for "
                    + "any other model";
        }
        if (!isSingleClassOpenQsys(sn)) {
            return "SolverMVA solves breakdowns only on a single-class open Source -> Queue -> Sink "
                    + "model (the M/G/1 breakdown closed form); use SolverCTMC";
        }
        int source_ist = firstStationOfType(sn, NodeType.Source);
        int queue_ist = firstStationOfType(sn, NodeType.Queue);
        Station qst = sn.stations.get(queue_ist);
        double cap = sn.cap != null ? sn.cap.get(queue_ist) : Double.POSITIVE_INFINITY;
        boolean downService = false;
        if (sn.downServiceRates != null && !sn.downServiceRates.isEmpty()) {
            for (int r = 0; r < sn.downServiceRates.getNumCols(); r++) {
                downService |= sn.downServiceRates.get(queue_ist, r) != 0;
            }
        }
        String why = "";
        if (procType(sn, source_ist) != jline.lang.constant.ProcessType.EXP) {
            why = "a Poisson source";
        } else if (sn.nservers.get(queue_ist) != 1) {
            why = "a single server";
        } else if (sn.sched.get(qst) != SchedStrategy.FCFS) {
            why = "FCFS scheduling";
        } else if (Double.isFinite(cap) && cap < Integer.MAX_VALUE) {
            why = "an infinite buffer";
        } else if (hasStateDependence(sn)) {
            why = "a load-independent server";
        } else if (SnPatienceHandles.snPatienceHandles(sn, queue_ist, 0) != null) {
            why = "no reneging";
        } else if (downService) {
            why = "no service while the server is down";
        } else if (sn.breakdownProc == null || sn.repairProc == null
                || !isOrderOneProc(sn.breakdownProc.get(qst)) || !isOrderOneProc(sn.repairProc.get(qst))) {
            why = "exponential failure and repair times";
        }
        if (!why.isEmpty()) {
            return "the M/G/1 breakdown closed form needs " + why + " at the breakdown station; "
                    + "use SolverCTMC";
        }
        return "";
    }

    /**
     * Refusal reason for MVAC, empty when the method may run.
     *
     * MVAC (Conway-de Souza e Silva-Lavenberg) is the exact chain recursion over
     * single-server fixed-rate (SSFR) queues and infinite-server centres of a
     * product-form network. Neither the server count nor product form has a
     * registry feature name, so both are structural; the scheduling restriction IS
     * nameable and lives in methodFeatureSet.
     *
     * @param sn     the network struct
     * @param method the requested method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String mvacReason(NetworkStruct sn, String method) {
        if (sn == null || !"mvac".equals(baseMethod(method))) {
            return "";
        }
        if (!snHasProductForm(sn)) {
            return "MVAC requires a product-form model.";
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(ist));
            if (ss == SchedStrategy.INF || ss == SchedStrategy.EXT) {
                continue;
            }
            // An infinite count is refused here too, as the reference does: a
            // station scheduled FCFS with infinitely many servers is not an IS
            // centre to MVAC, and infSET is built from the DISCIPLINE, not the count.
            double m = sn.nservers.get(ist);
            if (m != 1.0) {
                return "MVAC supports single-server (SSFR) queues only; use method 'exact' for "
                        + "multiserver stations.";
            }
        }
        // A pure-delay network is answered, as MATLAB solver_mvac.m does: Pfqn_mvac
        // runs on the IS centers alone (J1 = 0) and the delay rows follow from
        // Little's law.
        return "";
    }

    /**
     * Refusal reason for QNA's station update, empty when every station has an arm.
     *
     * The update has an arm for INF, PS and FCFS and none for any other discipline,
     * so a SIRO, LCFS, LCFS-PR, HOL or priority station would leave its whole row
     * of Q, U, R and T at zero and the table would be returned as a solution. The
     * registry expresses this as well (methodFeatureSet drops the disciplines from
     * QNA's envelope); this is the analyzer's half of it.
     *
     * @param sn the network struct
     * @return empty string if QNA may run, else the offending reason
     */
    public static String qnaSchedulingReason(NetworkStruct sn) {
        if (sn == null) {
            return "";
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            Station st = sn.stations.get(ist);
            if (sn.nodetype != null && sn.nodetype.get((int) sn.stationToNode.get(ist)) == NodeType.Join) {
                continue; // a Join station carries no service and is skipped below
            }
            SchedStrategy ss = sn.sched.get(st);
            if (ss == SchedStrategy.EXT || ss == SchedStrategy.INF
                    || ss == SchedStrategy.PS || ss == SchedStrategy.FCFS) {
                continue;
            }
            return "QNA decomposes every station as a GI/G/m centre and has no arm for "
                    + SchedStrategy.toText(ss) + " scheduling. Use the 'default' or 'lin' methods.";
        }
        return "";
    }

    /**
     * Why the order-independent analyzer cannot serve this model under METHOD,
     * or "" when it can or when the model has no OI/PAS station. Port of MATLAB
     * {@code SolverMVA.supportsOrderIndependent}. An order-independent (OI) or
     * pass-and-swap (PAS) station is served by the exact OI analyzer alone
     * (SolverMVAOIAnalyzer for a closed model, Solver_oi_open_analyzer for an
     * open one), which MVARunner reaches under 'default' and 'exact'. A MIXED
     * model is refused by name and pointed to SolverNC, whose closed-lattice
     * tables with the open classes summed out are a normalizing-constant
     * construction. MVARunner and supportsModelMethod call this same predicate.
     *
     * @param sn     the network structure
     * @param method the concrete method name
     * @return empty string if supported, else the refusal
     */
    public static String orderIndependentReason(NetworkStruct sn, String method) {
        boolean hasOIorPAS = false;
        for (int ist = 0; ist < sn.nstations; ist++) {
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            if (s == SchedStrategy.OI || s == SchedStrategy.PAS) {
                hasOIorPAS = true;
                break;
            }
        }
        if (!hasOIorPAS) {
            return "";
        }
        String base = baseMethod(method);
        if (!"default".equals(base) && !"exact".equals(base)) {
            return String.format("SolverMVA supports order-independent (OI) and pass-and-swap (PAS) stations only%n"
                    + "through its exact order-independent analyzer, which requires method 'default' or 'exact'%n"
                    + "(got '%s'), an empty/zero swap graph at every OI/PAS station, a closed or fully open model, and every%n"
                    + "other station to be product-form (INF, PS, LCFS-PR, SIRO, or class-independent-rate FCFS).%n"
                    + "Use SolverCTMC or SolverLDES for this model.", base);
        }
        boolean anyOpen = false;
        boolean allOpen = true;
        for (int r = 0; r < sn.njobs.getNumElements(); r++) {
            boolean open = Double.isInfinite(sn.njobs.get(r));
            anyOpen |= open;
            allOpen &= open;
        }
        if (anyOpen && !allOpen) {
            // the mixed OI route is a normalizing-constant construction
            // (closed-lattice tables with the open classes summed out), so it
            // lives in SolverNC alone
            return "the order-independent analyzer of SolverMVA serves closed and open networks; "
                    + "a mixed network with an OI station is solved exactly by SolverNC (method 'default' or 'exact').";
        }
        boolean hasRateFun = false;
        for (int ist = 0; ist < sn.nstations && !hasRateFun; ist++) {
            SchedStrategy s = sn.sched.get(sn.stations.get(ist));
            if (s != SchedStrategy.OI && s != SchedStrategy.PAS) {
                continue;
            }
            jline.lang.NodeParam np = sn.nodeparam != null
                    ? sn.nodeparam.get(sn.nodes.get((int) sn.stationToNode.get(ist))) : null;
            if (!(np instanceof jline.lang.nodeparam.QueueNodeParam)) {
                continue;
            }
            jline.lang.nodeparam.QueueNodeParam qp = (jline.lang.nodeparam.QueueNodeParam) np;
            if (qp.svcRateFun == null || qp.swapGraph == null || qp.swapGraph.isEmpty()) {
                continue;
            }
            if (qp.swapGraph.elementMaxAbs() != 0) {
                continue;
            }
            hasRateFun = true;
        }
        if (!hasRateFun || !jline.solvers.nc.handlers.Solver_nc_oi.nc_is_oi_model(sn)) {
            return "the order-independent analyzer requires a closed or fully open model, a zero swap graph and a "
                    + "service-rate function at every OI/PAS station, and every other station to be product-form "
                    + "(INF, PS, LCFS-PR, SIRO, or class-independent-rate FCFS). Use SolverCTMC or SolverLDES for this model.";
        }
        for (int c = 0; c < sn.nchains; c++) {
            if (sn.inchain.get(c).getNumElements() > 1) {
                return "the order-independent analyzer requires one class per chain (no class switching).";
            }
        }
        if (allOpen) {
            // the open route is Solver_oi_open_analyzer, shared with SolverNC; its
            // premises (no finite buffer at an OI station, ...) are the ones
            // nc_oi_refusal states
            return jline.solvers.nc.handlers.Solver_nc_oi.nc_oi_refusal(sn);
        }
        return "";
    }

    /**
     * Product-form precondition of method "exact", the same rule MVARunner
     * enforces at solve time. Order-independent and pass-and-swap stations are
     * exempt: Solver_mva_oi_analyzer is exact for them regardless of the
     * product-form test.
     *
     * @param model  the network model
     * @param method the concrete method name
     * @return empty string if the method may run, else the offending reason
     */
    public static String exactnessReason(Network model, String method) {
        if (!"exact".equals(method) || model.hasProductFormSolution()) {
            return "";
        }
        NetworkStruct s = model.getStruct(false);
        if (s.sched != null) {
            for (SchedStrategy sched : s.sched.values()) {
                if (sched == SchedStrategy.OI || sched == SchedStrategy.PAS) {
                    return "";
                }
            }
        }
        // the closed Delay + FCFS Queue cycle: M/G/1/K/K and D/D/c/K/K
        if (!finiteSourceVariant(s, method).isEmpty()) {
            return "";
        }
        // HOL M/G/1, preemptive-resume M/G/1 and HOL M/M/c (common rate)
        if (!qsysPrioVariant(s).isEmpty()) {
            return "";
        }
        return "method 'exact' requires a product-form solution; use 'mva' for "
                + "the approximation based on the exact MVA algorithm";
    }

    /**
     * MVA-specific finite-capacity gate, asked of the METHOD as well as of the
     * model. Mirrors MATLAB {@code SolverMVA.supportsFiniteCapacity}.
     *
     * <p>A Blocking-After-Service model is exempt where the finite buffers ARE
     * honoured, which is Solver_sqd alone: "sqd" names it and the default ladder
     * of Solver_mva_analyzer selects it. Every other name (the exact recursion
     * under "mva", every AMVA kernel, sum, mvac) solves the buffers away, and so
     * does "default" on a load-, class- or joint-dependent model, whose ladder
     * (Solver_mvald_analyzer) has no sqd arm. Everything else defers to the
     * shared product-form gate.
     *
     * <p>THE SECOND EXEMPTION is a single-station M/M/1/K with tail drop, which
     * the moment-based (MacGregor Smith) {@code Qsys_mg1k_loss_mgs} branch of
     * Solver_mva_qsys_analyzer answers, MVARunner reaching it by SHAPE under
     * every name. That branch is exact at scv=1 only, so "exact" is NOT exempted
     * and must refuse; every other name is.
     *
     * @param model  - the network model
     * @param sn     - the network structure
     * @param method - the concrete method name, "default" when unknown
     * @return null if the model has no binding capacity, otherwise the reason
     */
    public static String finiteCapacityReason(Network model, NetworkStruct sn, String method) {
        String m = (method == null || method.isEmpty()) ? "default" : baseMethod(method);
        boolean noScaling = (sn.lldscaling == null || sn.lldscaling.getNumElements() == 0)
                && (sn.cdscaling == null || sn.cdscaling.isEmpty())
                && (sn.jdscaling == null || sn.jdscaling.isEmpty());
        if (Solver_mva_analyzer.isBasModel(sn) && noScaling
                && ("default".equals(m) || "sqd".equals(m))) {
            return null;
        }
        // MVABLO honours BAS buffers on its own scope, which supportsModelMethod
        // has already enforced with its own refusal
        if ("mvablo".equals(m) && Solver_mvablo.scopeReason(sn) == null) {
            return null;
        }
        if ("debemva".equals(m) && Solver_debemva.scopeReason(sn) == null) {
            return null;
        }
        // Single-station M/M/1/K with tail drop is answered by the moment-based
        // (MacGregor Smith) Qsys_mg1k_loss_mgs branch of
        // Solver_mva_qsys_analyzer, exact only at scv=1. It is an approximation
        // in general, so "exact" is NOT exempted (it must refuse); every other
        // method is.
        if (!"exact".equals(m) && SnIsMm1kLoss.snIsMm1kLoss(sn)) {
            return null;
        }
        // The isolated order-independent loss queue is solved EXACTLY
        // (Qsys_oi_loss through Solver_oi_open_analyzer) under 'default' and
        // 'exact', the two names the OI route answers.
        if (("default".equals(m) || "exact".equals(m)) && SnIsOiLoss.snIsOiLoss(sn)) {
            return null;
        }
        return NetworkSolver.bindingCapacityReason(model, sn, "SolverMVA");
    }

    /**
     * The solver-level form of {@link #finiteCapacityReason(Network,
     * NetworkStruct, String)}, answered as the default method, as MATLAB
     * answers it when supportsFiniteCapacity is called with no method.
     *
     * @param model - the network model
     * @param sn    - the network structure
     * @return null if the model has no binding capacity, otherwise the reason
     */
    public static String finiteCapacityReason(Network model, NetworkStruct sn) {
        return finiteCapacityReason(model, sn, "default");
    }

    /**
     * Returns the logarithm of the normalizing constant for the aggregate state
     * probabilities
     *
     * @return the log of the normalizing constant
     */
    public ProbabilityResult getProbNormConstAggr() {
        if (this.result == null) {
            try {
                this.runAnalyzer();
            } catch (IllegalAccessException e) {
                throw new RuntimeException("Failed to run analyzer", e);
            }
        }

        MVAResult mvaResult = (MVAResult) this.result;
        if (mvaResult != null && !Double.isNaN(mvaResult.logNormConstAggr)) {
            return new ProbabilityResult(mvaResult.logNormConstAggr, true);
        } else {
            // If current method doesn't support exact calculations, try running with exact method
            SolverOptions exactOptions = this.options.copy();
            exactOptions.method = "exact";

            SolverMVA exactSolver = new SolverMVA(this.model, exactOptions);
            try {
                exactSolver.runAnalyzer();
                MVAResult exactResult = (MVAResult) exactSolver.result;
                if (exactResult != null && !Double.isNaN(exactResult.logNormConstAggr)) {
                    return new ProbabilityResult(exactResult.logNormConstAggr, true);
                }
            } catch (Exception e) {
                throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbNormConstAggr: exact method not supported for this model", e);
            }

            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getProbNormConstAggr: solver must be run first or exact method not supported");
        }
    }

    /**
     * Get marginal state probabilities for a specific station
     *
     * @param ist station index (0-based)
     * @return ProbabilityResult with probability and log probability
     */
    public ProbabilityResult getProbAggr(int ist) {
        if (ist >= this.sn.nstations) {
            throw new RuntimeException("Station number exceeds the number of stations in the model.");
        }

        if (this.result == null) {
            try {
                this.runAnalyzer();
            } catch (IllegalAccessException e) {
                throw new RuntimeException("Failed to run analyzer", e);
            }
        }

        Matrix Q = this.getAvgQLen();
        // Re-read the struct AFTER the analysis: the one captured at construction
        // predates the model's default initialization, and it is getAvgQLen that
        // triggers that initialization, so its state rows are otherwise not the
        // ones every metric above was computed for.
        this.sn = this.model.getStruct(false);
        Matrix N = this.sn.njobs;

        if (N.isFinite()) {
            switch (this.options.method) {
                case "exact": {
                    // The exact product-form marginal, a ratio of normalizing constants:
                    // Pr[n_i] = F_i(n_i) G_{-i}(N - n_i) / G(N), as getProbAggr.m takes it
                    // from solver_nc_margaggr under SolverNC's 'exact' method.
                    SolverOptions ncopt = jline.solvers.nc.SolverNC.defaultOptions();
                    ncopt.method = "exact";
                    double PnirExact = jline.solvers.nc.handlers.Solver_nc_margaggr
                            .solver_nc_margaggr(this.sn, ncopt, null).lPr.get(ist, 0);
                    ProbabilityResult exactResult = new ProbabilityResult(PnirExact);
                    exactResult.logNormalizingConstant = Math.log(PnirExact);
                    return exactResult;
                }
                default:
                    Matrix state = statefulState(ist);

                    jline.lang.state.State.StateMarginalStatistics margStats = ToMarginal.toMarginal(this.sn, ist, state, null, null, null, null, null);
                    Matrix nir = margStats.nir;

                    // Binomial approximation with mean fitted to queue-lengths
                    // Rainer Schmidt, "An approximate MVA ...", PEVA 29:245-254, 1997
                    double logPnir = 0.0;
                    for (int r = 0; r < nir.getNumCols(); r++) {
                        int nirVal = (int) nir.get(0, r);
                        int NVal = (int) N.get(r);
                        double QVal = Q.get(ist, r);

                        logPnir += logBinomial(NVal, nirVal);
                        if (QVal > 0 && NVal > 0) {
                            logPnir += nirVal * Math.log(QVal / NVal);
                            logPnir += (NVal - nirVal) * Math.log(1.0 - QVal / NVal);
                        }
                    }
                    double Pnir = Math.exp(logPnir);
                    ProbabilityResult result = new ProbabilityResult(Pnir);
                    result.logNormalizingConstant = logPnir;
                    return result;
            }
        } else {
            // Mixed or open model: the open classes' product form at this
            // station, times the closed classes' binomials.
            Matrix stateOpen = statefulState(ist);
            jline.lang.state.State.StateMarginalStatistics margStatsOpen =
                    ToMarginal.toMarginal(this.sn, ist, stateOpen, null, null, null, null, null);
            Matrix nirOpen = margStatsOpen.nir;
            double logPnir = snOpenProbTerms(this.sn, Q, this.getAvgUtil(), nirOpen, ist);
            for (int r = 0; r < this.sn.nclasses; r++) {
                if (Double.isInfinite(N.get(r))) {
                    continue;
                }
                int nirVal = (int) nirOpen.get(0, r);
                int NVal = (int) N.get(r);
                double QVal = Q.get(ist, r);
                logPnir += logBinomial(NVal, nirVal);
                if (QVal > 0 && NVal > 0) {
                    logPnir += nirVal * Math.log(QVal / NVal);
                    logPnir += (NVal - nirVal) * Math.log(1.0 - QVal / NVal);
                }
            }
            ProbabilityResult result = new ProbabilityResult(Math.exp(logPnir));
            result.logNormalizingConstant = logPnir;
            return result;
        }
    }

    /**
     * State row of the stateful node backing a station.
     *
     * @param ist station index (0-based)
     * @return the station's state row
     */
    private Matrix statefulState(int ist) {
        int statefulIndex = (int) this.sn.stationToStateful.get(ist);
        // Key the map by the node itself. Walking entrySet() and counting to
        // statefulIndex assumes the map iterates in stateful order, which a
        // HashMap does not: it returned another station's state row.
        Matrix state = this.sn.state.get(this.model.getStatefulNodes().get(statefulIndex));
        if (state == null) {
            throw new RuntimeException("Could not find state for station " + ist);
        }
        return state;
    }

    /**
     * Get joint system state probabilities
     *
     * @return ProbabilityResult with probability and log probability
     */
    public ProbabilityResult getProbSysAggr() {
        line_debug(options.verbose, "MVA: computing system aggregate probabilities");
        if (this.result == null) {
            try {
                this.runAnalyzer();
            } catch (IllegalAccessException e) {
                throw new RuntimeException("Failed to run analyzer", e);
            }
        }

        Matrix Q = this.getAvgQLen();
        // Re-read the struct AFTER the analysis: the one captured at construction
        // predates the model's default initialization, and it is getAvgQLen that
        // triggers that initialization, so its state rows are otherwise not the
        // ones every metric above was computed for.
        this.sn = this.model.getStruct(false);
        Matrix N = this.sn.njobs;

        if (N.isFinite()) {
            switch (this.options.method) {
                case "exact": {
                    // The exact product-form joint, Pr[n] = prod_i F_i(n_i) / G(N), as
                    // getProbSysAggr.m takes it from solver_nc_jointaggr under 'exact'.
                    SolverOptions ncopt = jline.solvers.nc.SolverNC.defaultOptions();
                    ncopt.method = "exact";
                    double PnExact = jline.solvers.nc.handlers.Solver_nc_jointaggr
                            .solver_nc_jointaggr(this.sn, ncopt).Pr;
                    ProbabilityResult exactJoint = new ProbabilityResult(PnExact);
                    exactJoint.logNormalizingConstant = Math.log(PnExact);
                    return exactJoint;
                }
                default:
                    // Binomial approximation with mean fitted to queue-lengths
                    // Rainer Schmidt, "An approximate MVA ...", PEVA 29:245-254, 1997
                    double logPn = 0.0;
                    for (int r = 0; r < N.length(); r++) {
                        logPn += factln((int) N.get(r));
                    }

                    for (int ist = 0; ist < this.sn.nstations; ist++) {
                        Matrix stateIst = statefulState(ist);

                        jline.lang.state.State.StateMarginalStatistics margStats = ToMarginal.toMarginal(this.sn, ist, stateIst, null, null, null, null, null);
                        Matrix nir = margStats.nir;

                        for (int r = 0; r < this.sn.nclasses; r++) {
                            int nirVal = (int) nir.get(0, r);
                            logPn -= factln(nirVal);
                            double QVal = Q.get(ist, r);
                            int NVal = (int) N.get(r);
                            if (QVal > 0 && NVal > 0) {
                                logPn += nirVal * Math.log(QVal / NVal);
                            }
                        }
                    }

                    double Pnir = Math.exp(logPn);
                    ProbabilityResult result = new ProbabilityResult(Pnir);
                    result.logNormalizingConstant = logPn;
                    return result;
            }
        } else {
            // Mixed or open model: the closed classes' multinomial over the
            // stations, plus each station's open-class product form.
            Matrix U = this.getAvgUtil();
            double logPn = 0.0;
            for (int r = 0; r < N.length(); r++) {
                if (!Double.isInfinite(N.get(r))) {
                    logPn += factln((int) N.get(r));
                }
            }
            for (int ist = 0; ist < this.sn.nstations; ist++) {
                jline.lang.state.State.StateMarginalStatistics margStats =
                        ToMarginal.toMarginal(this.sn, ist, statefulState(ist), null, null, null, null, null);
                Matrix nir = margStats.nir;
                logPn += snOpenProbTerms(this.sn, Q, U, nir, ist);
                for (int r = 0; r < this.sn.nclasses; r++) {
                    if (Double.isInfinite(N.get(r))) {
                        continue;
                    }
                    int nirVal = (int) nir.get(0, r);
                    logPn -= factln(nirVal);
                    if (Q.get(ist, r) > 0 && N.get(r) > 0) {
                        logPn += nirVal * Math.log(Q.get(ist, r) / N.get(r));
                    }
                }
            }
            ProbabilityResult result = new ProbabilityResult(Math.exp(logPn));
            result.logNormalizingConstant = logPn;
            return result;
        }
    }

    /**
     * Get marginalized state probabilities for a specific station and job class
     *
     * @param ist station index (0-based)
     * @param jobclass job class index (0-based)
     * @return ProbabilityResult with marginalized state probabilities
     */
    public ProbabilityResult getProbMarg(int ist, int jobclass) {
        if (ist >= this.sn.nstations) {
            throw new RuntimeException("Station number exceeds the number of stations in the model.");
        }
        if (jobclass >= this.sn.nclasses) {
            throw new RuntimeException("Job class index exceeds the number of classes in the model.");
        }

        if (this.result == null) {
            try {
                this.runAnalyzer();
            } catch (IllegalAccessException e) {
                throw new RuntimeException("Failed to run analyzer", e);
            }
        }

        Matrix N = this.sn.njobs;

        if (N.isFinite()) {
            switch (this.options.method) {
                case "exact":
                    // MATLAB SolverMVA.getProbMarg 'exact' branch: MVALDMX needs single-server
                    // stations, and the marginal it returns is the binomial of the exact mean
                    // queue length (the pfqn_mvaldmx call in MATLAB discards its probability
                    // output, so only its precondition carries over).
                    for (int i = 0; i < this.sn.nstations; i++) {
                        if (this.sn.nservers.get(i) != 1) {
                            throw new LineUnsupportedException(ErrorId.unsupported("MultiServer"), "MVALDMX exact marginalized probabilities require single-server stations.");
                        }
                    }
                    Matrix Qex = this.getAvgQLen();
                    double qEx = Qex.get(ist, jobclass);
                    int nEx = (int) N.get(jobclass);
                    Matrix PmargEx = new Matrix(1, nEx + 1);
                    for (int k = 0; k <= nEx; k++) {
                        double logPk = logBinomial(nEx, k) + k * Math.log(qEx / nEx) + (nEx - k) * Math.log(1 - qEx / nEx);
                        PmargEx.set(0, k, Math.exp(logPk));
                    }
                    return new ProbabilityResult(PmargEx);
                default:
                    // Use binomial approximation for marginalized probabilities 
                    // Similar to getProbAggr but for a single class
                    Matrix Q = this.getAvgQLen();
                    double qVal = Q.get(ist, jobclass);
                    int nVal = (int) N.get(jobclass);

                    // Create probability vector for this class at this station
                    Matrix Pmarg = new Matrix(1, nVal + 1);
                    for (int k = 0; k <= nVal; k++) {
                        // Binomial probability with mean qVal
                        // Rainer Schmidt, "An approximate MVA ...", PEVA 29:245-254, 1997
                        double logPk = logBinomial(nVal, k) + k * Math.log(qVal / nVal) + (nVal - k) * Math.log(1 - qVal / nVal);
                        Pmarg.set(0, k, Math.exp(logPk));
                    }

                    ProbabilityResult result = new ProbabilityResult(Pmarg);
                    return result;
            }
        } else {
            return getProbMargOpen(ist, jobclass, null);
        }
    }

    /**
     * Marginal queue-length distribution of one open class at a station, as in the
     * open branch of MATLAB SolverMVA.getProbMarg: a Poisson law at an infinite-server
     * station, and at a queue the geometric-like multiclass product form
     * P(n_r = k) = (1-rho) rho_r^k / (1-rho+rho_r)^(k+1), with rho the station
     * utilization and rho_r that of class r. A Source has no distribution.
     *
     * @param ist     station index (0-based)
     * @param jobclass job class index (0-based)
     * @param states  the queue lengths n to evaluate, or null for 0..n_max chosen from the tail
     * @return the probabilities, one per queried n
     */
    private ProbabilityResult getProbMargOpen(int ist, int jobclass, Matrix states) {
        Matrix U = this.getAvgUtil();
        Matrix Q = this.getAvgQLen();
        SchedStrategy sched = this.sn.sched.get(this.sn.stations.get(ist));
        double[] ns;
        double[] P;
        if (sched == SchedStrategy.INF) {
            double lambdaMean = Q.get(ist, jobclass);
            if (states == null || states.isEmpty()) {
                int nMax = (int) Math.max(1, Math.ceil(lambdaMean + 5 * Math.sqrt(Math.max(lambdaMean, 1))));
                ns = new double[nMax + 1];
                for (int n = 0; n <= nMax; n++) ns[n] = n;
            } else {
                ns = states.toArray1D();
            }
            P = new double[ns.length];
            for (int idx = 0; idx < ns.length; idx++) {
                int n = (int) ns[idx];
                double logP;
                if (lambdaMean > 0) {
                    logP = n * Math.log(lambdaMean) - lambdaMean - factln(n);
                } else {
                    logP = (n == 0) ? 0.0 : Double.NEGATIVE_INFINITY;
                }
                P[idx] = Math.exp(logP);
            }
        } else if (sched != SchedStrategy.EXT) {
            double rhoR = U.get(ist, jobclass);
            double rhoSum = 0;
            for (int r = 0; r < this.sn.nclasses; r++) {
                double u = U.get(ist, r);
                if (!Double.isNaN(u)) rhoSum += u;
            }
            double rhoTotal = Math.min(rhoSum, 1 - GlobalConstants.FineTol);
            if (states == null || states.isEmpty()) {
                int nMax;
                if (rhoR > 0 && rhoTotal < 1) {
                    double denom = 1 - rhoTotal + rhoR;
                    double ratio = rhoR / denom;
                    if (ratio > 0 && ratio < 1) {
                        nMax = (int) Math.max(1, Math.ceil(-Math.log(1e-10) / (-Math.log(ratio))));
                    } else {
                        nMax = 0;
                    }
                    nMax = Math.min(nMax, 1000);
                } else {
                    nMax = 0;
                }
                ns = new double[nMax + 1];
                for (int n = 0; n <= nMax; n++) ns[n] = n;
            } else {
                ns = states.toArray1D();
            }
            P = new double[ns.length];
            if (rhoTotal < 1 - GlobalConstants.FineTol) {
                double denom = 1 - rhoTotal + rhoR;
                for (int idx = 0; idx < ns.length; idx++) {
                    int n = (int) ns[idx];
                    double logP;
                    if (rhoR > 0) {
                        logP = Math.log(1 - rhoTotal) + n * Math.log(rhoR) - (n + 1) * Math.log(denom);
                    } else if (n == 0) {
                        logP = Math.log(1 - rhoTotal) - Math.log(denom);
                    } else {
                        logP = Double.NEGATIVE_INFINITY;
                    }
                    P[idx] = Math.exp(logP);
                }
            }
        } else {
            // Source/External node: no probability distribution
            P = new double[] { 1.0 };
        }
        Matrix Pmarg = new Matrix(1, P.length);
        for (int i = 0; i < P.length; i++) {
            Pmarg.set(0, i, P[i]);
        }
        return new ProbabilityResult(Pmarg);
    }

    /**
     * Get marginalized state probabilities for a specific station and job class with state filter
     *
     * @param ist station index (0-based)
     * @param jobclass job class index (0-based)
     * @param state_m marginalized state vector to query (optional, null for all states)
     * @return ProbabilityResult with marginalized state probabilities
     */
    public ProbabilityResult getProbMarg(int ist, int jobclass, Matrix state_m) {
        if (!this.sn.njobs.isFinite() && state_m != null && !state_m.isEmpty()) {
            // Open classes: state_m lists the queue lengths n to evaluate (MATLAB
            // evaluates the closed form at them), not indices into a precomputed vector.
            if (ist >= this.sn.nstations) {
                throw new RuntimeException("Station number exceeds the number of stations in the model.");
            }
            if (jobclass >= this.sn.nclasses) {
                throw new RuntimeException("Job class index exceeds the number of classes in the model.");
            }
            if (this.result == null) {
                try {
                    this.runAnalyzer();
                } catch (IllegalAccessException e) {
                    throw new RuntimeException("Failed to run analyzer", e);
                }
            }
            return getProbMargOpen(ist, jobclass, state_m);
        }
        ProbabilityResult result = getProbMarg(ist, jobclass);

        if (state_m != null && !state_m.isEmpty()) {
            // Filter results based on state_m
            Matrix filteredProb = new Matrix(1, state_m.length());
            for (int i = 0; i < state_m.length(); i++) {
                int stateIndex = (int) state_m.get(i);
                if (stateIndex < result.probability.getNumCols()) {
                    filteredProb.set(0, i, result.probability.get(0, stateIndex));
                }
            }
            return new ProbabilityResult(filteredProb);
        }

        return result;
    }

    /**
     * List all valid solution methods supported by this solver
     *
     * @return array of valid method names
     */
    public String[] listValidMethods() {
        // The names and their order are SolverMVA's row of the method registry
        // (doc/line-methods.json, MethodRegistry); this only drops the names the
        // model cannot run.
        List<String> allMethods = new ArrayList<String>(MethodRegistry.methods("MVA"));
        Set<String> drop = new HashSet<String>();

        int nInfSqni = 0;
        for (Station st : this.sn.stations) {
            if (this.sn.sched.get(st) == SchedStrategy.INF) nInfSqni++;
        }
        if (this.sn.nstations != 2 || nInfSqni != 1) {
            drop.add("sqni");
        }

        if (hasMultiServerStations()) {
            drop.addAll(Arrays.asList("aql", "amva.aql", "qsa", "amva.qsa", "tay", "amva.tay", "sqni"));
        }

        if (!snIsOpenModel(this.sn)) {
            drop.addAll(Arrays.asList("qna", "rqna", "rqt"));
        }

        boolean anyOpen = false;
        for (int i = 0; i < this.sn.njobs.getNumCols(); i++) {
            if (Double.isInfinite(this.sn.njobs.get(i))) { anyOpen = true; break; }
        }
        if (anyOpen) {
            drop.add("mvac");
        }

        if (!(!anyOpen && snHasSjn(this.sn))) {
            drop.addAll(Arrays.asList("sjn.mva", "sjn.amva"));
        }

        if (!Solver_mva_analyzer.isBasModel(this.sn)) {
            drop.add("sqd");
        }
        // MVABLO: offered on a BAS model inside its scope (Solver_mvablo.scopeReason)
        if (!Solver_mva_analyzer.isBasModel(this.sn) || Solver_mvablo.scopeReason(this.sn) != null) {
            drop.add("mvablo");
        }
        // debeMVA: offered on a BAS model inside its scope (Solver_debemva.scopeReason)
        if (!Solver_mva_analyzer.isBasModel(this.sn) || Solver_debemva.scopeReason(this.sn) != null) {
            drop.add("debemva");
        }
        // OQNRC: offered on an open model inside one finite capacity region (Solver_oqnrc.scopeReason)
        if (Solver_oqnrc.scopeReason(this.sn) != null) {
            drop.add("oqnrc");
        }

        if (snIsOpenModel(this.sn) || snHasClassdepRouting(this.sn)) {
            drop.addAll(Arrays.asList("marie", "amva.marie"));
        }

        if (!Solver_mapqn.mapqnReason(this.sn).isEmpty()) {
            drop.add("amva.mapqn");
        }

        if (!hasPrsPrioStation()) {
            drop.addAll(Arrays.asList("priomva", "amva.priomva"));
        }

        List<String> qsys = Arrays.asList(
                "mm1", "mmk", "mg1", "mgi1", "gm1", "gig1", "gim1", "gimc", "gig1.kingman",
                "gigk", "gigk.kingman_approx",
                "gig1.gelenbe", "gig1.heyman", "gig1.kimura", "gig1.allen",
                "gig1.kobayashi", "gig1.klb", "gig1.marchal",
                "gigk.whitt", "qed", "gig1.extremal", "gigk.diffusion");
        if (!(snIsOpenModel(this.sn) && this.sn.nstations == 2 && this.sn.nclasses == 1)) {
            drop.addAll(qsys);
            drop.addAll(Arrays.asList("erlanga", "mgisrgi"));
        } else {
            int qiList = queueStationIndex(this.sn);
            if (!(qiList >= 0 && SnPatienceHandles.snPatienceHandles(this.sn, qiList, 0) != null)) {
                drop.addAll(Arrays.asList("erlanga", "mgisrgi"));
            } else if (!erlangaPatienceReason(this.sn).isEmpty()) {
                drop.add("erlanga"); // Erlang A needs an exponential patience
            }
        }
        // finite-source closed forms: offered only on the Delay + FCFS Queue
        // cycle whose laws they read (finiteSourceVariant)
        for (String fs : new String[]{"mg1kk", "ddckk", "mmckk"}) {
            if (finiteSourceVariant(this.sn, fs).isEmpty()) {
                drop.add(fs);
            }
        }

        allMethods.removeAll(drop);
        return allMethods.toArray(new String[0]);
    }

    /**
     * Check whether any station schedules by preemptive-resume priority.
     *
     * @return true if some station is FCFSPRPRIO
     */
    private boolean hasPrsPrioStation() {
        if (this.sn == null || this.sn.sched == null) {
            return false;
        }
        for (SchedStrategy ss : this.sn.sched.values()) {
            if (ss == SchedStrategy.FCFSPRPRIO) {
                return true;
            }
        }
        return false;
    }

    /**
     * Check if the network has multi-server stations
     *
     * @return true if any station has more than one server
     */
    private boolean hasMultiServerStations() {
        if (this.sn == null || this.sn.nservers == null) {
            return false;
        }
        
        for (int ist = 0; ist < this.sn.nstations; ist++) {
            // Finite servers only. A delay station carries nservers = Inf, and
            // Inf > 1, so an unmasked test called EVERY model with a delay
            // multiserver and silently withheld aql/qsa/tay (and their amva.
            // aliases) from listValidMethods, six methods that run there. The
            // reference masks: sn_has_multi_server.m is
            // any(sn.nservers(isfinite(sn.nservers)) > 1), and the C++
            // has_multi_server() and Python both do the same.
            if (Double.isFinite(this.sn.nservers.get(ist)) && this.sn.nservers.get(ist) > 1) {
                return true;
            }
        }

        return false;
    }

    /**
     * Solves through a model transformation, with MVA as its own inner solve.
     *
     * <p>The inner options carry {@code transform='none'} and a raised depth, so
     * a transformed submodel cannot re-enter the driver.
     */
    private void runTransformAnalyzer() {
        long T0 = System.nanoTime();
        String methodName = jline.solvers.tr.TransformSolve.requested(options);
        SolverOptions sub = options.copy();
        sub.config.put("transform", methodName);
        jline.solvers.tr.TransformSolve.Result tr = jline.solvers.tr.TransformSolve.run(
                this.model, this.sn, sub, new jline.solvers.tr.TransformSolve.InnerSolve() {
                    @Override
                    public jline.solvers.tr.TransformSolve.Inner solve(jline.lang.Network submodel,
                                                                       SolverOptions opts) {
                        SolverMVA inner = new SolverMVA(submodel, opts);
                        try {
                            inner.runAnalyzer();
                        } catch (Exception e) {
                            throw new RuntimeException(e);
                        }
                        return new jline.solvers.tr.TransformSolve.Inner(
                                inner.getAvgQLen(), inner.getAvgUtil(), inner.getAvgRespT(),
                                inner.getAvgTput(), inner.getAvgSysTput(), Double.NaN,
                                inner.result == null ? "" : inner.result.method);
                    }
                });

        double runtime = (System.nanoTime() - T0) / 1000000000.0;
        String reported = options.method + "/" + tr.method;
        jline.solvers.AvgHandle TH = getAvgTputHandles();
        Matrix AN = jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput(sn, tr.T, TH);
        this.setAvgResults(tr.Q, tr.U, tr.R, tr.T, AN, new Matrix(0, 0),
                tr.C, tr.X, runtime, reported, tr.iter);
    }
}

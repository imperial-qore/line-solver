/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.ag;

import jline.solvers.MethodRegistry;

import jline.io.LineUnsupportedException;
import jline.io.ErrorId;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import jline.GlobalConstants;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.FeatureSet;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SolverType;
import jline.lang.nodes.Source;
import jline.lang.nodes.Station;
import jline.solvers.NetworkSolver;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.solvers.ag.analyzers.Solver_ag_analyzer;
import jline.util.matrix.Matrix;

import jline.solvers.AvgHandle;
import jline.solvers.SolverResult;
import jline.solvers.NetworkAvgTable;
import jline.lang.lal.Composition;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.solvers.ag.lal.LalAGResult;
import jline.solvers.ag.lal.LalGrouped;
import jline.solvers.ag.lal.LalMeanField;
import jline.solvers.ag.lal.LalRcat;
import jline.lang.lal.LalCtmc;
import java.util.LinkedHashMap;
import static jline.io.InputOutput.line_warning_always;

import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.api.sn.SnGetResidTFromRespT.snGetResidTFromRespT;
import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Agent-based (RCAT) solver.
 *
 * <p>Solves a network by the Reversed Compound Agent Theorem: every
 * (station, class) pair becomes an isolated agent, and the agents are coupled
 * ONLY through the reversed rates of the synchronizing actions. Agent k carries
 *
 * <pre>Q_k(x) = L_k + sum_{c passive at k} x_c Pb_c</pre>
 *
 * and publishes, for every action it is active on, a scalar read off its own
 * stationary vector. The fixed point over that scalar vector is the whole
 * analysis.</p>
 *
 * <p>Because the coupling is that thin, the sweep parallelises exactly rather
 * than approximately: see {@link AgExec} for the {@code threads} and
 * {@code cluster} execution backends and why they walk the same iterates as the
 * serial loop.</p>
 *
 * <p>Methods: {@code inap}, {@code inaprc}, {@code inapinf}, and the vestigial
 * {@code exact} alias which warns and falls back to {@code inap}. Per Marin,
 * Rota Bulo and Balsamo, "A Numerical Algorithm for the Decomposition of
 * Cooperating Structured Markov Processes", MASCOTS 2012.</p>
 *
 * <p>These are the only algorithms in LINE that read {@code sn.issignal}, so the
 * G-network feature names belong here and to no other solver.</p>
 */
public class SolverAG extends NetworkSolver {

    /** SolverAG's row of the method registry (doc/line-methods.json, MethodRegistry). */
    private static final String[] RCAT_METHODS = MethodRegistry.methods("AG").toArray(new String[0]);

    /**
     * Registry rows dispatched only by the finite LAL Composition branch; a
     * Network is never offered them (Python {@code _LAL_ONLY_METHODS}).
     */
    private static final List<String> LAL_ONLY_METHODS =
            java.util.Collections.unmodifiableList(Arrays.asList("ctmc", "rcat", "meanfield", "grouped"));

    public SolverAG(Network model) {
        super(model, "SolverAG", new AGOptions());
        this.result = new AGResult();
    }

    public SolverAG(Network model, String method) {
        super(model, "SolverAG", defaultOptions().method(method));
        this.result = new AGResult();
    }

    public SolverAG(Network model, Object... varargin) {
        this(model, defaultOptions());
        Solver.parseOptions(this.options, varargin);
        this.result = new AGResult();
    }

    public SolverAG(Network model, SolverOptions options) {
        super(model, "SolverAG", options);
        this.result = new AGResult();
    }

    // ------------------------------------------------------------------
    // Finite LAL compositions (Python solver_ag LAL paths)
    // ------------------------------------------------------------------

    /** The methods a finite LAL composition accepts, in registry order. */
    private static final List<String> LAL_METHODS;

    static {
        List<String> allowed = Arrays.asList("default", "inap", "inaprc", "ctmc", "rcat", "meanfield", "grouped");
        LAL_METHODS = java.util.Collections.unmodifiableList(new ArrayList<String>(allowed));
    }

    /** The composition under analysis, or null when solving a Network. */
    private Composition lalComposition;
    private LalAGResult lalResult;
    private String lalSignature;
    /** Python option {@code groups}: a list of lists (or arrays) of agent names. */
    private Object lalGroups;
    /** Python option {@code group_max_states}; validated by the grouped partition. */
    private Object groupMaxStates = Integer.valueOf(256);
    /** Python option {@code lal_ctmc_max_states}; null means unlimited. */
    private Integer lalCtmcMaxStates = Integer.valueOf(1000);

    /**
     * Solve a finite LAL composition. {@code args} are key-value pairs with the
     * Python option names: {@code method}, {@code tol}, {@code max_iter},
     * {@code groups}, {@code group_max_states}, {@code lal_ctmc_max_states},
     * {@code verbose}, {@code timeout} and {@code lang}. An unknown key is
     * refused. Results are read with {@link #getLALAvgTable()} and
     * {@link #getActTable()}.
     */
    public SolverAG(Composition model, Object... args) {
        super((Network) null, "SolverAG", defaultOptions());
        if (model == null) {
            throw new IllegalArgumentException("SolverAG requires a Network or a LAL Composition.");
        }
        this.lalComposition = model;
        this.result = new AGResult();
        if (args.length == 1 && args[0] instanceof String) {
            this.options.method = (String) args[0];
            return;
        }
        if (args.length % 2 != 0) {
            throw new IllegalArgumentException("SolverAG LAL options must be key-value pairs.");
        }
        for (int i = 0; i < args.length; i += 2) {
            if (!(args[i] instanceof String)) {
                throw new IllegalArgumentException("SolverAG LAL option names must be strings.");
            }
            setLALOption((String) args[i], args[i + 1]);
        }
    }

    private void setLALOption(String key, Object value) {
        if ("method".equals(key)) {
            this.options.method = (String) value;
        } else if ("tol".equals(key)) {
            this.options.iter_tol = ((Number) value).doubleValue();
        } else if ("max_iter".equals(key)) {
            this.options.iter_max = ((Number) value).intValue();
        } else if ("groups".equals(key)) {
            this.lalGroups = value;
        } else if ("group_max_states".equals(key)) {
            this.groupMaxStates = value;
        } else if ("lal_ctmc_max_states".equals(key)) {
            if (value != null && (!(value instanceof Integer) || (Integer) value <= 0)) {
                throw new IllegalArgumentException("lal_ctmc_max_states must be null or a positive integer");
            }
            this.lalCtmcMaxStates = (Integer) value;
        } else if ("verbose".equals(key)) {
            if (value instanceof Boolean) {
                this.options.verbose((Boolean) value);
            } else {
                this.options.verbose = (jline.VerboseLevel) value;
            }
        } else if ("timeout".equals(key)) {
            this.options.timeout = ((Number) value).doubleValue();
        } else if ("lang".equals(key)) {
            this.options.lang = (String) value;
        } else {
            throw new IllegalArgumentException("Unknown SolverAG LAL option '" + key + "'.");
        }
    }

    /** Python option {@code groups} for method 'grouped'. */
    public SolverAG setGroups(Object groups) {
        this.lalGroups = groups;
        return this;
    }

    public Object getGroups() {
        return lalGroups;
    }

    /** Python option {@code group_max_states}. */
    public SolverAG setGroupMaxStates(int maxStates) {
        this.groupMaxStates = Integer.valueOf(maxStates);
        return this;
    }

    /** Python option {@code lal_ctmc_max_states}; null means unlimited. */
    public SolverAG setLALCtmcMaxStates(Integer maxStates) {
        setLALOption("lal_ctmc_max_states", maxStates);
        return this;
    }

    /** Methods available for a finite LAL Composition (Python {@code listLALMethods}). */
    public static List<String> listLALMethods() {
        return new ArrayList<String>(LAL_METHODS);
    }

    /** True when this solver analyses a LAL composition rather than a Network. */
    public boolean isLALComposition() {
        return lalComposition != null;
    }

    private String lalSignatureNow() {
        SolverOptions o = this.options;
        return lalComposition.getModel().signature() + "|" + Boolean.TRUE.equals(lalComposition.getSourceTruncated())
                + "|" + o.method + "|" + o.iter_tol + "|" + o.iter_max + "|" + groupsRepr(lalGroups) + "|"
                + groupMaxStates + "|" + lalCtmcMaxStates + "|" + o.lang;
    }

    private static String groupsRepr(Object groups) {
        if (groups instanceof Object[]) {
            StringBuilder sb = new StringBuilder("[");
            for (Object g : (Object[]) groups) sb.append(groupsRepr(g)).append(',');
            return sb.append(']').toString();
        }
        return String.valueOf(groups);
    }

    private String lalSupportsModelMethod(String method) {
        if (!LAL_METHODS.contains(method)) {
            StringBuilder sb = new StringBuilder();
            for (int i = 0; i < LAL_METHODS.size(); i++) {
                if (i > 0) sb.append(", ");
                sb.append(LAL_METHODS.get(i));
            }
            return "Finite LAL compositions support " + sb + "; other RCAT methods are not implemented.";
        }
        LalModel snapshot = lalComposition.getModel();
        try {
            LalCore.validateModel(snapshot);
        } catch (IllegalArgumentException | LineUnsupportedException exc) {
            return exc.getMessage();
        }
        java.util.SortedSet<String> features = LalCore.modelFeatures(snapshot);
        if (!features.isEmpty() && !"default".equals(method) && !"ctmc".equals(method)) {
            // the RCAT, mean-field and grouped paths read the timed finite
            // kernel; the exact CTMC path interprets every extension
            return "SolverAG method " + method + " supports timed hand-declared agents only; the composition uses "
                    + LalCore.joinFeatures(features) + " actions (use ctmc).";
        }
        if (!features.isEmpty() && "default".equals(method)) {
            return "";
        }
        if ("inap".equals(method) || "inaprc".equals(method) || "rcat".equals(method)) {
            String reason = LalRcat.structuralSupport(snapshot, method);
            if (reason == null && "rcat".equals(method)) {
                reason = LalRcat.certificateSupport(snapshot);
            }
            return reason == null ? "" : reason;
        }
        if ("grouped".equals(method)) {
            try {
                LalGrouped.groupPartition(snapshot, lalGroups, groupMaxStates);
            } catch (IllegalArgumentException exc) {
                return exc.getMessage();
            }
        }
        return "";
    }

    private void lalRunAnalyzer() {
        if (this.options.lang != null && !"java".equals(this.options.lang)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Language"),
                    "SolverAG LAL compositions currently require lang=\"java\".");
        }
        String method = this.options.method;
        String reason = lalSupportsModelMethod(method);
        if (!reason.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), reason);
        }
        String signature = lalSignatureNow();
        double tol = this.options.iter_tol;
        int maxIter = this.options.iter_max;
        String fallbackReason = null;
        LalAGResult res = null;
        if ("default".equals(method) || "ctmc".equals(method)) {
            try {
                res = LalAGResult.fromCtmc(LalCtmc.solveComposition(lalComposition,
                        lalCtmcMaxStates == null ? null : Long.valueOf(lalCtmcMaxStates)));
            } catch (LineUnsupportedException exc) {
                if (!"default".equals(method) || !"LINE:unsupported:StateSpace".equals(exc.getIdentifier())) {
                    throw exc;
                }
                if (!LalCore.modelFeatures(lalComposition.getModel()).isEmpty()) {
                    throw exc;   // no approximate method reads the extended actions
                }
                fallbackReason = exc.getMessage();
                method = lalSupportsModelMethod("inaprc").isEmpty() ? "inaprc" : "meanfield";
            }
        }
        if ("inap".equals(method) || "inaprc".equals(method) || "rcat".equals(method)) {
            try {
                res = LalRcat.solveComposition(lalComposition, tol, maxIter, "rcat".equals(method) ? "inaprc" : method);
            } catch (LineUnsupportedException exc) {
                if (fallbackReason == null) throw exc;
                throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                        fallbackReason + " AG decomposition also refused the model: " + exc.getMessage(), exc);
            }
            if (!res.converged) {
                line_warning_always(mfilename(new Object() {
                }), "SolverAG LAL " + method + " did not converge within the iteration limit.");
            }
            if ("rcat".equals(method) || fallbackReason != null) {
                String why = LalRcat.certifyResult(lalComposition, res, tol);
                if ("rcat".equals(method) && why != null) {
                    throw new LineUnsupportedException(ErrorId.unsupported("ProductForm"),
                            "RCAT product form could not be certified: " + why);
                }
                if (fallbackReason != null && why != null) {
                    res.diagnostics.put("certificate_reason", why);
                }
            }
        }
        if ("meanfield".equals(method)) {
            try {
                res = LalMeanField.solveComposition(lalComposition, tol, maxIter);
            } catch (LineUnsupportedException exc) {
                if (fallbackReason == null) throw exc;
                throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"),
                        fallbackReason + " Mean-field decomposition also refused the model: " + exc.getMessage(), exc);
            }
            if (!res.converged) {
                line_warning_always(mfilename(new Object() {
                }), "SolverAG LAL meanfield did not converge within the iteration limit.");
            }
        }
        if ("grouped".equals(method)) {
            res = LalGrouped.solveComposition(lalComposition, lalGroups, (Integer) groupMaxStates, tol, maxIter);
            if (!res.converged) {
                line_warning_always(mfilename(new Object() {
                }), "SolverAG LAL grouped did not converge within the iteration limit.");
            }
        }
        // A flattened LINE import with an explicit cutoff represents that
        // finite truncation, not the original unbounded network.
        res.truncated = Boolean.TRUE.equals(lalComposition.getSourceTruncated());
        if (res.truncated && res.exact) {
            res.exact = false;
            res.stateTable.setAttr("exact", false);
            res.actionTable.setAttr("exact", false);
        }
        if ("ctmc".equals(method) || ("default".equals(method) && fallbackReason == null)) {
            res.exact = !res.truncated;
            res.stateTable.setAttr("exact", res.exact);
            res.actionTable.setAttr("exact", res.exact);
        }
        res.fallbackReason = fallbackReason;
        for (LalTable t : new LalTable[]{res.stateTable, res.actionTable}) {
            t.setAttr("truncated", res.truncated);
            t.setAttr("fallback_reason", fallbackReason);
        }
        this.lalResult = res;
        this.lalSignature = signature;
    }

    /**
     * Drop the cached results, including the cached LAL result, so the next getter re-solves
     * (Python {@code SolverAG.reset}).
     */
    @Override
    public void reset() {
        super.reset();
        this.lalResult = null;
        this.lalSignature = null;
    }

    private void ensureLALResults() {
        if (lalResult == null || !lalSignatureNow().equals(lalSignature)) {
            runAnalyzer();
        }
    }

    private void requireComposition(String what) {
        if (lalComposition == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"), what);
        }
    }

    /**
     * Agent state probabilities of a finite LAL composition, columns
     * Agent/State/Probability (Python {@code getAvgTable} on a Composition).
     * The table attributes carry the provenance: method, exact, converged,
     * truncated, fallback_reason and the method's residuals.
     */
    public LalTable getLALAvgTable() {
        requireComposition("getLALAvgTable requires a finite LAL composition.");
        ensureLALResults();
        return lalResult.stateTable.copy();
    }

    /** Steady-state labelled event rates, columns Action/Throughput (Python {@code getActTable}). */
    public LalTable getActTable() {
        requireComposition("getActTable requires a finite LAL composition.");
        ensureLALResults();
        return lalResult.actionTable.copy();
    }

    /** Throughput of one LAL action, named as in {@code SolverCTMC.getAvgAct}. */
    public double getAvgAct(Object... action) {
        return jline.lang.lal.LalTables.actValue(lalComposition, getActTable(), null, action);
    }

    /** Throughput of a Petri-net mode action {@code (transition, ENABLE|FIRE, mode)}. */
    public double getAvgActMode(Object node, jline.lang.constant.EventType event, String mode) {
        return jline.lang.lal.LalTables.actValue(lalComposition, getActTable(), mode, node, event);
    }

    /** Throughputs of several actions, each a name or an {@code Object[]} of {@link #getAvgAct} arguments. */
    public java.util.List<Double> getActAvg(java.util.List<?> actions) {
        return jline.lang.lal.LalTables.actValues(lalComposition, getActTable(), actions);
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code getActT}). */
    public LalTable getActT() {
        return getActTable();
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code actT}). */
    public LalTable actT() {
        return getActTable();
    }

    /** Alias of {@link #getActTable()} (MATLAB and Python {@code getActionTable}). */
    public LalTable getActionTable() {
        return getActTable();
    }

    /** The LAL result container, solving first if needed (Python {@code getAGResult} on a Composition). */
    public LalAGResult getLALResult() {
        requireComposition("getLALResult requires a finite LAL composition; use getAGResult for a Network.");
        ensureLALResults();
        return lalResult;
    }

    /** Python {@code getAGDiagnostics()}. */
    public Map<String, Object> getAGDiagnostics() {
        return getAGDiagnostics(false, null);
    }

    /**
     * Diagnostics of the LAL solution, optionally compared against the finite
     * CTMC (Python {@code getAGDiagnostics(compare_ctmc=, max_states=)}).
     * {@code maxStates == null} bounds the comparison CTMC only by the dense
     * storage limit of the LAL CTMC path.
     */
    public Map<String, Object> getAGDiagnostics(boolean compareCtmc, Integer maxStates) {
        requireComposition("getAGDiagnostics currently requires a LAL composition.");
        ensureLALResults();
        Map<String, Object> diagnostics;
        if (lalResult.diagnostics != null) {
            diagnostics = new LinkedHashMap<String, Object>(lalResult.diagnostics);
        } else {
            diagnostics = new LinkedHashMap<String, Object>();
            diagnostics.put("product_form_certified", false);
            diagnostics.put("certificate_reason", "The selected method is finite CTMC analysis.");
        }
        if (compareCtmc) {
            List<String> decompositions = Arrays.asList("inap", "inaprc", "rcat", "meanfield", "grouped");
            if (!decompositions.contains(lalResult.method)) {
                throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                        "CTMC comparison requires an AG decomposition result.");
            }
            diagnostics.put("ctmc_comparison", LalRcat.compareWithCtmc(lalComposition, lalResult, maxStates));
        }
        return diagnostics;
    }

    /**
     * Refused on a LAL composition, whose results are agent state
     * probabilities rather than station averages: use {@link #getLALAvgTable()}.
     */
    @Override
    public NetworkAvgTable getAvgTable() {
        if (lalComposition != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"),
                    "A LAL composition has no queueing-network average table; use getLALAvgTable() "
                            + "for state probabilities or getActTable() for event rates.");
        }
        return super.getAvgTable();
    }

    @Override
    public SolverResult getAvg() {
        if (lalComposition != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Metric"),
                    "Queueing-network averages are not defined for a general LAL composition; "
                            + "use getLALAvgTable() for state probabilities or getActTable() for event rates.");
        }
        return super.getAvg();
    }

    public static AGOptions defaultOptions() {
        return new AGOptions();
    }

    public NetworkStruct getStruct() {
        assertNetworkModel("getStruct");
        return model.getStruct(true);
    }

    /**
     * The registry row minus the LAL-only methods for a Network (Python
     * {@code _NETWORK_METHODS}); a finite LAL composition is offered
     * {@link #listLALMethods()} instead.
     */
    public List<String> listValidMethods() {
        if (lalComposition != null) {
            return listLALMethods();
        }
        List<String> methods = new ArrayList<String>();
        for (String m : RCAT_METHODS) {
            if (!LAL_ONLY_METHODS.contains(m)) {
                methods.add(m);
            }
        }
        return methods;
    }

    public List<String> listValidMethods(Network model) {
        return listValidMethods();
    }

    /**
     * The RCAT feature envelope. The G-network names live here because
     * {@link jline.solvers.ag.handlers.Solver_ag_build} is the only code in LINE
     * that reads {@code sn.issignal}.
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink", "Source",
                "Fork", "Join", "Forker", "Joiner",
                "Delay", "DelayStation", "Queue",
                "APH", "Coxian", "Erlang", "Exp", "HyperExp", "MAP", "MMPP2",
                "Det", "Gamma", "Lognormal", "Pareto", "Uniform", "Weibull", "LogLogistic", "MassAtOrigin",
                // class switching is read off sn.rt by the action builder,
                // including a switch INTO a removal signal (SUS-9)
                "ClassSwitch", "StatelessClassSwitcher", "InfiniteServer",
                "SharedServer", "Buffer", "Dispatcher",
                "Server", "JobSink", "RandomSource", "ServiceTunnel",
                "SchedStrategy_INF", "SchedStrategy_PS",
                "SchedStrategy_FCFS",
                "RoutingStrategy_PROB", "RoutingStrategy_RAND",
                "ClosedClass",
                "OpenClass",
                "OpenSignal", "ClosedSignal",
                "SignalType_NEGATIVE", "SignalType_CATASTROPHE",
                "SignalBatchRemoval"
        });
        return featSupported;
    }

    /**
     * Every AG method is the same decomposition differing only in how the
     * reversed rate is read off an agent, so they share one envelope; the genuine
     * restrictions are structural and applied in
     * {@link #supportsModelMethod(String)}.
     */
    public static FeatureSet methodFeatureSet(String method) {
        return SolverAG.getFeatureSet();
    }

    @Override
    public FeatureSet getMethodFeatureSet(String method) {
        return SolverAG.methodFeatureSet(method);
    }

    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        return FeatureSet.supports(SolverAG.getFeatureSet(), featUsed);
    }

    /**
     * True when the RCAT analyzers can give a process of this type a phase
     * dimension: after snNonmarkovToPh (which AG runs with phfit='ph' and
     * preserveDet=false) it must hold a genuine (D0,D1) pair with non-negative
     * off-diagonal rates and a single arrival per epoch.
     *
     * <p>The list is an ALLOW-list on purpose: a process type nobody has checked
     * against this construction must be refused, not answered. Refused are the
     * laws whose matrices are not a generator (ME, RAP), those that are not
     * time-homogeneous (NHPP, MAPt, PHt), those that are not continuous-time
     * (DMAP), and those that arrive in batches (BMAP, MMAP), since a batch moves
     * the level by more than one. Compare BY NAME across codebases, never by the
     * raw ordinal.</p>
     */
    public static boolean rcatSupportsProcess(ProcessType pt) {
        if (pt == null) {
            return true;   // nothing to serve
        }
        return pt == ProcessType.EXP || pt == ProcessType.ERLANG || pt == ProcessType.HYPEREXP
                || pt == ProcessType.PH || pt == ProcessType.APH || pt == ProcessType.COXIAN
                || pt == ProcessType.COX2 || pt == ProcessType.MAP || pt == ProcessType.MMPP2
                || pt == ProcessType.DET || pt == ProcessType.UNIFORM || pt == ProcessType.GAMMA
                || pt == ProcessType.PARETO || pt == ProcessType.WEIBULL
                || pt == ProcessType.LOGLOGISTIC || pt == ProcessType.MASSATORIGIN
                || pt == ProcessType.LOGNORMAL || pt == ProcessType.REPLAYER
                || pt == ProcessType.IMMEDIATE || pt == ProcessType.DISABLED;
    }

    @Override
    public String supportsModelMethod(String method) {
        if (lalComposition != null) {
            return lalSupportsModelMethod(method);
        }
        NetworkStruct sn = getStruct();
        if (sn.procid == null) {
            return "";
        }
        for (int i = 0; i < sn.nstations; i++) {
            Station st = sn.stations.get(i);
            Map<JobClass, ProcessType> byClass = sn.procid.get(st);
            if (byClass == null) {
                continue;
            }
            boolean isSource = st instanceof Source;
            for (int r = 0; r < sn.nclasses; r++) {
                JobClass jc = sn.jobclasses.get(r);
                ProcessType pt = byClass.get(jc);
                boolean isSignal = sn.issignal != null && sn.issignal.get(r, 0) > 0;
                // A signal is a trigger with no service, so its service entry is
                // never read; only its Source arrival rate is.
                if (isSignal && !isSource) {
                    continue;
                }
                double rate = sn.rates.get(i, r);
                if (!Double.isFinite(rate) || rate <= 0) {
                    continue;
                }
                if (isSignal) {
                    if (pt == null || pt == ProcessType.EXP) {
                        continue;
                    }
                    return "The " + method + " method needs an exponential signal arrival "
                            + "process (a removal signal is folded into the agent as a scalar "
                            + "rate), but station " + (i + 1) + " class " + (r + 1) + " is "
                            + ProcessType.toText(pt) + ". Use SolverMAM (method 'dec.source') "
                            + "for such models.";
                }
                if (rcatSupportsProcess(pt)) {
                    continue;
                }
                return "The " + method + " method supports processes with a Markovian "
                        + "(D0,D1) representation only (RCAT builds a phase dimension per "
                        + "agent out of it), but station " + (i + 1) + " class " + (r + 1)
                        + " is " + ProcessType.toText(pt) + ". Use SolverMAM (method "
                        + "'dec.source') for such models.";
            }
        }
        // RCAT models every station single-server; see _kb/06-solver-catalog.md
        for (int i = 0; i < sn.nstations; i++) {
            double c = sn.nservers.get(i);
            if (Double.isFinite(c) && c > 1) {
                return "The " + method + " method supports single-server stations only "
                        + "(RCAT does not model sn.nservers, so a multiserver station is "
                        + "driven at rho = lambda/mu instead of lambda/(c*mu)), but station "
                        + (i + 1) + " has " + (int) c + " servers. Use SolverMAM (method "
                        + "'dec.source') for multiserver models.";
            }
        }
        // An infinite server is a single-server component too, served exactly
        // only when its closed chain is conditioned; see infSupportsReason.
        String infReason = jline.solvers.ag.handlers.Solver_ag_closed.infSupportsReason(sn);
        if (infReason != null) {
            return infReason;
        }
        // A FINITE BUFFER IS NOT SOMETHING RCAT CAN CARRY, and it was being
        // answered rather than refused: nothing under solvers/ag reads sn.cap or
        // sn.classcap, so a capped station was decomposed as an unbounded one and
        // the table reported the UNCONSTRAINED figures (a closed 2-job tandem with
        // cap 1 on the second queue returned the same numbers with and without the
        // cap, 1.09 jobs in a buffer of 1). Lowering the component's level bound
        // (nlev = njobs(r)+1) to the buffer would not fix it: the top-level
        // boundary is a self-loop, which LOSES the arrival, whereas a closed job
        // refused at a full buffer must BLOCK the upstream departure, and that
        // coupling is exactly the independence RCAT assumes.
        // see _kb/06-solver-catalog.md
        String capReason = NetworkSolver.bindingCapacityReason(this.model, sn, "SolverAG");
        if (capReason != null) {
            return capReason;
        }
        return "";
    }

    @Override
    public void runAnalyzer() {
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() {
        if (this.options != null) {
            GlobalConstants.Verbose = options.verbose;
        }
        if (lalComposition != null) {
            lalRunAnalyzer();
            return;
        }
        if (this.enableChecks) {
            String reason = this.supportsModelMethod(this.options.method);
            if (!reason.isEmpty()) {
                line_error(unsupportedRefusalId(this.options.method, reason), mfilename(new Object() {
                }), "This model contains features not supported by the solver. " + reason);
                return;
            }
        }

        // Finite Capacity Region: the RCAT decomposition has no aggregate
        // per-region job limit and would silently return the unconstrained answer.
        if (this.model.getStruct(false).nregions > 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("Region"), "This model uses a Finite Capacity Region (addRegion), "
                    + "which is not supported by SolverAG. Use SolverCTMC, SolverJMT, "
                    + "SolverSSA or SolverLDES, or setCapacity for a single-station limit.");
        }

        double start = System.nanoTime();
        NetworkStruct sn = getStruct();

        AGResult res = Solver_ag_analyzer.solver_ag_analyzer(sn, this.options);

        AvgHandle T = getAvgTputHandles();
        Matrix AN = snGetArvRFromTput(sn, res.TN, T);
        AvgHandle W = getAvgResidTHandles();
        Matrix WN = snGetResidTFromRespT(sn, res.RN, W);
        double finish = System.nanoTime();
        setAvgResults(res.QN, res.UN, res.RN, res.TN, AN, WN, res.CN, res.XN,
                (finish - start) / 1.0e9, res.method, res.iter);

        AGResult stored = new AGResult();
        stored.QN = res.QN;
        stored.UN = res.UN;
        stored.RN = res.RN;
        stored.TN = res.TN;
        stored.CN = res.CN;
        stored.XN = res.XN;
        stored.iter = res.iter;
        stored.method = res.method;
        stored.actionRates = res.actionRates;
        stored.equilibrium = res.equilibrium;
        stored.generators = res.generators;
        stored.runtime = res.runtime;
        this.result = stored;
    }

    /**
     * The converged reversed rates and the agents they induce, in addition to the
     * mean measures returned by getAvg.
     *
     * <p>Mean values alone hide the objects the decomposition is built on. The
     * reversed rates ARE the coupling between agents -- one scalar per
     * synchronizing action -- so a run cannot be checked against a published
     * derivation, or against a product-form condition, without them.</p>
     */
    public AGResult getAGResult() {
        if (lalComposition != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Model"),
                    "A LAL composition has no network AG result; use getLALResult().");
        }
        if (!(this.result instanceof AGResult)) {
            runAnalyzer();
        }
        return (AGResult) this.result;
    }

    public static SolverType solverType() {
        return SolverType.AG;
    }
}

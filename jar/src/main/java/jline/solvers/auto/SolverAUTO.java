package jline.solvers.auto;

import jline.solvers.MethodRegistry;

import static jline.io.InputOutput.line_debug;
import static jline.io.InputOutput.line_warning;

import jline.GlobalConstants;
import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineUnsupportedException;
import jline.lang.Network;
import jline.lang.FeatureSet;
import jline.lang.NetworkStruct;
import jline.lang.layered.LayeredNetwork;
import jline.solvers.ln.SolverLN;
import jline.VerboseLevel;
import jline.lang.nodes.Node;
import jline.solvers.NetworkAvgChainTable;
import jline.solvers.NetworkAvgNodeTable;
import jline.solvers.NetworkAvgSysTable;
import jline.solvers.NetworkAvgTable;
import jline.solvers.NetworkSolver;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.solvers.ag.SolverAG;
import jline.solvers.ba.SolverBA;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ldes.SolverLDES;
import jline.solvers.env.SolverENV;
import jline.solvers.fluid.SolverFluid;
import jline.solvers.mam.SolverMAM;
import jline.solvers.mva.SolverMVA;
import jline.solvers.nc.SolverNC;
import jline.solvers.uq.SolverUQ;
import jline.solvers.NetworkBoundsTable;
import jline.solvers.NetworkMomentChainTable;
import jline.solvers.NetworkMomentStationTable;
import jline.solvers.NetworkMomentTable;
import jline.solvers.NetworkSensitivityTable;
import jline.lang.processes.MarkedMarkovProcess;
import jline.api.sym.SymEngine;
import jline.io.Ret.DistributionResult;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.SampleResult;
import jline.solvers.ssa.SolverSSA;
import jline.util.matrix.Matrix;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.JobClass;

import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Automatic solver selection for queueing network models.
 * <p>
 * This solver automatically selects the most appropriate solution method
 * based on model characteristics and requested performance metrics.
 */
public class SolverAUTO extends NetworkSolver {

    // JMT is not an AUTO candidate: LDES subsumes its feature set, so automatic
    // selection never dispatches to the external simulator.
    public static final int CANDIDATE_CTMC = 5;
    public static final int CANDIDATE_LDES = 6;
    public static final int CANDIDATE_FLUID = 3;
    public static final int CANDIDATE_MAM = 2;
    // Solver candidates constants
    public static final int CANDIDATE_MVA = 0;
    public static final int CANDIDATE_NC = 1;
    public static final int CANDIDATE_SSA = 4;
    // public static final String METHOD_AI = "ai";  // AI method not yet available
    // Method selection strategies
    public static final String METHOD_DEFAULT = "default";
    public static final String METHOD_HEURISTIC = "heur";
    public static final String METHOD_SIM = "sim";
    public static final String METHOD_EXACT = "exact";
    public static final String METHOD_FAST = "fast";
    public static final String METHOD_ACCURATE = "accurate";
    public static final String METHOD_BOUND = "bound";

    /**
     * Population at or below which an exact solver is preferred over an
     * approximation, when one is available.
     */
    public static final int EXACT_POPULATION_MAX = 5;

    // Solver instances
    private List<NetworkSolver> candidates;
    // Bound-analysis delegate for METHOD_BOUND, kept out of the candidate pool
    // because it returns bounds rather than point estimates.
    private NetworkSolver boundSolver;
    private SolverUQ uqSolver;
    private Map<String, Integer> solverNameToId;
    private NetworkSolver selectedSolver;
    private final String selectionMethod;

    /**
     * The delegate a FAMILY method name pinned, or null when the method name was an intent.
     *
     * A family method name ("nc", "nc.comom", or a bare algorithm name a family
     * declares) asks for a named engine and bypasses the ranking entirely, which
     * is what the reference's selectionMode = tokenFamily does.
     */
    private NetworkSolver pinnedSolver;

    /** The submethod the family method name pinned, "default" for a bare family name. */
    private String pinnedMethod;

    /**
     * True when the model carries a Prior and was routed to {@link #uqSolver()}
     * by the constructor, as the reference's {@code self.solvers{1,1} = SolverUQ(...)}.
     * Every accessor then answers from the prior-weighted UQ ensemble.
     */
    private boolean priorRouted;

    // Options specific to AUTO solver
    private final AUTOptions autoOptions;

    // Composite-model candidate slots, the 0-based twins of MATLAB's CANDIDATE_LQNS.. and CANDIDATE_ENV_*.
    public static final int CANDIDATE_LQNS = 0;
    public static final int CANDIDATE_LN_NC = 1;
    public static final int CANDIDATE_LN_MVA = 2;
    public static final int CANDIDATE_LN_MAM = 3;
    public static final int CANDIDATE_LN_FLUID = 4;
    public static final int CANDIDATE_ENV_MVA = 0;
    public static final int CANDIDATE_ENV_NC = 1;
    public static final int CANDIDATE_ENV_FLUID = 2;

    /**
     * The LayeredNetwork or Environment under analysis, or null for a Network. A composite model has no
     * queueing NetworkStruct of its own, so NetworkSolver.model stays null and every accessor resolves on
     * {@link #compositeSlots}, as MATLAB SolverAUTO switches on class(model).
     */
    private jline.lang.Ensemble compositeModel;
    /** Composite candidates by slot; a slot whose solver could not be built is null. */
    private Solver[] compositeSlots;
    /** The composite solver a family method name pinned ('ln', 'ln.mva', 'env.fld', 'lqns'), or null. */
    private Solver compositePinned;
    /** The composite delegate that answered last. */
    private Solver compositeSelected;

    /**
     * Constructor with model only
     */
    public SolverAUTO(Network model) {
        this(model, METHOD_DEFAULT);
    }

    /**
     * Constructor with model and method
     */
    public SolverAUTO(Network model, String method) {
        this(model, new AUTOptions(method));
    }

    /**
     * Constructor with model and options
     */
    public SolverAUTO(Network model, SolverOptions options) {
        super(model, "SolverAuto", options);

        if (options instanceof AUTOptions) {
            this.autoOptions = (AUTOptions) options;
        } else {
            this.autoOptions = new AUTOptions(options);
        }

        this.selectionMethod = autoOptions.selectionMethod;
        initializeCandidates();
        // A method name is either a selection intent or a request for a
        // specific algorithm. Resolving it HERE keeps the qualified form
        // 'family.submethod' intact and turns an unknown method name into an error
        // rather than into a silent fall-through to the heuristic. Mirrors the
        // MATLAB constructor.
        AutoToken tok = resolveMethodToken(this.selectionMethod);
        if ("family".equals(tok.kind)) {
            // As in the reference, the delegate keeps its OWN defaults and receives only what the caller
            // changed: AUTO's generic samples=1e4 replaced SolverLDES's 2e5 and SolverNC's 1e5.
            SolverOptions famOptions = overlayChanged(this.options, new SolverOptions(),
                    familyDefaultOptions(tok.family));
            famOptions.method = tok.submethod;
            Object built = buildFamilySolver(tok.family, famOptions);
            this.pinnedSolver = (NetworkSolver) built;
            this.pinnedMethod = tok.submethod;
        } else if (hasPriorParameters(model)) {
            // Uncertain parameters expand the model into one instance per
            // alternative, and the intent applies to each of them: the UQ
            // ensemble runs one SolverAUTO per design point. Mirrors the MATLAB
            // constructor, which tests for a family method name first.
            this.priorRouted = true;
            uqSolver();
        }
    }

    /**
     * True when the model carries uncertain parameters, which expand into one
     * model instance per alternative. Asked of SolverUQ, which owns the
     * question, so this routing and {@code SolverUQ.supports} cannot drift
     * apart. Mirrors MATLAB {@code SolverAUTO.hasPriorParameters}.
     *
     * @param model the network model
     * @return whether a service or arrival process of the model is a Prior
     */
    public static boolean hasPriorParameters(Network model) {
        return SolverUQ.modelHasPrior(model);
    }

    /**
     * Constructor with model and varargs
     */
    public SolverAUTO(Network model, Object... varargin) {
        this(model, parseAUTOptions(varargin));
    }

    /** Automatic selection over a LayeredNetwork: LQNS, then SolverLN over the NC, MVA, MAM and Fluid layers. */
    public SolverAUTO(LayeredNetwork model) {
        this(model, METHOD_DEFAULT);
    }

    /** Automatic selection over a LayeredNetwork with a selection intent or family method name. */
    public SolverAUTO(LayeredNetwork model, String method) {
        this(model, new AUTOptions(method));
    }

    /** Automatic selection over a LayeredNetwork with options. */
    public SolverAUTO(LayeredNetwork model, SolverOptions options) {
        this((jline.lang.Ensemble) model, options);
    }

    /** Automatic selection over a random Environment: SolverENV over MVA, NC and Fluid stages. */
    public SolverAUTO(jline.lang.Environment model) {
        this(model, METHOD_DEFAULT);
    }

    /** Automatic selection over a random Environment with a selection intent or family method name. */
    public SolverAUTO(jline.lang.Environment model, String method) {
        this(model, new AUTOptions(method));
    }

    /** Automatic selection over a random Environment with options. */
    public SolverAUTO(jline.lang.Environment model, SolverOptions options) {
        this((jline.lang.Ensemble) model, options);
    }

    /**
     * Composite constructor, mirroring the LayeredNetwork and Environment cases of the MATLAB constructor:
     * a family method name pins one solver ('ln', 'ln.INNER', 'env', 'env.INNER', 'lqns'), and a selection
     * intent builds the whole candidate ladder. 'bound' and the Network families are refused by name.
     */
    private SolverAUTO(jline.lang.Ensemble model, SolverOptions options) {
        super(null, "SolverAuto", options);
        this.autoOptions = (options instanceof AUTOptions) ? (AUTOptions) options : new AUTOptions(options);
        this.selectionMethod = autoOptions.selectionMethod == null ? METHOD_DEFAULT : autoOptions.selectionMethod;
        this.compositeModel = model;
        this.candidates = new ArrayList<NetworkSolver>();
        this.solverNameToId = new HashMap<>();
        boolean layered = model instanceof LayeredNetwork;
        AutoToken tok = resolveCompositeToken(this.selectionMethod, layered);
        if ("family".equals(tok.kind)) {
            SolverOptions famOptions = compositeOptions(tok.family);
            famOptions.method = tok.submethod;
            this.compositePinned = buildCompositeFamilySolver(tok.family, famOptions);
            this.compositeSlots = new Solver[]{compositePinned};
            return;
        }
        if (METHOD_BOUND.equals(tok.family)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "SolverAUTO: bound analysis "
                    + "(SolverBA) takes a Network; this is a " + model.getClass().getSimpleName() + ".");
        }
        if (layered) {
            final LayeredNetwork ln = (LayeredNetwork) model;
            final SolverOptions lqnsOptions = compositeOptions("lqns");
            final SolverOptions lnOptions = compositeOptions("ln");
            compositeSlots = new Solver[5];
            compositeSlots[CANDIDATE_LQNS] = tryBuild(new CompositeBuilder() {
                public Solver build() { return new jline.solvers.wrappers.lqns.SolverLQNS(ln, lqnsOptions); }
            });
            compositeSlots[CANDIDATE_LN_NC] = tryBuild(lnBuilder(ln, jline.lang.constant.SolverType.NC, lnOptions));
            compositeSlots[CANDIDATE_LN_MVA] = tryBuild(lnBuilder(ln, jline.lang.constant.SolverType.MVA, lnOptions));
            compositeSlots[CANDIDATE_LN_MAM] = tryBuild(lnBuilder(ln, jline.lang.constant.SolverType.MAM, lnOptions));
            compositeSlots[CANDIDATE_LN_FLUID] = tryBuild(lnBuilder(ln, jline.lang.constant.SolverType.FLUID, lnOptions));
        } else {
            jline.lang.Environment env = (jline.lang.Environment) model;
            SolverOptions envOptions = compositeOptions("env");
            compositeSlots = new Solver[3];
            compositeSlots[CANDIDATE_ENV_MVA] = tryBuild(envBuilder(env, "mva", envOptions));
            compositeSlots[CANDIDATE_ENV_NC] = tryBuild(envBuilder(env, "nc", envOptions));
            compositeSlots[CANDIDATE_ENV_FLUID] = tryBuild(envBuilder(env, "fld", envOptions));
        }
    }

    /**
     * Options of a composite family: its own defaults, overlaid with what the caller changed on AUTO (the
     * reference's optionsDelta), with the method reset to 'default' as the MATLAB constructor does.
     */
    private SolverOptions compositeOptions(String family) {
        jline.lang.constant.SolverType type = "lqns".equals(family) ? jline.lang.constant.SolverType.LQNS
                : ("ln".equals(family) ? jline.lang.constant.SolverType.LN : jline.lang.constant.SolverType.ENV);
        SolverOptions o = overlayChanged(this.options, new SolverOptions(), new SolverOptions(type));
        o.method = METHOD_DEFAULT;
        return o;
    }

    /** Deferred construction of one composite candidate. */
    private interface CompositeBuilder {
        Solver build();
    }

    /**
     * Build a composite candidate, leaving its slot empty when the solver refuses the model at construction
     * (an absent lqns binary, a stage the inner family cannot solve), which MATLAB discovers at run time and
     * answers with the next candidate. Input and internal errors still propagate.
     */
    private Solver tryBuild(CompositeBuilder b) {
        try {
            return b.build();
        } catch (RuntimeException e) {
            throwIfTerminal(e);
            line_debug(options.verbose, "AUTO: composite candidate refused the model: " + e.getMessage());
            return null;
        }
    }

    /** SolverLN over silent layer solvers of one type, as MATLAB's SolverLN(model, @(m) SolverX(m,'verbose',false)). */
    private static CompositeBuilder lnBuilder(final LayeredNetwork ln, final jline.lang.constant.SolverType type,
                                              final SolverOptions outer) {
        return new CompositeBuilder() {
            public Solver build() { return new SolverLN(ln, type, outer.copy()); }
        };
    }

    /** SolverENV over silent stage solvers of one family, as MATLAB's SolverENV(model, @(m) SolverX(m,'verbose',false)). */
    private static CompositeBuilder envBuilder(final jline.lang.Environment env, final String family,
                                               final SolverOptions outer) {
        return new CompositeBuilder() {
            public Solver build() {
                SolverOptions inner = new SolverOptions();
                inner.verbose = VerboseLevel.SILENT;
                return new SolverENV(env, stageSolvers(env, family, inner), outer.copy());
            }
        };
    }

    /** One solver of the given family per environment stage; a null family means SolverAUTO itself. */
    private static Solver[] stageSolvers(jline.lang.Environment env, String family, SolverOptions inner) {
        jline.lang.Model[] stages = env.getStageModels();
        Solver[] solvers = new Solver[stages.length];
        for (int e = 0; e < stages.length; e++) {
            solvers[e] = innerSolver(family, (Network) stages[e], inner);
        }
        return solvers;
    }

    /**
     * An inner (layer or stage) solver. The family keeps its own default options with verbosity silenced,
     * as MATLAB's innerFactory does; an unqualified composite runs SolverAUTO (MATLAB's LINE) per submodel.
     */
    private static NetworkSolver innerSolver(String family, Network m, SolverOptions inner) {
        if (family == null) {
            SolverOptions o = inner.copy();
            o.method = METHOD_DEFAULT;
            return new SolverAUTO(m, o);
        }
        NetworkSolver s = (NetworkSolver) newFamilySolver(family, m, null);
        s.options.verbose = VerboseLevel.SILENT;
        return s;
    }

    /**
     * Resolve a method name on a composite model. Intents and families resolve as for a Network; a bare
     * algorithm name is looked up among the families that can solve this model class, which for a
     * composite model are the composite families themselves, so it is refused.
     */
    private static AutoToken resolveCompositeToken(String token, boolean layered) {
        String tok = (token == null || token.isEmpty()) ? METHOD_DEFAULT : token;
        if ("auto".equalsIgnoreCase(tok)) {
            tok = METHOD_DEFAULT;
        }
        for (String intent : selectionIntents()) {
            if (intent.equalsIgnoreCase(tok)) {
                return new AutoToken("intent", intent.toLowerCase(), METHOD_DEFAULT);
            }
        }
        int dot = tok.indexOf('.');
        String head = dot < 0 ? tok : tok.substring(0, dot);
        String rest = dot < 0 ? "" : tok.substring(dot + 1);
        if ("qns".equalsIgnoreCase(head)) {
            return new AutoToken("family", "lqns", tok.toLowerCase());
        }
        String fam = familyAlias(head);
        if (!rest.isEmpty() && "fluid".equalsIgnoreCase(head)) {
            fam = "";
        }
        if (!fam.isEmpty()) {
            return new AutoToken("family", fam, rest.isEmpty() ? METHOD_DEFAULT : rest);
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Method"), "Unrecognized method '" + tok
                + "' for a " + (layered ? "LayeredNetwork" : "Environment") + ". Valid tokens are a selection "
                + "intent (default, heur, sim, exact, fast, accurate) or a method family such as "
                + (layered ? "'ln', 'ln.mva' or 'lqns'." : "'env' or 'env.fld'."));
    }

    /**
     * The composite twin of buildFamilySolver: 'ln' and 'lqns' over a LayeredNetwork, 'env' over an
     * Environment. 'ln.INNER' / 'env.INNER' name the family solving the submodels, as MATLAB's innerFactory.
     */
    private Solver buildCompositeFamilySolver(String family, SolverOptions famOptions) {
        boolean layered = compositeModel instanceof LayeredNetwork;
        if ("lqns".equals(family) && layered) {
            return new jline.solvers.wrappers.lqns.SolverLQNS((LayeredNetwork) compositeModel, famOptions);
        }
        if (("ln".equals(family) && layered) || ("env".equals(family) && !layered)) {
            String innerFam = familyAlias(famOptions.method);
            if (innerFam.isEmpty() || "ln".equals(innerFam) || "env".equals(innerFam)
                    || "lqns".equals(innerFam) || "uq".equals(innerFam) || "ba".equals(innerFam)) {
                innerFam = null;
            }
            SolverOptions outer = famOptions.copy();
            SolverOptions inner = new SolverOptions();
            inner.verbose = VerboseLevel.SILENT;
            if (innerFam != null || METHOD_DEFAULT.equals(famOptions.method)) {
                outer.method = METHOD_DEFAULT;
            }
            final String innerFamily = innerFam;
            final SolverOptions innerOptions = inner;
            if (layered) {
                return new SolverLN((LayeredNetwork) compositeModel, new jline.solvers.ln.SolverFactory() {
                    @Override
                    public NetworkSolver at(Network m) {
                        return innerSolver(innerFamily, m, innerOptions);
                    }
                }, outer);
            }
            jline.lang.Environment env = (jline.lang.Environment) compositeModel;
            return new SolverENV(env, stageSolvers(env, innerFamily, innerOptions), outer);
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Method"), "SolverAUTO: the '" + family
                + "' method family does not solve a " + compositeModel.getClass().getSimpleName()
                + (layered ? "; use 'ln', 'ln.INNER' or 'lqns'." : "; use 'env' or 'env.INNER'."));
    }

    /** True when this AUTO holds a LayeredNetwork or an Environment rather than a Network. */
    public boolean isComposite() {
        return compositeModel != null;
    }

    /** Refuse a Network-only accessor on a composite model, by name. */
    private void requireNetwork(String accessor) {
        if (compositeModel != null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "SolverAUTO." + accessor
                    + " analyses a Network and this SolverAUTO holds a "
                    + compositeModel.getClass().getSimpleName() + ".");
        }
    }

    /**
     * Parse AUTOptions from varargs
     */
    private static AUTOptions parseAUTOptions(Object... varargin) {
        AUTOptions options = new AUTOptions();

        for (int i = 0; i < varargin.length - 1; i += 2) {
            if (varargin[i] instanceof String) {
                String key = (String) varargin[i];
                Object value = varargin[i + 1];

                switch (key.toLowerCase()) {
                    case "method":
                        options.selectionMethod = (String) value;
                        break;
                    case "force":
                        options.forceSolver = (String) value;
                        break;
                    case "verbose":
                        if (value instanceof VerboseLevel) {
                            options.verbose = (VerboseLevel) value;
                        } else if (value instanceof Integer) {
                            int level = (Integer) value;
                            if (level == 0) {
                                options.verbose = VerboseLevel.SILENT;
                            } else if (level == 1) {
                                options.verbose = VerboseLevel.STD;
                            } else {
                                options.verbose = VerboseLevel.DEBUG;
                            }
                        }
                        break;
                    default:
                        // Pass other options to base SolverOptions
                        break;
                }
            }
        }

        return options;
    }

    /**
     * Copy results from the selected solver to this solver
     */
    private void copyResultsFromSolver(NetworkSolver solver) {
        // Copy the result object
        if (solver.result != null) {
            this.result = solver.result;
        }

        // The base NetworkSolver class will handle result access through getAvg() etc.
        // No need to copy protected fields directly
    }

    /**
     * Ensure a solver is selected before delegating calls
     */
    private void ensureSolverSelected() {
        if (selectedSolver == null) {
            selectSolver();
        }
    }

    /**
     * Find a solver by its class type from the candidates
     */
    private NetworkSolver findSolverByType(Class<? extends NetworkSolver> solverClass) {
        for (NetworkSolver solver : candidates) {
            if (solverClass.isInstance(solver)) {
                return solver;
            }
        }
        return null;
    }

    /**
     * Get list of candidate solver names
     */
    public List<String> getCandidateSolverNames() {
        List<String> names = new ArrayList<String>();
        for (NetworkSolver solver : candidates) {
            names.add(solver.getName());
        }
        return names;
    }

    /**
     * The CTMC candidate, built on demand. State-space and generator accessors
     * are CTMC-only concepts, so they resolve here rather than through the
     * ranked selection.
     *
     * @return a SolverCTMC over the same model
     */
    public SolverCTMC ctmcSolver() {
        requireNetwork("ctmcSolver");
        // a pinned 'ctmc'/'ctmc.METHOD' delegate carries the caller's options
        if (pinnedSolver instanceof SolverCTMC) {
            return (SolverCTMC) pinnedSolver;
        }
        for (NetworkSolver solver : candidates) {
            if (solver instanceof SolverCTMC) {
                return (SolverCTMC) solver;
            }
        }
        return new SolverCTMC(model);
    }

    /**
     * Infinitesimal generator, always from SolverCTMC.
     *
     * @return the generator, event filtrations and synchronization info
     */
    public SolverCTMC.generatorResult getGenerator() {
        return ctmcSolver().getGenerator();
    }

    /**
     * Infinitesimal generator, always from SolverCTMC.
     *
     * @param options solver options for the CTMC solve
     * @return the generator, event filtrations and synchronization info
     */
    public SolverCTMC.generatorResult getGenerator(SolverOptions options) {
        return ctmcSolver().getGenerator(options);
    }

    /**
     * Symbolic infinitesimal generator, always from SolverCTMC.
     *
     * @return the symbolic generator decomposition
     */
    public SolverCTMC.symbolicGeneratorResult getSymbolicGenerator() {
        return ctmcSolver().getSymbolicGenerator();
    }

    /**
     * Symbolic infinitesimal generator, always from SolverCTMC.
     *
     * @param invertSymbol divide each event filtration by its symbol instead of
     *                     multiplying
     * @return the symbolic generator decomposition
     */
    public SolverCTMC.symbolicGeneratorResult getSymbolicGenerator(boolean invertSymbol) {
        return ctmcSolver().getSymbolicGenerator(invertSymbol);
    }

    /**
     * State space, always from SolverCTMC.
     *
     * @return the global and per-node state spaces
     */
    public SolverCTMC.StateSpace getStateSpace() {
        return ctmcSolver().getStateSpace();
    }

    /**
     * State space, always from SolverCTMC.
     *
     * @param options solver options for the state-space generation
     * @return the global and per-node state spaces
     */
    public SolverCTMC.StateSpace getStateSpace(SolverOptions options) {
        return ctmcSolver().getStateSpace(options);
    }

    /**
     * Aggregated state space, always from SolverCTMC.
     *
     * @return one row per CTMC state, holding the per-station class populations
     */
    public Matrix getStateSpaceAggr() {
        return ctmcSolver().getStateSpaceAggr();
    }

    /**
     * Infinitesimal generator under its historical name, always from SolverCTMC.
     *
     * @return the generator, event filtrations and synchronization info
     */
    public SolverCTMC.generatorResult getInfGen() {
        return ctmcSolver().getInfGen();
    }

    /**
     * Infinitesimal generator under its historical name, always from SolverCTMC.
     *
     * @param options solver options for the CTMC solve
     * @return the generator, event filtrations and synchronization info
     */
    public SolverCTMC.generatorResult getInfGen(SolverOptions options) {
        return ctmcSolver().getInfGen(options);
    }

    /**
     * Embedded transition matrix, always from SolverCTMC.
     *
     * @return the transition matrix of the embedded jump chain
     */
    public Matrix getTransMat() {
        return ctmcSolver().getTransMat();
    }

    /**
     * Marked CTMC, always from SolverCTMC.
     *
     * @return the CTMC with its transitions marked by event
     */
    public MarkedMarkovProcess getMarkedCTMC() {
        return ctmcSolver().getMarkedCTMC();
    }

    /**
     * Marked CTMC, always from SolverCTMC.
     *
     * @param options solver options for the CTMC solve
     * @return the CTMC with its transitions marked by event
     */
    public MarkedMarkovProcess getMarkedCTMC(SolverOptions options) {
        return ctmcSolver().getMarkedCTMC(options);
    }

    /**
     * Symbolic stationary solution, always from SolverCTMC.
     *
     * @return the symbolic stationary distribution
     */
    public SymEngine.CTMCSolution getSymbolicSolution() {
        return ctmcSolver().getSymbolicSolution();
    }

    /**
     * Symbolic stationary solution, always from SolverCTMC.
     *
     * @param engine the symbolic engine to solve with
     * @return the symbolic stationary distribution
     */
    public SymEngine.CTMCSolution getSymbolicSolution(SymEngine engine) {
        return ctmcSolver().getSymbolicSolution(engine);
    }

    /**
     * Steady-state parameter sensitivity, always from SolverCTMC.
     *
     * @param param  the parameter and how to set it
     * @param reward reward rate per state, or null for the distribution alone
     * @param method "fd" (default) or "symbolic"
     * @return the sensitivity
     */
    public SolverCTMC.sensitivityResult getSensitivity(SolverCTMC.SensitivityParameter param,
                                                       Matrix reward, String method) {
        return ctmcSolver().getSensitivity(param, reward, method);
    }

    /**
     * Steady-state parameter sensitivity, always from SolverCTMC.
     *
     * @param param  the parameter and how to set it
     * @param reward reward rate per state, or null for the distribution alone
     * @return the sensitivity
     */
    public SolverCTMC.sensitivityResult getSensitivity(SolverCTMC.SensitivityParameter param,
                                                       Matrix reward) {
        return ctmcSolver().getSensitivity(param, reward);
    }

    /**
     * Parameters ranked by their influence on a steady-state reward, always
     * from SolverCTMC.
     *
     * @param params the parameters to rank
     * @param reward reward rate per state
     * @param method "fd" (default) or "symbolic"
     * @return the ranked table
     */
    public SolverCTMC.SensitivityRankingTable getSensitivityRanking(
            List<SolverCTMC.SensitivityParameter> params, Matrix reward, String method) {
        return ctmcSolver().getSensitivityRanking(params, reward, method);
    }

    /**
     * Parameters ranked by their influence on a steady-state reward, always
     * from SolverCTMC.
     *
     * @param params the parameters to rank
     * @param reward reward rate per state
     * @return the ranked table
     */
    public SolverCTMC.SensitivityRankingTable getSensitivityRanking(
            List<SolverCTMC.SensitivityParameter> params, Matrix reward) {
        return ctmcSolver().getSensitivityRanking(params, reward);
    }

    /**
     * First-passage-time distribution from state set A to state set B, always
     * from SolverCTMC.
     *
     * @param A the starting state set
     * @param B the target state set
     * @return the first-passage-time distribution
     */
    public SolverCTMC.FirstPassageResult getCdfFirstPassT(Matrix A, Matrix B) {
        return ctmcSolver().getCdfFirstPassT(A, B);
    }

    /**
     * First-passage-time moments from state set A to state set B, always from
     * SolverCTMC.
     *
     * @param A    the starting state set
     * @param B    the target state set
     * @param nmax the highest moment order
     * @return the first-passage-time moments
     */
    public SolverCTMC.FirstPassageMomentsResult getFirstPassTMoments(Matrix A, Matrix B, int nmax) {
        return ctmcSolver().getFirstPassTMoments(A, B, nmax);
    }

    /**
     * First-passage-time moments from state set A to state set B, always from
     * SolverCTMC, at the CTMC default moment order.
     *
     * @param A the starting state set
     * @param B the target state set
     * @return the first-passage-time moments
     */
    public SolverCTMC.FirstPassageMomentsResult getFirstPassTMoments(Matrix A, Matrix B) {
        return ctmcSolver().getFirstPassTMoments(A, B);
    }

    /**
     * Model structure, as every other solver exposes it.
     *
     * @return the NetworkStruct of the model under analysis
     */
    public NetworkStruct getStruct() {
        requireNetwork("getStruct");
        if (this.sn == null) {
            this.sn = this.model.getStruct(false);
        }
        return this.sn;
    }

    /**
     * Every token the CONSTRUCTOR accepts, INDEPENDENT of the model: the
     * selection intents, the method families, and every family method in its
     * QUALIFIED form. The unqualified form is accepted too (resolveMethodToken
     * looks it up) and is left out here to keep the list unambiguous.
     *
     * <p>THIS is the list a method-NAME check must gate on.
     * {@link #listValidMethods()} narrows it to the model in hand, and gating a
     * name check on that would replace a rejection the delegate would have
     * EXPLAINED with a flat "the method is unsupported by this solver" -- the
     * same distinction SolverBA draws between its own listAllMethods and
     * listValidMethods.
     *
     * @return every AUTO token, regardless of the model
     */
    public String[] listAllMethods() {
        // the intents and the "auto" alias
        Set<String> methods = new TreeSet<String>(jline.solvers.MethodRegistry.methods("AUTO"));
        SolverOptions probeOptions = this.options.copy();
        probeOptions.verbose = VerboseLevel.SILENT;
        probeOptions.method = METHOD_DEFAULT;
        for (String fam : familyNames()) {
            try {
                // Built only to learn whether the family can be INSTANTIATED
                // here: one that cannot ('ln', 'env' and 'uq' do not solve a
                // Network) contributes nothing. Its names are its row of the
                // method registry, model-independent as this list must be.
                buildFamilySolver(fam, probeOptions);
            } catch (LineUnsupportedException | jline.io.LineExternalException e) {
                continue;
            }
            List<String> declared = MethodRegistry.methods(fam.toUpperCase());
            methods.add(fam);
            for (String d : declared) {
                methods.add(fam + "." + d);
            }
        }
        return methods.toArray(new String[0]);
    }

    /**
     * The method names of {@link #listAllMethods()} that THIS MODEL can actually run.
     *
     * <p>The gate is the one {@code chooseSolverRanked} already applies before
     * delegating, asked here of every candidate instead of the first feasible
     * one: a method whose {@code supportsModelMethod} refuses the model is not
     * offered, and a family with no method-level gate is judged by its flat
     * feature set through {@code supports(model)}. The method-level gate is
     * where the rules a feature set cannot express live (product form for
     * "exact", a binding finite buffer, NC "mem" applicability).
     *
     * <p>Without it this would return every method name regardless of the model,
     * inviting a caller enumerating the list to ask for an analysis no candidate
     * would perform.
     *
     * <p>A family whose every method is refused loses its bare method name too: "nc"
     * alone delegates to SolverNC, which is exactly the rejection the per-method
     * gate just returned.
     *
     * @return the AUTO tokens this model can run
     */
    public String[] listValidMethods() {
        // IT IS THE RUNNABLE ROWS OF findSolver, projected onto their method
        // name. findSolver owns the narrowing; do not write it out a second time
        // here, since a second copy of one gate lets two answers to one question
        // differ. This adds only the method names that name no single method:
        // the selection intents, which name a RANKING rather than an algorithm,
        // and each family's bare method name. A family with no runnable row
        // contributes no row, so it loses its bare method name too.
        // the intents and the "auto" alias
        Set<String> methods = new TreeSet<String>(jline.solvers.MethodRegistry.methods("AUTO"));
        for (SolverCandidate row : findSolver()) {
            methods.add(row.method);
            methods.add(row.solver);
        }
        return methods.toArray(new String[0]);
    }

    // ------------------------------------------------------------------
    // findSolver: which solvers and methods can analyze this model
    // Port of @@SolverAUTO/findSolver.m and its native python twin.
    // ------------------------------------------------------------------

    /**
     * The measure groups {@link #findSolver} reports on, in report order.
     *
     * <p>A group is a family of accessors that stand or fall together: a solver
     * that returns getCdfRespT returns getCdfPassT and getPerctRespT as well,
     * because all three read the same passage time, so listing the three
     * separately would say nothing extra.
     *
     * @return the group names
     */
    public static String[] metricGroups() {
        return new String[]{"avg", "tran", "cdf", "prob", "tranprob", "sample",
                "cache", "loss", "orbit", "moment", "sens"};
    }

    /**
     * The measure group an accessor belongs to, "" when the name is none.
     *
     * <p>A group name maps to itself, so findSolver("cdf") and
     * findSolver("getCdfRespT") ask the same question.
     *
     * <p>THIS IS NOT chooseSolverHeur's TABLE, although both are keyed by
     * accessor name. That one maps an accessor to a RANKING, i.e. which
     * candidate should be preferred; this one maps it to a CAPABILITY question,
     * i.e. which candidates can answer it at all. The two differ wherever a
     * family can serve a measure but is never the one AUTO would pick for it.
     *
     * @param name an accessor name or a group name
     * @return the group, or "" when the name belongs to none
     */
    public static String metricGroupOf(String name) {
        if (name == null || name.isEmpty()) {
            return "";
        }
        for (String g : metricGroups()) {
            if (g.equals(name)) {
                return g;
            }
        }
        if ("any".equalsIgnoreCase(name) || "all".equalsIgnoreCase(name)) {
            return "";
        }
        if (in(name, "getTranAvg", "getTranAvgVar", "tranAvg")) return "tran";
        if (in(name, "getCdfRespT", "getCdfPassT", "getPerctRespT", "getTranCdfPassT",
                "getTranCdfRespT", "getCdfSysRespT")) return "cdf";
        if (in(name, "getTranProb", "getTranProbSys", "getTranProbAggr",
                "getTranProbSysAggr")) return "tranprob";
        if (in(name, "getProb", "getProbAggr", "getProbSys", "getProbSysAggr",
                "getProbMarg", "getProbNormConstAggr")) return "prob";
        if (in(name, "sample", "sampleSys", "sampleAggr", "sampleSysAggr")) return "sample";
        if (in(name, "getAvgCacheTable", "getAvgCacheT", "getAvgItemTable", "getAvgItemT",
                "cacheAvgT", "itemAvgT", "aCaT", "aIT")) return "cache";
        if (in(name, "getAvgLossTable", "getAvgLossT", "getAvgRegionLossTable",
                "getAvgRegionLossT", "lossAvgT", "regionLossAvgT", "aLT", "aRLT")) return "loss";
        if (in(name, "getAvgOrbitTable", "getAvgOrbitT", "getAvgOrbit", "orbitAvgT",
                "aOT")) return "orbit";
        if (in(name, "getMomentTable", "getMomentChainTable", "getMomentStationTable",
                "getMomentT", "getMomentChainT", "getMomentStationT", "momentT",
                "momentChainT", "momentStationT", "mT", "mCT", "mST")) return "moment";
        if (in(name, "getSensitivityTable", "getSensitivityT", "sensitivityT", "sT",
                "getSensitivity", "getSensitivityRanking")) return "sens";
        // Everything else in the accessor surface is a mean measure: getAvg, its
        // chain, node and system forms, their handles and their short aliases.
        if (name.startsWith("getAvg") || name.startsWith("avg")
                || in(name, "getAvgSysRespT", "getAvgSysTput", "aT", "aNT", "aCT", "aST", "aNCT")) {
            return "avg";
        }
        return "";
    }

    private static boolean in(String name, String... names) {
        for (String n : names) {
            if (n.equals(name)) {
                return true;
            }
        }
        return false;
    }

    /**
     * The measure groups a method family can answer.
     *
     * <p>Every family answers "avg", which is what a solver is for; the rest is
     * the capability declaration this class owns.
     *
     * <p>SOURCES, so that a claim here can be checked rather than trusted:
     * "tran" is supportsTransientAnalysis, which FLD, CTMC, LDES and JMT
     * override to true and no one else does. "cdf", "prob", "tranprob" and
     * "sample" are the families that carry an implementation of the
     * corresponding accessor rather than inheriting the base refusal. The
     * remaining five groups are computed by NetworkSolver from a solver's own
     * results, so no per-solver method marks them: their lists are
     * chooseSolverHeur's rankings for the same accessors, which is where AUTO
     * already records who can serve them.
     *
     * <p>A family that gains or loses a measure must be edited here in the same
     * change, the way a solver that gains a feature is edited into its feature
     * set: an omission here does not fail, it silently hides the family from a
     * caller asking for that measure.
     *
     * @param family the method family
     * @return its measure groups
     */
    public static String[] familyMetrics(String family) {
        if ("mva".equals(family)) {
            return new String[]{"avg", "prob", "cache", "orbit", "moment", "sens"};
        }
        if ("nc".equals(family)) {
            return new String[]{"avg", "cdf", "prob", "cache", "moment", "sens"};
        }
        if ("ctmc".equals(family)) {
            return new String[]{"avg", "tran", "cdf", "prob", "tranprob", "sample",
                    "cache", "loss", "orbit", "moment"};
        }
        if ("fld".equals(family)) {
            return new String[]{"avg", "tran", "cdf", "prob", "cache", "sens"};
        }
        if ("mam".equals(family)) {
            return new String[]{"avg", "cdf"};
        }
        if ("ag".equals(family)) {
            // The RCAT fixed point reports means only; the passage-time law it
            // answers is the base exponential fit, not its own.
            return new String[]{"avg"};
        }
        if ("ba".equals(family)) {
            // A bound brackets the mean measures and nothing else.
            return new String[]{"avg"};
        }
        if ("ssa".equals(family)) {
            return new String[]{"avg", "cdf", "prob", "sample", "loss"};
        }
        if ("ldes".equals(family)) {
            return new String[]{"avg", "tran", "cdf", "prob", "sample", "cache", "loss", "orbit"};
        }
        if ("jmt".equals(family)) {
            return new String[]{"avg", "tran", "cdf", "prob", "tranprob", "sample"};
        }
        if ("ln".equals(family)) {
            return new String[]{"avg", "tran", "cdf", "sens"};
        }
        if ("env".equals(family)) {
            return new String[]{"avg", "tran"};
        }
        return new String[]{"avg"};
    }

    /**
     * What KIND of answer a method returns: exact, approx, bound or simulation.
     *
     * <p>"simulation" is not decided here: isStochastic is the solver's own
     * isStochasticMethod, which already tokenizes qualified and
     * runtime-resolved names and is the only place that knowledge lives.
     *
     * <p>"exact" IS CLAIMED ONLY WHERE IT IS TRUE OF THIS MODEL, never of the
     * algorithm in the abstract. Exactness of a normalizing constant or of mean
     * value analysis is a property of the product-form model it is computed on,
     * and of the QBD shape for the matrix analytic methods, so both conditions
     * are passed in and a method that needs one reports "approx" without it.
     * The bias is deliberate: an under-claimed "approx" costs a user a better
     * method they could have had, an over-claimed "exact" costs them a wrong
     * number they trusted.
     *
     * <p>A CACHE IS THE THIRD CONDITION, and it is the over-claim the bias
     * above exists to prevent. snHasProductForm answers about the QUEUEING
     * network and knows nothing of a cache: the hit/miss split is a class switch
     * whose probabilities are not routing data but the output of a cache model,
     * so a network holding one reads as product form and "mva.exact" would be
     * labelled exact on it, although exact MVA is then off by double-digit
     * percentages at the hit station. The analytic families are conditioned on
     * it; SolverCTMC is NOT, because its state space carries the cache contents
     * and it is exact there.
     *
     * @param family        the method family
     * @param method        the unqualified method name
     * @param isStochastic  the solver's own isStochasticMethod verdict
     * @param isProductForm whether the model has a product-form solution
     * @param isQbdShape    whether the model is one queueing station fed by a Source
     * @param hasCache      whether the model holds a Cache node
     * @return one of the SolverCandidate CLASS_ constants
     */
    public static String methodClass(String family, String method, boolean isStochastic,
                                     boolean isProductForm, boolean isQbdShape,
                                     boolean hasCache) {
        if ("ba".equals(family)) {
            // Bounds are what SolverBA is for; every one of its methods returns
            // a bracket rather than an estimate.
            return SolverCandidate.CLASS_BOUND;
        }
        if (isStochastic) {
            return SolverCandidate.CLASS_SIMULATION;
        }
        if ("ctmc".equals(family)) {
            // The generator is solved as written, so every state-space route is
            // exact. "mdd" is exact on a product-form model and an
            // approximation otherwise.
            if ("mdd".equals(method)) {
                return exactIf(isProductForm);
            }
            return SolverCandidate.CLASS_EXACT;
        }
        if ("nc".equals(family)) {
            // The normalizing-constant routes that evaluate G exactly rather
            // than expanding or estimating it. The asymptotic expansions
            // (pana, le, kt, bk, gm, ...) and the non-product-form
            // "morrison" are approximations by construction and are left out.
            // "cftp" samples the product-form law itself; "cftp.approx" says in
            // its own name that it stops before coalescence, so it falls through.
            if (in(method, "exact", "divdiff", "ca", "comom", "comomld", "rec", "ms",
                    "cub", "rgf", "cftp")) {
                return exactIf(isProductForm && !hasCache);
            }
            return SolverCandidate.CLASS_APPROX;
        }
        if ("mva".equals(family)) {
            // Exact MVA; every "amva.*" arm is an approximation, and so are the
            // open-network QNA transforms.
            if (in(method, "exact", "mva")) {
                return exactIf(isProductForm && !hasCache);
            }
            return SolverCandidate.CLASS_APPROX;
        }
        if ("jmt".equals(family)) {
            // JMVA's exact algorithms. "jsim" (and its transient ensemble under
            // "default") is simulation and never reaches here.
            if (in(method, "jmva.mva", "jmva.recal", "jmva.comom", "jmva.treeconv")) {
                return exactIf(isProductForm && !hasCache);
            }
            return SolverCandidate.CLASS_APPROX;
        }
        if ("mam".equals(family)) {
            // The QBD is solved exactly on the shape it is stated for, one
            // queueing station fed by a Source. Everything named "dec.*" is a
            // decomposition of a larger network into such queues and is
            // therefore an approximation of it.
            if (in(method, "default", "mna", "ldqbd", "bgchain", "retrial")) {
                return exactIf(isQbdShape);
            }
            return SolverCandidate.CLASS_APPROX;
        }
        if ("ag".equals(family)) {
            // Every RCAT arm estimates the reversed rate of each synchronising
            // action and iterates to a fixed point, an approximation by
            // construction; SolverAG's "exact" is a vestigial alias that warns
            // and runs "inap", so nothing here is claimed exact.
            return SolverCandidate.CLASS_APPROX;
        }
        return SolverCandidate.CLASS_APPROX;
    }

    private static String exactIf(boolean cond) {
        return cond ? SolverCandidate.CLASS_EXACT : SolverCandidate.CLASS_APPROX;
    }

    /**
     * Which solvers and solver methods can analyze this model: the runnable
     * pairs, for every measure.
     *
     * @return one row per runnable (family, method) pair
     */
    public List<SolverCandidate> findSolver() {
        return findSolver("", false);
    }

    /**
     * Which solvers and solver methods can analyze this model, and for the ones
     * that cannot, why not.
     *
     * <p>One row per (family, method) pair AUTO can be asked for; see
     * {@link SolverCandidate} for the columns.
     *
     * <p>THE GATE IS NOT A SECOND ONE. It is the gate chooseSolverRanked applies
     * before delegating, asked of every candidate instead of of the first
     * feasible one; {@link #listValidMethods} is the method column of the
     * runnable rows, so the two cannot disagree. The REASON the gate produced is
     * kept rather than discarded, and the answer carries the two facts a caller
     * needs in order to choose among the survivors: whether the method is exact
     * on this model, and which measures it can report.
     *
     * <p>WHY A REASON HAS TO BE RECONSTRUCTED for some rows. The base
     * supportsModelMethod returns a reason that names no feature when the solver
     * does not diverge per method, since it then falls back to supports(model),
     * which answers with a bare boolean. That is enough for a gate, which only
     * has to stop the run, and not enough for a report, whose whole content is
     * the explanation. So a refused row is re-asked against the solver's own
     * feature set, which is where the offending feature names are.
     *
     * @param metric  a measure group ("cdf") or the accessor that returns it
     *                ("getCdfRespT"); "" or "any" keeps every pair
     * @param showAll keep the refused pairs too, with the reason each was refused
     * @return the rows, in family order
     */
    public List<SolverCandidate> findSolver(String metric, boolean showAll) {
        String group = metricGroupOf(metric);
        if (group.isEmpty() && metric != null && !metric.isEmpty()
                && !"any".equalsIgnoreCase(metric) && !"all".equalsIgnoreCase(metric)) {
            throw new jline.io.LineInputException(ErrorId.input("Argument"), "'" + metric
                    + "' names no measure. Pass a group ("
                    + String.join(", ", metricGroups())
                    + ") or the accessor that returns it, e.g. 'getCdfRespT'.");
        }

        // The three model properties an exactness claim can rest on, evaluated
        // once: a method whose exactness needs one of them reports "approx"
        // without it, see methodClass.
        boolean isProductForm = false;
        boolean isQbdShape = false;
        boolean hasCache = false;
        isProductForm = model.hasProductFormSolution();
        NetworkStruct sn = model.getStruct(false);
        int nsources = 0;
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Source) {
                nsources++;
            }
        }
        boolean allOpen = sn.njobs.length() > 0;
        for (int r = 0; r < sn.njobs.length(); r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                allOpen = false;
            }
        }
        isQbdShape = allOpen && (sn.nstations - nsources) == 1;
        for (NodeType t : sn.nodetype) {
            if (t == NodeType.Cache) {
                hasCache = true;
            }
        }

        SolverOptions probeOptions = this.options.copy();
        probeOptions.verbose = VerboseLevel.SILENT;
        probeOptions.method = METHOD_DEFAULT;

        // A REPORT MUST NOT PRINT. Asking a solver whether it supports the model
        // runs FeatureSet.supports, which warns naming the missing feature: a
        // side effect that is right on the solve path, where nobody asked to be
        // told, and wrong here, where every refused row would raise one and the
        // answer IS the table.
        VerboseLevel savedVerbose = GlobalConstants.getVerbose();
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
        List<SolverCandidate> rows = new ArrayList<SolverCandidate>();
        try {
            for (String family : familyNames()) {
                String[] groups = familyMetrics(family);
                if (!group.isEmpty() && !contains(groups, group)) {
                    continue;
                }
                Object probe;
                List<String> declared;
                try {
                    probe = buildFamilySolver(family, probeOptions);
                    declared = NetworkSolver.declaredValidMethods(probe);
                } catch (LineUnsupportedException | jline.io.LineExternalException e) {
                    // A family that cannot even be instantiated here (ln, env
                    // and uq take another model type) contributes nothing:
                    // there is no solver to report on and no gate to ask.
                    continue;
                }
                if (declared == null) {
                    continue;
                }
                String metricList = String.join(",", groups);
                // Once per family, not once per refused row: the flat feature
                // set does not vary with the method, and a family that refuses
                // every one of its forty methods would otherwise recompute the
                // same comparison forty times.
                String famFeatureReason = featureReason(probe);
                for (String name : declared) {
                    // Dedicated reward estimates are outside AUTO's metric catalog.
                    if (family.equals("ssa") && name.equals("mlmc")) continue;
                    if (name.startsWith(family + ".")) {
                        // A spelling already qualified with its own family.
                        // SolverFluid declares both "dae" and "fld.dae" so
                        // that its own gate takes either, and prefixing the
                        // family again yields "fld.fld.dae": a method name that
                        // does resolve, but that names the same method twice and
                        // would double every fluid row of this report.
                        continue;
                    }
                    if (isMethodAlias(family, name, declared)) {
                        // The same duplication under a different prefix.
                        // SolverMVA advertises every AMVA name twice, plain and
                        // "amva."-prefixed, and its dispatch strips the prefix,
                        // so the two spellings are one algorithm. The plain
                        // spelling is the one kept.
                        continue;
                    }
                    // Gated as the method the name RUNS AS, through the very call
                    // runAnalyzerChecks makes, so a row called runnable is a run the
                    // gate admits and a refused row is one it refuses.
                    String[] verdict = gateVerdict(probe, name, probeOptions);
                    String reason = verdict[0];
                    String resolved = verdict[1];
                    boolean ok = reason.isEmpty();
                    if (!ok && isGenericReason(reason)) {
                        // A SPECIFIC GATE REASON WINS; the feature-set names
                        // only replace a generic one ("Some features are not
                        // supported by the chosen solver", which names none) or
                        // fill an empty one. Getting this the other way round
                        // buried real reasons under a list of every feature the
                        // model uses, for any solver whose feature set answers a
                        // different question than "what do I accept".
                        if (!famFeatureReason.isEmpty()) {
                            reason = famFeatureReason;
                        } else if (reason.isEmpty()) {
                            reason = "This solver refuses the model through its own "
                                    + "structural check.";
                        }
                    }
                    if (ok) {
                        reason = "";
                    }
                    if (!resolved.equals(name)) {
                        // The verdict is about the method the name RESOLVED to,
                        // which a reader of the row cannot otherwise know: 'default'
                        // refused for "(feature: Join)" reads as nonsense until it
                        // says it ran as rqna, and a runnable 'mfq' on a tandem is
                        // honest only if the row says it runs as matrix.
                        reason = ("'" + name + "' runs as '" + resolved + "' on this model. "
                                + reason).trim();
                    }
                    if (!ok && !showAll) {
                        continue;
                    }
                    rows.add(new SolverCandidate(family, family + "." + name, ok,
                            methodClass(family, name, stochasticVerdict(probe, name),
                                    isProductForm, isQbdShape, hasCache),
                            metricList, reason));
                }
            }
        } finally {
            GlobalConstants.setVerbose(savedVerbose);
        }
        return rows;
    }

    /**
     * findSolver for a LayeredNetwork, which this class does not otherwise
     * solve: its constructor takes a Network, and buildFamilySolver says so.
     *
     * <p>THE FAMILY SET IS THE ONE THAT CAN BE BUILT OVER A LayeredNetwork, and
     * not a shorter hand-picked list. MATLAB's familyAcceptsModelClass admits
     * every family for a layered model and lets the ones that cannot be
     * constructed drop out, which is how "ldes" stays in -- it analyzes an LQN
     * natively -- while mva, nc, ctmc and the rest fall away because their
     * constructors take a Network. Naming only "ln" and "lqns" here would have
     * hidden the LDES row that MATLAB and native python both report.
     *
     * @param model   the layered model
     * @param metric  a measure group or the accessor that returns it; "" keeps all
     * @param showAll keep the refused pairs too
     * @return the rows, in family order
     */
    public static List<SolverCandidate> findSolverLayered(LayeredNetwork model, String metric,
                                                          boolean showAll) {
        String group = metricGroupOf(metric);
        if (group.isEmpty() && metric != null && !metric.isEmpty()
                && !"any".equalsIgnoreCase(metric) && !"all".equalsIgnoreCase(metric)) {
            throw new jline.io.LineInputException(ErrorId.input("Argument"), "'" + metric
                    + "' names no measure. Pass a group ("
                    + String.join(", ", metricGroups())
                    + ") or the accessor that returns it, e.g. 'getCdfRespT'.");
        }
        SolverOptions probeOptions = new SolverOptions();
        probeOptions.verbose = VerboseLevel.SILENT;
        probeOptions.method = METHOD_DEFAULT;

        VerboseLevel savedVerbose = GlobalConstants.getVerbose();
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
        List<SolverCandidate> rows = new ArrayList<SolverCandidate>();
        try {
            String[] families = new String[]{"ldes", "ln", "lqns"};
            for (String family : families) {
                String[] groups = familyMetrics(family);
                if (!group.isEmpty() && !contains(groups, group)) {
                    continue;
                }
                Object probe;
                List<String> declared;
                try {
                    if ("ln".equals(family)) {
                        probe = new SolverLN(model, probeOptions);
                    } else if ("lqns".equals(family)) {
                        probe = new jline.solvers.wrappers.lqns.SolverLQNS(model, probeOptions);
                    } else {
                        probe = new jline.solvers.ldes.SolverLDES(model, probeOptions);
                    }
                    declared = NetworkSolver.declaredValidMethods(probe);
                } catch (LineUnsupportedException | jline.io.LineExternalException e) {
                    // SolverLQNS without the lqns binary is the case this
                    // catches: no solver to report on and no gate to ask.
                    continue;
                }
                if (declared == null) {
                    continue;
                }
                String metricList = String.join(",", groups);
                for (String name : declared) {
                    // Dedicated reward estimates are outside AUTO's metric catalog.
                    if (family.equals("ssa") && name.equals("mlmc")) continue;
                    if (name.startsWith(family + ".")) {
                        continue;
                    }
                    String reason = gateReason(probe, name);
                    boolean ok = reason.isEmpty();
                    if (!ok && !showAll) {
                        continue;
                    }
                    // No product-form or QBD claim is made for a layered model:
                    // no layered solver is exact, which is what chooseSolverExact
                    // already records by ranking the NC layers first and calling
                    // them the closest available.
                    rows.add(new SolverCandidate(family, family + "." + name, ok,
                            methodClass(family, name, stochasticVerdict(probe, name), false, false,
                                    false),
                            metricList, ok ? "" : reason));
                }
            }
        } finally {
            GlobalConstants.setVerbose(savedVerbose);
        }
        return rows;
    }

    /**
     * findSolver for an Environment, which this class does not otherwise report on: the Network walk
     * builds every family over a Network, and the only family that takes an Environment is "env".
     * Its stage models are solved by SolverAUTO itself (MATLAB's LINE per submodel), so the probe is the
     * unqualified SolverENV, and a method name qualified by another family is not repeated here.
     *
     * @param model   the random environment
     * @param metric  a measure group or the accessor that returns it; "" keeps all
     * @param showAll keep the refused pairs too
     * @return the rows, one per (env, method) pair
     */
    public static List<SolverCandidate> findSolverEnvironment(jline.lang.Environment model, String metric,
                                                              boolean showAll) {
        String group = metricGroupOf(metric);
        if (group.isEmpty() && metric != null && !metric.isEmpty()
                && !"any".equalsIgnoreCase(metric) && !"all".equalsIgnoreCase(metric)) {
            throw new jline.io.LineInputException(ErrorId.input("Argument"), "'" + metric
                    + "' names no measure. Pass a group ("
                    + String.join(", ", metricGroups())
                    + ") or the accessor that returns it, e.g. 'getCdfRespT'.");
        }
        List<SolverCandidate> rows = new ArrayList<SolverCandidate>();
        String family = "env";
        String[] groups = familyMetrics(family);
        if (!group.isEmpty() && !contains(groups, group)) {
            return rows;
        }
        SolverOptions probeOptions = new SolverOptions();
        probeOptions.verbose = VerboseLevel.SILENT;
        probeOptions.method = METHOD_DEFAULT;

        VerboseLevel savedVerbose = GlobalConstants.getVerbose();
        GlobalConstants.setVerbose(VerboseLevel.SILENT);
        try {
            Object probe;
            List<String> declared;
            try {
                SolverOptions inner = new SolverOptions();
                inner.verbose = VerboseLevel.SILENT;
                probe = new SolverENV(model, stageSolvers(model, null, inner), probeOptions);
                declared = NetworkSolver.declaredValidMethods(probe);
            } catch (LineUnsupportedException | jline.io.LineExternalException e) {
                // A stage no solver accepts leaves no probe to ask.
                return rows;
            }
            if (declared == null) {
                return rows;
            }
            String metricList = String.join(",", groups);
            for (String name : declared) {
                if (name.startsWith(family + ".")) {
                    continue;
                }
                String reason = gateReason(probe, name);
                boolean ok = reason.isEmpty();
                if (!ok && !showAll) {
                    continue;
                }
                rows.add(new SolverCandidate(family, family + "." + name, ok,
                        methodClass(family, name, stochasticVerdict(probe, name), false, false, false),
                        metricList, ok ? "" : reason));
            }
        } finally {
            GlobalConstants.setVerbose(savedVerbose);
        }
        return rows;
    }

    /** Array membership; the varargs {@code in} above cannot also take a String[]. */
    private static boolean contains(String[] hay, String needle) {
        for (String h : hay) {
            if (h.equals(needle)) {
                return true;
            }
        }
        return false;
    }

    /**
     * Does the reason say only that SOME feature is unsupported, without naming
     * one? That is the sentence the shared base gate returns, and the one worth
     * replacing with the offending feature names. Empty counts: a gate that
     * answered with a bare boolean said nothing at all.
     */
    private static boolean isGenericReason(String reason) {
        if (reason == null || reason.isEmpty()) {
            return true;
        }
        return reason.toLowerCase().contains("features are not supported")
                && !reason.contains("(feature:");
    }

    /**
     * The method-level gate: "" when the pair runs, the reason for a refusal
     * otherwise. Terminal errors propagate. The base supportsModelMethod already falls
     * back to the flat supports(model) for a solver that does not diverge per
     * method, so this one call is both gates.
     */
    private static String gateReason(Object probe, String method) {
        if (!(probe instanceof Solver)) {
            return "";
        }
        try {
            String reason = ((Solver) probe).supportsModelMethod(method);
            return reason == null ? "" : reason;
        } catch (Exception e) {
            throwIfTerminal(e);
            // A gate that raises has said something, and it is the only thing it
            // can say about this pair; reporting it beats swallowing it and
            // calling the pair runnable.
            String msg = e.getMessage();
            return (msg == null || msg.isEmpty()) ? e.toString() : msg;
        }
    }

    /**
     * The method-level gate asked through {@link Solver#supportsResolvedMethod},
     * returning {reason, resolved}, where reason is "" when the
     * pair runs and resolved is the method the name runs as on this model. The
     * probe is asked with the options the run would carry (AUTO's own, method
     * set to the name), which is what a resolution may read. A probe that is not
     * a Solver has no resolution step and no gate. Mirrors MATLAB findSolver's
     * gateVerdict.
     */
    private static String[] gateVerdict(Object probe, String method, SolverOptions probeOptions) {
        if (!(probe instanceof Solver)) {
            return new String[]{"", method};
        }
        try {
            SolverOptions own = ((Solver) probe).getOptions();
            SolverOptions opts = (own != null ? own : probeOptions).copy();
            opts.method = method;
            Solver.ResolvedVerdict v = ((Solver) probe).supportsResolvedMethod(opts);
            String resolved = v.method == null ? method : v.method;
            return new String[]{v.ok ? "" : v.reason, resolved};
        } catch (Exception e) {
            throwIfTerminal(e);
            // A gate that raises has said something, and it is the only thing it
            // can say about this pair; reporting it beats swallowing it and
            // calling the pair runnable.
            String msg = e.getMessage();
            return new String[]{(msg == null || msg.isEmpty()) ? e.toString() : msg, method};
        }
    }

    /**
     * isStochasticMethod asked without letting it raise; a solver that cannot
     * classify a name is taken at its class default, deterministic.
     */
    private static boolean stochasticVerdict(Object probe, String method) {
        if (!(probe instanceof Solver)) {
            return false;
        }
        try {
            return ((Solver) probe).isStochasticMethod(method);
        } catch (LineUnsupportedException e) {
            return false;
        }
    }

    /**
     * The offending feature names, or "" when the solver's feature set accepts
     * the model. The empty answer is meaningful and not a failure: it says the
     * refusal came from somewhere the feature set cannot see, so the caller
     * should keep whatever the gate itself said.
     *
     * <p>getFeatureSet is static on every solver and is not declared by any
     * shared supertype, so it is reached by reflection rather than by a cast.
     */
    private String featureReason(Object probe) {
        try {
            java.lang.reflect.Method m = probe.getClass().getMethod("getFeatureSet");
            Object fs = m.invoke(null);
            if (!(fs instanceof FeatureSet)) {
                return "";
            }
            // A SOLVER THAT DECLARES NOTHING HAS NO ENVELOPE, and a
            // missing-feature list against an empty set is not an explanation:
            // it is every feature the model uses. Such a refusal is structural,
            // so the caller keeps the gate's own words instead.
            FeatureSet declared = (FeatureSet) fs;
            boolean any = false;
            for (String feature : declared.featureNames()) {
                if (declared.inspectFeature(feature)) {
                    any = true;
                    break;
                }
            }
            if (!any) {
                return "";
            }
            return FeatureSet.supportsReason(declared, model.getUsedLangFeatures());
        } catch (NoSuchMethodException | IllegalAccessException e) {
            // no public static getFeatureSet on this solver: no envelope to compare against
            return "";
        } catch (java.lang.reflect.InvocationTargetException e) {
            Throwable c = e.getCause();
            if (c instanceof RuntimeException) {
                throw (RuntimeException) c;
            }
            if (c instanceof Error) {
                throw (Error) c;
            }
            throw new jline.io.LineInternalException(ErrorId.internal("Reflection"),
                    "getFeatureSet raised a checked exception", c);
        }
    }

    /**
     * Union of the feature sets of every solver AUTO can delegate to: a model
     * AUTO can analyze is one that at least one candidate supports.
     *
     * @return the union feature set over all candidate solvers
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        FeatureSet[] sets = new FeatureSet[]{
                SolverMVA.getFeatureSet(), SolverNC.getFeatureSet(),
                SolverMAM.getFeatureSet(), SolverFluid.getFeatureSet(),
                SolverSSA.getFeatureSet(),
                SolverCTMC.getFeatureSet(), SolverLDES.getFeatureSet()};
        for (FeatureSet fs : sets) {
            for (String feature : fs.featureNames()) {
                if (fs.inspectFeature(feature)) {
                    featSupported.setTrue(feature);
                }
            }
        }
        return featSupported;
    }

    /**
     * Get the name of the selected solver
     */
    public String getSelectedSolverName() {
        if (compositeModel != null) {
            return compositeSelected != null ? compositeSelected.getName() : "none";
        }
        if (priorRouted) {
            return uqSolver().getName();
        }
        return selectedSolver != null ? selectedSolver.getName() : "none";
    }

    /**
     * If a delegate solver has been selected, classify by it (once run, it
     * knows the method it resolved at runtime). Before selection, the
     * delegate choice is unknown, so classify conservatively: true if any
     * candidate is stochastic.
     *
     * @return true if the (prospective) delegate returns stochastic estimates
     */
    @Override
    public boolean isStochastic() {
        if (compositeModel != null) {
            if (compositeSelected != null) {
                return compositeSelected.isStochastic();
            }
            for (Solver c : compositeSlots) {
                if (c != null && c.isStochastic()) {
                    return true;
                }
            }
            return false;
        }
        if (priorRouted) {
            return uqSolver().isStochastic();
        }
        if (selectedSolver != null) {
            return selectedSolver.isStochastic();
        }
        if (candidates != null) {
            for (NetworkSolver solver : candidates) {
                if (solver != null && solver.isStochastic()) {
                    return true;
                }
            }
        }
        return false;
    }

    // ------------------------------------------------------------------
    // Method name resolution.
    //
    // Port of @@SolverAUTO/resolveMethodToken.m, familyAlias, familyNames,
    // selectionIntents, familyDeclaringMethod and buildFamilySolver.
    //
    // WHY IT MATTERS. Switching on selectionMethod alone, with a `default:` arm
    // falling through to the heuristic, would SILENTLY IGNORE every method name
    // that is not an intent: SolverAUTO(model, "nc.comom") would run the ranked
    // heuristic and answer with whatever it picked, under the caller's name.
    // MATLAB, native python and the C++ port all resolve the method name first
    // and error on one no family owns.
    // ------------------------------------------------------------------

    /**
     * Tokens that state what the solution is for, rather than naming an algorithm:
     * the AUTO row of doc/line-methods.json without the "auto" alias, which the
     * token resolution maps to "default" first.
     */
    public static String[] selectionIntents() {
        List<String> intents = new ArrayList<String>(jline.solvers.MethodRegistry.methods("AUTO"));
        intents.remove("auto");
        return intents.toArray(new String[0]);
    }

    /**
     * Method families, in the order in which an unqualified method name is looked up.
     *
     * <p>"ag" SITS AFTER "mam", whose RCAT names it took over, and is a family
     * for the METHOD NAME and REPORT tables only: LINE(model, "ag.inap") and
     * model.help() reach SolverAG through it. It is deliberately NOT a candidate
     * of the automatic ranking (initializeCandidates builds that list by hand)
     * and NOT in the feature-set union of getFeatureSet, so a G-network is still
     * refused by "default" and has to be asked for by name; see
     * _kb/06-solver-catalog.md, "SolverAG owns the RCAT methods".
     */
    public static String[] familyNames() {
        return new String[]{"mva", "nc", "ctmc", "fld", "mam", "ag", "ba", "ssa", "ldes", "jmt",
                "ln", "env", "lqns", "uq"};
    }

    /**
     * The prefixes under which a family advertises a SECOND SPELLING of a
     * method it already declares plainly.
     *
     * <p>THIS IS A DECLARATION, not a derivation, and belongs beside
     * familyMetrics and methodClass for the same reason: the knowledge lives in
     * the solver's own dispatch (SolverMVA strips a leading "amva." before
     * selecting an algorithm) and no accessor exposes it, so a family that gains
     * or loses an alias spelling must be edited into all four copies in the SAME
     * change. An omission does not fail; it puts the same algorithm in the
     * report twice.
     *
     * @param family the method family
     * @return the alias prefixes, empty when the family advertises none
     */
    public static String[] methodAliasPrefixes(String family) {
        if ("mva".equals(family)) {
            return new String[]{"amva."};
        }
        return new String[0];
    }

    /**
     * Is {@code name} a second spelling of another method this family declares?
     *
     * <p>The remainder has to be declared too, which is what keeps the rule from
     * eating a genuine method that merely starts with the prefix: it is an alias
     * only when the thing it aliases is there beside it.
     *
     * @param family   the method family
     * @param name     the declared method name under test
     * @param declared every method name the family declares on this model
     * @return true when the name only respells one of the others
     */
    public static boolean isMethodAlias(String family, String name, List<String> declared) {
        for (String prefix : methodAliasPrefixes(family)) {
            if (name.length() > prefix.length() && name.startsWith(prefix)
                    && declared.contains(name.substring(prefix.length()))) {
                return true;
            }
        }
        return false;
    }

    /**
     * Canonical family of a method name, or "" when the method name names none.
     *
     * @param name the token to classify
     * @return the family name, or "" when the method name names no family
     */
    public static String familyAlias(String name) {
        if (name == null || name.isEmpty()) {
            return "";
        }
        String n = name.toLowerCase();
        if (n.equals("mam")) return "mam";
        if (n.equals("ag")) return "ag";
        if (n.equals("mva")) return "mva";
        if (n.equals("nc")) return "nc";
        if (n.equals("fld") || n.equals("fluid")) return "fld";
        if (n.equals("jmt")) return "jmt";
        if (n.equals("ssa")) return "ssa";
        if (n.equals("ctmc")) return "ctmc";
        if (n.equals("ldes") || n.equals("des")) return "ldes";
        if (n.equals("ba")) return "ba";
        if (n.equals("env")) return "env";
        if (n.equals("ln")) return "ln";
        if (n.equals("lqns") || n.equals("lqsim") || n.equals("qns")) return "lqns";
        if (n.equals("uq")) return "uq";
        return "";
    }

    /** A method name split into a selection intent, or a family plus its submethod. */
    public static final class AutoToken {
        /** "intent" or "family". */
        public final String kind;
        /** The intent, when kind is "intent"; the family name otherwise. */
        public final String family;
        /** The method handed to the family; "default" for a bare family name. */
        public final String submethod;

        AutoToken(String kind, String family, String submethod) {
            this.kind = kind;
            this.family = family;
            this.submethod = submethod;
        }
    }

    /**
     * Find the family that declares an unqualified algorithm name, by asking each
     * family for its own method list. Keeping the question there avoids a second
     * copy of the name table here, which would drift.
     *
     * @param token the unqualified algorithm name
     * @return the family that declares it, or "" when none does
     */
    public String familyDeclaringMethod(String token) {
        SolverOptions probeOptions = new SolverOptions();
        probeOptions.verbose = VerboseLevel.SILENT;
        probeOptions.method = METHOD_DEFAULT;
        for (String fam : familyNames()) {
            try {
                Object probe = buildFamilySolver(fam, probeOptions);
                List<String> declared = NetworkSolver.declaredValidMethods(probe);
                if (declared == null) {
                    continue;
                }
                for (String d : declared) {
                    if (d.equalsIgnoreCase(token)) {
                        return fam;
                    }
                }
            } catch (LineUnsupportedException | jline.io.LineExternalException e) {
                // A family that cannot even be instantiated on this model cannot
                // own the token; the next one is asked instead.
            }
        }
        return "";
    }

    /**
     * Split a method name into a selection intent, or into a family and the
     * submethod handed to it. A qualified method name "family.submethod" KEEPS its
     * submethod: dropping it would silently downgrade a pinned method to the
     * family default.
     *
     * @param token the requested method name, may be null
     * @return the resolved token
     * @throws RuntimeException when no family owns the method name
     */
    public AutoToken resolveMethodToken(String token) {
        String tok = (token == null || token.isEmpty()) ? METHOD_DEFAULT : token;
        if ("auto".equalsIgnoreCase(tok)) {
            tok = METHOD_DEFAULT;
        }
        for (String intent : selectionIntents()) {
            if (intent.equalsIgnoreCase(tok)) {
                return new AutoToken("intent", intent.toLowerCase(), METHOD_DEFAULT);
            }
        }
        int dot = tok.indexOf('.');
        String head = dot < 0 ? tok : tok.substring(0, dot);
        String rest = dot < 0 ? "" : tok.substring(dot + 1);
        if ("qns".equalsIgnoreCase(head)) {
            // "qns" and "qns.<m>" are SolverLQNS method names in their own right, so
            // the whole name is the submethod of the lqns family.
            return new AutoToken("family", "lqns", tok.toLowerCase());
        }
        String fam = familyAlias(head);
        if (!rest.isEmpty() && "fluid".equalsIgnoreCase(head)) {
            // bare "fluid" is an input alias of the "fld" family; the qualified spelling is "fld.<m>" only
            fam = "";
        }
        if (!fam.isEmpty()) {
            // A bare family name means its default method; for bounds the
            // default is the composite tightest-of-all family, not a single one.
            String sub = rest.isEmpty() ? ("ba".equals(fam) ? "auto" : METHOD_DEFAULT) : rest;
            return new AutoToken("family", fam, sub);
        }
        // Unqualified algorithm name, e.g. "comom" or "gb.upper". The family
        // that declares it owns it, so the name table stays in the families.
        fam = familyDeclaringMethod(tok);
        if (!fam.isEmpty()) {
            return new AutoToken("family", fam, tok);
        }
        StringBuilder fams = new StringBuilder();
        for (String f : familyNames()) {
            if (fams.length() > 0) fams.append(", ");
            fams.append(f);
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Method"), "Unrecognized method '" + tok
                + "'. Valid tokens are a selection intent (default, heur, sim, exact, fast, "
                + "accurate, bound), a method family (" + fams
                + "), or a qualified method name such as 'nc.comom'.");
    }

    /**
     * The default options of a method family, read off a solver built with its own no-argument
     * constructor so that the options subclass (LDESOptions, NCOptions, ...) is the family's own.
     *
     * @param family the family name
     * @return the family's default options
     */
    private SolverOptions familyDefaultOptions(String family) {
        if ("mam".equals(family)) return new SolverMAM(model).options;
        if ("ag".equals(family)) return new SolverAG(model).options;
        if ("mva".equals(family)) return new SolverMVA(model).options;
        if ("nc".equals(family)) return new SolverNC(model).options;
        if ("fld".equals(family)) return new SolverFluid(model).options;
        if ("jmt".equals(family)) return new jline.solvers.wrappers.jmt.SolverJMT(model).options;
        if ("ssa".equals(family)) return new SolverSSA(model).options;
        if ("ctmc".equals(family)) return new SolverCTMC(model).options;
        if ("ldes".equals(family)) return new SolverLDES(model).options;
        if ("ba".equals(family)) return new SolverBA(model).options;
        if ("lqns".equals(family)) return new jline.solvers.wrappers.lqns.SolverLQNS(model).options;
        // A family that does not solve a Network: buildFamilySolver refuses it by name.
        return ((NetworkSolver) buildFamilySolver(family, this.options.copy())).options;
    }

    /**
     * Overlay on {@code base} every option of {@code user} that differs from the generic
     * {@code generic} defaults, comparing the {@code config} block one level down. Mirrors the
     * reference's optionsDelta + mergeOptions. A field of a type without value equality
     * (ODESolvers, QrfParams) counts as unchanged, so the family keeps its own.
     *
     * @param user    the options the caller gave SolverAUTO
     * @param generic the generic defaults, against which a change is detected
     * @param base    the family's own defaults, which are modified and returned
     * @return {@code base} with the caller's changes applied
     */
    static SolverOptions overlayChanged(SolverOptions user, SolverOptions generic, SolverOptions base) {
        overlayFields(SolverOptions.class, user, generic, base);
        if (user.config != null && generic.config != null && base.config != null) {
            overlayFields(SolverOptions.Config.class, user.config, generic.config, base.config);
        }
        return base;
    }

    private static void overlayFields(Class<?> cls, Object user, Object generic, Object base) {
        for (java.lang.reflect.Field f : cls.getFields()) {
            int mod = f.getModifiers();
            if (java.lang.reflect.Modifier.isStatic(mod) || java.lang.reflect.Modifier.isFinal(mod)
                    || "config".equals(f.getName())) {
                continue;
            }
            try {
                Object uv = f.get(user);
                if (!sameOptionValue(uv, f.get(generic))) {
                    f.set(base, uv);
                }
            } catch (IllegalAccessException e) {
                throw new IllegalStateException("Option field " + f.getName() + " is not accessible", e);
            }
        }
    }

    private static boolean sameOptionValue(Object a, Object b) {
        if (a == b) return true;
        if (a == null || b == null) return false;
        if (a.getClass().isArray()) return java.util.Objects.deepEquals(a, b);
        if (a instanceof Number || a instanceof String || a instanceof Boolean || a instanceof Character
                || a instanceof Enum || a instanceof Matrix || a instanceof List) {
            return a.equals(b);
        }
        return true;
    }

    /**
     * Instantiate the solver of a method family. {@code options.method} already
     * holds the submethod resolved by {@link #resolveMethodToken}, so a pinned
     * method reaches the family that runs it.
     *
     * @param family  the family name
     * @param options the options, carrying the resolved submethod
     * @return the family's solver
     */
    public Object buildFamilySolver(String family, SolverOptions options) {
        requireNetwork("buildFamilySolver");
        return newFamilySolver(family, model, options);
    }

    /**
     * Instantiate a Network method family over {@code m}; with null options the family keeps its own
     * defaults. The shared body of {@link #buildFamilySolver} and of the composite inner factories.
     */
    private static Object newFamilySolver(String family, Network m, SolverOptions options) {
        if (options == null) {
            if ("mam".equals(family)) return new SolverMAM(m);
            if ("ag".equals(family)) return new SolverAG(m);
            if ("mva".equals(family)) return new SolverMVA(m);
            if ("nc".equals(family)) return new SolverNC(m);
            if ("fld".equals(family)) return new SolverFluid(m);
            if ("jmt".equals(family)) return new jline.solvers.wrappers.jmt.SolverJMT(m);
            if ("ssa".equals(family)) return new SolverSSA(m);
            if ("ctmc".equals(family)) return new SolverCTMC(m);
            if ("ldes".equals(family)) return new SolverLDES(m);
            if ("ba".equals(family)) return new SolverBA(m);
            if ("lqns".equals(family)) return new jline.solvers.wrappers.lqns.SolverLQNS(m);
        } else {
            if ("mam".equals(family)) return new SolverMAM(m, options);
            if ("ag".equals(family)) return new SolverAG(m, options);
            if ("mva".equals(family)) return new SolverMVA(m, options);
            if ("nc".equals(family)) return new SolverNC(m, options);
            if ("fld".equals(family)) return new SolverFluid(m, options);
            if ("jmt".equals(family)) return new jline.solvers.wrappers.jmt.SolverJMT(m, options);
            if ("ssa".equals(family)) return new SolverSSA(m, options);
            if ("ctmc".equals(family)) return new SolverCTMC(m, options);
            if ("ldes".equals(family)) return new SolverLDES(m, options);
            if ("ba".equals(family)) return new SolverBA(m, options);
            if ("lqns".equals(family)) return new jline.solvers.wrappers.lqns.SolverLQNS(m, options);
        }
        // 'ln' and 'env' take a LayeredNetwork or an Environment rather than a
        // Network: SolverAUTO built over that model class reaches them through
        // buildCompositeFamilySolver. 'uq' is reached through a Prior.
        throw new LineUnsupportedException(ErrorId.unsupported("Method"), "The '" + family
                + "' method family does not solve a Network "
                + "model; build SolverAUTO over the LayeredNetwork or Environment itself, "
                + "or construct Solver" + family.toUpperCase() + " directly.");
    }

    /**
     * Bound-analysis delegate: SolverBA with its own family selection ('auto').
     *
     * @return the lazily created SolverBA instance used by METHOD_BOUND
     */
    private NetworkSolver getBoundSolver() {
        if (boundSolver == null) {
            SolverOptions baOptions = SolverBA.defaultOptions();
            baOptions.method = "auto";
            baOptions.verbose = options.verbose;
            boundSolver = new SolverBA(model, baOptions);
        }
        return boundSolver;
    }

    /**
     * Initialize solver candidates based on model type
     */
    private void initializeCandidates() {
        candidates = new ArrayList<NetworkSolver>();
        solverNameToId = new HashMap<>();

        // A model with a Prior is answered by the UQ ensemble, whose members see
        // concrete distributions; no candidate accepts the Prior itself, and the
        // reference builds no candidate list for it either.
        if (hasPriorParameters(model)) {
            return;
        }

        // Add all solver candidates
        candidates.add(new SolverMVA(model));
        solverNameToId.put("mva", CANDIDATE_MVA);

        candidates.add(new SolverNC(model));
        solverNameToId.put("nc", CANDIDATE_NC);

        candidates.add(new SolverMAM(model));
        solverNameToId.put("mam", CANDIDATE_MAM);

        candidates.add(new SolverFluid(model));
        solverNameToId.put("fld", CANDIDATE_FLUID);
        solverNameToId.put("fluid", CANDIDATE_FLUID);

        candidates.add(new SolverSSA(model));
        solverNameToId.put("ssa", CANDIDATE_SSA);

        // CTMC solver integration
        candidates.add(new SolverCTMC(model));
        solverNameToId.put("ctmc", CANDIDATE_CTMC);

        // LDES solver integration
        candidates.add(new SolverLDES(model));
        solverNameToId.put("ldes", CANDIDATE_LDES);

        // A candidate keeps its own defaults, but a verbosity the caller changed on AUTO reaches it,
        // as the reference's optionsDelta does: otherwise AUTO at SILENT still prints the candidate's
        // completion line, once per solve of an optimiser run. Only verbose is overlaid here.
        if (options.verbose != new SolverOptions().verbose) {
            for (NetworkSolver solver : candidates) {
                solver.options.verbose = options.verbose;
            }
        }

        // Filter candidates by those that support the model
        List<NetworkSolver> supportedCandidates = new ArrayList<NetworkSolver>();
        for (NetworkSolver solver : candidates) {
            // SolverMAM.supports reads the queueing envelope; a stochastic Petri
            // net with an open class is its 'ispn' method's (see ispnPreferred)
            if (solver.supports(model) || (solver instanceof SolverMAM && ispnPreferred())) {
                supportedCandidates.add(solver);
            }
        }
        candidates = supportedCandidates;

        if (candidates.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"), "No solver supports this model");
        }
    }

    /**
     * Override the main run method to ensure proper delegation
     */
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
        // Propagate solver verbose level to global
        if (this.options != null) {
            GlobalConstants.Verbose = options.verbose;
        }
        line_debug(options.verbose, String.format("AUTO solver starting: selectionMethod=%s", selectionMethod));
        if (compositeModel != null) {
            runComposite();
            return;
        }
        // A FAMILY METHOD NAME BYPASSES THE RANKING. The caller named an engine, so
        // running the ranked heuristic instead would answer a different
        // algorithm under their name -- and there is no fallback either, for the
        // same reason an explicit 'bound' request must not degrade.
        if (pinnedSolver != null) {
            line_debug(options.verbose, String.format("AUTO: method token pinned solver=%s, method=%s",
                    pinnedSolver.getName(), pinnedMethod));
            selectedSolver = pinnedSolver;
            pinnedSolver.getAvg();
            copyResultsFromSolver(pinnedSolver);
            if (options.verbose != VerboseLevel.SILENT) {
                System.out.println("SolverAuto: Successfully used " + pinnedSolver.getName());
            }
            return;
        }
        if (priorRouted) {
            line_debug(options.verbose, "AUTO: model has a Prior, delegating to SolverUQ");
            SolverUQ uq = uqSolver();
            uq.runAnalyzer();
            this.result = uq.result;
            if (options.verbose != VerboseLevel.SILENT) {
                System.out.println("SolverAuto: Successfully used " + uq.getName());
            }
            return;
        }
        List<NetworkSolver> fallbacks = candidates;
        if (usesExactRanking()) {
            fallbacks = exactCandidates("getAvg");
            selectedSolver = fallbacks.get(0);
        } else {
            ensureSolverSelected();
        }
        line_debug(options.verbose, String.format("AUTO: selected solver=%s", selectedSolver.getName()));

        // Try the selected solver first by using getAvg() which will trigger runAnalyzer()
        Exception lastFailure = null;
        try {
            selectedSolver.getAvg(); // This will call runAnalyzer() internally
            copyResultsFromSolver(selectedSolver);

            if (options.verbose != VerboseLevel.SILENT) {
                System.out.println("SolverAuto: Successfully used " + selectedSolver.getName());
            }
            return;
        } catch (Exception e) {
            if (options.verbose != VerboseLevel.SILENT) {
                System.out.println("SolverAuto: " + selectedSolver.getName() +
                        " failed: " + e.getMessage());
            }
            // An explicit 'bound' request must not silently degrade to a point
            // estimate from the candidate pool. The wrapper keeps the cause's category.
            if (METHOD_BOUND.equals(selectionMethod)) {
                throw LineException.create(LineException.errorIdOf(e),
                        "SolverAuto: bound analysis failed: " + e.getMessage(), e);
            }
            onCandidateFailure(selectedSolver.getName(), e);
            lastFailure = e;
        }

        // Try other candidates if the selected solver fails
        for (NetworkSolver candidate : fallbacks) {
            if (candidate != selectedSolver) {
                try {
                    line_debug(options.verbose, String.format("AUTO: trying fallback solver=%s", candidate.getName()));
                    if (options.verbose != VerboseLevel.SILENT) {
                        System.out.println("SolverAuto: Trying " + candidate.getName());
                    }

                    candidate.getAvg(); // This will call runAnalyzer() internally
                    copyResultsFromSolver(candidate);
                    selectedSolver = candidate; // Update to successful solver

                    if (options.verbose != VerboseLevel.SILENT) {
                        System.out.println("SolverAuto: Successfully used " + candidate.getName());
                    }
                    return;
                } catch (Exception e) {
                    if (options.verbose == VerboseLevel.DEBUG) {
                        System.out.println("SolverAuto: " + candidate.getName() +
                                " also failed: " + e.getMessage());
                    }
                    onCandidateFailure(candidate.getName(), e);
                    lastFailure = e;
                }
            }
        }

        throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"),
                "SolverAuto: No solver could handle this model", lastFailure);
    }

    /**
     * Decides a failed candidate by the category of its error id
     * (_kb/17-error-vocabulary.md, "SolverAUTO"): unsupported, numerical and
     * external return so the next candidate is tried; input and internal
     * propagate, since no other solver can fix a malformed model or a bug. An
     * unclassified failure (LINE:Error or a foreign exception) still moves on,
     * but with a warning, since it may be a crash rather than a refusal.
     */
    private void onCandidateFailure(String candidate, Exception e) {
        throwIfTerminal(e);
        ErrorId id = LineException.errorIdOf(e);
        if (id.is(ErrorId.NUMERICAL)) {
            line_warning("SolverAUTO", "AUTO candidate %s failed numerically [%s], trying the next one: %s",
                    candidate, id.toString(), e.getMessage());
        }
        if (id.getCategory() == null) {
            line_warning("SolverAUTO", "%s failed with an unclassified error, trying the next candidate: %s",
                    candidate, e.getMessage() == null ? e.toString() : e.getMessage());
        }
    }

    private static void throwIfTerminal(Exception e) {
        // The candidates share ONE wall-clock budget (options.timeout), armed by
        // runAnalyzer around the whole selection, so the next one would start with
        // none left: a timeout is final (MATLAB candidateFailed.m).
        if (jline.util.LineTimeout.isTimeout(e)) {
            if (e instanceof jline.io.LineNumericalException
                    && ErrorId.numerical("Timeout").equals(((LineException) e).getErrorId())) {
                throw (jline.io.LineNumericalException) e;
            }
            throw new jline.io.LineNumericalException(ErrorId.numerical("Timeout"), e.getMessage(), e);
        }
        ErrorId id = LineException.errorIdOf(e);
        if (id.is(ErrorId.INPUT) || id.is(ErrorId.INTERNAL)) {
            if (e instanceof LineException && id.equals(((LineException) e).getErrorId())) {
                throw (LineException) e;
            }
            throw LineException.create(id, e.getMessage(), e);
        }
    }

    /**
     * Force selection of a specific solver
     */
    private void selectForcedSolver(String solverName) {
        Integer solverId = solverNameToId.get(solverName.toLowerCase());
        if (solverId != null && solverId < candidates.size()) {
            selectedSolver = candidates.get(solverId);
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), "Unknown solver: " + solverName);
        }
    }

    /**
     * Select the most appropriate solver based on model characteristics
     */
    private void selectSolver() {
        if (autoOptions.forceSolver != null && !autoOptions.forceSolver.isEmpty()) {
            // Force specific solver
            line_debug(options.verbose, String.format("AUTO: forcing solver=%s", autoOptions.forceSolver));
            selectForcedSolver(autoOptions.forceSolver);
        } else {
            // Automatic selection based on method
            line_debug(options.verbose, String.format("AUTO: selecting solver using method=%s", selectionMethod));
            switch (selectionMethod) {
                case METHOD_DEFAULT:
                case METHOD_HEURISTIC:
                    selectSolverHeuristic();
                    break;
                // case METHOD_AI:  // AI method not yet available
                //     selectSolverAI();
                //     break;
                case METHOD_SIM:
                    selectedSolver = chooseSolverSim("getAvg");
                    if (selectedSolver == null) {
                        selectSolverHeuristic();
                    }
                    break;
                case METHOD_EXACT:
                    selectedSolver = chooseSolverExact("getAvg");
                    if (selectedSolver == null) {
                        throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"),
                                "SolverAuto: no exact solver supports this model; "
                                + "use method 'default' for the approximate heuristic");
                    }
                    break;
                case METHOD_FAST:
                    selectedSolver = chooseSolverRanked(new Class<?>[]{SolverMVA.class,
                            SolverNC.class, SolverFluid.class, SolverMAM.class});
                    if (selectedSolver == null) {
                        selectSolverHeuristic();
                    }
                    break;
                case METHOD_BOUND:
                    selectedSolver = getBoundSolver();
                    break;
                case METHOD_ACCURATE:
                    selectedSolver = chooseSolverRanked(new Class<?>[]{SolverFluid.class,
                            SolverMAM.class, SolverCTMC.class, SolverLDES.class});
                    if (selectedSolver == null) {
                        selectSolverHeuristic();
                    }
                    break;
                default:
                    selectSolverHeuristic();
            }
        }

        if (options.verbose != VerboseLevel.SILENT) {
            System.out.println("SolverAuto: Selected " + selectedSolver.getName());
        }
    }

    // /**
    //  * Select solver using AI-based method (not yet available)
    //  */
    // private void selectSolverAI() {
    //     // Placeholder - would require loading trained model
    //     // For now, fall back to heuristic
    //     selectSolverHeuristic();
    // }

    /**
     * First solver in the ranked order whose feature set accepts the model.
     *
     * @param order candidate solver classes, most preferred first
     * @return the first feasible solver, or null when none qualifies
     */
    private NetworkSolver chooseSolverRanked(Class<?>[] order) {
        return chooseSolverRanked(order, null);
    }

    /**
     * Ranked choice gated on a concrete method. With a non-null methodToken the
     * gate tightens from supports(model) to supportsModelMethod(methodToken),
     * which is where the rules a flat feature set cannot express live (product
     * form for 'exact', finite capacity, NC 'mem' applicability).
     *
     * @param order       ranked candidate classes
     * @param methodToken the method to gate on, or null for the coarse gate
     * @return the first feasible candidate, or null when none qualifies
     */
    private NetworkSolver chooseSolverRanked(Class<?>[] order, String methodToken) {
        for (Class<?> family : order) {
            NetworkSolver solver = rankedCandidate(family, methodToken);
            if (solver != null) {
                return solver;
            }
        }
        return null;
    }

    private NetworkSolver rankedCandidate(Class<?> family, String methodToken) {
        for (NetworkSolver solver : candidates) {
            if (!family.isInstance(solver)) {
                continue;
            }
            try {
                boolean supported = methodToken == null ? solver.supports(model)
                        : solver.supportsModelMethod(methodToken).isEmpty();
                if (supported && (!(solver instanceof SolverCTMC)
                        || SolverCTMC.isStateSpaceTractable(model, solver.getOptions()).ok)) {
                    solver.getOptions().method = methodToken == null ? METHOD_DEFAULT : methodToken;
                    return solver;
                }
            } catch (RuntimeException e) {
                onCandidateFailure(solver.getName(), e);
            }
        }
        return null;
    }

    /**
     * True for a pure stochastic Petri net with an open class: every node is a
     * Place, a Transition, a Source or a Sink, at least one is a Place, and some
     * class is open, so some place may grow without bound. That is the shape the
     * 'ispn' method of SolverMAM solves exactly (Haverkort 1998, ch. 17); its
     * structural requirements are checked by Spn_ispn when it runs. Mirrors
     * MATLAB SolverAUTO.ispnPreferred.
     *
     * @return true when the mean metrics should go to SolverMAM 'ispn'
     */
    private boolean ispnPreferred() {
        NetworkStruct s = getStruct();
        if (s == null || s.nodetype == null) {
            return false;
        }
        boolean hasPlace = false;
        for (NodeType t : s.nodetype) {
            if (t == NodeType.Place) {
                hasPlace = true;
            } else if (t != NodeType.Transition && t != NodeType.Source && t != NodeType.Sink) {
                return false;
            }
        }
        if (!hasPlace || s.njobs == null) {
            return false;
        }
        for (int k = 0; k < s.njobs.length(); k++) {
            if (Double.isInfinite(s.njobs.get(k))) {
                return true;
            }
        }
        return false;
    }

    /**
     * Cache node present: cache metrics invert the analytical order to NC first.
     *
     * @return true when the model contains a Cache node
     */
    private boolean hasCacheNode() {
        NetworkStruct s = getStruct();
        if (s.nodetype == null) {
            return false;
        }
        for (NodeType t : s.nodetype) {
            if (t == NodeType.Cache) {
                return true;
            }
        }
        return false;
    }

    /**
     * Autocorrelated arrival or service process: only MAM keeps the correlation.
     *
     * @return true when any process is a MAP or MMPP2
     */
    private boolean hasMAPProcess() {
        NetworkStruct s = getStruct();
        if (s.procid == null) {
            return false;
        }
        for (Map<JobClass, ProcessType> byClass : s.procid.values()) {
            for (ProcessType t : byClass.values()) {
                if (t == ProcessType.MAP || t == ProcessType.MMPP2) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Priority flavour, which ranks differently: preemptive priority is served
     * analytically only by MAM, and the PS family only by CTMC or a simulator.
     * The split follows SchedStrategyType: "hol" is exactly NPPrio (HOL,
     * FCFSPRIO, LCFSPRIO), "ps" the PS family of PRPrio, and "preempt" the rest
     * of PRPrio and PNRPrio, SRPTPRIO included. Mirrors MATLAB solverTraits.m.
     *
     * @return "preempt", "ps", "hol" or "none"
     */
    private String priorityKind() {
        NetworkStruct s = getStruct();
        if (s.sched == null) {
            return "none";
        }
        boolean hol = false;
        for (SchedStrategy sched : s.sched.values()) {
            if (sched == SchedStrategy.FCFSPRPRIO || sched == SchedStrategy.FCFSPIPRIO
                    || sched == SchedStrategy.LCFSPRPRIO || sched == SchedStrategy.LCFSPIPRIO
                    || sched == SchedStrategy.SRPTPRIO) {
                return "preempt";
            }
            if (sched == SchedStrategy.PSPRIO || sched == SchedStrategy.DPSPRIO
                    || sched == SchedStrategy.GPSPRIO) {
                return "ps";
            }
            if (sched == SchedStrategy.HOL || sched == SchedStrategy.FCFSPRIO
                    || sched == SchedStrategy.LCFSPRIO) {
                hol = true;
            }
        }
        return hol ? "hol" : "none";
    }

    /**
     * Ranked choice for mean-value metrics. Global order is MVA &gt; NC &gt; MAM,
     * inverted to NC &gt; MVA on cache models, with Fluid promoted for large
     * populations and MAM promoted on autocorrelated traffic. Mirrors MATLAB's
     * chooseAvgSolverHeur.m.
     *
     * @return the ranked solver for average metrics
     */
    private NetworkSolver chooseAvgSolverHeuristic() {
        // A stochastic Petri net with an open class goes to the iSPN analyzer of
        // SolverMAM, the one exact solver of an unbounded net; a net breaking an
        // iSPN requirement is refused and the delegate moves to the next candidate.
        if (ispnPreferred()) {
            for (NetworkSolver solver : candidates) {
                if (solver instanceof SolverMAM) {
                    solver.getOptions().method = "ispn";
                    return solver;
                }
            }
        }
        ModelAnalyzer analyzer = new ModelAnalyzer(model);
        Class<?>[] order;
        String prio = priorityKind();
        // Small populations: an approximation buys nothing there, so take an
        // exact solver whenever one is available, preferring MVA over NC over
        // CTMC (inverted to NC first on caches). The "exact" token is what
        // makes this a claim rather than a preference: MVA and NC reject it
        // without a product-form solution and CTMC rejects it when the chain
        // does not fit memory.
        if (analyzer.getTotalJobs() > 0 && analyzer.getTotalJobs() <= EXACT_POPULATION_MAX) {
            Class<?>[] exactOrder = hasCacheNode()
                    ? new Class<?>[]{SolverNC.class, SolverMVA.class, SolverCTMC.class}
                    : new Class<?>[]{SolverMVA.class, SolverNC.class, SolverCTMC.class};
            NetworkSolver exact = chooseSolverRanked(exactOrder, METHOD_EXACT);
            if (exact != null) {
                return exact;
            }
        }
        if (hasCacheNode()) {
            order = new Class<?>[]{SolverNC.class, SolverMVA.class, SolverFluid.class,
                    SolverCTMC.class, SolverLDES.class};
        } else if (getStruct().nregions > 0) {
            if (analyzer.getTotalJobs() <= 10) {
                order = new Class<?>[]{SolverNC.class, SolverCTMC.class, SolverLDES.class};
            } else {
                order = new Class<?>[]{SolverNC.class, SolverLDES.class, SolverCTMC.class};
            }
        } else if ("preempt".equals(prio)) {
            order = new Class<?>[]{SolverMAM.class, SolverLDES.class, SolverCTMC.class, SolverSSA.class};
        } else if ("ps".equals(prio)) {
            order = new Class<?>[]{SolverCTMC.class, SolverLDES.class, SolverSSA.class};
        } else if (hasMAPProcess()) {
            order = new Class<?>[]{SolverMAM.class, SolverMVA.class, SolverFluid.class,
                    SolverLDES.class};
        } else if ("hol".equals(prio)) {
            order = new Class<?>[]{SolverMVA.class, SolverMAM.class, SolverFluid.class,
                    SolverCTMC.class, SolverLDES.class};
        } else if (analyzer.getAvgJobsPerChain() > 30) {
            order = new Class<?>[]{SolverFluid.class, SolverMVA.class, SolverNC.class};
        } else if (analyzer.getTotalJobs() > 0 && analyzer.getTotalJobs() <= EXACT_POPULATION_MAX) {
            // No exact solver was available at this population (tried above),
            // so keep the exact-leaning approximate order.
            order = new Class<?>[]{SolverNC.class, SolverMVA.class, SolverMAM.class};
        } else if (analyzer.hasHomogeneousScheduling(SchedStrategy.INF)) {
            order = new Class<?>[]{SolverMVA.class, SolverNC.class, SolverFluid.class};
        } else {
            order = new Class<?>[]{SolverMVA.class, SolverNC.class, SolverMAM.class,
                    SolverFluid.class, SolverLDES.class};
        }

        NetworkSolver solver = chooseSolverRanked(order);
        if (solver == null) {
            solver = chooseSolverRanked(new Class<?>[]{SolverMVA.class, SolverNC.class,
                    SolverMAM.class, SolverFluid.class, SolverLDES.class,
                    SolverCTMC.class, SolverSSA.class});
        }
        if (solver == null && !candidates.isEmpty()) {
            solver = candidates.get(0);
        }
        return solver;
    }

    /**
     * Metric-aware ranked choice. Mirrors MATLAB's chooseSolverHeur.m: LDES is
     * the only simulation candidate, MVA leads NC leads MAM for analytical
     * solvers (inverted on caches), and Fluid leads where a smooth answer is
     * wanted.
     *
     * @param methodName the accessor being delegated
     * @return the ranked solver for that accessor
     */
    private NetworkSolver chooseSolverHeuristic(String methodName) {
        ModelAnalyzer analyzer = new ModelAnalyzer(model);
        Class<?>[] order;

        switch (methodName) {
            // Average metrics - delegate to chooseAvgSolverHeuristic
            case "getAvgChainTable":
            case "getAvgTputTable":
            case "getAvgRespTTable":
            case "getAvgUtilTable":
            case "getAvgSysTable":
            case "getAvgNodeTable":
            case "getAvgNodeChainTable":
            case "getAvgTable":
            case "getAvg":
            case "getAvgChain":
            case "getAvgSys":
            case "getAvgNode":
            case "getAvgNodeChain":
            case "getAvgArvRChain":
            case "getAvgQLenChain":
            case "getAvgUtilChain":
            case "getAvgRespTChain":
            case "getAvgTputChain":
            case "getAvgSysRespT":
            case "getAvgSysTput":
            case "getAvgQLen":
            case "getAvgUtil":
            case "getAvgRespT":
            case "getAvgResidT":
            case "getAvgWaitT":
            case "getAvgTput":
            case "getAvgArvR":
            case "getAvgQLenTable":
            case "getAvgResidTChain":
            case "getAvgNodeQLenChain":
            case "getAvgNodeUtilChain":
            case "getAvgNodeRespTChain":
            case "getAvgNodeResidTChain":
            case "getAvgNodeTputChain":
            case "getAvgNodeArvRChain":
                return chooseAvgSolverHeuristic();

            case "getTranAvg":
            case "getTranCdfPassT":
            case "getTranCdfRespT":
                order = new Class<?>[]{SolverFluid.class, SolverLDES.class};
                break;

            case "getCdfRespT":
            case "getCdfPassT":
            case "getPerctRespT":
                if (analyzer.hasHomogeneousScheduling(SchedStrategy.FCFS) && analyzer.hasProductForm()) {
                    order = new Class<?>[]{SolverNC.class, SolverFluid.class, SolverLDES.class};
                } else {
                    order = new Class<?>[]{SolverFluid.class, SolverLDES.class};
                }
                break;

            case "getTranProb":
            case "getTranProbSys":
            case "getTranProbAggr":
            case "getTranProbSysAggr":
                order = new Class<?>[]{SolverCTMC.class};
                break;

            case "sample":
            case "sampleSys":
                order = new Class<?>[]{SolverSSA.class, SolverLDES.class};
                break;

            case "sampleAggr":
            case "sampleSysAggr":
                order = new Class<?>[]{SolverLDES.class, SolverSSA.class};
                break;

            case "getProb":
            case "getProbAggr":
            case "getProbSys":
            case "getProbSysAggr":
            case "getProbMarg":
            case "getProbNormConstAggr":
                if (analyzer.hasProductForm()) {
                    order = new Class<?>[]{SolverNC.class, SolverCTMC.class, SolverLDES.class};
                } else {
                    order = new Class<?>[]{SolverCTMC.class, SolverLDES.class};
                }
                break;

            case "getAvgCacheTable":
            case "getAvgItemTable":
                order = new Class<?>[]{SolverNC.class, SolverMVA.class, SolverFluid.class,
                        SolverCTMC.class, SolverLDES.class};
                break;

            case "getAvgLossTable":
            case "getAvgRegionLossTable":
                order = new Class<?>[]{SolverLDES.class, SolverCTMC.class, SolverSSA.class};
                break;

            case "getAvgOrbitTable":
            case "getAvgOrbit":
                order = new Class<?>[]{SolverMVA.class, SolverCTMC.class, SolverLDES.class};
                break;

            case "getMomentTable":
            case "getMomentChainTable":
            case "getMomentStationTable":
                order = new Class<?>[]{SolverMVA.class, SolverNC.class, SolverCTMC.class, SolverLDES.class};
                break;

            case "getSensitivityTable":
                order = new Class<?>[]{SolverFluid.class, SolverMVA.class, SolverNC.class};
                break;

            case "getEnsembleAvg":
            case "getEnsembleAvgTables":
            case "getSolver":
            case "setSolver":
            case "getNumberOfModels":
            case "getIteration":
            case "get_state":
            case "set_state":
            case "update_solver":
            case "getState":
            case "setState":
            case "updateSolver":
                throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                        "Method " + methodName + " is only available for LayeredNetwork models");

            default:
                return chooseAvgSolverHeuristic();
        }

        NetworkSolver solver = chooseSolverRanked(order);
        if (solver == null) {
            solver = chooseAvgSolverHeuristic();
        }
        return solver;
    }

    /**
     * Ranked choice restricted to exact solvers. Exactness overrides the global
     * MVA &gt; NC order. Mirrors MATLAB's chooseSolverExact.m.
     *
     * @param methodName the accessor being delegated
     * @return the exact solver for that accessor, or null when none is feasible
     */
    private NetworkSolver chooseSolverExact(String methodName) {
        return chooseSolverRanked(exactOrder(methodName), METHOD_EXACT);
    }

    private boolean usesExactRanking() {
        return METHOD_EXACT.equals(selectionMethod)
                && (autoOptions.forceSolver == null || autoOptions.forceSolver.isEmpty());
    }

    private List<NetworkSolver> exactCandidates(String methodName) {
        List<NetworkSolver> result = new ArrayList<>();
        for (Class<?> family : exactOrder(methodName)) {
            NetworkSolver solver = rankedCandidate(family, METHOD_EXACT);
            if (solver != null) {
                result.add(solver);
            }
        }
        if (result.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"),
                    "No exact solver supports this model for " + methodName);
        }
        return result;
    }

    private Class<?>[] exactOrder(String methodName) {
        ModelAnalyzer analyzer = new ModelAnalyzer(model);
        Class<?>[] order;
        if ("sample".equals(methodName) || "sampleSys".equals(methodName)
                || "sampleAggr".equals(methodName) || "sampleSysAggr".equals(methodName)) {
            // A sample path is exact in distribution, not in the mean.
            order = new Class<?>[]{SolverSSA.class, SolverLDES.class};
        } else if (methodName.startsWith("getTranProb") || methodName.startsWith("getCdf")
                || methodName.startsWith("getTranCdf") || "getPerctRespT".equals(methodName)
                || "getTranAvg".equals(methodName)) {
            order = new Class<?>[]{SolverCTMC.class};
        } else if (methodName.startsWith("getProb")) {
            if (analyzer.hasProductForm()) {
                order = new Class<?>[]{SolverNC.class, SolverCTMC.class};
            } else {
                order = new Class<?>[]{SolverCTMC.class};
            }
        } else if (analyzer.hasProductForm() && !analyzer.hasMultiServer()) {
            order = new Class<?>[]{SolverNC.class, SolverCTMC.class};
        } else {
            order = new Class<?>[]{SolverCTMC.class, SolverNC.class};
        }
        if (!methodName.startsWith("sample") && !methodName.startsWith("getProb")
                && !methodName.startsWith("getTranProb") && !methodName.startsWith("getCdf")
                && !methodName.startsWith("getTranCdf") && !"getPerctRespT".equals(methodName)
                && !"getTranAvg".equals(methodName)) {
            // chooseSolverExact.m: an open class leaves CTMC only a TRUNCATED chain, which is not
            // exact, and the exact open product-form answer is MVA's, so it leads the ranking there.
            boolean anyOpen = false;
            Matrix njobs = getStruct().njobs;
            for (int r = 0; r < njobs.length(); r++) {
                if (Double.isInfinite(njobs.get(r))) {
                    anyOpen = true;
                }
            }
            if (anyOpen) {
                java.util.List<Class<?>> kept = new java.util.ArrayList<Class<?>>();
                if (analyzer.hasProductForm()) {
                    kept.add(SolverMVA.class);
                }
                for (Class<?> c : order) {
                    if (c != SolverCTMC.class) {
                        kept.add(c);
                    }
                }
                order = kept.toArray(new Class<?>[0]);
            }
        }
        // Gate on the method-level rule, not just the feature set: NC and MVA
        // reject 'exact' on a non-product-form model, which a flat feature set
        // cannot express.
        return order;
    }

    /**
     * Ranked choice restricted to simulators: LDES leads everywhere except
     * event-level sampling, where SSA is the native sample-path engine. Mirrors
     * MATLAB's chooseSolverSim.m.
     *
     * @param methodName the accessor being delegated
     * @return the simulator for that accessor, or null when none is feasible
     */
    private NetworkSolver chooseSolverSim(String methodName) {
        Class<?>[] order;
        if ("sample".equals(methodName) || "sampleSys".equals(methodName)) {
            order = new Class<?>[]{SolverSSA.class, SolverLDES.class};
        } else {
            order = new Class<?>[]{SolverLDES.class, SolverSSA.class};
        }
        return chooseSolverRanked(order);
    }

    /**
     * Select solver using heuristic rules (default for runAnalyzer)
     */
    private void selectSolverHeuristic() {
        selectedSolver = chooseAvgSolverHeuristic();
        if (selectedSolver == null && !candidates.isEmpty()) {
            selectedSolver = candidates.get(0);
        }
    }

    // ========== Composite (LayeredNetwork / Environment) selection ==========
    //
    // Port of the LayeredNetwork and Environment arms of MATLAB chooseSolver,
    // chooseSolverHeur (chooseLayeredSolver), chooseAvgSolverHeur,
    // chooseSolverExact, chooseSolverSim, chooseSolverRanked, runAnalyzer and
    // delegate. 'fast' and 'accurate' take the heuristic, since their ranked
    // shortcut is Network-only in the reference too.

    /** The composite candidate in slot s, or null when absent. */
    private Solver compositeSlot(int s) {
        return (compositeSlots != null && s >= 0 && s < compositeSlots.length) ? compositeSlots[s] : null;
    }

    /**
     * Composite candidates with no usable coarse check can still answer through their delegate.
     */
    private boolean compositeSupports(Solver s) {
        try {
            if (s instanceof SolverLN) {
                return ((SolverLN) s).supports(compositeModel);
            }
            if (s instanceof NetworkSolver) {
                return ((NetworkSolver) s).supports((Network) null);
            }
            return true;
        } catch (RuntimeException e) {
            throwIfTerminal(e);
            return true;
        }
    }

    /** First present and supporting composite candidate in slot order, with its method reset to 'default'. */
    private Solver compositeRanked(int... order) {
        for (int s : order) {
            Solver c = compositeSlot(s);
            if (c != null && compositeSupports(c)) {
                c.getOptions().method = METHOD_DEFAULT;
                return c;
            }
        }
        return null;
    }

    private static boolean inNames(String name, String... names) {
        for (String n : names) {
            if (n.equals(name)) {
                return true;
            }
        }
        return false;
    }

    /** The composite delegate for one accessor, by the selection intent; mirrors MATLAB chooseSolver. */
    private Solver chooseCompositeSolver(String methodName) {
        if (compositePinned != null) {
            return compositePinned;
        }
        boolean layered = compositeModel instanceof LayeredNetwork;
        Solver s;
        if (METHOD_EXACT.equals(selectionMethod)) {
            // No layered solver is exact; NC layers are the closest available.
            s = layered ? compositeRanked(CANDIDATE_LN_NC, CANDIDATE_LN_MVA)
                    : compositeRanked(CANDIDATE_ENV_NC, CANDIDATE_ENV_MVA);
            if (s == null) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                        layered ? "No LayeredNetwork solver available" : "No Environment solver available");
            }
            return s;
        }
        if (METHOD_SIM.equals(selectionMethod)) {
            // lqsim is the layered simulator; the LN solvers are the fallback.
            s = layered ? compositeRanked(CANDIDATE_LQNS, CANDIDATE_LN_MVA, CANDIDATE_LN_NC)
                    : compositeRanked(CANDIDATE_ENV_MVA, CANDIDATE_ENV_NC, CANDIDATE_ENV_FLUID);
            if (s == null) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                        layered ? "No LayeredNetwork simulator available" : "No Environment solver available");
            }
            return s;
        }
        if (layered) {
            return chooseLayeredSolver(methodName);
        }
        // Fluid leads: the blending method restarts each stage from the mean state left by the previous
        // one, so an inner solver without transient analysis returns zeros for every blended metric.
        s = compositeRanked(CANDIDATE_ENV_FLUID, CANDIDATE_ENV_MVA, CANDIDATE_ENV_NC);
        if (s == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "No Environment solver available");
        }
        return s;
    }

    /** Metric-aware ranked choice over the layered candidates; mirrors chooseLayeredSolver in chooseSolverHeur.m. */
    private Solver chooseLayeredSolver(String methodName) {
        int[] order;
        if (inNames(methodName, "getTranAvg", "getCdfRespT", "getCdfPassT", "getPerctRespT",
                "getTranCdfPassT", "getTranCdfRespT")) {
            order = new int[]{CANDIDATE_LN_FLUID, CANDIDATE_LN_MVA, CANDIDATE_LN_NC};
        } else if (inNames(methodName, "sample", "sampleSys", "sampleAggr", "sampleSysAggr")) {
            order = new int[]{CANDIDATE_LQNS, CANDIDATE_LN_MVA, CANDIDATE_LN_NC};
        } else if (inNames(methodName, "getProb", "getProbAggr", "getProbSys", "getProbSysAggr", "getProbMarg",
                "getProbNormConstAggr", "getTranProb", "getTranProbSys", "getTranProbAggr", "getTranProbSysAggr")) {
            order = new int[]{CANDIDATE_LN_NC, CANDIDATE_LN_MVA};
        } else if (inNames(methodName, ENSEMBLE_ONLY_METHODS)) {
            order = new int[]{CANDIDATE_LN_MVA, CANDIDATE_LN_NC, CANDIDATE_LN_MAM, CANDIDATE_LN_FLUID, CANDIDATE_LQNS};
        } else {
            return chooseAvgLayeredSolver();
        }
        Solver s = compositeRanked(order);
        return s != null ? s : chooseAvgLayeredSolver();
    }

    /** Mean-value choice over the layered candidates; the LayeredNetwork arm of chooseAvgSolverHeur.m. */
    private Solver chooseAvgLayeredSolver() {
        // A layered cache model needs the NC layer solver: the cache layer is where NC beats MVA.
        for (jline.lang.layered.Task t : ((LayeredNetwork) compositeModel).getTasks().values()) {
            if (t instanceof jline.lang.layered.CacheTask && compositeSlot(CANDIDATE_LN_NC) != null) {
                return compositeSlot(CANDIDATE_LN_NC);
            }
        }
        Solver s;
        if (compositeSlot(CANDIDATE_LQNS) != null && jline.solvers.wrappers.lqns.SolverLQNS.isAvailable()) {
            s = compositeSlot(CANDIDATE_LQNS);
        } else {
            s = compositeRanked(CANDIDATE_LN_MVA, CANDIDATE_LN_NC, CANDIDATE_LN_MAM, CANDIDATE_LN_FLUID);
        }
        if (s == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), "No LayeredNetwork solver available");
        }
        return s;
    }

    /** Accessors that exist only on an ensemble (SolverLN / SolverENV) delegate. */
    private static final String[] ENSEMBLE_ONLY_METHODS = {"getEnsembleAvg", "getEnsembleAvgTables", "getSolver",
            "setSolver", "getNumberOfModels", "getIteration", "get_state", "set_state", "update_solver",
            "getState", "setState", "updateSolver"};

    /** The composite delegates to try for one accessor: the chosen one first, then every other candidate. */
    private List<Solver> compositeProposed(String methodName) {
        List<Solver> proposed = new ArrayList<Solver>();
        if (compositePinned != null) {
            proposed.add(compositePinned);
            return proposed;
        }
        Solver chosen = chooseCompositeSolver(methodName);
        if (chosen != null && compositeSupports(chosen)) {
            proposed.add(chosen);
        }
        if (METHOD_EXACT.equals(selectionMethod)) {
            // Only NC and MVA stages belong to the composite exact-mode ranking.
            int alternate = compositeModel instanceof LayeredNetwork ? CANDIDATE_LN_MVA : CANDIDATE_ENV_MVA;
            Solver fallback = compositeRanked(alternate);
            if (fallback != null && fallback != chosen) {
                proposed.add(fallback);
            }
            return proposed;
        }
        for (Solver c : compositeSlots) {
            if (c != null && !proposed.contains(c)) {
                proposed.add(c);
            }
        }
        return proposed;
    }

    /** Run one composite candidate's analysis: an ensemble iterates through getEnsembleAvg. */
    private static void runCompositeCandidate(Solver s) {
        if (s instanceof SolverLN) {
            ((SolverLN) s).getEnsembleAvg();
        } else if (s instanceof SolverENV) {
            ((SolverENV) s).getEnsembleAvg();
        } else {
            try {
                s.runAnalyzer();
            } catch (RuntimeException e) {
                throw e;
            } catch (Exception e) {
                throw new RuntimeException(e);
            }
        }
    }

    /** runAnalyzer over a composite model; the LayeredNetwork/Environment arm of MATLAB runAnalyzer.m. */
    private void runComposite() {
        List<Solver> proposed = compositeProposed("getAvg");
        RuntimeException last = null;
        for (Solver s : proposed) {
            try {
                line_debug(options.verbose, "AUTO attempting composite solver: " + s.getName());
                runCompositeCandidate(s);
                if (s.result != null) {
                    this.result = s.result;
                }
                compositeSelected = s;
                if (options.verbose != VerboseLevel.SILENT) {
                    System.out.println("SolverAuto: Successfully used " + s.getName());
                }
                return;
            } catch (RuntimeException e) {
                if (proposed.size() == 1) {
                    // a pinned family owns the diagnostic
                    throw e;
                }
                onCandidateFailure(s.getName(), e);
                last = e;
            }
        }
        throw compositeAllFailed("All candidate solvers failed to analyze the model.", last);
    }

    /** The all-failed error, carrying the last failure's category as the reference does. */
    private static RuntimeException compositeAllFailed(String message, Throwable last) {
        if (last == null) {
            return new LineUnsupportedException(ErrorId.unsupported("NoCandidate"), message);
        }
        ErrorId id = LineException.errorIdOf(last);
        if (id.getCategory() == null) {
            id = ErrorId.unsupported("NoCandidate");
        }
        return LineException.create(id, message + " Last error: " + last.getMessage(), last);
    }

    /** delegate() over a composite model; the LayeredNetwork/Environment arm of MATLAB delegate.m. */
    private Object[] delegateComposite(String methodName, Object... args) {
        List<Solver> proposed = compositeProposed(methodName);
        Throwable last = null;
        for (Solver s : proposed) {
            java.lang.reflect.Method m = findMethod(s.getClass(), methodName, args);
            if (m == null) {
                // the reference's MATLAB:noSuchMethodOrField: a refusal, so the next candidate is tried
                last = new LineUnsupportedException(ErrorId.unsupported("Method"),
                        s.getName() + " does not provide " + methodName);
                continue;
            }
            try {
                Object out = m.invoke(s, args);
                compositeSelected = s;
                if (s.result != null) {
                    this.result = s.result;
                }
                return new Object[]{out};
            } catch (java.lang.reflect.InvocationTargetException e) {
                Throwable t = e.getCause() != null ? e.getCause() : e;
                if (proposed.size() == 1) {
                    throw LineException.propagate(t);
                }
                onCandidateFailure(s.getName(), LineException.propagate(t));
                last = t;
            } catch (IllegalAccessException e) {
                throw new RuntimeException(e);
            }
        }
        if (proposed.size() == 1 && last != null) {
            throw LineException.propagate(last);
        }
        throw compositeAllFailed("All candidate solvers failed to execute method '" + methodName + "'.", last);
    }

    // ========== Delegation Methods ==========

    /**
     * Generic delegation method that tries multiple solvers until one succeeds
     */
    private Object[] delegate(String methodName, int numOutputs, Object... args) {
        try (jline.util.LineTimeout.Scope scope = armTimeout()) {
            Object[] result = delegateUnderBudget(methodName, numOutputs, args);
            flagTimeout(scope);
            return result;
        }
    }

    private Object[] delegateUnderBudget(String methodName, int numOutputs, Object... args) {
        if (compositeModel != null) {
            return delegateComposite(methodName, args);
        }
        List<NetworkSolver> proposedSolvers = new ArrayList<NetworkSolver>();

        // A FAMILY METHOD NAME BYPASSES THE RANKING AND THE FALLBACK SWEEP. The caller
        // named an engine, so answering from another one would report a
        // different algorithm under their name -- the same reason an explicit
        // 'bound' request must not degrade. Every accessor reaches this method
        // rather than runAnalyzer, so the pin has to be honoured here too.
        if (pinnedSolver != null) {
            selectedSolver = pinnedSolver;
            proposedSolvers.add(pinnedSolver);
            return delegateTo(proposedSolvers, methodName, numOutputs, args);
        }
        // A model with a Prior has the UQ ensemble as its only delegate, as in
        // the reference, where the candidate list is never built for it.
        if (priorRouted) {
            return delegateToPrior(methodName, args);
        }

        // An explicit 'bound' request must not silently degrade to a point
        // estimate, so the candidate pool is not consulted.
        if (METHOD_BOUND.equals(selectionMethod)) {
            proposedSolvers.add(getBoundSolver());
        } else if (usesExactRanking()) {
            proposedSolvers = exactCandidates(methodName);
        } else if (candidates.size() > 1) {
            NetworkSolver chosenSolver = chooseSolver(methodName);
            if (chosenSolver != null && (chosenSolver.supports(model)
                    || (chosenSolver instanceof SolverMAM && ispnPreferred()))) {
                proposedSolvers.add(chosenSolver);
            }
            // Add all other candidates
            for (NetworkSolver candidate : candidates) {
                if (!proposedSolvers.contains(candidate)) {
                    proposedSolvers.add(candidate);
                }
            }
        } else {
            // Use the single solver
            proposedSolvers.addAll(candidates);
        }
        
        return delegateTo(proposedSolvers, methodName, numOutputs, args);
    }

    /**
     * Answer {@code methodName} from the UQ ensemble of a model with a Prior.
     *
     * <p>A method SolverUQ declares (getAvgTable, getInterval, getPosteriorTable,
     * ...) is invoked on it. The steady-state getAvg family, which SolverUQ has no
     * Java accessor for, is read off its prior-weighted aggregate, which carries
     * QN, UN, RN, TN, AN and WN exactly as MATLAB {@code UQ.getAvg} returns them.
     * Anything else is refused by name: the members are what solve, and there is
     * no ranked candidate to fall back on.</p>
     */
    private Object[] delegateToPrior(String methodName, Object... args) {
        SolverUQ uq = uqSolver();
        java.lang.reflect.Method method = findMethod(uq.getClass(), methodName, args);
        if (method != null) {
            try {
                Object out = method.invoke(uq, args);
                if (uq.result != null) {
                    this.result = uq.result;
                }
                return new Object[]{out};
            } catch (java.lang.reflect.InvocationTargetException e) {
                Throwable t = e.getCause() != null ? e.getCause() : e;
                throw LineException.propagate(t);
            } catch (IllegalAccessException e) {
                throw new RuntimeException(e);
            }
        }
        if (args.length == 0) {
            Matrix m = null;
            boolean known = true;
            if ("getAvg".equals(methodName)) {
                return new Object[]{priorAggregate(uq)};
            } else if ("getAvgQLen".equals(methodName)) {
                m = priorAggregate(uq).QN;
            } else if ("getAvgUtil".equals(methodName)) {
                m = priorAggregate(uq).UN;
            } else if ("getAvgRespT".equals(methodName)) {
                m = priorAggregate(uq).RN;
            } else if ("getAvgTput".equals(methodName)) {
                m = priorAggregate(uq).TN;
            } else if ("getAvgArvR".equals(methodName)) {
                m = priorAggregate(uq).AN;
            } else if ("getAvgResidT".equals(methodName)) {
                m = priorAggregate(uq).WN;
            } else {
                known = false;
            }
            if (known) {
                return new Object[]{m};
            }
        }
        throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                "SolverAUTO delegates a model with a Prior to SolverUQ, which does not provide "
                        + methodName + "; it answers getAvg, getAvgTable, the per-metric getAvg "
                        + "accessors, getInterval and the posterior queries.");
    }

    /** The prior-weighted aggregate of the UQ ensemble, analysed on first use. */
    private SolverResult priorAggregate(SolverUQ uq) {
        if (uq.result == null) {
            uq.runAnalyzer();
        }
        this.result = uq.result;
        return uq.result;
    }

    /**
     * Invoke {@code methodName} on the first solver of {@code proposedSolvers}
     * that can answer it.
     *
     * @param proposedSolvers the delegates to try, most preferred first
     * @param methodName      the accessor to invoke
     * @param numOutputs      how many values the caller expects back
     * @param args            the accessor's arguments
     * @return the delegate's answer
     */
    private Object[] delegateTo(List<NetworkSolver> proposedSolvers, String methodName,
                                int numOutputs, Object... args) {
        Throwable last = null;
        // Try each solver until one succeeds
        for (NetworkSolver solver : proposedSolvers) {
            try {
                java.lang.reflect.Method method = findMethod(solver.getClass(), methodName, args);
                if (method != null) {
                    Object result = method.invoke(solver, args);
                    selectedSolver = solver;
                    copyResultsFromSolver(solver);
                    
                    if (options.verbose == VerboseLevel.DEBUG) {
                        System.out.println("Successful method execution completed by " + solver.getName());
                    }
                    
                    // Handle different return types
                    if (numOutputs == 1) {
                        return new Object[]{result};
                    } else {
                        // For multiple outputs, assume result is an array or return single result
                        if (result instanceof Object[]) {
                            return (Object[]) result;
                        } else {
                            return new Object[]{result};
                        }
                    }
                }
                last = new LineUnsupportedException(ErrorId.unsupported("Method"),
                        solver.getName() + " does not provide " + methodName);
            } catch (java.lang.reflect.InvocationTargetException e) {
                RuntimeException failure = LineException.propagate(e.getCause());
                if (proposedSolvers.size() == 1) {
                    throw failure;
                }
                onCandidateFailure(solver.getName(), failure);
                last = failure;
            } catch (IllegalAccessException e) {
                throw LineException.create(ErrorId.internal("Invariant"),
                        "Cannot invoke " + methodName + " on " + solver.getName(), e);
            }
        }
        if (proposedSolvers.size() == 1 && last != null) {
            throw LineException.propagate(last);
        }
        throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"),
                "No solver could execute method: " + methodName, last);
    }
    
    /**
     * Find method by name and compatible parameter types
     */
    private java.lang.reflect.Method findMethod(Class<?> clazz, String methodName, Object... args) {
        java.lang.reflect.Method[] methods = clazz.getMethods();
        for (java.lang.reflect.Method method : methods) {
            if (method.getName().equals(methodName)) {
                Class<?>[] paramTypes = method.getParameterTypes();
                if (paramTypes.length == args.length) {
                    boolean compatible = true;
                    for (int i = 0; i < args.length; i++) {
                        if (args[i] != null && !paramTypes[i].isAssignableFrom(args[i].getClass())) {
                            // Check for primitive type compatibility
                            if (!isPrimitiveCompatible(paramTypes[i], args[i].getClass())) {
                                compatible = false;
                                break;
                            }
                        }
                    }
                    if (compatible) {
                        return method;
                    }
                }
            }
        }
        return null;
    }
    
    /**
     * Check if primitive types are compatible
     */
    private boolean isPrimitiveCompatible(Class<?> paramType, Class<?> argType) {
        if (paramType == int.class && argType == Integer.class) return true;
        if (paramType == double.class && argType == Double.class) return true;
        if (paramType == boolean.class && argType == Boolean.class) return true;
        if (paramType == long.class && argType == Long.class) return true;
        return false;
    }
    
    /**
     * Choose solver for a specific method based on selection method.
     * Matches MATLAB's chooseSolver.m
     */
    private NetworkSolver chooseSolver(String methodName) {
        // If a solver is forced, always use it
        if (autoOptions.forceSolver != null && !autoOptions.forceSolver.isEmpty()) {
            Integer solverId = solverNameToId.get(autoOptions.forceSolver.toLowerCase());
            // An unknown name is refused as selectForcedSolver does; falling through ran the heuristic's pick instead.
            if (solverId == null) {
                throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                        "Unknown solver: " + autoOptions.forceSolver);
            }
            // Find the solver by its type based on the ID
            switch (solverId) {
                case CANDIDATE_MVA:
                    return findSolverByType(SolverMVA.class);
                case CANDIDATE_NC:
                    return findSolverByType(SolverNC.class);
                case CANDIDATE_MAM:
                    return findSolverByType(SolverMAM.class);
                case CANDIDATE_FLUID:
                    return findSolverByType(SolverFluid.class);
                case CANDIDATE_SSA:
                    return findSolverByType(SolverSSA.class);
                case CANDIDATE_CTMC:
                    return findSolverByType(SolverCTMC.class);
            }
        }

        // Otherwise use selection method
        switch (selectionMethod) {
            // case METHOD_AI:  // AI method not yet available
            //     return chooseSolverHeuristic(methodName);
            case METHOD_BOUND:
                return getBoundSolver();
            case METHOD_EXACT: {
                NetworkSolver exact = chooseSolverExact(methodName);
                if (exact == null) {
                    throw new LineUnsupportedException(ErrorId.unsupported("NoCandidate"),
                            "SolverAuto: no exact solver supports this model for "
                            + methodName + "; use method 'default' for the approximate heuristic");
                }
                return exact;
            }
            case METHOD_SIM: {
                NetworkSolver sim = chooseSolverSim(methodName);
                return sim != null ? sim : chooseSolverHeuristic(methodName);
            }
            case METHOD_FAST: {
                NetworkSolver fast = chooseSolverRanked(new Class<?>[]{SolverMVA.class,
                        SolverNC.class, SolverFluid.class, SolverMAM.class});
                return fast != null ? fast : chooseSolverHeuristic(methodName);
            }
            case METHOD_ACCURATE: {
                NetworkSolver acc = chooseSolverRanked(new Class<?>[]{SolverFluid.class,
                        SolverMAM.class, SolverCTMC.class, SolverLDES.class});
                return acc != null ? acc : chooseSolverHeuristic(methodName);
            }
            case METHOD_HEURISTIC:
            case METHOD_DEFAULT:
            default:
                return chooseSolverHeuristic(methodName);
        }
    }

    @Override
    public boolean supports(Network model) {
        // AUTO solver supports any model that at least one candidate supports,
        // or one with a Prior, which the UQ ensemble answers
        return !candidates.isEmpty() || hasPriorParameters(model);
    }

    // ========== Basic Network Analysis Methods ==========

    public NetworkAvgChainTable getAvgChainTable() {
        Object[] results = delegate("getAvgChainTable", 1);
        if (results.length > 0 && results[0] instanceof NetworkAvgChainTable) {
            return (NetworkAvgChainTable) results[0];
        }
        // Fallback to empty table if delegation fails
        return new NetworkAvgChainTable(new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>());
    }

    public NetworkAvgSysTable getAvgSysTable() {
        Object[] results = delegate("getAvgSysTable", 1);
        if (results.length > 0 && results[0] instanceof NetworkAvgSysTable) {
            return (NetworkAvgSysTable) results[0];
        }
        // Fallback to empty table if delegation fails
        return new NetworkAvgSysTable(new ArrayList<Double>(), new ArrayList<Double>(), this.options);
    }

    public NetworkAvgNodeTable getAvgNodeTable() {
        Object[] results = delegate("getAvgNodeTable", 1);
        if (results.length > 0 && results[0] instanceof NetworkAvgNodeTable) {
            return (NetworkAvgNodeTable) results[0];
        }
        // Fallback to empty table if delegation fails
        return new NetworkAvgNodeTable(new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>());
    }

    public NetworkAvgTable getAvgTable() {
        Object[] results = delegate("getAvgTable", 1);
        if (results.length > 0 && results[0] instanceof NetworkAvgTable) {
            return (NetworkAvgTable) results[0];
        }
        if (compositeModel != null) {
            // SolverLN answers with a per-element layered table, which a station table cannot hold;
            // MATLAB's untyped getAvgTable returns it, the JAR names the accessor that does.
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"), "getAvgTable is indexed by "
                    + "station and the delegate " + (compositeSelected != null ? compositeSelected.getName() : "")
                    + " returned a layered table; use getAvgTableLayered() or getEnsembleAvg().");
        }
        // Fallback to empty table if delegation fails
        return new NetworkAvgTable(new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>(), new ArrayList<Double>());
    }

    /** Fork-join section metrics of the delegate; see NetworkSolver.getAvgFJ. */
    @Override
    public jline.solvers.FJResult getAvgFJ() {
        Object[] results = delegate("getAvgFJ", 1);
        if (results.length > 0 && results[0] instanceof jline.solvers.FJResult) {
            return (jline.solvers.FJResult) results[0];
        }
        return new jline.solvers.FJResult();
    }

    /** Fork-join section table of the delegate; see NetworkSolver.getAvgFJTable. */
    @Override
    public jline.solvers.NetworkAvgFJTable getAvgFJTable() {
        return jline.io.LineResultRecorder.around(this, "fj", () -> {
            Object[] results = delegate("getAvgFJTable", 1);
            if (results.length > 0 && results[0] instanceof jline.solvers.NetworkAvgFJTable) {
                return (jline.solvers.NetworkAvgFJTable) results[0];
            }
            return getAvgFJTableImpl();
        });
    }

    @Override
    public SolverResult getAvg() {
        return delegatedResult(delegate("getAvg", 1));
    }

    /** The delegate's accessor already returns a SolverResult; hand it back rather than re-box it. */
    private static SolverResult delegatedResult(Object[] results) {
        return (SolverResult) results[0];
    }

    public SolverResult getAvgChain() {
        return delegatedResult(delegate("getAvgChain", 1));
    }

    public void getAvgSys() {
        delegate("getAvgSys", 2);
    }

    public SolverResult getAvgNode() {
        return delegatedResult(delegate("getAvgNode", 1));
    }

    // ========== Chain Methods ==========

    public Matrix getAvgArvRChain() {
        Object[] results = delegate("getAvgArvRChain", 1);
        return (Matrix) results[0];
    }

    public Matrix getAvgQLenChain() {
        Object[] results = delegate("getAvgQLenChain", 1);
        return (Matrix) results[0];
    }

    public Matrix getAvgUtilChain() {
        Object[] results = delegate("getAvgUtilChain", 1);
        return (Matrix) results[0];
    }

    public Matrix getAvgRespTChain() {
        Object[] results = delegate("getAvgRespTChain", 1);
        return (Matrix) results[0];
    }

    public Matrix getAvgTputChain() {
        Object[] results = delegate("getAvgTputChain", 1);
        return (Matrix) results[0];
    }

    // ========== System Methods ==========

    public Matrix getAvgSysRespT() {
        Object[] results = delegate("getAvgSysRespT", 1);
        return (Matrix) results[0];
    }

    public Matrix getAvgSysTput() {
        Object[] results = delegate("getAvgSysTput", 1);
        return (Matrix) results[0];
    }

    // ========== Transient Analysis Methods ==========

    public void getTranAvg() {
        delegate("getTranAvg", 3);
    }

    public DistributionResult getTranCdfPassT() {
        Object[] results = delegate("getTranCdfPassT", 1);
        return (DistributionResult) results[0];
    }

    public DistributionResult getTranCdfRespT() {
        Object[] results = delegate("getTranCdfRespT", 1);
        return (DistributionResult) results[0];
    }

    // ========== Probability Methods ==========

    public Matrix[] getTranProb(Node node) {
        Object[] results = delegate("getTranProb", 2, node);
        return new Matrix[]{(Matrix) results[0], (Matrix) results[1]};
    }

    public Matrix[] getTranProbAggr(Node node) {
        jline.solvers.TransientProbabilityResult res =
                (jline.solvers.TransientProbabilityResult) delegate("getTranProbAggr", 1, node)[0];
        return new Matrix[]{res.Pi_t, res.SSnode_a};
    }

    public Matrix[] getTranProbSys() {
        Object[] results = delegate("getTranProbSys", 2);
        return new Matrix[]{(Matrix) results[0], (Matrix) results[1]};
    }

    public Matrix[] getTranProbSysAggr() {
        Object[] results = delegate("getTranProbSysAggr", 2);
        return new Matrix[]{(Matrix) results[0], (Matrix) results[1]};
    }

    // ========== Sampling Methods ==========

    public SampleResult sample(Node node, int numEvents) {
        Object[] results = delegate("sample", 1, node, numEvents);
        return (SampleResult) results[0];
    }

    public SampleResult sampleAggr(Node node, int numEvents) {
        Object[] results = delegate("sampleAggr", 1, node, numEvents);
        return (SampleResult) results[0];
    }

    public SampleResult sampleSys(int numEvents) {
        Object[] results = delegate("sampleSys", 1, numEvents);
        return (SampleResult) results[0];
    }

    public SampleResult sampleSysAggr(int numEvents) {
        Object[] results = delegate("sampleSysAggr", 1, numEvents);
        return (SampleResult) results[0];
    }

    // ========== Distribution Methods ==========

    public DistributionResult getCdfRespT() {
        Object[] results = delegate("getCdfRespT", 1);
        return (DistributionResult) results[0];
    }

    /**
     * System response time CDF per chain, always from SolverCTMC -- like the
     * state-space accessors, it is a property of the CTMC representation, so it
     * resolves on the CTMC candidate rather than the ranked selection, as the
     * reference {@code @SolverAUTO/getCdfSysRespT} does.
     */
    public java.util.List<Matrix> getCdfSysRespT() {
        return ctmcSolver().getCdfSysRespT();
    }

    /**
     * A SolverFluid over the same model, reusing the fluid candidate when one
     * exists -- the {@code fldSolver()} helper of the reference.
     */
    public SolverFluid fldSolver() {
        requireNetwork("fldSolver");
        // a pinned 'fld'/'fld.METHOD' delegate carries the caller's method, which is
        // what decides whether getMoments has a second moment to report
        if (pinnedSolver instanceof SolverFluid) {
            return (SolverFluid) pinnedSolver;
        }
        for (NetworkSolver solver : candidates) {
            if (solver instanceof SolverFluid) {
                return (SolverFluid) solver;
            }
        }
        return new SolverFluid(model);
    }

    /** Backward-compatible passage-time CDF name, resolved on the fluid family. */
    public DistributionResult getCdfPT() {
        return fldSolver().getCdfPT();
    }

    /** Age-of-Information CDFs, a property of the ODE representation, so fluid-only. */
    public Matrix[] getCdfAoI() {
        return fldSolver().getCdfAoI();
    }

    /** Age-of-Information CDFs on caller-supplied time points, fluid-only. */
    public Matrix[] getCdfAoI(Matrix tValues) {
        return fldSolver().getCdfAoI(tValues);
    }

    /** Mean Age of Information, a property of the ODE representation, so fluid-only. */
    public Map<String, Object> getAvgAoI() {
        return fldSolver().getAvgAoI();
    }

    /** Transient queue-length means and variances, fluid-only. */
    public Matrix[][] getTranAvgVar() {
        return fldSolver().getTranAvgVar();
    }

    /**
     * Second-order results of the fluid moment-closure methods, fluid-only:
     * null unless the fluid delegate ran a closure method ('minnormal',
     * 'refined' on a cache model, 'dae').
     */
    public jline.solvers.fluid.FluidMoments getMoments() {
        return fldSolver().getMoments();
    }

    /** Symbolic drift of the fluid ODEs, fluid-only. */
    public List<String> getSymbolicDrift() {
        return fldSolver().getSymbolicDrift();
    }

    /** Symbolic Jacobian of the fluid ODEs, fluid-only. */
    public String[][] getJacobian() {
        return fldSolver().getJacobian();
    }

    /**
     * Symbolic Jacobian of the fluid ODEs, fluid-only.
     *
     * @param equilibria also solve for the equilibria
     * @return the ODE system with its Jacobian
     */
    public SymEngine.FluidODEs getJacobian(boolean equilibria) {
        return fldSolver().getJacobian(equilibria);
    }

    /** Fluid ODE system as LaTeX, fluid-only. */
    public String exportODEs() {
        return fldSolver().exportODEs();
    }

    /** Fluid ODE system as LaTeX written to fileName, fluid-only. */
    public String exportODEs(String fileName) {
        return fldSolver().exportODEs(fileName);
    }

    /** Fluid ODE system as LaTeX written to fileName in the given notation, fluid-only. */
    public String exportODEs(String fileName, String notation) {
        return fldSolver().exportODEs(fileName, notation);
    }

    // ========== NC / BA / UQ resolved accessors ==========

    /**
     * The NC candidate, built on demand -- the {@code ncSolver()} helper of the
     * reference.
     */
    public SolverNC ncSolver() {
        requireNetwork("ncSolver");
        for (NetworkSolver solver : candidates) {
            if (solver instanceof SolverNC) {
                return (SolverNC) solver;
            }
        }
        return new SolverNC(model);
    }

    /** Normalizing constant, from the NC family. */
    public SolverNC.NormalizingConstantResult getNormalizingConstant() throws IllegalAccessException {
        return ncSolver().getNormalizingConstant();
    }

    /**
     * Mean busy periods of a subnetwork, from the NC family. Daduna (J. ACM
     * 35(3), 1988) is a normalizing-constant transform, so the NC family owns it
     * here; SolverLDES measures the same quantity on a sample path and is
     * reached by naming that solver.
     *
     * @param stations the 0-based stations forming the subnetwork
     * @param orders   the busy-period orders
     * @return one mean duration per requested order
     */
    public double[] getAvgBusyPeriod(int[] stations, int[] orders) {
        return ncSolver().getAvgBusyPeriod(stations, orders);
    }

    /** Single-order form of {@link #getAvgBusyPeriod(int[], int[])}, from the NC family. */
    public double getAvgBusyPeriod(int[] stations, int order) {
        return ncSolver().getAvgBusyPeriod(stations, order);
    }

    /**
     * The bound-analysis delegate. Bounds are never in the ranked candidate
     * list, since they return an interval rather than a point estimate: a pinned
     * 'ba.*' method is honoured, otherwise SolverBA runs its own 'auto' family.
     */
    public SolverBA baSolver() {
        requireNetwork("baSolver");
        if (pinnedSolver instanceof SolverBA) {
            return (SolverBA) pinnedSolver;
        }
        return (SolverBA) getBoundSolver();
    }

    /** Bound interval, from the BA family. */
    public SolverBA.Bounds getBounds() {
        return baSolver().getBounds();
    }

    /** Bound interval as a table, from the BA family. */
    public NetworkBoundsTable getBoundsTable() {
        return baSolver().getBoundsTable();
    }

    /** Bound interval as a table, from the BA family. */
    public NetworkBoundsTable getBoundsTable(boolean keepDisabled) {
        return baSolver().getBoundsTable(keepDisabled);
    }

    /**
     * The UQ delegate over this model: one SolverAUTO per alternative of the
     * Prior, run silently, as the reference's {@code uqSolver()} builds it.
     */
    public SolverUQ uqSolver() {
        requireNetwork("uqSolver");
        if (uqSolver == null) {
            final SolverOptions inner = options.copy();
            inner.verbose = VerboseLevel.SILENT;
            uqSolver = new SolverUQ(model, new SolverUQ.SolverFactory() {
                @Override
                public NetworkSolver create(Network m) {
                    return new SolverAUTO(m, inner);
                }
            }, options);
        }
        return uqSolver;
    }

    /** Posterior table over the uncertain parameters, from the UQ family. */
    public SolverUQ.PosteriorTable getPosteriorTable() {
        return uqSolver().getPosteriorTable();
    }

    /** Posterior distribution of one metric at one station and class, from the UQ family. */
    public SolverUQ.EmpiricalCDF getPosteriorDist(String metric, jline.lang.nodes.Station station, JobClass jobClass) {
        return uqSolver().getPosteriorDist(metric, station, jobClass);
    }

    // ========== Selection introspection ==========

    /**
     * The delegate that holds results, or the one the selection rule would use for the mean metrics.
     * Mirrors MATLAB getSelectedSolver: a single (pinned, bound or prior) delegate is returned as is, then
     * the first candidate with results in slot order, then the getAvg choice; null when nothing is feasible.
     *
     * @return the delegate solver, or null
     */
    public Solver getSelectedSolver() {
        if (compositeModel != null) {
            if (compositePinned != null) {
                return compositePinned;
            }
            for (Solver c : compositeSlots) {
                if (c != null && c.hasResults()) {
                    return c;
                }
            }
            try {
                return chooseCompositeSolver("getAvg");
            } catch (RuntimeException e) {
                // no feasible delegate: the caller learns it from the analysis, not from introspection
                throwIfTerminal(e);
                return null;
            }
        }
        if (pinnedSolver != null) {
            return pinnedSolver;
        }
        if (priorRouted) {
            return uqSolver();
        }
        if (METHOD_BOUND.equals(selectionMethod)) {
            return getBoundSolver();
        }
        for (NetworkSolver c : candidates) {
            if (c.hasResults()) {
                return c;
            }
        }
        try {
            return chooseSolver("getAvg");
        } catch (RuntimeException e) {
            throwIfTerminal(e);
            return null;
        }
    }

    /**
     * Name of the method family that answered the last request (or would answer the mean metrics), as
     * MATLAB getSelectedMethod's first output; "" when no delegate is feasible.
     *
     * @return the family name, e.g. "mva", "ln", "env", "lqns"
     */
    public String getSelectedMethod() {
        return familyOfSolver(getSelectedSolver());
    }

    /**
     * The method family a solver instance belongs to; mirrors MATLAB SolverAUTO.familyOfSolver.
     *
     * @param solver a solver, may be null
     * @return the family name, "" for null, the lower-cased class name for an unknown solver
     */
    public static String familyOfSolver(Object solver) {
        if (solver == null) return "";
        if (solver instanceof SolverMVA) return "mva";
        if (solver instanceof SolverNC) return "nc";
        if (solver instanceof SolverCTMC) return "ctmc";
        if (solver instanceof SolverFluid) return "fld";
        if (solver instanceof SolverMAM) return "mam";
        if (solver instanceof SolverAG) return "ag";
        if (solver instanceof SolverSSA) return "ssa";
        if (solver instanceof SolverLDES) return "ldes";
        if (solver instanceof jline.solvers.wrappers.jmt.SolverJMT) return "jmt";
        if (solver instanceof SolverBA) return "ba";
        if (solver instanceof SolverLN) return "ln";
        if (solver instanceof SolverENV) return "env";
        if (solver instanceof jline.solvers.wrappers.lqns.SolverLQNS) return "lqns";
        if (solver instanceof SolverUQ) return "uq";
        return solver.getClass().getSimpleName().toLowerCase();
    }

    /** The sole delegate for a pinned family, bound or prior, or null for ranked selection. */
    public Solver getFixedDelegate() {
        return compositeModel != null ? compositePinned
                : (pinnedSolver != null ? pinnedSolver
                : (priorRouted ? uqSolver() : (METHOD_BOUND.equals(selectionMethod) ? getBoundSolver() : null)));
    }

    /**
     * True when the delegate that a transient request would reach can run one: the single delegate when
     * the method name pinned one, otherwise any feasible candidate. Mirrors MATLAB supportsTransientAnalysis.
     */
    @Override
    public boolean supportsTransientAnalysis() {
        Solver single = getFixedDelegate();
        if (single != null) {
            try {
                return single.supportsTransientAnalysis();
            } catch (RuntimeException e) {
                throwIfTerminal(e);
                return false;
            }
        }
        List<Solver> pool = new ArrayList<Solver>();
        if (compositeModel != null) {
            pool.addAll(Arrays.asList(compositeSlots));
        } else {
            pool.addAll(candidates);
        }
        for (Solver c : pool) {
            if (c == null) {
                continue;
            }
            try {
                if (c.supportsTransientAnalysis()) {
                    return true;
                }
            } catch (RuntimeException e) {
                throwIfTerminal(e);
            }
        }
        return false;
    }

    // ========== Layered and random-environment accessors ==========
    //
    // Resolved on the delegate that decomposes the model (SolverLN, SolverENV
    // or SolverLQNS), through the same ranked delegate() as every other
    // accessor. On a Network model the ensemble-only ones are refused by the
    // chooser, and the rest fail because no Network candidate provides them,
    // exactly as in MATLAB.

    /** Ensemble averages of the LN/ENV delegate. */
    public jline.solvers.AvgTable getEnsembleAvg() {
        return (jline.solvers.AvgTable) delegate("getEnsembleAvg", 1)[0];
    }

    /** Average table of every submodel of the decomposing delegate, MATLAB getEnsembleAvgTables. */
    public jline.solvers.NetworkAvgTable[] getEnsembleAvgTables() {
        return (jline.solvers.NetworkAvgTable[]) delegate("getEnsembleAvgTables", 1)[0];
    }

    /** Registers a solver for every submodel of the decomposing delegate (SolverLN silences it). */
    public NetworkSolver setSolver(NetworkSolver solver) {
        return (NetworkSolver) delegate("setSolver", 1, solver)[0];
    }

    /** Registers a solver for submodel e (0-based) of the decomposing delegate. */
    public NetworkSolver setSolver(NetworkSolver solver, int e) {
        return (NetworkSolver) delegate("setSolver", 1, solver, e)[0];
    }

    /** Exports the solution state of the SolverLN delegate for continuation (MATLAB get_state). */
    public SolverLN.LNState getState() {
        return (SolverLN.LNState) delegate("getState", 1)[0];
    }

    /** Imports a solution state into the SolverLN delegate (MATLAB set_state). */
    public void setState(SolverLN.LNState state) {
        delegate("setState", 0, state);
    }

    /** Changes the layer solver of the SolverLN delegate (MATLAB update_solver). */
    public void updateSolver(jline.solvers.ln.SolverFactory factory) {
        delegate("updateSolver", 0, factory);
    }

    /** Number of submodels (layers or stages) of the decomposing delegate. */
    public int getNumberOfModels() {
        return (Integer) delegate("getNumberOfModels", 1)[0];
    }

    /** Solver of submodel e (0-based) of the decomposing delegate. */
    public NetworkSolver getSolver(int e) {
        return (NetworkSolver) delegate("getSolver", 1, e)[0];
    }

    /** Iterations the decomposing delegate has run. */
    public int getIteration() {
        return (Integer) delegate("getIteration", 1)[0];
    }

    /** Coupled LN transient (all layers co-evolving in model time), from SolverLN. */
    public jline.solvers.ln.LNTranAvgResult getTranAvgCoupled() {
        return (jline.solvers.ln.LNTranAvgResult) delegate("getTranAvgCoupled", 1)[0];
    }

    /** Decoupled LN transient (inter-layer demands frozen at steady state), from SolverLN. */
    public jline.solvers.ln.LNTranAvgResult getTranAvgDecoupled() {
        return (jline.solvers.ln.LNTranAvgResult) delegate("getTranAvgDecoupled", 1)[0];
    }

    /** Sojourn-time CDF of environment stage e (0-based) at time t, from SolverENV. */
    public double computeSojournCdf(int e, double t) {
        return (Double) delegate("computeSojournCdf", 1, e, t)[0];
    }

    /** Transient metrics along a sample path of environment stages, from SolverENV. */
    public SolverENV.SamplePathResult getSamplePathTable(List<Object[]> samplePath) {
        return (SolverENV.SamplePathResult) delegate("getSamplePathTable", 1, samplePath)[0];
    }

    /**
     * Per-stage averages, resolved on the delegate as in MATLAB. No solver in any codebase implements
     * getStageAvg (MATLAB's SolverLN body is commented out), so this reports that no candidate provides it.
     */
    public Object getStageAvg(Object... args) {
        return delegate("getStageAvg", 1, args)[0];
    }

    /** The per-element layered table (MATLAB getAvgTableLayered), from the delegate's getLNAvgTable. */
    public jline.solvers.AvgTable getAvgTableLayered() {
        return jline.io.LineResultRecorder.around(this, "avg",
                () -> (jline.solvers.AvgTable) delegate("getLNAvgTable", 1)[0]);
    }

    /** Alias for {@link #getEnsembleAvgTables()}. */
    public jline.solvers.NetworkAvgTable[] ensembleAvgTables() { return getEnsembleAvgTables(); }

    /** Alias for {@link #getEnsembleAvgTables()}. */
    public jline.solvers.NetworkAvgTable[] getEnsembleAvgTs() { return getEnsembleAvgTables(); }

    /** Alias for {@link #getEnsembleAvg()}. */
    public jline.solvers.AvgTable ensembleAvg() { return getEnsembleAvg(); }

    /** Alias for {@link #getSolver(int)}. */
    public NetworkSolver solver(int e) { return getSolver(e); }

    /** Alias for {@link #getIteration()}. */
    public int iteration() { return getIteration(); }

    /** Alias for {@link #getNumberOfModels()}. */
    public int numberOfModels() { return getNumberOfModels(); }

    // ========== Short aliases MATLAB SolverAUTO declares ==========

    /** Alias for {@link #getAvgQLenTable()}. */
    public NetworkAvgTable avgQLenTable() { return getAvgQLenTable(); }

    /** Alias for {@link #getAvgUtilTable()}. */
    public NetworkAvgTable avgUtilTable() { return getAvgUtilTable(); }

    /** Alias for {@link #getAvgRespTTable()}. */
    public NetworkAvgTable avgRespTTable() { return getAvgRespTTable(); }

    /** Alias for {@link #getAvgTputTable()}. */
    public NetworkAvgTable avgTputTable() { return getAvgTputTable(); }

    /** Alias for {@link #getSjrnT()}. */
    public DistributionResult sjrnT() { return getSjrnT(); }

    /** Alias for {@link #getTranProb(Node)}. */
    public Matrix[] tranProb(Node node) { return getTranProb(node); }

    /** Alias for {@link #getTranProbAggr(Node)}. */
    public Matrix[] tranProbAggr(Node node) { return getTranProbAggr(node); }

    /** Alias for {@link #getTranProbSys()}. */
    public Matrix[] tranProbSys() { return getTranProbSys(); }

    /** Alias for {@link #getTranProbSysAggr()}. */
    public Matrix[] tranProbSysAggr() { return getTranProbSysAggr(); }

    // ========== Ranked delegation: rewards and specialised tables ==========

    /** Steady-state rewards, from the first ranked candidate that computes them. */
    @SuppressWarnings("unchecked")
    public Map<String, Double> getAvgReward() {
        return (Map<String, Double>) delegate("getAvgReward", 1)[0];
    }

    /** Steady-state value of one reward, from the first ranked candidate that computes it. */
    public double getAvgReward(String rewardName) {
        return (Double) delegate("getAvgReward", 1, rewardName)[0];
    }

    /** Transient rewards, from the first ranked candidate that computes them. */
    @SuppressWarnings("unchecked")
    public Map<String, double[]> getTranReward() {
        return (Map<String, double[]>) delegate("getTranReward", 1)[0];
    }

    /** Transient value of one reward, from the first ranked candidate that computes it. */
    @SuppressWarnings("unchecked")
    public Map<String, double[]> getTranReward(String rewardName) {
        return (Map<String, double[]>) delegate("getTranReward", 1, rewardName)[0];
    }

    /** Sojourn-time distribution, from the first ranked candidate that computes it. */
    public DistributionResult getSjrnT() {
        return (DistributionResult) delegate("getSjrnT", 1)[0];
    }

    /** Sensitivity table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkSensitivityTable getSensitivityTable() {
        return (NetworkSensitivityTable) delegate("getSensitivityTable", 1)[0];
    }

    /** Sensitivity table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkSensitivityTable getSensitivityTable(String method, double step, String scheme) {
        return (NetworkSensitivityTable) delegate("getSensitivityTable", 1, method, step, scheme)[0];
    }

    /** Moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentTable getMomentTable() {
        return (NetworkMomentTable) delegate("getMomentTable", 1)[0];
    }

    /** Moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentTable getMomentTable(int order) {
        return (NetworkMomentTable) delegate("getMomentTable", 1, order)[0];
    }

    /** Moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentTable getMomentTable(int[] order) {
        return (NetworkMomentTable) delegate("getMomentTable", 1, (Object) order)[0];
    }

    /** Moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentTable getMomentTable(int[] order, String method) {
        return (NetworkMomentTable) delegate("getMomentTable", 1, order, method)[0];
    }

    /** Per-chain moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentChainTable getMomentChainTable() {
        return (NetworkMomentChainTable) delegate("getMomentChainTable", 1)[0];
    }

    /** Per-chain moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentChainTable getMomentChainTable(int order) {
        return (NetworkMomentChainTable) delegate("getMomentChainTable", 1, order)[0];
    }

    /** Per-chain moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentChainTable getMomentChainTable(int[] order) {
        return (NetworkMomentChainTable) delegate("getMomentChainTable", 1, (Object) order)[0];
    }

    /** Per-station moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentStationTable getMomentStationTable() {
        return (NetworkMomentStationTable) delegate("getMomentStationTable", 1)[0];
    }

    /** Per-station moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentStationTable getMomentStationTable(int order) {
        return (NetworkMomentStationTable) delegate("getMomentStationTable", 1, order)[0];
    }

    /** Per-station moment table, from the ranked candidate rather than computed on AUTO itself. */
    @Override
    public NetworkMomentStationTable getMomentStationTable(int[] order) {
        return (NetworkMomentStationTable) delegate("getMomentStationTable", 1, (Object) order)[0];
    }

    public double getProb(Node node, Matrix state) {
        Object[] results = delegate("getProb", 1, node, state);
        return (Double) results[0];
    }

    public double getProbAggr(Node node, Matrix state_a) {
        Object[] results = delegate("getProbAggr", 1, node, state_a);
        return (Double) results[0];
    }

    // The int-indexed accessors are the ones line-cli and the NetworkSolver contract use; without
    // these overrides AUTO answered them with the base class's "not supported by SolverAUTO".
    @Override
    public ProbabilityResult getProb(int node, Matrix state) {
        return (ProbabilityResult) delegate("getProb", 1, node, state)[0];
    }

    @Override
    public ProbabilityResult getProb(int node) {
        return (ProbabilityResult) delegate("getProb", 1, node)[0];
    }

    @Override
    public ProbabilityResult getProbAggr(int node, Matrix state_a) {
        return (ProbabilityResult) delegate("getProbAggr", 1, node, state_a)[0];
    }

    @Override
    public ProbabilityResult getProbAggr(int node) {
        return (ProbabilityResult) delegate("getProbAggr", 1, node)[0];
    }

    @Override
    public ProbabilityResult getProbMarg(int node, int jobclass, Matrix state_m) {
        return (ProbabilityResult) delegate("getProbMarg", 1, node, jobclass, state_m)[0];
    }

    @Override
    public ProbabilityResult getProbMarg(int node, int jobclass) {
        return (ProbabilityResult) delegate("getProbMarg", 1, node, jobclass)[0];
    }

    public ProbabilityResult getProbSys() {
        Object[] results = delegate("getProbSys", 1);
        return (ProbabilityResult) results[0];
    }

    public ProbabilityResult getProbSysAggr() {
        Object[] results = delegate("getProbSysAggr", 1);
        return (ProbabilityResult) results[0];
    }

    public ProbabilityResult getProbNormConstAggr() {
        Object[] results = delegate("getProbNormConstAggr", 1);
        return (ProbabilityResult) results[0];
    }

    // ========== Basic Metric Methods ==========

    /**
     * Get average queue lengths at steady-state
     */
    public Matrix getAvgQLen() {
        Object[] results = delegate("getAvgQLen", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average utilizations at steady-state
     */
    public Matrix getAvgUtil() {
        Object[] results = delegate("getAvgUtil", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average response times at steady-state
     */
    public Matrix getAvgRespT() {
        Object[] results = delegate("getAvgRespT", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average residence times at steady-state
     */
    public Matrix getAvgResidT() {
        Object[] results = delegate("getAvgResidT", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average waiting times (queue time excluding service)
     */
    public Matrix getAvgWaitT() {
        Object[] results = delegate("getAvgWaitT", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average throughputs at steady-state
     */
    public Matrix getAvgTput() {
        Object[] results = delegate("getAvgTput", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average arrival rates at steady-state
     */
    public Matrix getAvgArvR() {
        Object[] results = delegate("getAvgArvR", 1);
        return (Matrix) results[0];
    }

    // ========== Additional Table Methods ==========

    /**
     * Get average queue length table
     */
    public NetworkAvgTable getAvgQLenTable() {
        return (NetworkAvgTable) delegate("getAvgQLenTable", 1)[0];
    }

    /**
     * Get average queue length table, keeping all-zero rows when asked
     */
    public NetworkAvgTable getAvgQLenTable(boolean keepDisabled) {
        return (NetworkAvgTable) delegate("getAvgQLenTable", 1, keepDisabled)[0];
    }

    /**
     * Get average utilization table
     */
    public NetworkAvgTable getAvgUtilTable() {
        return (NetworkAvgTable) delegate("getAvgUtilTable", 1)[0];
    }

    /**
     * Get average utilization table, keeping all-zero rows when asked
     */
    public NetworkAvgTable getAvgUtilTable(boolean keepDisabled) {
        return (NetworkAvgTable) delegate("getAvgUtilTable", 1, keepDisabled)[0];
    }

    /**
     * Get average response time table
     */
    public NetworkAvgTable getAvgRespTTable() {
        return (NetworkAvgTable) delegate("getAvgRespTTable", 1)[0];
    }

    /**
     * Get average response time table, keeping all-zero rows when asked
     */
    public NetworkAvgTable getAvgRespTTable(boolean keepDisabled) {
        return (NetworkAvgTable) delegate("getAvgRespTTable", 1, keepDisabled)[0];
    }

    /**
     * Get average throughput table
     */
    public NetworkAvgTable getAvgTputTable() {
        return (NetworkAvgTable) delegate("getAvgTputTable", 1)[0];
    }

    /**
     * Get average throughput table, keeping all-zero rows when asked
     */
    public NetworkAvgTable getAvgTputTable(boolean keepDisabled) {
        return (NetworkAvgTable) delegate("getAvgTputTable", 1, keepDisabled)[0];
    }

    // ========== Additional Chain Methods ==========

    /**
     * Get average residence time by chain
     */
    public Matrix getAvgResidTChain() {
        Object[] results = delegate("getAvgResidTChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node queue length by chain
     */
    public Matrix getAvgNodeQLenChain() {
        Object[] results = delegate("getAvgNodeQLenChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node utilization by chain
     */
    public Matrix getAvgNodeUtilChain() {
        Object[] results = delegate("getAvgNodeUtilChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node response time by chain
     */
    public Matrix getAvgNodeRespTChain() {
        Object[] results = delegate("getAvgNodeRespTChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node residence time by chain
     */
    public Matrix getAvgNodeResidTChain() {
        Object[] results = delegate("getAvgNodeResidTChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node throughput by chain
     */
    public Matrix getAvgNodeTputChain() {
        Object[] results = delegate("getAvgNodeTputChain", 1);
        return (Matrix) results[0];
    }

    /**
     * Get average node arrival rate by chain
     */
    public Matrix getAvgNodeArvRChain() {
        Object[] results = delegate("getAvgNodeArvRChain", 1);
        return (Matrix) results[0];
    }

    // ========== Additional Distribution Methods ==========

    /**
     * Get CDF of passage times at steady-state
     */
    public DistributionResult getCdfPassT() {
        Object[] results = delegate("getCdfPassT", 1);
        return (DistributionResult) results[0];
    }

    /**
     * Get response time percentiles
     */
    public Matrix getPerctRespT(double[] percentiles) {
        Object[] results = delegate("getPerctRespT", 1, percentiles);
        return (Matrix) results[0];
    }

    /**
     * Get marginalized state probability
     */
    public double getProbMarg(Node node, int jobclass, Matrix state_m) {
        Object[] results = delegate("getProbMarg", 1, node, jobclass, state_m);
        return (Double) results[0];
    }

    // ========== Aliases ==========
    // These provide shorter method names without the 'get' prefix

    /** Alias for getAvgTable() */
    public NetworkAvgTable avgTable() { return getAvgTable(); }

    /** Alias for getAvgSysTable() */
    public NetworkAvgSysTable avgSysTable() { return getAvgSysTable(); }

    /** Alias for getAvgNodeTable() */
    public NetworkAvgNodeTable avgNodeTable() { return getAvgNodeTable(); }

    /** Alias for getAvgChainTable() */
    public NetworkAvgChainTable avgChainTable() { return getAvgChainTable(); }

    /** Alias for getAvg() */
    public SolverResult avg() { return getAvg(); }

    /** Alias for getAvgChain() */
    public SolverResult avgChain() { return getAvgChain(); }

    /** Alias for getAvgNode() */
    public SolverResult avgNode() { return getAvgNode(); }

    /** Alias for getAvgQLen() */
    public Matrix avgQLen() { return getAvgQLen(); }

    /** Alias for getAvgUtil() */
    public Matrix avgUtil() { return getAvgUtil(); }

    /** Alias for getAvgRespT() */
    public Matrix avgRespT() { return getAvgRespT(); }

    /** Alias for getAvgResidT() */
    public Matrix avgResidT() { return getAvgResidT(); }

    /** Alias for getAvgWaitT() */
    public Matrix avgWaitT() { return getAvgWaitT(); }

    /** Alias for getAvgTput() */
    public Matrix avgTput() { return getAvgTput(); }

    /** Alias for getAvgArvR() */
    public Matrix avgArvR() { return getAvgArvR(); }

    /** Alias for getAvgQLenChain() */
    public Matrix avgQLenChain() { return getAvgQLenChain(); }

    /** Alias for getAvgUtilChain() */
    public Matrix avgUtilChain() { return getAvgUtilChain(); }

    /** Alias for getAvgRespTChain() */
    public Matrix avgRespTChain() { return getAvgRespTChain(); }

    /** Alias for getAvgResidTChain() */
    public Matrix avgResidTChain() { return getAvgResidTChain(); }

    /** Alias for getAvgTputChain() */
    public Matrix avgTputChain() { return getAvgTputChain(); }

    /** Alias for getAvgArvRChain() */
    public Matrix avgArvRChain() { return getAvgArvRChain(); }

    /** Alias for getAvgSysRespT() */
    public Matrix avgSysRespT() { return getAvgSysRespT(); }

    /** Alias for getAvgSysTput() */
    public Matrix avgSysTput() { return getAvgSysTput(); }

    /** Alias for getCdfRespT() */
    public DistributionResult cdfRespT() { return getCdfRespT(); }

    /** Alias for getCdfPassT() */
    public DistributionResult cdfPassT() { return getCdfPassT(); }

    /** Alias for getPerctRespT() */
    public Matrix perctRespT(double[] percentiles) { return getPerctRespT(percentiles); }

    /** Alias for getProb() */
    public double prob(Node node, Matrix state) { return getProb(node, state); }

    /** Alias for getProbAggr() */
    public double probAggr(Node node, Matrix state_a) { return getProbAggr(node, state_a); }

    /** Alias for getProbSys() */
    public ProbabilityResult probSys() { return getProbSys(); }

    /** Alias for getProbSysAggr() */
    public ProbabilityResult probSysAggr() { return getProbSysAggr(); }

    /** Alias for getProbNormConstAggr() */
    public ProbabilityResult probNormConstAggr() { return getProbNormConstAggr(); }

    /** Alias for getProbMarg() */
    public double probMarg(Node node, int jobclass, Matrix state_m) { return getProbMarg(node, jobclass, state_m); }

    /** Alias for sample() */
    public SampleResult sample(Node node) { return sample(node, 1000); }

    /** Alias for sampleSys() */
    public SampleResult sampleSys() { return sampleSys(1000); }
}

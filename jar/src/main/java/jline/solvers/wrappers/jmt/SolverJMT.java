/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.wrappers.jmt;

import jline.solvers.MethodRegistry;

import static jline.GlobalConstants.Inf;
import static jline.GlobalConstants.NegInf;
import static jline.io.InputOutput.line_warning;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.io.*;
import jline.lang.FeatureSet;
import jline.lang.JobClass;
import jline.lang.Metric;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.RoutingMatrix;
import jline.lang.constant.*;
import jline.lang.nodes.Cache;
import jline.lang.nodes.ClassSwitch;
import jline.lang.nodes.Logger;
import jline.lang.nodes.Node;
import jline.lang.nodes.Sink;
import jline.lang.nodes.Station;
import jline.lang.nodes.StatefulNode;
import jline.lang.sections.Section;
import jline.lang.state.State;
import jline.lang.state.ToMarginal;
import jline.solvers.AvgHandle;
import jline.solvers.MethodType;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.io.Ret;
import jline.io.Ret.DistributionResult;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.SampleResult;
import jline.solvers.wrappers.jmt.handlers.SaveHandlers;
import jline.util.RandomManager;
import jline.util.Utils;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;
import org.w3c.dom.Document;
import org.w3c.dom.Element;
import org.w3c.dom.NamedNodeMap;
import org.w3c.dom.NodeList;

import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.parsers.ParserConfigurationException;
import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.*;

import static java.lang.Double.NaN;
import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.api.sn.SnGetDemandsChain.snGetDemandsChain;
import static jline.io.InputOutput.*;
import static jline.io.SysUtils.jmtGetPath;
import static jline.util.Utils.isInf;

/**
 * Solver interface to the Java Modelling Tools (JMT) simulation engine.
 * 
 * <p>SolverJMT provides integration with the JMT discrete-event simulation toolkit
 * for analyzing queueing networks through simulation. JMT offers powerful simulation
 * capabilities for complex network topologies and general service distributions that
 * may not be analytically tractable.</p>
 * 
 * <p>Key JMT solver capabilities:
 * <ul>
 *   <li>Discrete-event simulation via JMT engine</li>
 *   <li>Complex network topology support (fork-join, finite capacity, etc.)</li>
 *   <li>General service and interarrival time distributions</li>
 *   <li>Statistical analysis with confidence intervals</li>
 *   <li>Transient and steady-state performance metrics</li>
 *   <li>Model export to JMT JSIMG format</li>
 * </ul>
 * </p>
 * 
 * <p><strong>Requirements:</strong> This solver requires JMT.jar to be available
 * in the classpath. The solver can operate with or without the external JMT GUI
 * application installed.</p>
 * 
 * @see JMTResult
 * @see JMTOptions
 * @since 1.0
 */
public class SolverJMT extends NetworkSolver {
    public static final String FILE_FORMAT = "jsimg";
    public static final String JSIMG_PATH = "";
    public static final String XSI_NO_NAMESPACE_SCHEMA_LOCATION = "Archive.xsd";
    private SaveHandlers saveHandlers;
    private String jmtPath;
    private String filePath;
    private String fileName;
    private String lastCommandOutput = "";
    private double maxSimulatedTime;
    // the transient ensemble's replication counts, as getters report them (0 before any ran)
    private int lastReplicationsRequested = 0;
    private int lastReplicationsValid = 0;
    private long maxSamples;
    private long maxEvents;
    private long simulationTimeoutSeconds;  // Timeout in seconds for JMT subprocess (0 = no timeout)
    private long seed;
    private double simConfInt;
    private double simMaxRelErr;
    private JMTResult jmtResult;

    public SolverJMT(Network model) {
        this(model, SolverJMT.defaultOptions());
    }

    public SolverJMT(Network model, SolverOptions options) {
        super(model, "SolverJMT", options);
        this.simConfInt = 0.99;
        this.simMaxRelErr = 0.03;
        this.maxEvents = -1;
        this.simulationTimeoutSeconds = 0;  // No timeout by default
        this.jmtPath = jmtGetPath();
        this.result = new JMTResult();
        // Initialize seed and maxSamples from options
        this.seed = options.seed;
        this.maxSamples = options.samples;
    }

    public SolverJMT(Network model, SolverOptions options, String jmtPath) {
        super(model, "SolverJMT", options);
        this.simConfInt = 0.99;
        this.simMaxRelErr = 0.03;
        this.maxEvents = -1;
        this.simulationTimeoutSeconds = 0;  // No timeout by default
        this.jmtPath = jmtGetPath(jmtPath);
        this.result = new JMTResult();
        // Initialize seed and maxSamples from options
        this.seed = options.seed;
        this.maxSamples = options.samples;
    }

    public SolverJMT(Network model, String jmtPath) {
        this(model, SolverJMT.defaultOptions(), jmtPath);
    }

    public SolverJMT(Network model, Object... varargin) {
        this(model, SolverJMT.defaultOptions());
        this.options = SolverJMT.parseOptions(this.options, varargin);
        this.result = new JMTResult();
    }

    /**
     * Creates a new SolverJMT that preloads the stations with the steady-state
     * solution of an auxiliary solver (see
     * {@link jline.solvers.NetworkSolver#initFromSolver}).
     *
     * @param model The network model to analyze
     * @param initSolver auxiliary solver used to compute the steady-state distribution
     * @param varargin Variable arguments for solver options
     */
    public SolverJMT(Network model, NetworkSolver initSolver, Object... varargin) {
        this(model, varargin);
        this.initFromSolver(initSolver);
    }

    private static boolean anyElementIsInfinity(double[] array) {
        for (double val : array) {
            if (isInf(val)) {
                return true;
            }
        }
        return false;
    }

    private static int countNodesWithType(List<NodeType> nodetypes, NodeType type) {
        int count = 0;
        for (NodeType nodeType : nodetypes) {
            if (nodeType == type) count++;
        }
        return count;
    }

    public static SolverOptions defaultOptions() {
        return new SolverOptions(SolverType.JMT);
    }

    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink",
                "Source",
                "Router",
                "ClassSwitch",
                "Delay",
                "DelayStation",
                "Queue",
                "Fork",
                "Join",
                "Forker",
                "Joiner",
                "JoinPartial", // quorum join, written out as a jmt PartialJoin
                // A variable forking level: saveForkStrategy turns isSimplifiedFork
                // off and writes the per-branch entries, so jmt reads the counts, the
                // probabilities and the degree distribution rather than sending one
                // job down every link.
                "ForkFanoutVector",
                "ForkFanoutRandom",
                "ForkBranchProbability",
                "Logger",
                "Coxian",
                "Cox2",
                "APH",
                "Erlang",
                "Exp",
                "HyperExp",
                "Det",
                "Gamma",
                "Lognormal",
                "MAP",
                "MMPP2",
                "Normal",
                "PH",
                "Pareto",
                "Weibull",
                "Replayer",
                "Uniform",
                "StatelessClassSwitcher",
                "InfiniteServer",
                "SharedServer",
                "Buffer",
                "Dispatcher",
                "Server",
                "JobSink",
                "RandomSource",
                "ServiceTunnel",
                "LogTunnel",
                "Buffer",
                // Finite capacity regions: JMT is the reference FCR engine --
                // every other solver's FCR refusal message points users here.
                "Region",
                "Linkage",
                "Enabling",
                "Inhibiting",
                "Timing",
                "Firing",
                "Storage",
                "Place",
                // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: QueueingPlace cannot be exported to JMT)
                "Transition",
                "SchedStrategy_INF",
                "SchedStrategy_PS",
                "SchedStrategy_DPS",
                "SchedStrategy_FCFS",
                "SchedStrategy_GPS",
                "SchedStrategy_SIRO",
                "SchedStrategy_HOL",
                "SchedStrategy_PSPRIO",
                "SchedStrategy_DPSPRIO",
                "SchedStrategy_GPSPRIO",
                "SchedStrategy_LCFS",
                "SchedStrategy_LCFSPR",
                // The preemptive family SaveHandlers already emits (the
                // QueuePutStrategies switch) and PreemptiveServer already backs.
                // Withholding the names refused a model this wrapper exports
                // correctly; MATLAB's SolverJMT gained the same six names in the
                // same change.
                "SchedStrategy_LCFSPI",
                "SchedStrategy_LCFSPIPRIO",
                "SchedStrategy_FCFSPR",
                "SchedStrategy_FCFSPI",
                "SchedStrategy_FCFSPRPRIO",
                "SchedStrategy_FCFSPIPRIO",
                "SchedStrategy_LCFSPRIO",
                "SchedStrategy_LCFSPRPRIO",
                "SchedStrategy_SEPT",
                "SchedStrategy_LEPT",
                "SchedStrategy_SJF",
                "SchedStrategy_LJF",
                "SchedStrategy_SRPT",
                "SchedStrategy_SRPTPRIO",
                "SchedStrategy_LPS",
                "SchedStrategy_POLLING",
                // JMT 1.2.x EDDStrategy/EDFStrategy are real; the due dates ride in
                // <classSoftDeadlines>, and a served class without a finite deadline is
                // refused by name (SaveHandlers.jmtDeadlineRefusal), as in MATLAB.
                "SchedStrategy_EDD",
                "SchedStrategy_EDF",
                "RoutingStrategy_PROB",
                "RoutingStrategy_RAND",
                "RoutingStrategy_RROBIN",
                "RoutingStrategy_WRROBIN",
                "RoutingStrategy_JSQ",
                // RoutingStrategy_SQ is NOT declared: JMT's PowerOfKRoutingStrategy draws d DISTINCT candidates (JSQ once d >= #outputs), LINE's SQ(d) draws with replacement.
                "SchedStrategy_EXT",
                "ClosedClass", "SelfLoopingClass",
                "OpenClass",
                "Cache", "CacheClassSwitcher",
                "ReplacementStrategy_RR", "ReplacementStrategy_FIFO",
                "ReplacementStrategy_SFIFO", "ReplacementStrategy_LRU",
                // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: class dependence is not exported to JMT)
                // Limited load dependence reaches JMT only as a SERVER COUNT:
                // saveNumberOfServers exports max(nservers,max(alpha)) and the JMVA
                // writer the matching <ldstation>. That is exact for alpha(n) =
                // min(n,c) and for nothing else, so supportsModelMethod refuses any
                // other scaling by name -- a featset cannot inspect the vector.
                "LoadDependence",
                // Exported as delayOffTime/setUpTime (SaveHandlers.saveDelayOffStrategy).
                "SetupDelayOff",
                "ServerParallelism",
                // Heterogeneous server pools: the type names, the servers per
                // type and the compatibility matrix are exported as
                // serverTypesNames / serverTypesNumOfServers /
                // serverTypesCompatibilities (SaveHandlers), so jsim simulates
                // the pools rather than a station of the same total size.
                "HeteroServers",
                // Exported as Impatience/Reneging and Impatience/Balking
                // strategies (SaveHandlers.saveImpatience).
                "Reneging", "Balking",
                // Queue.setRetrial: writeJSIM picks the retrial Queue constructor
                // and saveRetrialDistributions writes the per-class orbit delay.
                // Batch arrivals (Source.setArrivalBatch) are NOT declared:
                // saveArrivalStrategy has no batch element, so the stream would be
                // written single.
                "Retrial",
                // c-server stations (saveNumberOfServers) and finite buffers
                // (saveBufferCapacity with the drop rule): the JSIM writer exports
                // both, and jmtBufferCapacityRefusal keeps refusing the buffers JMT
                // would answer unconstrained (closed WAITQ, BBS, RSRD,
                // RETRIAL_WITH_LIMIT); the JMVA set withdraws the buffer.
                "MultiServer", "FiniteCapacity"
        });
        return featSupported;
    }

    /**
     * What the JMVA ANALYTICAL engine accepts, which is much less than the JSIM
     * simulator above.
     *
     * <p>The envelope is derived from the writer rather than guessed: writeJMVA
     * emits, per station, a &lt;delaystation&gt;, a &lt;listation&gt; or an
     * &lt;ldstation&gt;, a per-chain &lt;servicetime&gt; and a per-chain
     * &lt;visit&gt;, and at model level the closed populations, the open arrival
     * rates and the reference station. NOTHING ELSE IN THE MODEL REACHES JMVA,
     * so a construct whose whole effect is not carried by (station type, demand,
     * visits, population) would be solved away silently -- which is how all
     * eight closed-form jmva methods came to return an entirely zero table on a
     * cache model, jmva.mva labelled 'exact' among them.
     *
     * <p>Dropped from the JSIM set: the cache and its replacement strategies (no
     * cache element exists), fork-join and the fan-out names (a visit ratio
     * cannot express the join synchronization), the Petri-net sections, the
     * finite capacity region, impatience, the setup/parallelism/heterogeneous
     * server attributes, the non-BCMP disciplines (the writer emits NO
     * discipline, so a priority, weighted, size-based or limited-sharing station
     * would be solved as an ordinary load-independent one) and the
     * state-dependent routings. The DISTRIBUTIONS are kept: JMVA consumes a mean
     * service demand, so any renewal law with a finite mean is admissible,
     * exactly as it is for SolverMVA and SolverNC.
     *
     * @return the JMVA feature envelope
     */
    public static FeatureSet getJMVAFeatureSet() {
        FeatureSet featSupported = SolverJMT.getFeatureSet();
        featSupported.setFalse(new String[]{
                "Cache", "CacheClassSwitcher",
                "ReplacementStrategy_RR", "ReplacementStrategy_FIFO",
                "ReplacementStrategy_SFIFO", "ReplacementStrategy_LRU",
                "Fork", "Join", "Forker", "Joiner", "JoinPartial",
                "ForkFanoutVector", "ForkFanoutRandom", "ForkBranchProbability",
                "Place", "Transition", "Enabling", "Inhibiting", "Timing",
                "Firing", "Storage",
                "Region",
                "Reneging", "Balking",
                "SetupDelayOff", "ServerParallelism", "HeteroServers",
                "SchedStrategy_DPS", "SchedStrategy_GPS", "SchedStrategy_HOL",
                "SchedStrategy_PSPRIO", "SchedStrategy_DPSPRIO", "SchedStrategy_GPSPRIO",
                "SchedStrategy_LCFSPI", "SchedStrategy_LCFSPIPRIO",
                "SchedStrategy_LCFSPRIO", "SchedStrategy_LCFSPRPRIO",
                "SchedStrategy_FCFSPR", "SchedStrategy_FCFSPI",
                "SchedStrategy_FCFSPRPRIO", "SchedStrategy_FCFSPIPRIO",
                "SchedStrategy_SEPT", "SchedStrategy_LEPT",
                "SchedStrategy_SJF", "SchedStrategy_LJF",
                "SchedStrategy_SRPT", "SchedStrategy_SRPTPRIO",
                "SchedStrategy_LPS", "SchedStrategy_POLLING",
                "SchedStrategy_EDD", "SchedStrategy_EDF",
                "RoutingStrategy_RROBIN", "RoutingStrategy_WRROBIN",
                "RoutingStrategy_JSQ", "RoutingStrategy_SQ",
                "Retrial",
                // the JMVA document has no capacity element at all
                "FiniteCapacity"
        });
        return featSupported;
    }

    /**
     * True for the JMVA algorithms that solve a CLOSED product-form network only.
     *
     * <p>RECAL, CoMoM, Chow, Bard-Schweitzer (both spellings), AQL, Linearizer
     * and De Souza-Muntz Linearizer. Measured against JMT 1.2.x: each answers an
     * open or a mixed model with {@code
     * jmt.common.exception.UnsupportedModelException: The selected solver cannot
     * handle open classes, please choose another.} and a load-dependent one with
     * the same exception naming load-dependent stations, while the exact MVA
     * engine behind 'jmva' and 'jmva.mva' serves both.
     *
     * @param method the concrete method name
     * @return true when the method is one of the eight closed-only algorithms
     */
    public static boolean jmvaIsClosedOnly(String method) {
        if (method == null) {
            return false;
        }
        String m = method.toLowerCase();
        return m.equals("jmva.amva") || m.equals("jmva.recal") || m.equals("jmva.comom")
                || m.equals("jmva.chow") || m.equals("jmva.bs") || m.equals("jmva.aql")
                || m.equals("jmva.lin") || m.equals("jmva.dmlin");
    }

    /**
     * The structural half of SolverJMT's method gate; empty when admissible.
     *
     * <p>The two rules that decide whether a JMT METHOD can run this model and
     * that no registry feature name can state. ONE PREDICATE, TWO CALLERS:
     * supportsModelMethod asks it, so findSolver and SolverAUTO never offer a
     * pair that would die at run time, and the analyzer asks it again -- the
     * JMVA writer through setAlgTypeName, runAnalyzer before dispatch -- so a
     * caller naming the method by hand gets the same sentence. The removed
     * 'replication' method is refused here too, with its migration sentence.
     *
     * @param nservers the station server counts, sn.nservers
     * @param method   the concrete method name
     * @param options  the solver options, read for the timespan
     * @return empty string when supported, otherwise the refusal
     */
    /**
     * What the JMVA document cannot state; "" otherwise (MATLAB jmtMethodRefusal, isJmva arm). The
     * document carries a station type, a mean demand and a visit count per chain and nothing else.
     * A FCFS station whose classes have different mean service times is not BCMP, and the engine
     * answers for the PS station with the same demands (3+2 jobs, rates 2 and 0.5: QLen 1.99/1.76
     * against the exact 2.42/1.65); that rule is keyed on the jmva* NAME, since SolverLQNS's qnsolver
     * methods read the same document with their own FCFS approximations. Fork-join and a
     * non-exponential law at a FCFS/SIRO/LCFS station are keyed on the ENGINE, as in MATLAB.
     */
    static String jmvaDocumentRefusal(NetworkStruct sn, String name, String engine) {
        boolean namedJmva = name.startsWith("jmva") || name.startsWith("jmt.jmva");
        if (sn == null || !(namedJmva || "jmva".equalsIgnoreCase(engine))) {
            return "";
        }
        if (namedJmva && jline.api.sn.SnHasMultiClassHeterFCFS.snHasMultiClassHeterFCFS(sn)) {
            return name + " requires a product-form model, but a FCFS station serves its classes with "
                    + "different mean service times, and the JMVA engine would answer for the "
                    + "processor-sharing station with the same demands. Use SolverJMT 'jsim', SolverMVA "
                    + "(whose FCFS correction handles it), SolverCTMC or SolverLDES.";
        }
        if (jline.api.sn.SnHasForkJoin.snHasForkJoin(sn)) {
            return "The JMVA document has no fork or join element, so the analytical engine would "
                    + "solve the model without the synchronisation. Use a simulator (SolverJMT 'jsim', "
                    + "SolverLDES) or SolverMVA, which approximates fork-join.";
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            jline.lang.constant.SchedStrategy sc = sn.sched.get(sn.stations.get(ist));
            if (sc != jline.lang.constant.SchedStrategy.FCFS && sc != jline.lang.constant.SchedStrategy.SIRO
                    && sc != jline.lang.constant.SchedStrategy.LCFS) {
                continue;
            }
            for (int r = 0; r < sn.nclasses; r++) {
                double rate = sn.rates.get(ist, r);
                double scv = sn.scv.get(ist, r);
                if (Double.isFinite(rate) && rate > 0 && Double.isFinite(scv)
                        && FastMath.abs(scv - 1) > GlobalConstants.FineTol) {
                    return String.format("Station %s serves class %s under %s with a non-exponential law "
                                    + "(SCV %.4g). The JMVA document carries the mean demand only, so the "
                                    + "analytical engine would answer for the exponential law. Use a simulator "
                                    + "(SolverJMT 'jsim', SolverLDES), SolverMVA, whose AMVA corrections read the "
                                    + "SCV, or SolverCTMC or SolverSSA.",
                            sn.nodenames.get((int) sn.stationToNode.get(ist)), sn.classnames.get(r),
                            sc.name(), scv);
                }
            }
        }
        return "";
    }

    public static String jmtMethodRefusal(NetworkStruct sn, String method, SolverOptions options) {
        return jmtMethodRefusal(sn, method, options, null);
    }

    /** The refusal a caller naming the removed 'replication' method receives. */
    public static final String REPLICATION_REMOVED = "the 'replication' method was removed: "
            + "use a finite timespan with options.config.replications";

    /** The transient ensemble size when options.config.replications is unset. */
    public static final int DEFAULT_REPLICATIONS = 10;

    /**
     * The transient ensemble size, options.config.replications, or 10 when unset.
     *
     * @param options the solver options
     * @return the number of seeded JSIM runs the transient ensemble averages
     */
    public static int jmtReplications(SolverOptions options) {
        Integer r = (options == null || options.config == null) ? null : options.config.replications;
        if (r == null) {
            return DEFAULT_REPLICATIONS;
        }
        if (r < 1) {
            throw new IllegalArgumentException("options.config.replications must be an integer >= 1, got " + r);
        }
        return r;
    }

    /**
     * The same predicate, told WHO IS ASKING.
     *
     * <p>IMMEDIATE FEEDBACK: a job that self-loops keeps its server instead of
     * re-queueing, which neither JMT document can state. It is refused HERE, in the
     * gate, so that the pair is never called runnable and then answered with an
     * empty table. The rule is keyed on the CALLER: without an ENGINE argument
     * the asker is SolverJMT's own gate or analyzer. writeJMVA passes "jmva" on
     * behalf of SolverLQNS too, which refuses the same feature in its own words
     * (SnHasImmfeed through SolverLQNS), so this sentence must not be handed to it.
     *
     * @param engine the engine on whose behalf the question is asked, or null when
     *               SolverJMT asks for itself
     */
    public static String jmtMethodRefusal(NetworkStruct sn, String method, SolverOptions options,
                                          String engine) {
        boolean askedByJmt = (engine == null || engine.isEmpty());
        if (askedByJmt && sn != null && jline.api.sn.SnHasImmfeed.snHasImmfeed(sn)) {
            return "SolverJMT does not support immediate feedback (sn.immfeed): neither the JSIM "
                    + "nor the JMVA document can keep a self-looping job on its server. Use "
                    + "SolverCTMC or SolverSSA, whose state space carries the self-loop.";
        }
        if ("replication".equalsIgnoreCase(method)) {
            // An error, not an alias: the ensemble is now the finite-horizon arm of 'default'.
            return REPLICATION_REMOVED;
        }
        if (sn == null) {
            return "";
        }
        // LINEAR ADMISSION CONSTRAINTS: no JMT region carries A*n <= b, so the writer dropped them.
        if (askedByJmt && sn.regionlincon != null) {
            for (jline.util.matrix.MatrixCell lc : sn.regionlincon.values()) {
                if (lc != null && lc.size() > 0 && lc.get(0) != null && !lc.get(0).isEmpty()) {
                    return "SolverJMT does not support linear admission constraints on a finite capacity region (setLinearConstraints): no JMT region carries them, so the region would be simulated without its A*n <= b limit. Use SolverCTMC, SolverNC or SolverLDES.";
                }
            }
        }
        // EXHAUSTIVE AND K-LIMITED POLLING. The export is JMT's own
        // (ExhaustivePollingServer/LimitedPollingServer with the matching polling
        // get strategy, as JMT's XMLWriter writes them), but the engine reports a
        // queue length that grows without bound next to a sane response time, and
        // a throughput below the arrival rate (QLen 2674, Tput 0.283 against the
        // exact 0.883 and 0.3 on two classes at 0.3/s, Exp(1.5) service, Exp(1)
        // switchover). GATED polling is simulated correctly.
        if (askedByJmt && sn.nodeparam != null) {
            for (int ist = 0; ist < sn.nstations; ist++) {
                jline.lang.nodes.Station st = sn.stations.get(ist);
                if (sn.sched.get(st) != jline.lang.constant.SchedStrategy.POLLING) {
                    continue;
                }
                jline.lang.NodeParam np = sn.nodeparam.get(st);
                if (np instanceof jline.lang.nodeparam.QueueNodeParam) {
                    jline.lang.constant.PollingType pt = ((jline.lang.nodeparam.QueueNodeParam) np).pollingType;
                    if (pt == jline.lang.constant.PollingType.EXHAUSTIVE || pt == jline.lang.constant.PollingType.KLIMITED) {
                        return "SolverJMT does not support "
                                + (pt == jline.lang.constant.PollingType.EXHAUSTIVE ? "EXHAUSTIVE" : "K-LIMITED")
                                + " polling: JMT's polling server for it reports a queue length that grows without "
                                + "bound and a throughput below the arrival rate on a stable station. Use SolverMVA, "
                                + "SolverLDES or SolverSSA; JMT simulates GATED polling correctly.";
                    }
                    if (pt == jline.lang.constant.PollingType.DECREMENTING || pt == jline.lang.constant.PollingType.GLIMITED) {
                        return "SolverJMT does not support "
                                + (pt == jline.lang.constant.PollingType.DECREMENTING ? "DECREMENTING" : "G-LIMITED")
                                + " polling: JMT has no polling server for this discipline. Use SolverLDES, "
                                + "SolverSSA or SolverCTMC.";
                    }
                }
            }
        }
        // AN EDD OR EDF STATION WHOSE SERVED CLASSES CARRY NO DUE DATE: the JSIM run would abort.
        if (askedByJmt) {
            String deadlineReason = jline.solvers.wrappers.jmt.handlers.SaveHandlers.jmtDeadlineRefusal(sn);
            if (!deadlineReason.isEmpty()) {
                return deadlineReason;
            }
        }
        if (askedByJmt) {
            String cacheReason = jmtCachePopularityRefusal(sn);
            if (!cacheReason.isEmpty()) {
                return cacheReason;
            }
        }
        // A CACHE WHOSE LIST DYNAMICS THE JSIM CACHE SECTION CANNOT STATE (per-class or per-item access graph, a miss not
        // inserted into list 1, a demotion out of the cache, FIFO hits staying in a list of capacity above 1). The writer's
        // own predicate (SaveHandlers.jmtCachePromotion, MATLAB jmtCachePromotion), so the gate binds where the writer does.
        if (jmtIsJsim(method, engine)) {
            String promoReason = jmtCachePromotionRefusal(sn);
            if (!promoReason.isEmpty()) {
                return promoReason;
            }
        }
        if (jmvaIsClosedOnly(method) && sn.nservers != null) {
            // JMVA implements these seven algorithms for SINGLE-SERVER stations
            // only, which is why the writer refuses the model rather than
            // emitting an <ldstation> the algorithm cannot read. A server count
            // is not a declared feature, so it cannot ride in the feature set
            // the way the load-dependent scaling of the same restriction does.
            double maxFiniteValue = NegInf;
            for (int i = 0; i < sn.nservers.getNumRows(); i++) {
                if (!Utils.isInf(sn.nservers.get(i, 0))) {
                    maxFiniteValue = FastMath.max(maxFiniteValue, sn.nservers.get(i, 0));
                }
            }
            if (maxFiniteValue > 1) {
                return method + " does not support multi-server stations.";
            }
        }
        // JMVA'S MULTICLASS CoMoM ANSWERS A DIFFERENT MODEL EVERY RUN: when its BTF
        // system is singular, SolverMultiClosedCoMoM perturbs every demand with an
        // unseeded MersenneTwister, re-solves, and reports the result as an exact
        // CoMoM solution. Keyed on the chain count, as in MATLAB jmtMethodRefusal,
        // because the singular case cannot be predicted from the demands; a
        // single-chain model runs SolverSingleClosedRECAL and stays exact. An open or mixed model is
        // left to the OpenClass refusal of getMethodFeatureSet: the closed-only CoMoM never runs on it.
        if (method != null && ("jmva.comom".equalsIgnoreCase(method) || "jmt.jmva.comom".equalsIgnoreCase(method))
                && sn.nchains > 1 && jmtAllClassesClosed(sn)) {
            return method + " is refused on a model with " + sn.nchains + " chains: JMT's multiclass CoMoM "
                    + "engine silently re-solves a randomly perturbed model whenever its exact linear "
                    + "system is singular, and reports that as an exact CoMoM solution, so the answer is "
                    + "wrong and different on every run. Use 'jmva.recal', which is exact and "
                    + "reproducible on the same document, 'jmva'/'jmva.mva' for exact MVA, or "
                    + "SolverNC for a LINE-native normalizing constant.";
        }
        // WHICH ENGINE THE METHOD NAMES. A name that is neither engine's belongs
        // to another solver reaching this predicate (SolverLQNS through
        // writeJMVA), and gets no verdict here: that solver carries its own
        // capacity gate.
        String name = method == null ? "" : method.toLowerCase();
        String doc = jmvaDocumentRefusal(sn, name, engine);
        if (!doc.isEmpty()) {
            return doc;
        }
        if (name.startsWith("jmva")) {
            return jmtBufferCapacityRefusal(sn, true);
        }
        if (name.equals("default") || name.equals("jsim")) {
            return jmtBufferCapacityRefusal(sn, false);
        }
        return "";
    }

    /** True when every class has a finite population (MATLAB all(isfinite(sn.njobs))). */
    private static boolean jmtAllClassesClosed(NetworkStruct sn) {
        if (sn.njobs == null) {
            return false;
        }
        for (int r = 0; r < sn.njobs.length(); r++) {
            if (!Double.isFinite(sn.njobs.get(r))) {
                return false;
            }
        }
        return true;
    }

    /** Whether the question is asked for the JSIM engine: by ENGINE when given, else by the method name. */
    private static boolean jmtIsJsim(String method, String engine) {
        if (engine != null && !engine.isEmpty()) {
            return "jsim".equalsIgnoreCase(engine);
        }
        String nm = method == null ? "" : method.toLowerCase();
        return nm.equals("default") || nm.equals("jsim");
    }

    /**
     * The first Cache whose list dynamics the JSIM Cache section cannot state; empty otherwise.
     *
     * @param sn the model struct
     * @return empty string when every cache is expressible, otherwise the writer's refusal
     */
    public static String jmtCachePromotionRefusal(NetworkStruct sn) {
        if (sn == null || sn.nodetype == null || sn.nodeparam == null || sn.nodes == null) {
            return "";
        }
        for (int ind = 0; ind < sn.nodetype.size(); ind++) {
            if (sn.nodetype.get(ind) != NodeType.Cache || ind >= sn.nodes.size()
                    || !(sn.nodeparam.get(sn.nodes.get(ind)) instanceof jline.lang.nodeparam.CacheNodeParam)) {
                continue;
            }
            String why = SaveHandlers.jmtCachePromotion(sn, ind, null);
            if (!why.isEmpty()) {
                return why;
            }
        }
        return "";
    }

    /**
     * The disciplines LINE exports to JSIM as a {@code PreemptiveServer}: the
     * preemptive-resume/repeat families, SRPT and EDF.
     */
    static boolean jmtIsPreemptiveServerSched(SchedStrategy sched) {
        return sched == SchedStrategy.SRPT || sched == SchedStrategy.SRPTPRIO
                || sched == SchedStrategy.LCFSPR || sched == SchedStrategy.LCFSPRPRIO
                || sched == SchedStrategy.LCFSPI || sched == SchedStrategy.LCFSPIPRIO
                || sched == SchedStrategy.FCFSPR || sched == SchedStrategy.FCFSPRPRIO
                || sched == SchedStrategy.FCFSPI || sched == SchedStrategy.FCFSPIPRIO
                || sched == SchedStrategy.EDF;
    }

    /**
     * What a JSIM run cannot carry when the JMT.jar in use is release 1.5.0 or
     * later; "" when the jar predates 1.5.0 (LINE's own patched JMT) or the
     * model needs none of it.
     *
     * <p>Stock JMT 1.5.0 lacks the engine patches LINE's JMT carries, and two
     * of the gaps change the answer rather than failing loudly:
     * <ul>
     *   <li>PREEMPTION. 1.5.0 has no {@code PreemptiveServer(Integer,
     *   Integer[], ServiceStrategy[])} constructor, and when the station is
     *   given the 4-argument form it accepts, it serves the jobs
     *   non-preemptively: an M/M/1 SRPT queue reports E[N] 0.851 against the
     *   0.717 of LINE's JMT, and a preemptive-priority class 0.847 against the
     *   exact 0.600. The FCFS-PI and LCFS-PI strategy classes are absent.</li>
     *   <li>CACHES. The cache hit/miss class switch is keyed on JobClass
     *   instances that 1.5.0's XML loader does not share with the runtime, so
     *   every hit class reports a zero hit rate and zero throughput, and a
     *   closed cache model does not terminate.</li>
     * </ul>
     *
     * @param sn      the model struct
     * @param method  the concrete method name; JMVA methods are unaffected
     * @param version the JMT version, as {@link SysUtils#jmtVersion(String)}
     * @return empty string when supported, otherwise the refusal
     */
    public static String jmt150Refusal(NetworkStruct sn, String method, String version) {
        if (sn == null || !SysUtils.jmtIsAtLeast150(version)) {
            return "";
        }
        if (method != null && method.toLowerCase().startsWith("jmva")) {
            return "";
        }
        if (sn.sched != null && sn.stations != null) {
            for (int ist = 0; ist < sn.nstations; ist++) {
                SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
                if (jmtIsPreemptiveServerSched(sched)) {
                    return "Station " + sn.nodenames.get((int) sn.stationToNode.get(ist)) + " uses "
                            + SchedStrategy.toText(sched) + " scheduling, which JMT " + version
                            + " does not simulate correctly: its PreemptiveServer serves the jobs"
                            + " non-preemptively (and the FCFS-PI/LCFS-PI strategies are missing),"
                            + " so the result would describe a different discipline. Use the JMT.jar"
                            + " shipped with LINE (LINE_JMT_JAR), or SolverSSA, SolverLDES or SolverCTMC.";
                }
            }
        }
        if (sn.nodetype != null) {
            for (int ind = 0; ind < sn.nodetype.size(); ind++) {
                if (sn.nodetype.get(ind) == NodeType.Cache) {
                    return "Node " + sn.nodenames.get(ind) + " is a Cache, which JMT " + version
                            + " does not simulate correctly: its cache never routes a job to the hit"
                            + " class, so hit rates and hit/miss throughputs come back as zero, and a"
                            + " closed cache model does not terminate. Use the JMT.jar shipped with"
                            + " LINE (LINE_JMT_JAR), or SolverLDES, SolverSSA, SolverNC or SolverMVA.";
                }
            }
        }
        return "";
    }

    /** The FeatureSet-style refusal id of a {@link #jmt150Refusal} sentence. */
    static ErrorId jmt150RefusalId(NetworkStruct sn, String reason) {
        if (reason != null && reason.startsWith("Node ")) {
            return ErrorId.unsupported("Cache");
        }
        if (sn != null && sn.sched != null && sn.stations != null) {
            for (int ist = 0; ist < sn.nstations; ist++) {
                SchedStrategy sched = sn.sched.get(sn.stations.get(ist));
                if (jmtIsPreemptiveServerSched(sched)) {
                    return ErrorId.unsupported("SchedStrategy_" + sched.name());
                }
            }
        }
        return ErrorId.unsupported("Structure");
    }

    /** The version of the JMT.jar this solver runs, "" when it declares none. */
    public String getJmtVersion() {
        return SysUtils.jmtVersion(this.jmtPath);
    }

    /**
     * The refusal id for a structural sentence: LINE:unsupported:Cache when it is one of the cache refusals (the id the
     * JSIM writer throws for them), else LINE:unsupported:Structure.
     */
    static ErrorId jmtStructuralRefusalId(NetworkStruct sn, String reason) {
        if (reason != null && sn != null && !reason.isEmpty()
                && (reason.equals(jmtCachePromotionRefusal(sn)) || reason.equals(jmtCachePopularityRefusal(sn)))) {
            return ErrorId.unsupported("Cache");
        }
        return ErrorId.unsupported("Structure");
    }

    /**
     * A non-uniform DiscreteSampler cache popularity, which JMT cannot express; empty otherwise.
     *
     * <p>JMT's Cache section takes a parametric popularity (Zipf or uniform) and has no empirical
     * discrete form, so a measured pmf, or the point mass that {@link Cache#setItemReadClasses}
     * gives each per-item class of a cache network, would be exported as a uniform draw over all
     * items and solved as a different model. MATLAB's JMTIO.saveCacheStrategy refuses the same.
     */
    public static String jmtCachePopularityRefusal(NetworkStruct sn) {
        if (sn.nodes == null) {
            return "";
        }
        for (Node node : sn.nodes) {
            if (!(node instanceof Cache)) {
                continue;
            }
            Cache cache = (Cache) node;
            int nitems = cache.getNumberOfItems();
            for (int r = 0; r < sn.nclasses; r++) {
                jline.lang.processes.Distribution d = cache.popularityGet(0, r);
                if (!(d instanceof jline.lang.processes.DiscreteSampler)) {
                    continue;
                }
                Matrix p = (Matrix) d.getParam(1).getValue();
                double psum = p.elementSum();
                for (int k = 0; k < p.length(); k++) {
                    if (FastMath.abs(p.get(k) / psum - 1.0 / p.length()) > GlobalConstants.CoarseTol) {
                        return "SolverJMT: cache '" + cache.getName() + "' gives class '" + sn.classnames.get(r)
                                + "' a non-uniform DiscreteSampler popularity, which JMT cannot express: its Cache"
                                + " section takes a parametric popularity (Zipf or uniform) and has no empirical"
                                + " discrete form, so this would be exported as a uniform draw over all " + nitems
                                + " items and solved as a different model. Use Zipf, a uniform popularity, or a"
                                + " solver other than JMT (SSA, LDES, CTMC, MVA, NC all take it).";
                    }
                }
            }
        }
        return "";
    }

    /**
     * A binding finite buffer, which NEITHER engine can carry; empty otherwise.
     *
     * <p>The two engines fail it for opposite reasons, so the binding TEST is
     * shared and the verdict is not.
     *
     * <p>What makes a buffer BIND is not that sn.cap is finite: refreshCapacity
     * DERIVES a finite cap for every station nobody capped. It is that the cap
     * is strictly below the population that can REACH the station, which is the
     * JSIM writer's own test, and an infinite-server station has no buffer at
     * all. Both are the writer's own
     * (SaveHandlers.jmtReachablePopulation), so the gate binds exactly where the
     * writer binds.
     *
     * <p>JSIM exports the buffer, but only for the rules JMT can read, and
     * SaveHandlers.jmtStationCapRefusal -- the writer's own predicate -- is what
     * decides which. An open loss buffer and a declared BAS one stay runnable;
     * only the cases JMT would answer unconstrained go.
     *
     * <p>JMVA is refused OUTRIGHT: writeJMVA emits a station type, a per-chain
     * service demand and a per-chain visit count and nothing else, so the
     * document has no capacity element for the buffer to ride in. Measured on a
     * closed Delay+FCFS model, N=4, cap 2: every jmva method reported 2.19 jobs
     * at a station that can hold 2, against the exact 1.33. SolverLQNS writes
     * THIS SAME DOCUMENT and already refuses such a model, so the jmva arm was
     * the one hole in that rule.
     *
     * @param sn     the model struct
     * @param method the concrete method name
     * @return empty string when supported, otherwise the refusal
     */
    public static String jmtBufferCapacityRefusal(NetworkStruct sn, boolean isJmva) {
        if (sn == null || sn.cap == null) {
            return "";
        }
        // THE ENGINE IS PASSED IN, NOT PARSED OUT OF A METHOD NAME. writeJMVA is
        // also the writer of SolverLQNS's qns methods, which reach it with their own names
        // ('default', 'qns.conway', ...): keying on the name gave a qnsolver run
        // the JSIM verdict, which threw before the .jmva file was written and
        // left qnsolver reporting "Cannot open input file". The writer knows
        // which document it is producing; only the GATE has to derive it.
        for (int ist = 0; ist < sn.nstations; ist++) {
            // A SOURCE AND A SINK HAVE NO BUFFER THAT CAN BIND. The Source IS
            // the external world and the Sink absorbs, so neither ever holds a
            // job that a capacity could refuse; refreshCapacity nonetheless
            // writes them a row, and for a Source serving open classes that row
            // is a SUM of unbounded sentinels. Excluded here on node type, as
            // NetworkSolver.checkBindingCapacity and qn::binding_capacity_reason
            // exclude them, and not by name.
            NodeType ntype = sn.nodetype.get((int) sn.stationToNode.get(ist));
            if (ntype == NodeType.Source || ntype == NodeType.Sink) {
                continue;
            }
            // The writer's own question: sn.cap does NOT carry Inf for an
            // unbounded station in this port, it carries Integer.MAX_VALUE
            // SUMMED over the classes served there.
            if (SaveHandlers.jmtCapIsUnbounded(sn, ist)) {
                continue;
            }
            if (sn.cap.get(ist) >= SaveHandlers.jmtReachablePopulation(sn, ist)) {
                continue;
            }
            if (sn.nservers != null && ist < sn.nservers.length() && Utils.isInf(sn.nservers.get(ist))) {
                continue;
            }
            if (isJmva) {
                return "Station " + sn.nodenames.get((int) sn.stationToNode.get(ist))
                        + " carries a finite capacity " + (long) sn.cap.get(ist)
                        + " that binds. The JMVA document has no capacity element at all, so the "
                        + "analytical engine would solve the model as if the buffer were unbounded "
                        + "and report that as the answer. Use the 'jsim' method, which exports the "
                        + "buffer with its drop rule when JMT can express it, or SolverCTMC, "
                        + "SolverSSA or SolverLDES.";
            }
            String reason = SaveHandlers.jmtStationCapRefusal(sn, ist);
            if (!reason.isEmpty()) {
                return reason;
            }
        }
        return "";
    }

    private static void setAlgTypeName(Element algTypeElement, NetworkStruct sn, String method, String name) {
        // The structural rules (the single-server restriction of the closed-form
        // algorithms and the binding buffer) live in jmtMethodRefusal, which writeJMVA
        // asks once before this switch so that the exact-MVA arm is covered by them too.
        // "jmva" as the engine: SolverLQNS reaches this writer too, and the
        // immediate-feedback rule is SolverJMT's own sentence.
        String refusal = jmtMethodRefusal(sn, method, null, "jmva");
        if (!refusal.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), refusal);
        }
        algTypeElement.setAttribute("name", name);
    }

    public static void viewModel(String jmtPath, String filename, ViewMode viewMode) {
        viewModel(jmtPath, filename, viewMode, VerboseLevel.STD);
    }

    public static void viewModel(String jmtPath, String filename, ViewMode viewMode, VerboseLevel verboseLevel) {
        Path path = Paths.get(filename).getParent();
        if (path == null) {
            filename = Paths.get(java.lang.System.getProperty("user.dir"), filename).toString();
        }

        boolean suppressOutput = verboseLevel != VerboseLevel.DEBUG;

        // Spawned as an argument vector rather than as a shell string: the
        // launcher path and the model path both carry spaces on a default
        // Windows install, and a shell redirection appended to that string
        // reached JMT as two extra arguments instead of silencing anything.
        java.util.List<String> argv = new java.util.ArrayList<String>();
        argv.add(SysUtils.javaLauncher());
        argv.add("-cp");
        argv.add(jmtPath);
        argv.add("jmt.commandline.Jmt");
        argv.add(viewMode.toString().toLowerCase());
        argv.add(filename);

        if (verboseLevel == VerboseLevel.DEBUG) {
            java.lang.System.out.println("JMT view model command: " + argv);
        }

        try {
            ProcessBuilder pb = new ProcessBuilder(argv);
            if (suppressOutput) {
                pb.redirectOutput(ProcessBuilder.Redirect.to(new File(
                        java.lang.System.getProperty("os.name").startsWith("Windows") ? "NUL" : "/dev/null")));
                pb.redirectErrorStream(true);
            } else {
                pb.inheritIO();
            }
            pb.start();
        } catch (IOException e) {
            // A launcher that cannot be run is a missing JVM, not a JMT fault:
            // say which one was tried and how to point LINE at another.
            line_error(ErrorId.external("Java"), mfilename(new Object() {
            }), "Could not start JMT with the Java launcher '" + argv.get(0) + "': " + e.getMessage()
                    + ". Install a JRE and put it on the PATH, or set JAVA_HOME or LINE_JAVA.");
        }
    }

    public static void viewModel(String filename, ViewMode viewMode) {
        viewModel(jmtGetPath(), filename, viewMode);
    }

    public static String writeJMVA(NetworkStruct sn, String outputFileName, SolverOptions options) {
        try {
            DocumentBuilderFactory dbFactory = DocumentBuilderFactory.newInstance();
            DocumentBuilder dBuilder = dbFactory.newDocumentBuilder();
            Document mvaDoc = dBuilder.newDocument();

            Element mvaElem = mvaDoc.createElement("model");
            mvaDoc.appendChild(mvaElem);
            mvaElem.setAttribute("xmlns:xsi", "http://www.w3.org/2001/XMLSchema-instance");
            mvaElem.setAttribute("xsi:noNamespaceSchemaLocation", "JMTmodel.xsd");

            Element algTypeElement = mvaDoc.createElement("algType");

            // The same predicate supportsModelMethod asks, so the gate that
            // decides whether to OFFER the pair and the run that executes it
            // cannot answer differently. Asked BEFORE the switch because the
            // exact-MVA arm below sets its name directly and would otherwise
            // escape the binding-buffer rule.
            String jmvaRefusal = jmtMethodRefusal(sn, options.method, null, "jmva");
            if (jmvaRefusal.isEmpty()) {
                // THIS IS THE JMVA WRITER, whoever called it: SolverLQNS reaches
                // it with its own method names, and the document it produces has
                // no capacity element either. Asked with the engine rather than
                // with the caller's method name, so a qnsolver run cannot be handed
                // JSIM's verdict.
                jmvaRefusal = jmtBufferCapacityRefusal(sn, true);
            }
            if (!jmvaRefusal.isEmpty()) {
                throw new LineUnsupportedException(ErrorId.unsupported("Structure"), jmvaRefusal);
            }

            switch (options.method) {
                case "jmva.recal":
                    setAlgTypeName(algTypeElement, sn, options.method, "RECAL");
                    break;
                case "jmva.comom":
                    setAlgTypeName(algTypeElement, sn, options.method, "CoMoM");
                    break;
                case "jmva.chow":
                    setAlgTypeName(algTypeElement, sn, options.method, "Chow");
                    break;
                case "jmva.bs":
                case "jmva.amva":
                    setAlgTypeName(algTypeElement, sn, options.method, "Bard-Schweitzer");
                    break;
                case "jmva.aql":
                    setAlgTypeName(algTypeElement, sn, options.method, "AQL");
                    break;
                case "jmva.lin":
                    setAlgTypeName(algTypeElement, sn, options.method, "Linearizer");
                    break;
                case "jmva.dmlin":
                    setAlgTypeName(algTypeElement, sn, options.method, "De Souza-Muntz Linearizer");
                    break;
                default:
                    algTypeElement.setAttribute("name", "MVA");
                    break;
            }

            algTypeElement.setAttribute("tolerance", "1.0E-7");
            algTypeElement.setAttribute("maxSamples", String.valueOf(options.samples));

            int M = sn.nstations;    //number of stations
            Matrix NK = sn.njobs.transpose();  // initial population per class
            int C = sn.nchains;
            Matrix SCV = sn.scv;
            Matrix ST = new Matrix(sn.rates.getNumRows(), sn.rates.getNumCols());

            for (int i = 0; i < sn.rates.getNumRows(); i++) {
                for (int j = 0; j < sn.rates.getNumCols(); j++) {

                    double currentRate = sn.rates.get(i, j);
                    if (Double.isNaN(currentRate)) {
                        ST.set(i, j, 0);
                    } else {
                        ST.set(i, j, 1.0 / currentRate);
                    }

                    if (Double.isNaN(SCV.get(i, j))) {
                        SCV.set(i, j, 1);
                    }
                }
            }

            Ret.snGetDemands snGetDemandsChainReturn = snGetDemandsChain(sn);

            Element parametersElem = mvaDoc.createElement("parameters");
            Element classesElem = mvaDoc.createElement("classes");
            classesElem.setAttribute("number", String.valueOf(sn.nchains));
            Element stationsElem = mvaDoc.createElement("stations");
            int numberOfStations = sn.nstations - countNodesWithType(sn.nodetype, NodeType.Source);
            stationsElem.setAttribute("number", String.valueOf(numberOfStations));
            Element refStationsElem = mvaDoc.createElement("ReferenceStation");
            refStationsElem.setAttribute("number", String.valueOf(sn.nchains));
            Element algParamsElem = mvaDoc.createElement("algParams");

            boolean[] sourceid = new boolean[sn.nodetype.size()];
            for (int i = 0; i < sn.nodetype.size(); i++) {
                sourceid[i] = sn.nodetype.get(i) == NodeType.Source;
            }

            for (int c = 0; c < sn.nchains; c++) {
                Element classElem;
                double sumOfNJobs = 0.0;
                // Check if chains matrix has enough rows
                if (c < sn.chains.getNumRows()) {
                    // Iterate over all classes (columns) to find which classes belong to this chain
                    for (int k = 0; k < sn.chains.getNumCols(); k++) {
                        // sn.chains.get(c, k) > 0 means class k belongs to chain c
                        if (sn.chains.get(c, k) > 0 && k < sn.njobs.length()) {
                            sumOfNJobs += sn.njobs.get(k);
                        }
                    }
                }
                if (!Utils.isInf(sumOfNJobs) && !Double.isNaN(sumOfNJobs)) {
                    classElem = mvaDoc.createElement("closedclass");
                    classElem.setAttribute("population", String.valueOf(snGetDemandsChainReturn.Nchain.get(c)));
                    classElem.setAttribute("name", String.format("Chain%02d", c + 1));
                } else {
                    double rateSum = 0.0;
                    for (int i = 0; i < sourceid.length; i++) {
                        if (sourceid[i]) {
                            // Check if chains matrix has enough rows
                            if (c < sn.chains.getNumRows()) {
                                // Iterate over all classes (columns) to find which classes belong to this chain
                                for (int k = 0; k < sn.chains.getNumCols(); k++) {
                                    // sn.chains.get(c, k) > 0 means class k belongs to chain c
                                    if (sn.chains.get(c, k) > 0 && k < sn.rates.getNumCols()) {
                                        rateSum += sn.rates.get(i, k);
                                    }
                                }
                            }
                        }
                    }
                    classElem = mvaDoc.createElement("openclass");
                    classElem.setAttribute("rate", String.valueOf(rateSum));
                    classElem.setAttribute("name", String.format("Chain%02d", c + 1));
                }
                classesElem.appendChild(classElem);
            }

            boolean[] isLoadDep = new boolean[sn.nstations];
            // Effective server count per station. A load-dependent scaling reaches
            // JMVA as the c of an <ldstation>, the same encoding saveNumberOfServers
            // uses for JSIM: supportsModelMethod admits only alpha(n) = min(n,c), so
            // max(alpha) is that c. Reading sn.nservers alone wrote a <listation> at
            // nominal service time and dropped the scaling.
            double[] cEff = new double[sn.nstations];
            for (int i = 0; i < sn.nstations; i++) {
                cEff[i] = sn.nservers.get(i);
                if (sn.lldscaling != null && i < sn.lldscaling.getNumRows()) {
                    for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                        cEff[i] = FastMath.max(cEff[i], sn.lldscaling.get(i, j));
                    }
                }
            }
            for (int i = 0; i < sn.nstations; i++) {
                Element statElem = null;
                NodeType currentNodeType = sn.nodetype.get((int) sn.stationToNode.get(i));
                switch (currentNodeType) {
                    case Delay:
                        statElem = mvaDoc.createElement("delaystation");
                        statElem.setAttribute("name", sn.nodenames.get((int) sn.stationToNode.get(i)));
                        break;
                    case Queue:
                        if (cEff[i] == 1) {
                            isLoadDep[i] = false;
                            statElem = mvaDoc.createElement("listation");
                        } else {
                            isLoadDep[i] = true;
                            statElem = mvaDoc.createElement("ldstation");
                        }
                        statElem.setAttribute("name", sn.nodenames.get((int) sn.stationToNode.get(i)));
                        statElem.setAttribute("servers", "1");
                        break;
                    default:
                        continue;
                }

                Element srvTimesElem = mvaDoc.createElement("servicetimes");
                for (int c = 0; c < sn.nchains; c++) {
                    if (isLoadDep[i]) {
                        Element statSrvTimeElem = mvaDoc.createElement("servicetimes");
                        statSrvTimeElem.setAttribute("customerclass", String.format("Chain%02d", c + 1));
                        String ldSrvString = String.valueOf(snGetDemandsChainReturn.STchain.get(i, c));
                        // For open models (Inf population), use nservers as cutoff
                        // since service time is constant at S/c for n >= c
                        int ldLimit;
                        if (anyElementIsInfinity(NK.toArray1D())) {
                            ldLimit = (int) cEff[i];
                        } else {
                            ldLimit = (int) Arrays.stream(NK.toArray1D()).sum();
                        }

                        for (int n = 2; n <= ldLimit; n++) {
                            ldSrvString = String.format("%s;%s", ldSrvString, snGetDemandsChainReturn.STchain.get(i, c) / FastMath.min(n, cEff[i]));
                        }

                        statSrvTimeElem.appendChild(mvaDoc.createTextNode(ldSrvString));
                        srvTimesElem.appendChild(statSrvTimeElem);
                    } else {
                        Element statSrvTimeElem = mvaDoc.createElement("servicetime");
                        statSrvTimeElem.setAttribute("customerclass", String.format("Chain%02d", c + 1));
                        statSrvTimeElem.appendChild(mvaDoc.createTextNode(String.valueOf(snGetDemandsChainReturn.STchain.get(i, c))));
                        srvTimesElem.appendChild(statSrvTimeElem);
                    }
                }
                statElem.appendChild(srvTimesElem);
                Element visitsElem = mvaDoc.createElement("visits");
                for (int c = 0; c < sn.nchains; c++) {
                    Element statVisitElem = mvaDoc.createElement("visit");
                    statVisitElem.setAttribute("customerclass", String.format("Chain%02d", c + 1));

                    double val;
                    if (snGetDemandsChainReturn.STchain.get(i, c) > 0) {
                        val = snGetDemandsChainReturn.Dchain.get(i, c) / snGetDemandsChainReturn.STchain.get(i, c);
                    } else {
                        val = 0;
                    }

                    statVisitElem.appendChild(mvaDoc.createTextNode(String.valueOf(val)));
                    visitsElem.appendChild(statVisitElem);
                }
                statElem.appendChild(visitsElem);
                stationsElem.appendChild(statElem);
            }

            // JMVA carries one reference station per chain, so the chain anchor is what
            // the document can express
            Matrix refstatchainM = jline.api.sn.SnGetRefstatChain.snGetRefstatChain(sn);
            int[] refstatchain = new int[C];
            for (int c = 0; c < sn.nchains; c++) {
                refstatchain[c] = (int) refstatchainM.get(c, 0);
            }
            for (int c = 0; c < sn.nchains; c++) {
                Element classRefElem = mvaDoc.createElement("Class");
                classRefElem.setAttribute("name", String.format("Chain%02d", c + 1));
                // For open chains, the refstat is Source which is excluded from JMVA output.
                // Use the first non-Source station as the reference station instead.
                int refIdx = refstatchain[c];
                NodeType refNodeType = sn.nodetype.get((int) sn.stationToNode.get(refIdx));
                if (refNodeType == NodeType.Source) {
                    for (int i = 0; i < sn.nstations; i++) {
                        NodeType nt = sn.nodetype.get((int) sn.stationToNode.get(i));
                        if (nt != NodeType.Source && nt != NodeType.Sink) {
                            refIdx = i;
                            break;
                        }
                    }
                }
                classRefElem.setAttribute("refStation", sn.nodenames.get((int) sn.stationToNode.get(refIdx)));
                refStationsElem.appendChild(classRefElem);
            }

            Element compareAlgsElem = mvaDoc.createElement("compareAlgs");
            compareAlgsElem.setAttribute("value", "false");
            algParamsElem.appendChild(algTypeElement);
            algParamsElem.appendChild(compareAlgsElem);

            parametersElem.appendChild(classesElem);
            parametersElem.appendChild(stationsElem);
            parametersElem.appendChild(refStationsElem);
            mvaElem.appendChild(parametersElem);
            mvaElem.appendChild(algParamsElem);
            writeXML(outputFileName, mvaDoc);
        } catch (Exception e) {
            e.printStackTrace();
        }
        return outputFileName;
    }


    private List<Integer> findInd(String term, List<String> list) {
        List<Integer> res = new ArrayList<>();
        for (int i = 0; i < list.size(); i++) {
            String nodeName = list.get(i);
            if (nodeName.equalsIgnoreCase(term)) {
                res.add(i);
            }
        }
        return res;
    }

    public DistributionResult getCdfRespT() {
        AvgHandle R = getAvgRespTHandles();
        return getCdfRespT(R);
    }

    public DistributionResult getCdfRespT(AvgHandle RH) {
        return cdfRespTPipeline(RH, true);
    }

    /**
     * The shared logged-run pipeline behind getCdfRespT (seeded from the rounded
     * steady-state queue lengths) and getTranCdfRespT (unseeded, so the samples
     * cover the transient) -- the reference's two sibling files differ only in
     * that seed.
     */
    private DistributionResult cdfRespTPipeline(AvgHandle RH, boolean initFromSteady) {
        if (GlobalConstants.DummyMode) {
            DistributionResult result = new DistributionResult();
            NetworkStruct sn = this.getStruct();
            result.numStations = sn.nstations;
            result.numClasses = sn.nclasses;
            result.distributionType = "ResponseTime";
            result.isTransient = false;
            result.cdfData = new ArrayList<>();
            for (int i = 0; i < sn.nstations; i++) {
                List<Matrix> stationData = new ArrayList<>();
                for (int r = 0; r < sn.nclasses; r++) {
                    stationData.add(null);
                }
                result.cdfData.add(stationData);
            }
            return result;
        }
        
        NetworkStruct sn = this.getStruct();

        // Steady-state seed (getCdfRespT only): rounded queue lengths, the
        // closed-class remainder on the fullest station
        Matrix n = null;
        if (initFromSteady) {
            Matrix QN = this.getAvgQLen();
            n = QN.copy();

            // Adjust job numbers based on network constraints (following dev version logic)
            for (int r = 0; r < sn.nclasses; r++) {
                if (Double.isInfinite(sn.njobs.get(r))) {
                    // Open class - use floor of queue lengths
                    for (int i = 0; i < sn.nstations; i++) {
                        n.set(i, r, Math.floor(QN.get(i, r)));
                    }
                } else {
                    // Closed class - ensure total population equals njobs
                    for (int i = 0; i < sn.nstations; i++) {
                        n.set(i, r, Math.floor(QN.get(i, r)));
                    }
                    double totalJobs = n.sumCols(r);
                    if (totalJobs < sn.njobs.get(r)) {
                        // Find bottleneck station (maxpos equivalent) and add remaining jobs
                        int maxIdx = 0;
                        double maxVal = n.get(0, r);
                        for (int i = 1; i < sn.nstations; i++) {
                            if (n.get(i, r) > maxVal) {
                                maxVal = n.get(i, r);
                                maxIdx = i;
                            }
                        }
                        n.set(maxIdx, r, n.get(maxIdx, r) + sn.njobs.get(r) - totalJobs);
                    }
                }
            }
        }

        try {
            // Copy model to avoid modifying original (following dev version pattern)
            Network cdfmodel = this.model.copy();
            cdfmodel.resetNetwork();
            cdfmodel.reset();
            
            // Set up logging configuration based on R handles (following dev version logic)
            boolean[][] isNodeClassLogged = new boolean[cdfmodel.getNumberOfNodes()][cdfmodel.getNumberOfClasses()];
            
            for (int i = 0; i < cdfmodel.getNumberOfStations(); i++) {
                for (int r = 0; r < cdfmodel.getNumberOfClasses(); r++) {
                    Station station = cdfmodel.getStations().get(i);
                    JobClass jobClass = cdfmodel.getJobClasses().get(r);
                    if (RH != null && RH.hasMetric(station, jobClass)) {
                        Metric metric = RH.get(station, jobClass);
                        if (metric != null && !metric.isDisabled) {
                            String stationName = station.getName();
                            int ni = this.model.getNodeIndex(stationName);
                            isNodeClassLogged[ni][r] = true;
                        }
                    }
                }
            }
            
            // Convert boolean[][] to boolean[] for isNodeLogged
            boolean[] isNodeLogged = new boolean[cdfmodel.getNumberOfNodes()];
            for (int i = 0; i < cdfmodel.getNumberOfNodes(); i++) {
                boolean nodeLogged = false;
                for (int r = 0; r < cdfmodel.getNumberOfClasses(); r++) {
                    if (isNodeClassLogged[i][r]) {
                        nodeLogged = true;
                        break;
                    }
                }
                isNodeLogged[i] = nodeLogged;
            }
            
            // Set up logging path
            String logPath = SysUtils.lineTempName("jmt_cdf_logs");
            
            // Create routing matrix from the original routing information
            RoutingMatrix Plinked = new RoutingMatrix(cdfmodel, cdfmodel.getClasses(), cdfmodel.getNodes());

            // Copy the original routing values from sn.rtorig
            // Need to find corresponding classes in cdfmodel since it's a copy
            for (JobClass origFromClass : sn.rtorig.keySet()) {
                for (JobClass origToClass : sn.rtorig.get(origFromClass).keySet()) {
                    // Find corresponding classes in cdfmodel by index
                    JobClass fromClass = cdfmodel.getClasses().get(origFromClass.getIndex() - 1);
                    JobClass toClass = cdfmodel.getClasses().get(origToClass.getIndex() - 1);
                    Matrix routingMatrix = sn.rtorig.get(origFromClass).get(origToClass);
                    Plinked.set(fromClass, toClass, routingMatrix);
                }
            }

            // Link and log (following dev version pattern)
            cdfmodel.linkAndLog(Plinked, isNodeLogged, logPath, true);
            
            if (initFromSteady) {
                // For CDF analysis, ensure closed class jobs start at reference stations
                // This is critical for correct transient analysis
                // NOTE: After linkAndLog, we need to use the updated network structure
                NetworkStruct cdfSn = cdfmodel.getStruct(false);
                Matrix n_ref = new Matrix(cdfSn.nstations, cdfSn.nclasses);
                n_ref.zero();

                // Map original stations to new stations after linkAndLog
                for (int r = 0; r < cdfSn.nclasses; r++) {
                    if (!Double.isInfinite(cdfSn.njobs.get(r))) { // closed class
                        // Find the reference station in the new network
                        String refStatName = this.model.getStations().get((int)sn.refstat.get(r, 0)).getName();
                        int newRefStat = -1;
                        for (int i = 0; i < cdfmodel.getNumberOfStations(); i++) {
                            if (cdfmodel.getStations().get(i).getName().equals(refStatName)) {
                                newRefStat = i;
                                break;
                            }
                        }
                        if (newRefStat >= 0) {
                            n_ref.set(newRefStat, r, cdfSn.njobs.get(r));
                        }
                    } else { // open class - use the steady-state distribution
                        // Map original stations to new stations
                        for (int i = 0; i < sn.nstations; i++) {
                            String statName = this.model.getStations().get(i).getName();
                            for (int j = 0; j < cdfmodel.getNumberOfStations(); j++) {
                                if (cdfmodel.getStations().get(j).getName().equals(statName)) {
                                    n_ref.set(j, r, n.get(i, r));
                                    break;
                                }
                            }
                        }
                    }
                }
                cdfmodel.initFromMarginal(n_ref);
            }

            // Run simulation to generate log data
            // one logged JSIM run; 'default' at a finite horizon would run the transient ensemble instead
            SolverOptions cdfOptions = this.options;
            if ("default".equals(cdfOptions.method)) {
                cdfOptions = cdfOptions.copy();
                cdfOptions.method = "jsim";
            }
            SolverJMT cdfSolver = new SolverJMT(cdfmodel, cdfOptions);
            cdfSolver.getAvg();

            // Parse logs following dev version approach
            // After linkAndLog, cdfmodel may have more nodes than the original
            // We need to map which nodes in the transformed model should be logged
            boolean[] cdfIsNodeLogged = new boolean[cdfmodel.getNumberOfNodes()];
            
            // isNodeLogged was created for the original cdfmodel before linkAndLog
            // We need to find which nodes in the transformed model correspond to logged nodes
            for (int i = 0; i < Math.min(isNodeLogged.length, this.model.getNumberOfNodes()); i++) {
                if (isNodeLogged[i]) {
                    String nodeName = this.model.getNodes().get(i).getName();
                    // Find this node in the transformed cdfmodel
                    for (int j = 0; j < cdfmodel.getNumberOfNodes(); j++) {
                        if (cdfmodel.getNodes().get(j).getName().equals(nodeName)) {
                            cdfIsNodeLogged[j] = true;
                            break;
                        }
                    }
                }
            }
            Matrix[][][] logData = parseLogs(cdfmodel, cdfIsNodeLogged, MetricType.RespT);
            
            // Create distribution result
            DistributionResult result = new DistributionResult();
            result.numStations = sn.nstations;
            result.numClasses = sn.nclasses;
            result.distributionType = "ResponseTime";
            result.isTransient = !initFromSteady;

            // Convert from nodes in logData to stations
            // The logData is indexed by cdfmodel nodes, not original model nodes
            List<List<Matrix>> cdfData = new ArrayList<>();
            List<Station> origStations = this.model.getStations();
            for (int i = 0; i < origStations.size(); i++) {
                List<Matrix> stationData = new ArrayList<>();
                // Find the corresponding node in cdfmodel
                String stationName = origStations.get(i).getName();
                int cdfNodeIndex = -1;
                for (int j = 0; j < cdfmodel.getNumberOfNodes(); j++) {
                    if (cdfmodel.getNodes().get(j).getName().equals(stationName)) {
                        cdfNodeIndex = j;
                        break;
                    }
                }
                
                for (int r = 0; r < this.model.getNumberOfClasses(); r++) {
                    if (cdfNodeIndex >= 0 && cdfNodeIndex < logData.length && 
                        cdfIsNodeLogged[cdfNodeIndex] && logData[cdfNodeIndex] != null && 
                        r < logData[cdfNodeIndex].length && 
                        logData[cdfNodeIndex][r] != null && logData[cdfNodeIndex][r].length > 0) {
                        Matrix respTimes = logData[cdfNodeIndex][r][0]; // Response times
                        if (respTimes != null && respTimes.getNumRows() > 0) {
                            // Create empirical CDF from response times (ecdf equivalent)
                            Matrix[] cdfArray = createEmpiricalCDF(respTimes);
                            if (cdfArray != null && cdfArray.length == 2) {
                                // Store as [F, X] like dev version. DENSE: a
                                // curve is a full block, and filling one entry
                                // by entry into a CSC is quadratic in its size.
                                Matrix combinedCDF = Matrix.dense(cdfArray[0].getNumRows(), 2);
                                for (int k = 0; k < cdfArray[0].getNumRows(); k++) {
                                    combinedCDF.set(k, 0, cdfArray[0].get(k, 0)); // F values
                                    combinedCDF.set(k, 1, cdfArray[1].get(k, 0)); // X values
                                }
                                stationData.add(combinedCDF);
                            } else {
                                stationData.add(null);
                            }
                        } else {
                            stationData.add(null);
                        }
                    } else {
                        stationData.add(null);
                    }
                }
                cdfData.add(stationData);
            }
            
            result.cdfData = cdfData;
            cleanupDir(logPath);
            return result;

        } catch (Exception e) {
            line_warning("SolverJMT.getCdfRespT", "Error: %s", e.getMessage());
            return null;
        }
    }

    private Matrix[] createEmpiricalCDF(Matrix data) {
        // Empirical CDF creation equivalent to MATLAB's ecdf function
        double[] array = data.toArray1D();
        if (array.length == 0) {
            return new Matrix[]{new Matrix(0, 1), new Matrix(0, 1)};
        }
        
        // Sort the data
        java.util.Arrays.sort(array);
        
        // Find unique values and their counts
        java.util.List<Double> uniqueValues = new java.util.ArrayList<>();
        java.util.List<Integer> counts = new java.util.ArrayList<>();
        
        double currentValue = array[0];
        int currentCount = 1;
        
        for (int i = 1; i < array.length; i++) {
            if (array[i] == currentValue) {
                currentCount++;
            } else {
                uniqueValues.add(currentValue);
                counts.add(currentCount);
                currentValue = array[i];
                currentCount = 1;
            }
        }
        // Add the last group
        uniqueValues.add(currentValue);
        counts.add(currentCount);
        
        int n = array.length;
        int numUnique = uniqueValues.size();
        // DENSE: both columns are full, one entry per distinct sample.
        Matrix F = Matrix.dense(numUnique + 1, 1); // CDF values (include 0 at start)
        Matrix X = Matrix.dense(numUnique + 1, 1); // Data points
        
        // Start with F(0) = 0 at the first data point
        F.set(0, 0, 0.0);
        X.set(0, 0, uniqueValues.get(0));
        
        int cumulativeCount = 0;
        for (int i = 0; i < numUnique; i++) {
            cumulativeCount += counts.get(i);
            F.set(i + 1, 0, (double) cumulativeCount / n);
            X.set(i + 1, 0, uniqueValues.get(i));
        }
        
        return new Matrix[]{F, X};
    }

    public String getFileName() {
        return fileName;
    }

    public void setFileName(String fileName) {
        this.fileName = fileName;
    }

    private SaveHandlers getSaveHandlers() {
        if (saveHandlers == null) {
            saveHandlers = new SaveHandlers(
                getModel(),
                getSimMaxRelErr(),
                getSimConfInt(),
                getAvgHandles(),
                getSeed(),
                getFileName(),
                getMaxEvents(),
                getMaxSamples(),
                getMaxSimulatedTime()
            );
        }
        return saveHandlers;
    }

    public String getFilePath() {
        return filePath;
    }

    public void setFilePath(String filePath) {
        this.filePath = filePath;
    }

    /**
     * Removes this solver's temporary working directory (the JSIM/JMVA model
     * folder returned by {@link #getFilePath()}) unless {@code options.keep} is
     * set. Mirrors MATLAB @SolverJMT/runAnalyzer.m, which runs
     * {@code if ~options.keep, rmdir(getFilePath(self),'s'); end} after parsing
     * results, so JMT does not accumulate scratch directories under the
     * workspace temp folder.
     */
    private void cleanupTempDir() {
        cleanupDir(this.getFilePath());
    }

    /**
     * Best-effort removal of a temporary directory created during a JMT solve
     * (model folder or sampling log folder), gated on {@code !options.keep}.
     *
     * @param dir absolute path of the directory to remove, or null to skip
     */
    private void cleanupDir(String dir) {
        if (this.options != null && this.options.keep) return;
        if (dir == null) return;
        java.nio.file.Path p = java.nio.file.Paths.get(dir);
        if (!java.nio.file.Files.exists(p)) return;
        try {
            SysUtils.removeDirectory(p);
        } catch (IOException e) {
            line_warning("SolverJMT.cleanupDir", "Failed to remove temp dir %s: %s", dir, e.getMessage());
        }
    }

    public String getJMVATempPath() {
        if (this.filePath == null || this.fileName == null) {
            try {
                this.filePath = SysUtils.lineTempName("jmva");
            } catch (IOException ioe) {
                ioe.printStackTrace();
                throw new RuntimeException("Unable to get JMVA temp path");
            }
            this.fileName = "model";
        }
        String fname = this.fileName + ".jmva";
        return filePath + File.separator + fname;
    }

    public String getJSIMTempPath() {
        if (this.filePath == null || this.fileName == null) {
            try {
                this.filePath = SysUtils.lineTempName("jsim");
            } catch (IOException ioe) {
                ioe.printStackTrace();
                throw new RuntimeException("Unable to get JSIM temp path");
            }
            // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: getJSIMTempPath naming consistency)
            this.fileName = "model";
        }
        String fname = this.fileName + ".jsim";
        return filePath + File.separator + fname;
    }

    public String getJmtJarPath() {
        return jmtPath;
    }

    public void setJmtJarPath(String path) {
        this.jmtPath = path;
    }

    public long getMaxEvents() {
        return maxEvents;
    }

    public void setMaxEvents(long maxEvents) {
        this.maxEvents = maxEvents;
    }

    public long getMaxSamples() {
        return maxSamples;
    }

    public void setMaxSamples(long maxSamples) {
        this.maxSamples = maxSamples;
    }

    public double getMaxSimulatedTime() {
        return maxSimulatedTime;
    }

    public void setMaxSimulatedTime(double maxSimulatedTime) {
        this.maxSimulatedTime = maxSimulatedTime;
    }

    public long getSimulationTimeoutSeconds() {
        return simulationTimeoutSeconds;
    }

    /**
     * The hard bound for one JMT subprocess: the remaining armed budget plus
     * {@link JmtBackend#HARD_GRACE_SECONDS}, tightened by an explicit
     * {@link #setSimulationTimeoutSeconds(long)}; 0 when neither is set.
     */
    private long subprocessKillSeconds() {
        long kill = JmtBackend.killSeconds();
        if (this.simulationTimeoutSeconds > 0) {
            kill = kill > 0 ? Math.min(kill, this.simulationTimeoutSeconds) : this.simulationTimeoutSeconds;
        }
        return kill;
    }

    public void setSimulationTimeoutSeconds(long timeoutSeconds) {
        this.simulationTimeoutSeconds = timeoutSeconds;
    }

    public double getProbAggr(Node node, Matrix state_a) {
        double Pr = NaN;
        if (GlobalConstants.DummyMode) {
            return Pr;
        }

        try {
            NetworkStruct sn = getStruct();
            SampleResult stationStateAggr = this.sampleAggr(node);

            // Validate sample result
            if (stationStateAggr == null) {
                line_warning(mfilename(new Object(){}), "JMT getProbAggr: no sample result available, returning NaN.");
                return Pr;
            }

            // Get the state matrix from the sample result
            Matrix stateMatrix = stationStateAggr.getStateMatrix();

            // Validate state matrix
            if (stateMatrix == null || stateMatrix.getNumRows() == 0) {
                line_warning(mfilename(new Object(){}), "JMT getProbAggr: empty state matrix, returning 0.");
                return 0.0;
            }

            // Validate state_a
            if (state_a == null || state_a.getNumRows() == 0) {
                line_warning(mfilename(new Object(){}), "JMT getProbAggr: target state not set, returning 0.");
                return 0.0;
            }

            // Check dimension compatibility
            if (state_a.getNumCols() != stateMatrix.getNumCols()) {
                line_warning(mfilename(new Object(){}), "JMT getProbAggr: state dimensions mismatch (target: " +
                    state_a.getNumCols() + " cols, samples: " + stateMatrix.getNumCols() + " cols), returning 0.");
                return 0.0;
            }

            // Find rows that match the requested state
            List<Integer> rows = Matrix.findRows(stateMatrix, state_a);

            // Get time points and calculate time differences
            Matrix t = stationStateAggr.t;
            if (t == null || t.getNumRows() == 0) {
                line_warning(mfilename(new Object(){}), "JMT getProbAggr: no time data available, returning 0.");
                return 0.0;
            }

            Matrix dt = new Matrix(t.getNumRows(), 1);

            // Calculate time differences: dt = diff(t) with last element as 0
            for (int i = 0; i < t.getNumRows() - 1; i++) {
                dt.set(i, 0, t.get(i + 1, 0) - t.get(i, 0));
            }
            dt.set(t.getNumRows() - 1, 0, 0.0); // Last element is 0

            // Calculate probability as sum of time spent in matching states divided by total time
            double numerator = 0.0;
            double denominator = 0.0;

            for (int i = 0; i < dt.getNumRows(); i++) {
                double timeSpent = dt.get(i, 0);
                denominator += timeSpent;
                if (rows.contains(i)) {
                    numerator += timeSpent;
                }
            }

            if (denominator > 0) {
                Pr = numerator / denominator;
            } else {
                Pr = 0.0;
            }

        } catch (IOException e) {
            line_error(mfilename(new Object(){}), "IOException in getProbAggr(): " + e.getMessage());
        } catch (Exception e) {
            line_error(mfilename(new Object(){}), "Exception in getProbAggr(): " + e.getMessage());
        }
        return Pr;
    }

    public double getProbAggr(Node node) {
        double Pr = NaN;
        if (GlobalConstants.DummyMode) {
            return Pr;
        }
        try {
            // The target is the node's declared state DECODED into per-class job
            // counts, the row space sampleAggr reports in. A raw state row equals
            // those counts only at a PS/INF station; at an FCFS station
            // (buffer + server blocks, as initFromMarginal writes it) it is wider
            // than the K count columns, so the comparison below never matched and
            // getProbAggr answered 0 on statepr_allprobs_fcfs. The row was also
            // looked up by its stateful index in the STATION list.
            NetworkStruct snNow = getStruct();
            int ind = node.getNodeIndex();
            StatefulNode sfn = snNow.stateful.get((int) snNow.nodeToStateful.get(ind));
            Matrix row = snNow.state.get(sfn);
            Matrix state_a = ToMarginal.toMarginal(snNow, ind, row, null, null, null, null, null).nir;
            return getProbAggr(node, state_a);
        } catch (Exception e) {
            line_error(mfilename(new Object(){}), "Exception in getProbAggr(): " + e.getMessage());
            return Pr;
        }
    }

    /**
     * Node-index form of {@link #getProbAggr(Node, Matrix)}, the overload the CLI's
     * {@code prob-aggr} analysis calls; without it the base class refused JMT by name.
     *
     * @param node  the node index
     * @param state per-class job counts, or null for the node's own state
     * @return scalar probability in [0,1]
     */
    @Override
    public ProbabilityResult getProbAggr(int node, Matrix state) {
        Node n = this.model.getNodes().get(node);
        return new ProbabilityResult(state == null ? getProbAggr(n) : getProbAggr(n, state));
    }

    /*
     * Returns the normalizing constant of the joint distribution of the system state and the aggregated state.
     * The normalizing constant is the sum of the probabilities of all possible states of the system.
     * @return the normalizing constant of the joint distribution of the system state and the aggregated state
     * @throws ParserConfigurationException
     */
    public ProbabilityResult getProbNormConstAggr() {
        Double lNormConst;
        if (GlobalConstants.DummyMode) {
            lNormConst = NaN;
            return new ProbabilityResult(lNormConst, true);
        }
        try {
            switch (options.method) {
                case "jmva":
                    // JMVA's plain MVA algorithm writes logValue="NaN"; RECAL is exact and computes G, as in MATLAB.
                    options.method = "jmva.recal";
                    try {
                        this.runAnalyzer();
                    } finally {
                        options.method = "jmva";
                    }
                    lNormConst = this.jmtResult.logNormConstAggr;
                    break;
                case "jmva.recal":
                case "jmva.comom":
                    this.runAnalyzer();
                    lNormConst = this.jmtResult.logNormConstAggr;
                    break;
                default:
                    lNormConst = NaN;
                    line_error(ErrorId.unsupported("Method"), mfilename(new Object(){}), "Selected solver method does not compute normalizing constants. Choose either jmva, jmva.recal or jmva.comom.");
            }
        } catch (ParserConfigurationException e) {
            // was catch (Exception): it also swallowed the line_error just above and returned NaN
            throw new RuntimeException(e);
        }
        return new ProbabilityResult(lNormConst, true);
    }

    public SolverResult getResults() {
        SolverOptions options = this.options;
        SolverResult solverResult = new JMTResult();
        switch (options.method) {
            case "jsim":
            case "default":
                this.jmtResult = getResultsJSIM();
                break;
            default:
                this.jmtResult = getResultsJMVA();
                break;
        }


        NetworkStruct sn = getStruct();
        int numOfNodes = sn.nnodes;
        int numOfCache = 0;
        List<Cache> caches = new ArrayList<>();
        List<Integer> cacheNodeIndices = new ArrayList<>();
        for (int r = 0; r < numOfNodes; r++) {
            Node node = model.getNodes().get(r);
            if (node instanceof Cache) {
                numOfCache++;
                caches.add((Cache) node);
                cacheNodeIndices.add(r);
            }
        }

        solverResult.QN = new Matrix(sn.nstations, sn.nclasses);
        solverResult.UN = new Matrix(sn.nstations, sn.nclasses);
        solverResult.RN = new Matrix(sn.nstations, sn.nclasses);
        solverResult.TN = new Matrix(sn.nstations, sn.nclasses);
        Matrix cacheTN = new Matrix(numOfCache, sn.nclasses);
        // Node-indexed matrices for cache metrics (will be stored in JMTResult)
        Matrix nodeCacheTN = new Matrix(sn.nnodes, sn.nclasses);
        Matrix nodeCacheAN = new Matrix(sn.nnodes, sn.nclasses);
        solverResult.AN = new Matrix(sn.nstations, sn.nclasses);
        solverResult.WN = new Matrix(sn.nstations, sn.nclasses);
        solverResult.TardN = new Matrix(sn.nstations, sn.nclasses);
        // Cells the recurrence test below leaves NaN, so that getAvg keeps them NaN
        // instead of zeroing them as disabled handles (MATLAB result.Avg.Unmeasured)
        solverResult.Unmeasured = new Matrix(sn.nstations, sn.nclasses);
        solverResult.SysTardN = new Matrix(1, sn.nclasses);
        solverResult.CN = new Matrix(1, sn.nchains);  // Mean system response times per chain
        solverResult.XN = new Matrix(1, sn.nchains);  // Mean system throughputs per chain

        // Initialize FCR metric matrices
        if (sn.nregions > 0) {
            solverResult.QNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.UNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.RNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.TNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.ANfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.WNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.WeightNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.MemOccNfcr = new Matrix(sn.nregions, sn.nclasses);
            solverResult.DropRateNfcr = new Matrix(sn.nregions, sn.nclasses);
            // Initialize with zeros (will be populated from JMT results)
            solverResult.QNfcr.fill(0.0);
            solverResult.UNfcr.fill(Double.NaN);  // JMT doesn't provide Util for regions
            solverResult.RNfcr.fill(0.0);
            solverResult.TNfcr.fill(0.0);
            solverResult.ANfcr.fill(Double.NaN);  // JMT reports no region ArvR
            solverResult.WNfcr.fill(0.0);
            solverResult.WeightNfcr.fill(0.0);
            solverResult.MemOccNfcr.fill(0.0);
            solverResult.DropRateNfcr.fill(0.0);  // derived post-loop as ANfcr - TNfcr
        }

        // Fork-join section measures, per (fork node, class); see SaveHandlers.saveFJMetrics
        Matrix fjRespT = new Matrix(sn.nnodes, sn.nclasses);
        fjRespT.fill(Double.NaN);
        Matrix fjQLen = new Matrix(sn.nnodes, sn.nclasses);
        fjQLen.fill(Double.NaN);

        // A (station, class) cell that NO measure ever sampled (analyzed + discarded = 0
        // in every measure reported for it) never held a job of that class during the
        // run, so an unmeasured cell there is exactly 0. sn.visits cannot see this under
        // REDUCIBLE routing (test_CQN_Reduc_2: visits 0.5 in all four cells, yet from
        // the initial state Class2 never reaches the Delay). A starved class that is
        // PRESENT (prio_hol_closed HOLQueue Class2, QLen sampled) keeps NaN. Matches
        // MATLAB getResults.m cellSampled (2026-11-16).
        boolean[][] cellSampled = new boolean[sn.nstations][sn.nclasses];
        for (int m = 0; m < this.jmtResult.metrics.size(); m++) {
            Metric metric = this.jmtResult.metrics.get(m);
            String sName = metric.getStationName();
            String cName = metric.getClassName();
            if (sName == null || cName == null) {
                continue;
            }
            int nd = sn.nodenames.indexOf(sName);
            int r = sn.classnames.indexOf(cName);
            if (nd < 0 || r < 0) {
                continue;
            }
            int ist = (int) sn.nodeToStation.get(nd);
            if (ist < 0 || ist >= sn.nstations) {
                continue;
            }
            long nsamp = (long) metric.getAnalyzedSamples() + (long) metric.getDiscardedSamples();
            cellSampled[ist][r] = cellSampled[ist][r] || nsamp > 0;
        }

        for (int m = 0; m < this.jmtResult.metrics.size(); m++) {
            Metric metric = this.jmtResult.metrics.get(m);
            String stationName = metric.getStationName();
            if (metric.getMetricType() == MetricType.FJRespT || metric.getMetricType() == MetricType.FJQLen) {
                int f = stationName == null ? -1 : sn.nodenames.indexOf(stationName);
                int r = metric.getClassName() == null ? -1 : sn.classnames.indexOf(metric.getClassName());
                if (f >= 0 && r >= 0) {
                    if (metric.getMetricType() == MetricType.FJRespT) {
                        fjRespT.set(f, r, metric.getMeanValue());
                    } else {
                        fjQLen.set(f, r, metric.getMeanValue());
                    }
                }
                continue;
            }

            // Check if this is a region (FCR) metric
            if ("region".equals(metric.getNodeType())) {
                // Parse FCR index from station name "FCRegion1", "FCRegion2", etc.
                if (stationName != null && stationName.startsWith("FCRegion")) {
                    try {
                        int fcrIndex = Integer.parseInt(stationName.substring(8)) - 1;
                        if (fcrIndex >= 0 && fcrIndex < sn.nregions) {
                            // FCR metrics are aggregate (not per-class), so apply to all classes
                            switch (metric.getMetricType()) {
                                case QLen:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.QNfcr.set(fcrIndex, r, metric.getMeanValue() / sn.nclasses);
                                    }
                                    break;
                                case RespT:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.RNfcr.set(fcrIndex, r, metric.getMeanValue());
                                    }
                                    break;
                                case ResidT:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.WNfcr.set(fcrIndex, r, metric.getMeanValue());
                                    }
                                    break;
                                case Tput:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.TNfcr.set(fcrIndex, r, metric.getMeanValue() / sn.nclasses);
                                    }
                                    break;
                                case FCRWeight:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.WeightNfcr.set(fcrIndex, r, metric.getMeanValue() / sn.nclasses);
                                    }
                                    break;
                                case FCRMemOcc:
                                    for (int r = 0; r < sn.nclasses; r++) {
                                        solverResult.MemOccNfcr.set(fcrIndex, r, metric.getMeanValue() / sn.nclasses);
                                    }
                                    break;
                                default:
                                    break;
                            }
                        }
                    } catch (NumberFormatException e) {
                        // Ignore malformed FCR names
                    }
                }
                continue;  // Skip further processing for region metrics
            }
            List<Integer> indList = findInd(stationName, sn.nodenames);
            List<Integer> istStations = new ArrayList<>();
            for (int ind : indList) {
                istStations.add((int) sn.nodeToStation.get(ind));
            }
            // A measure type outside MetricType.toMetricType falls through the
            // MATLAB switch without an assignment; in Java it would reach the
            // switch below as a null and throw, so skip it here.
            if (metric.getMetricType() == null) {
                line_warning(mfilename(new Object() {
                }), "JMT returned a measure of unrecognised type at station '%s'; the measure is ignored.",
                        stationName == null ? "" : stationName);
                continue;
            }
            // A measure whose station attribute matches no node in the model has
            // nowhere to be stored. MATLAB getResults.m assigns through an empty
            // index (a no-op) and the Python handler skips on station_idx < 0;
            // the JAR must skip it too instead of indexing istStations, which the
            // Tput and ArvR branches do to tell a station from a cache node. The
            // system-level measures (station attribute empty by construction, see
            // SaveHandlers.saveMetric) are exempt: they are stored per class only.
            if (istStations.isEmpty() && metric.getMetricType() != MetricType.SysTard) {
                line_warning(mfilename(new Object() {
                }), "JMT returned a %s measure for station '%s', which matches no node of the model; the measure is ignored.",
                        metric.getMetricType().toString(),
                        stationName == null ? "" : stationName);
                continue;
            }
            List<Integer> rList = new ArrayList<>();
            String metricClass = metric.getClassName();
            
            // Check if this is a JMVA result (chain-based)
            if (metricClass != null && metricClass.startsWith("Chain")) {
                // Extract chain number from "Chain01", "Chain02", etc.
                try {
                    int chainIdx = Integer.parseInt(metricClass.substring(5)) - 1;
                    if (chainIdx >= 0 && chainIdx < sn.nchains) {
                        // Get all classes in this chain
                        Matrix inchain = sn.inchain.get(chainIdx);
                        for (int i = 0; i < inchain.length(); i++) {
                            rList.add((int) inchain.get(i));
                        }
                    }
                } catch (NumberFormatException | StringIndexOutOfBoundsException e) {
                    // Fall back to exact match
                    for (int i = 0; i < sn.classnames.size(); i++) {
                        String className = sn.classnames.get(i);
                        if (metricClass.equalsIgnoreCase(className)) {
                            rList.add(i);
                        }
                    }
                }
            } else {
                // Regular class-based matching
                for (int i = 0; i < sn.classnames.size(); i++) {
                    String className = sn.classnames.get(i);
                    if (metricClass != null && metricClass.equalsIgnoreCase(className)) {
                        rList.add(i);
                    }
                }
            }
            boolean open = true;
            for (int r : rList) {
                if (!Utils.isInf(sn.njobs.get(r)) && !Double.isNaN(sn.njobs.get(r))) {
                    open = false;
                }
            }
            // Debug: check if rList is empty for JMVA
            if (rList.isEmpty()) {
                line_warning("SolverJMT", "rList is empty for metric class: %s", metricClass);
            }

            // RECURRENCE TEST FOR CLOSED CLASSES (matches MATLAB getResults.m). A measure
            // with no more analyzed samples than the class's CHAIN holds jobs estimates
            // nothing. The population compared against is the CHAIN's: it used to be the
            // sum over rList, i.e. one class's population for a per-class measure. Such a
            // cell is exactly 0 for a class with zero visits in its chain (structurally
            // transient) and NaN otherwise: a recurrent but unconverged class (e.g. one
            // starved behind higher priorities, prio_hol_closed) is not empty, and
            // leaving the 0 the matrix was created with fabricated an empty station.
            double value = metric.getMeanValue();
            if (!open && !rList.isEmpty() && metric.getAnalyzedSamples() <= jmtChainPopulation(sn, rList.get(0))) {
                int ist0 = istStations.isEmpty() ? -1 : istStations.get(0);
                boolean neverSampled = ist0 >= 0 && ist0 < sn.nstations && !cellSampled[ist0][rList.get(0)];
                value = (jmtClassTransient(sn, rList.get(0)) || jmtAbsentAtStation(sn, ist0, rList.get(0))
                        || neverSampled) ? 0.0 : Double.NaN;
                if (Double.isNaN(value) && !istStations.isEmpty() && istStations.get(0) >= 0) {
                    switch (metric.getMetricType()) {
                        case QLen:
                        case Util:
                        case RespT:
                        case ArvR:
                        case Tput:
                            solverResult.Unmeasured = setValues(solverResult.Unmeasured, istStations, rList, 1.0);
                            break;
                        default:
                            break;
                    }
                }
            }

            switch (metric.getMetricType()) {
                case QLen:
                    solverResult.QN = setValues(solverResult.QN, istStations, rList, value);
                    break;
                case Util:
                    solverResult.UN = setValues(solverResult.UN, istStations, rList, value);
                    break;
                case RespT:
                    solverResult.RN = setValues(solverResult.RN, istStations, rList, value);
                    break;
                case ResidT:
                    solverResult.WN = setValues(solverResult.WN, istStations, rList, value);
                    break;
                case ArvR:
                    if (istStations.get(0) >= 0) {
                        // Regular station
                        solverResult.AN = setValues(solverResult.AN, istStations, rList, value);
                    } else {
                        // This is a cache node - store in nodeCacheAN using the actual node index
                        // Validate bounds before setting
                        if (!indList.isEmpty() && indList.get(0) < sn.nnodes) {
                            nodeCacheAN = setValues(nodeCacheAN, indList, rList, value);
                        }
                    }
                    break;
                case Tput:
                    if (istStations.get(0) >= 0) {
                        // Regular station
                        solverResult.TN = setValues(solverResult.TN, istStations, rList, value);
                    } else {
                        // This is a cache node - store in both cacheTN and nodeCacheTN
                        // Validate bounds before setting
                        if (!indList.isEmpty() && indList.get(0) < sn.nnodes) {
                            int cacheIdx = 0;
                            for (int idx = 0; idx < cacheNodeIndices.size(); idx++) {
                                if (cacheNodeIndices.get(idx).equals(indList.get(0))) {
                                    cacheIdx = idx;
                                    break;
                                }
                            }
                            List<Integer> cacheIdxList = new ArrayList<>();
                            cacheIdxList.add(cacheIdx);
                            cacheTN = setValues(cacheTN, cacheIdxList, rList, value);
                            // Also store in node-indexed matrix using the actual node index
                            nodeCacheTN = setValues(nodeCacheTN, indList, rList, value);
                        }
                    }
                    break;
                case Tard:
                    solverResult.TardN = setValues(solverResult.TardN, istStations, rList, value);
                    break;
                case SysTard:
                    // System tardiness is a 1 x classes metric (no station index)
                    for (int r : rList) {
                        solverResult.SysTardN.set(0, r, value);
                    }
                    break;
            }
        }

        // JMT keeps no utilization at an ORDINARY Place (a storage section with no server). A Place is an
        // INF station, so U == Q, the value SolverCTMC, SolverSSA and SolverNC report. A queueing place
        // keeps the busy-server utilization JMT measures for its embedded queue.
        for (int ist = 0; ist < sn.nstations; ist++) {
            Station pst = this.model.getStations().get(ist);
            if (pst instanceof jline.lang.nodes.Place && !((jline.lang.nodes.Place) pst).isQueueing()) {
                for (int r = 0; r < sn.nclasses; r++) {
                    solverResult.UN.set(ist, r, solverResult.QN.get(ist, r));
                }
            }
        }

        // Region drop rate by flow balance. JMT exposes no region drop measure and
        // its region Throughput is the carried (admitted) rate, so the offered rate
        // is reconstructed as the rate at which external stations route jobs across
        // the region boundary (unaffected by the drop):
        //   offered(f,r) = sum_{i in region, j not in region, r'} TN(j,r') * rt[(j,r'),(i,r)]
        // with rt in station-major ((station)*K + class) order. DropRateNfcr =
        // offered - carried, clamped at 0, and zeroed for non-DROP regions.
        if (sn.nregions > 0 && solverResult.DropRateNfcr != null && sn.rt != null) {
            int M = sn.nstations;
            int K = sn.nclasses;
            for (int f = 0; f < sn.nregions; f++) {
                boolean[] member = jline.api.sn.SnRegionMembers.snRegionMembers(
                        sn, f, sn.region.get(f), null);
                for (int r = 0; r < K; r++) {
                    double offered = 0.0;
                    // JMT's region Throughput is one value for all classes, and its even split gave every
                    // class the same carried rate; the per-class carried rate is the class-r flow LEAVING
                    // the region (departures to the Sink are routed to the Source in sn.rt).
                    double carried = 0.0;
                    for (int i = 0; i < M; i++) {
                        if (i >= member.length || !member[i]) continue;
                        for (int j = 0; j < M; j++) {
                            if (j < member.length && member[j]) continue;
                            for (int rp = 0; rp < K; rp++) {
                                double w = sn.rt.get(j * K + rp, i * K + r);
                                if (w != 0.0) {
                                    offered += solverResult.TN.get(j, rp) * w;
                                }
                                carried += solverResult.TN.get(i, r) * sn.rt.get(i * K + r, j * K + rp);
                            }
                        }
                    }
                    solverResult.TNfcr.set(f, r, carried);
                    double drop = offered - carried;
                    boolean isDrop = sn.regionrule == null
                            || sn.regionrule.get(f, r) == jline.lang.constant.DropStrategy.Drop.getID();
                    solverResult.DropRateNfcr.set(f, r, (isDrop && drop > 0) ? drop : 0.0);
                }
            }
        }

        Matrix hitProb = Matrix.zeros(numOfCache, sn.nclasses);
        for (int i = 0; i < numOfCache; i++) {
            for (int j = 0; j < sn.nclasses / 3; j++) {
                double total = solverResult.TN.get(i, 3 * j);
                if (j == 0) {
                    hitProb.set(i, 0, cacheTN.get(i, 1) / total);
                } else {
                    double hit = cacheTN.get(i, 3 * j + 1);
                    hitProb.set(i, j + 2, cacheTN.get(i, 3 * j + 1) / total);
                }
            }
            caches.get(i).setResultHitProb(hitProb);
        }


        // Fork-join section metrics for getAvgFJ: FJRespT and FJQLen as JMT measured
        // them at the Fork, FJTput the class throughput at the matching Join.
        solverResult.fj = jline.solvers.FJResult.zeros(sn);
        if (solverResult.fj != null) {
            jline.solvers.FJResult fj = solverResult.fj;
            for (int p = 0; p < fj.getNumPairs(); p++) {
                int jst = (int) sn.nodeToStation.get(fj.joins[p]);
                for (int r = 0; r < sn.nclasses; r++) {
                    double resp = fjRespT.get(fj.forks[p], r);
                    if (Double.isFinite(resp)) {
                        fj.RespT.set(p, r, resp);
                        double q = fjQLen.get(fj.forks[p], r);
                        if (Double.isFinite(q)) {
                            fj.QLen.set(p, r, q);
                        }
                        if (jst >= 0) {
                            fj.Tput.set(p, r, solverResult.TN.get(jst, r));
                        }
                    }
                }
            }
        }

        this.result = solverResult;
        solverResult.method = this.options.method != null ? this.options.method : "default";

        // Store cache metrics in JMTResult for use in getAvgNode()
        if (solverResult instanceof JMTResult) {
            JMTResult jmtResult = (JMTResult) solverResult;
            jmtResult.cacheTN = nodeCacheTN;
            jmtResult.cacheAN = nodeCacheAN;
            jmtResult.cacheNodeIndices = cacheNodeIndices;
        }

        return solverResult;
    }

    public JMTResult getResultsJMVA() {
        JMTResult result = new JMTResult();
        String fileName = this.getFileName() + ".jmva-result.jmva";
        Path filePath = Paths.get(getFilePath(), fileName);
        File file = new File(filePath.toUri());
        if (file.exists() && !file.isDirectory()) {
            DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
            try {
                DocumentBuilder builder = factory.newDocumentBuilder();
                Document doc = builder.parse(file);
                
                // Get normalizing constant if available
                NodeList normConstList = doc.getElementsByTagName("normconst");
                if (normConstList.getLength() > 0) {
                    org.w3c.dom.Node normConstNode = normConstList.item(0);
                    if (normConstNode.getAttributes().getNamedItem("logValue") != null) {
                        String logValueStr = normConstNode.getAttributes().getNamedItem("logValue").getNodeValue();
                        result.logNormConstAggr = Double.parseDouble(logValueStr);
                    }
                }
                
                // JMVA solves CHAINS, so every <classresults> is a chain and its
                // customerclass attribute reads "Chain01", not a model class name.
                // Each chain measure must therefore be disaggregated back onto the
                // classes of that chain, rescaling by the per-class share of the
                // chain demand. Mirrors MATLAB @SolverJMT/getResultsJMVA.m; without
                // it the consumer in getResults() matches "Chain01" against the
                // model class names, never hits, and leaves every cell at zero.
                NetworkStruct sn = getStruct();
                Ret.snGetDemands demands = snGetDemandsChain(sn);
                Matrix STchain = demands.STchain;
                Matrix Vchain = demands.Vchain;
                Matrix alpha = demands.alpha;
                // Vchain is normalized at the chain anchor; sn.refstat is per CLASS
                Matrix refstatchain = jline.api.sn.SnGetRefstatChain.snGetRefstatChain(sn);

                // ST = 1./rates, with a NaN rate meaning "class absent here" -> 0.
                Matrix ST = new Matrix(sn.rates.getNumRows(), sn.rates.getNumCols());
                for (int i = 0; i < sn.rates.getNumRows(); i++) {
                    for (int r = 0; r < sn.rates.getNumCols(); r++) {
                        double rate = sn.rates.get(i, r);
                        ST.set(i, r, Double.isNaN(rate) ? 0.0 : 1.0 / rate);
                    }
                }

                NodeList stationResults = doc.getElementsByTagName("stationresults");

                // Model-identity check. The result file is located purely by path, so a
                // stale .jmva left in a reused temp directory would otherwise be parsed
                // as this model's answer with no error. filePath is cached after its
                // first allocation, so one solver instance run twice reuses the
                // directory. Containment rather than set equality: JMVA legitimately
                // omits stations the model has (Source/Sink of an open model).
                for (int i = 0; i < stationResults.getLength(); i++) {
                    String named = stationResults.item(i).getAttributes()
                            .getNamedItem("station").getNodeValue();
                    boolean known = false;
                    for (int s = 0; s < this.model.getStations().size(); s++) {
                        if (this.model.getStations().get(s).getName().equals(named)) {
                            known = true;
                            break;
                        }
                    }
                    if (!known) {
                        line_error(mfilename(new Object(){}), "The JMVA result file at "
                                + filePath + " reports station '" + named + "', which this"
                                + " model does not contain: it describes a DIFFERENT model."
                                + " A stale result file is being read as this model's answer.");
                    }
                }

                for (int i = 0; i < stationResults.getLength(); i++) {
                    org.w3c.dom.Node stationNode = stationResults.item(i);
                    String stationName = stationNode.getAttributes().getNamedItem("station").getNodeValue();

                    NodeList classResults = ((Element)stationNode).getElementsByTagName("classresults");
                    for (int c = 0; c < classResults.getLength(); c++) {
                        org.w3c.dom.Node classNode = classResults.item(c);
                        Matrix inchain = sn.inchain.get(c);
                        if (inchain == null) {
                            continue;
                        }

                        NodeList measures = ((Element)classNode).getElementsByTagName("measure");
                        // A multiserver Queue is exported as <ldstation servers="1">, and a
                        // single ldstation switches JMVA to its load-dependent algorithm,
                        // whose Utilization measure is 1-p_i(0) for EVERY station, including
                        // the delay ones. That is a different random variable from LINE's
                        // E[busy servers], not a mis-scaled one, so no rescaling of the
                        // reported value can recover it. Derive U from the chain THROUGHPUT,
                        // which JMVA reports identically under both algorithms.
                        double chainTput = Double.NaN;
                        for (int m = 0; m < measures.getLength(); m++) {
                            Metric probe = new Metric(measures.item(m).getAttributes());
                            if (probe.getMetricType() == MetricType.Tput) {
                                chainTput = probe.getMeanValue();
                                break;
                            }
                        }
                        for (int m = 0; m < measures.getLength(); m++) {
                            NamedNodeMap attributes = measures.item(m).getAttributes();
                            for (int p = 0; p < inchain.length(); p++) {
                                int k = (int) inchain.get(p);
                                Metric metric = new Metric(attributes);
                                metric.setStationName(stationName);
                                metric.setClassName(sn.classnames.get(k));
                                // JMVA is analytical and reports no sample counts, so
                                // analyzedSamples parses as 0 and the closed-class
                                // sample-sufficiency filter in getResults() would drop
                                // every metric. MATLAB stamps Inf here; int saturates.
                                metric.setAnalyzedSamples(Integer.MAX_VALUE);
                                metric.setNodeType("station");

                                int refk = (int) refstatchain.get(c, 0); // chain anchor
                                double chainValue = metric.getMeanValue();
                                // The share this class takes of its chain's demand at i.
                                double share = ST.get(i, k) / STchain.get(i, c)
                                        / Vchain.get(refk, c) * alpha.get(i, k);

                                if (metric.getMetricType() == MetricType.Util) {
                                    if (Double.isNaN(chainTput)) {
                                        line_error(mfilename(new Object(){}), "The JMVA result"
                                                + " file reports a Utilization at station '"
                                                + stationName + "' with no Throughput measure"
                                                + " alongside it; utilization is derived from"
                                                + " the chain throughput and cannot be"
                                                + " recovered from the reported value.");
                                    }
                                    double util = ST.get(i, k) * chainTput
                                            / Vchain.get(refk, c) * alpha.get(i, k);
                                    // The divisor is the capacity the JMVA writer
                                    // exported, max(nservers, max(lldscaling)): a
                                    // load-dependent station carries its c in the
                                    // scaling and leaves sn.nservers at 1, so reading
                                    // nservers alone reported U = c * E[busy]/c.
                                    double cEffUtil = sn.nservers.get(i);
                                    if (sn.lldscaling != null && i < sn.lldscaling.getNumRows()) {
                                        for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                                            cEffUtil = FastMath.max(cEffUtil, sn.lldscaling.get(i, j));
                                        }
                                    }
                                    if (!Double.isInfinite(cEffUtil)) {
                                        util /= cEffUtil;
                                    }
                                    metric.setMeanValue(util);
                                } else if (metric.getMetricType() == MetricType.Tput) {
                                    metric.setMeanValue(chainValue * alpha.get(i, k));
                                } else if (metric.getMetricType() == MetricType.QLen) {
                                    metric.setMeanValue(chainValue * share);
                                } else if (metric.getMetricType() == MetricType.ResidT) {
                                    // JMVA reports residence time (per chain visit); LINE
                                    // wants response time per visit, hence the divide.
                                    Matrix visitsChain = sn.visits.get(c);
                                    double visit = (visitsChain == null) ? 1.0 : visitsChain.get(i, k);
                                    metric.setMetricType(MetricType.RespT);
                                    metric.setMeanValue(chainValue / visit * share);
                                }
                                result.metrics.add(metric);
                            }
                        }
                    }
                }
            } catch (Exception e) {
                e.printStackTrace();
            }
        } else {
            String errorMsg = "JMT did not output a result file, the analysis has likely failed.";
            if (this.lastCommandOutput != null && !this.lastCommandOutput.isEmpty()) {
                errorMsg += " JMT output: " + this.lastCommandOutput;
            }
            line_error(ErrorId.external("JMT"), mfilename(new Object(){}), errorMsg);
        }
        return result;
    }

    public JMTResult getResultsJSIM() {
        JMTResult result = new JMTResult();
        String fileName = this.getFileName() + ".jsim-result.jsim";
        Path filePath = Paths.get(getFilePath(), fileName);
        File file = new File(filePath.toUri());
        if (file.exists() && !file.isDirectory()) {
            DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
            try {
                DocumentBuilder builder = factory.newDocumentBuilder();
                Document doc = builder.parse(file);
                NodeList measure = doc.getElementsByTagName("measure");
                for (int i = 0; i < measure.getLength(); i++) {
                    NamedNodeMap attributes = measure.item(i).getAttributes();
                    Metric metric = new Metric(attributes);
                    result.metrics.add(metric);
                }
            } catch (Exception e) {
                // A RESULT FILE THAT WILL NOT PARSE IS THE SAME FAILURE AS NO
                // RESULT FILE, and is raised as one: returning an EMPTY result
                // would read as a missing solver, not as a truncated simulation.
                line_error(ErrorId.external("JMT"), mfilename(new Object(){}),
                        jmtFailureMessage("JMT wrote a result file that could not be parsed: "
                                + e.getMessage()));
            }
            if (result.metrics.isEmpty()) {
                // Likewise a file that parses and declares nothing. JMT emits a
                // measure per requested metric, so an empty one means the run
                // did not reach the end of its measures.
                line_error(ErrorId.external("JMT"), mfilename(new Object(){}),
                        jmtFailureMessage("JMT wrote a result file with no measures in it, "
                                + "the simulation has likely failed."));
            }
        } else {
            line_error(ErrorId.external("JMT"), mfilename(new Object(){}),
                    jmtFailureMessage("JMT did not output a result file, "
                            + "the simulation has likely failed."));
        }
        return result;
    }

    /** `reason`, with whatever JMT last printed appended when there is any. */
    private String jmtFailureMessage(String reason) {
        if (this.lastCommandOutput != null && !this.lastCommandOutput.isEmpty()) {
            return reason + " JMT output: " + this.lastCommandOutput;
        }
        return reason;
    }

    /**
     * Computes average performance metrics at steady-state for all nodes.
     * Overrides NetworkSolver.getAvgNode() to use JMT simulation values
     * for cache node throughputs and arrival rates instead of computing them from routing probabilities.
     *
     * @return solver result containing node-level average metrics
     */
    @Override
    public SolverResult getAvgNode() {
        // Call parent implementation first
        SolverResult noderesult = super.getAvgNode();

        // If we have cached metrics from JMT simulation, use those for cache nodes
        if (this.result instanceof JMTResult) {
            JMTResult jmtResult = (JMTResult) this.result;
            if (jmtResult.cacheNodeIndices != null && !jmtResult.cacheNodeIndices.isEmpty()) {
                // Override the computed cache throughputs with the actual JMT values
                if (jmtResult.cacheTN != null) {
                    for (int cacheIdx : jmtResult.cacheNodeIndices) {
                        for (int r = 0; r < sn.nclasses; r++) {
                            double cachedValue = jmtResult.cacheTN.get(cacheIdx, r);
                            if (cachedValue > 0) {
                                noderesult.TN.set(cacheIdx, r, cachedValue);
                            }
                        }
                    }
                }
                // Override the computed cache arrival rates with the actual JMT values
                if (jmtResult.cacheAN != null) {
                    for (int cacheIdx : jmtResult.cacheNodeIndices) {
                        for (int r = 0; r < sn.nclasses; r++) {
                            double cachedValue = jmtResult.cacheAN.get(cacheIdx, r);
                            if (cachedValue > 0) {
                                noderesult.AN.set(cacheIdx, r, cachedValue);
                            }
                        }
                    }
                }

                // For cache models, fix arrival rates at Sink and ClassSwitch nodes
                // These arrival rates should equal cache output throughputs, not routing-based computation
                for (int ind = 0; ind < sn.nnodes; ind++) {
                    Node node = model.getNodes().get(ind);
                    if (node instanceof Sink || node instanceof ClassSwitch) {
                        // Get the cache node to read throughputs from
                        for (int cacheIdx : jmtResult.cacheNodeIndices) {
                            Cache cacheNode = (Cache) model.getNodes().get(cacheIdx);
                            // For each class, if it's a hit or miss class, set arrival rate = cache throughput
                            // For init class (non-hit/miss), set arrival rate to 0
                            for (int r = 0; r < sn.nclasses; r++) {
                                // Check if this class is a hit class or miss class from the cache
                                boolean isHitOrMissClass = false;
                                for (int col = 0; col < cacheNode.getHitClass().getNumCols(); col++) {
                                    if ((int) cacheNode.getHitClass().get(col) == r ||
                                        (int) cacheNode.getMissClass().get(col) == r) {
                                        isHitOrMissClass = true;
                                        break;
                                    }
                                }
                                if (isHitOrMissClass) {
                                    // Arrival rate at Sink/ClassSwitch = throughput at Cache for this class
                                    noderesult.AN.set(ind, r, noderesult.TN.get(cacheIdx, r));
                                } else if (node instanceof Sink) {
                                    // InitClass doesn't arrive at Sink (gets converted at Cache)
                                    noderesult.AN.set(ind, r, 0.0);
                                }
                                // For ClassSwitch nodes, InitClass keeps its computed arrival rate
                            }
                        }
                    }
                }
            }
        }

        return noderesult;
    }

    public long getSeed() {
        return seed;
    }

    public void setSeed(int seed) {
        this.seed = seed;
    }

    public double getSimConfInt() {
        return simConfInt;
    }

    public void setSimConfInt(double simConfInt) {
        this.simConfInt = simConfInt;
    }

    public double getSimMaxRelErr() {
        return simMaxRelErr;
    }

    public void setSimMaxRelErr(double simMaxRelErr) {
        this.simMaxRelErr = simMaxRelErr;
    }

    public NetworkStruct getStruct() {
        if (this.sn == null)
            this.sn = this.model.getStruct(true);
        return this.sn;
    }

    public DistributionResult getTranCdfPassT() {
        NetworkStruct sn = getStruct();
        Matrix RD = new Matrix(sn.nstations, sn.nclasses);
        if (GlobalConstants.DummyMode) {
            return new DistributionResult(sn.nstations, sn.nclasses, "passage_time");
        }
        AvgHandle R = getAvgRespTHandles();
        return getTranCdfPassT(R);
    }

    public DistributionResult getTranCdfPassT(AvgHandle R) {
        // For a single-visit network the passage time equals the response
        // time; the reference's sibling file runs the same logged pipeline and
        // parses the same RespT logs, so this delegates
        return getTranCdfRespT(R);
    }

    public DistributionResult getTranCdfRespT() {
        AvgHandle R = getAvgRespTHandles();
        return getTranCdfRespT(R);
    }

    public DistributionResult getTranCdfRespT(AvgHandle R) {
        // The same logged pipeline as getCdfRespT WITHOUT the steady-state
        // seed, the reference's own sibling contract: the run starts from the
        // default initial state so the samples cover the transient
        return cdfRespTPipeline(R, false);
    }
    
    /**
     * Computes transient average station metrics over the specified time interval.
     * Overrides NetworkSolver.getTranAvg() to provide JMT-specific transient analysis.
     *
     * <p>Under method 'default' the analyzer runs the transient ensemble, averaging
     * options.config.replications seeded JSIM runs (default 10). An explicit 'jsim'
     * keeps a single logged run, whose series is one sample path.
     */
    @Override
    public void getTranAvg() {
        if (this.options.timespan == null || this.options.timespan.length < 2
                || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "Transient analysis requires finite timespan. Please specify timespan option, e.g., SolverJMT(model, \"timespan\", new double[]{0, 10}).");
        }
        if (this.options.method == null || this.options.method.isEmpty()) {
            this.options.method = "default";
        }
        if (this.options.method.equals("default")) {
            this.tranHandles = model.getTranHandles();
            try {
                this.runAnalyzer();
            } catch (ParserConfigurationException e) {
                throw LineException.create(LineException.errorIdOf(e), "Error in getTranAvg: " + e.getMessage(), e);
            }
            return;
        }

        // Set up transient handles
        this.tranHandles = model.getTranHandles();
        NetworkStruct sn = this.model.getStruct(true);
        
        // Prepare logging configuration for transient metrics
        boolean[] isNodeLogged = new boolean[this.model.getNumberOfNodes()];
        boolean[][] isNodeClassLogged = new boolean[this.model.getNumberOfNodes()][this.model.getNumberOfClasses()];
        
        // Enable logging for all active handles
        for (int i = 0; i < this.model.getNumberOfStations(); i++) {
            for (int r = 0; r < this.model.getNumberOfClasses(); r++) {
                Station station = this.model.getStations().get(i);
                JobClass jobClass = this.model.getJobClasses().get(r);
                
                // Check if any metric is requested for this station-class pair
                boolean hasActiveMetric = false;
                if (this.tranHandles.Qt.hasMetric(station, jobClass) && !this.tranHandles.Qt.get(station, jobClass).isDisabled) {
                    hasActiveMetric = true;
                }
                if (this.tranHandles.Ut.hasMetric(station, jobClass) && !this.tranHandles.Ut.get(station, jobClass).isDisabled) {
                    hasActiveMetric = true;
                }
                if (this.tranHandles.Tt.hasMetric(station, jobClass) && !this.tranHandles.Tt.get(station, jobClass).isDisabled) {
                    hasActiveMetric = true;
                }
                
                if (hasActiveMetric) {
                    int ni = this.model.getNodeIndex(station);
                    isNodeLogged[ni] = true;
                    isNodeClassLogged[ni][r] = true;
                }
            }
        }
        
        try {
            // Set up logging path for transient analysis
            String logPath = SysUtils.lineTempName("jmt_logs_tran");
            
            // Log a COPY linked with the model's own routing (sn.rtorig), as sampleAggr and
            // getTranCdfRespT do; re-linking the user's model with an empty matrix wiped its routing
            Network modelCopy = this.model.copy();
            modelCopy.resetNetwork();
            RoutingMatrix Plinked = new RoutingMatrix(modelCopy, modelCopy.getClasses(), modelCopy.getNodes());
            for (JobClass origFromClass : sn.rtorig.keySet()) {
                for (JobClass origToClass : sn.rtorig.get(origFromClass).keySet()) {
                    JobClass fromClass = modelCopy.getClasses().get(origFromClass.getIndex() - 1);
                    JobClass toClass = modelCopy.getClasses().get(origToClass.getIndex() - 1);
                    Plinked.set(fromClass, toClass, sn.rtorig.get(origFromClass).get(origToClass));
                }
            }
            modelCopy.linkAndLog(Plinked, isNodeLogged, logPath, true);
            modelCopy.refreshStruct(false);

            // One logged JSIM run of the copy; this arm is reached only for a non-default method
            SolverJMT solverjmt = new SolverJMT(modelCopy, this.getOptions());
            solverjmt.runAnalyzer();
            this.result.runtime = solverjmt.result.runtime;

            // Parse transient data from the copy's logs (loggers are appended, so original node indices hold)
            Matrix[][][] tranQData = parseTransientLogs(modelCopy, isNodeLogged, isNodeClassLogged, MetricType.QLen);
            Matrix[][][] tranUData = parseTransientLogs(modelCopy, isNodeLogged, isNodeClassLogged, MetricType.Util);
            Matrix[][][] tranTData = parseTransientLogs(modelCopy, isNodeLogged, isNodeClassLogged, MetricType.Tput);
            
            // Convert node-based data to station-based results
            Matrix[][] Qt = new Matrix[1][sn.nstations * sn.nclasses];
            Matrix[][] Ut = new Matrix[1][sn.nstations * sn.nclasses];
            Matrix[][] Tt = new Matrix[1][sn.nstations * sn.nclasses];
            
            for (int i = 0; i < sn.nstations; i++) {
                int ni = (int) sn.stationToNode.get(i);
                for (int r = 0; r < sn.nclasses; r++) {
                    int index = i * sn.nclasses + r;
                    
                    // Queue length transients
                    if (isNodeClassLogged[ni][r] && tranQData[ni][r] != null && tranQData[ni][r].length > 0) {
                        Qt[0][index] = tranQData[ni][r][0]; // Time series data
                    } else {
                        Qt[0][index] = new Matrix(0, 2); // Empty matrix [value, time] format
                    }
                    
                    // Utilization transients
                    if (isNodeClassLogged[ni][r] && tranUData[ni][r] != null && tranUData[ni][r].length > 0) {
                        Ut[0][index] = tranUData[ni][r][0];
                    } else {
                        Ut[0][index] = new Matrix(0, 2);
                    }
                    
                    // Throughput transients
                    if (isNodeClassLogged[ni][r] && tranTData[ni][r] != null && tranTData[ni][r].length > 0) {
                        Tt[0][index] = tranTData[ni][r][0];
                    } else {
                        Tt[0][index] = new Matrix(0, 2);
                    }
                }
            }
            
            // Store transient results using the parent method
            this.setTranAvgResults(Qt, Ut, new Matrix[0][0], Tt, new Matrix[0][0], new Matrix[0][0], this.result.runtime);
            
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Error in getTranAvg: " + e.getMessage(), e);
        }
    }
    
    /**
     * Returns transient queue length results from the last getTranAvg() call.
     * @return Matrix array with transient queue length data [stations x classes]
     */
    public Matrix[][] getTranQLen() {
        if (this.result == null || this.result.QNt == null || this.result.QNt.length == 0) {
            NetworkStruct sn = this.model.getStruct(false);
            return new Matrix[sn.nstations][sn.nclasses];
        }
        
        NetworkStruct sn = this.model.getStruct(false);
        if (this.result.QNt.length == sn.nstations && sn.nstations > 1) {
            // the transient ensemble stores [stations x classes] directly (with one station the layouts agree)
            return this.result.QNt.clone();
        }
        Matrix[][] resultMatrix = new Matrix[sn.nstations][sn.nclasses];
        
        // The transient results are stored as Qt[time_index][station*class + class_index]
        // Convert back to [stations x classes] format
        for (int i = 0; i < sn.nstations; i++) {
            for (int r = 0; r < sn.nclasses; r++) {
                int index = i * sn.nclasses + r;
                if (index < this.result.QNt[0].length) {
                    resultMatrix[i][r] = this.result.QNt[0][index];
                }
            }
        }
        
        return resultMatrix;
    }
    
    /**
     * Returns transient utilization results from the last getTranAvg() call.
     * @return Matrix array with transient utilization data [stations x classes]
     */
    public Matrix[][] getTranUtil() {
        if (this.result == null || this.result.UNt == null || this.result.UNt.length == 0) {
            NetworkStruct sn = this.model.getStruct(false);
            return new Matrix[sn.nstations][sn.nclasses];
        }
        
        NetworkStruct sn = this.model.getStruct(false);
        if (this.result.UNt.length == sn.nstations && sn.nstations > 1) {
            // the transient ensemble stores [stations x classes] directly (with one station the layouts agree)
            return this.result.UNt.clone();
        }
        Matrix[][] resultMatrix = new Matrix[sn.nstations][sn.nclasses];
        
        for (int i = 0; i < sn.nstations; i++) {
            for (int r = 0; r < sn.nclasses; r++) {
                int index = i * sn.nclasses + r;
                if (index < this.result.UNt[0].length) {
                    resultMatrix[i][r] = this.result.UNt[0][index];
                }
            }
        }
        
        return resultMatrix;
    }
    
    /**
     * Returns transient throughput results from the last getTranAvg() call.
     * @return Matrix array with transient throughput data [stations x classes]
     */
    public Matrix[][] getTranTput() {
        if (this.result == null || this.result.TNt == null || this.result.TNt.length == 0) {
            NetworkStruct sn = this.model.getStruct(false);
            return new Matrix[sn.nstations][sn.nclasses];
        }
        
        NetworkStruct sn = this.model.getStruct(false);
        if (this.result.TNt.length == sn.nstations && sn.nstations > 1) {
            // the transient ensemble stores [stations x classes] directly (with one station the layouts agree)
            return this.result.TNt.clone();
        }
        Matrix[][] resultMatrix = new Matrix[sn.nstations][sn.nclasses];
        
        for (int i = 0; i < sn.nstations; i++) {
            for (int r = 0; r < sn.nclasses; r++) {
                int index = i * sn.nclasses + r;
                if (index < this.result.TNt[0].length) {
                    resultMatrix[i][r] = this.result.TNt[0][index];
                }
            }
        }
        
        return resultMatrix;
    }

    /**
     * Parses JMT log files to extract performance metrics data.
     * 
     * @param model The network model
     * @param isNodeLogged Array indicating which nodes are logged
     * @param metric The metric type to parse
     * @return 3D array of matrices containing parsed data [nodes][classes][data]
     */
    private Matrix[][][] parseLogs(Network model, boolean[] isNodeLogged, MetricType metric) {
        NetworkStruct sn = model.getStruct(false);
        int nclasses = sn.nclasses;
        Matrix[][][] logData = new Matrix[sn.nnodes][nclasses][];

        String logPath = model.getLogPath();

        for (int ind = 0; ind < sn.nnodes; ind++) {
            boolean isStateful = sn.isstateful.get(ind) == 1.0;
            boolean isLogged = ind < isNodeLogged.length && isNodeLogged[ind];

            if (isStateful && isLogged) {
                String nodeName = model.getNodeNames().get(ind);
                String logFileArv = logPath + "/" + nodeName + "-Arv.csv";
                String logFileDep = logPath + "/" + nodeName + "-Dep.csv";

                boolean arvExists = new java.io.File(logFileArv).exists();
                boolean depExists = new java.io.File(logFileDep).exists();

                try {
                    if (arvExists && depExists) {
                        
                        // Parse arrival data
                        java.util.List<String[]> arvData = parseCSVLog(logFileArv);
                        java.util.List<String[]> depData = parseCSVLog(logFileDep);
                        
                        if (metric == MetricType.RespT) {
                            // Parse response time data
                            Matrix[][] nodeRespTData = parseTranRespT(arvData, depData, model);
                            for (int r = 0; r < Math.min(nclasses, nodeRespTData.length); r++) {
                                if (nodeRespTData[r] != null) {
                                    logData[ind][r] = nodeRespTData[r];
                                }
                            }
                        } else if (metric == MetricType.QLen) {
                            // Parse queue length data from arrival/departure logs
                            Matrix[][] nodeQLenData = parseTranQLen(arvData, depData, model);
                            for (int r = 0; r < Math.min(nclasses, nodeQLenData.length); r++) {
                                if (nodeQLenData[r] != null) {
                                    logData[ind][r] = nodeQLenData[r];
                                }
                            }
                        }
                    }
                } catch (Exception e) {
                    // Log the error but continue with other nodes
                    line_warning("SolverJMT.getLog", "Error parsing logs for node %d: %s", ind, e.getMessage());
                }
            }
        }

        return logData;
    }

    /**
     * Parses CSV log files with semicolon delimiter.
     * 
     * @param filePath Path to the CSV file
     * @return List of parsed rows
     */
    private java.util.List<String[]> parseCSVLog(String filePath) throws java.io.IOException {
        java.util.List<String[]> data = new java.util.ArrayList<>();
        try (java.io.BufferedReader br = new java.io.BufferedReader(new java.io.FileReader(filePath))) {
            String line;
            boolean firstLine = true;
            while ((line = br.readLine()) != null) {
                if (firstLine) {
                    firstLine = false;
                    continue; // Skip header
                }
                String[] values = line.split(";");
                data.add(values);
            }
        }
        return data;
    }
    
    /**
     * Parses transient response time data from arrival and departure logs.
     * 
     * @param arvData Arrival log data
     * @param depData Departure log data
     * @param model The network model
     * @return Array of matrices containing response time data per class
     */
    private Matrix[][] parseTranRespT(java.util.List<String[]> arvData, java.util.List<String[]> depData, Network model) {
        // Passages paired by job id, as MATLAB JMTIO.parseTranRespT does: one
        // sample per visit, none for a dropped job or for a job already at the
        // node when logging started; see JMTIO.pairLogPassages for the rules.
        java.util.List<double[]> arrivals = new java.util.ArrayList<>();
        java.util.List<double[]> departures = new java.util.ArrayList<>();
        for (String[] row : arvData) {
            if (row.length >= 4) {
                arrivals.add(new double[]{Double.parseDouble(row[1]),
                        Math.floor(Double.parseDouble(row[2])), getClassIndex(model, row[3])});
            }
        }
        for (String[] row : depData) {
            if (row.length >= 4) {
                departures.add(new double[]{Double.parseDouble(row[1]),
                        Math.floor(Double.parseDouble(row[2])), getClassIndex(model, row[3])});
            }
        }

        int nclasses = model.getNumberOfClasses();
        java.util.List<java.util.List<Double>> classRespTimes = new java.util.ArrayList<>();
        for (int i = 0; i < nclasses; i++) {
            classRespTimes.add(new java.util.ArrayList<>());
        }
        for (double[] p : jline.solvers.wrappers.jmt.io.JMTIO.pairLogPassages(arrivals, departures)) {
            int classId = (int) p[2];
            if (classId >= 0 && classId < nclasses) {
                classRespTimes.get(classId).add(p[1]);
            }
        }

        // Convert to result format
        Matrix[][] classRespTData = new Matrix[nclasses][];
        for (int r = 0; r < nclasses; r++) {
            if (!classRespTimes.get(r).isEmpty()) {
                // DENSE: one row per observed response time, so it is full.
                Matrix respTMatrix = Matrix.dense(classRespTimes.get(r).size(), 1);
                for (int i = 0; i < classRespTimes.get(r).size(); i++) {
                    respTMatrix.set(i, 0, classRespTimes.get(r).get(i));
                }
                classRespTData[r] = new Matrix[]{respTMatrix};
            }
        }
        
        return classRespTData;
    }
    
    /**
     * Helper method to get class index from class name.
     * 
     * @param model The network model
     * @return The class index
     */
    private int getClassIndex(Network model, String className) {
        java.util.List<String> classNames = model.getClassNames();
        for (int i = 0; i < classNames.size(); i++) {
            if (classNames.get(i).equals(className)) {
                return i;
            }
        }
        return 0; // Default to first class if not found
    }

    /**
     * The per-event trace of one logged node, mirroring MATLAB
     * {@code JMTIO.parseTranState} (the {@code evtype/evclass/evjob} outputs).
     *
     * <p>Arrivals followed by departures are stably sorted on the timestamp, and
     * instantaneous events of one job that JMT logged out of causal order (two
     * successive arrivals, or two successive departures, of the same job at one
     * timestamp) are repaired the way MATLAB repairs them: the event type and job
     * id of the offending row are swapped with the job's next instantaneous row,
     * while the class column is left where it was (MATLAB swaps the state row,
     * timestamp included, the job id and the type, not the class). The INIT row MATLAB prepends is
     * not returned: it carries no class and no job, so MATLAB's per-class loop
     * never turns it into an Event.</p>
     *
     * @param arvData rows of the {@code -Arv.csv} log
     * @param depData rows of the {@code -Dep.csv} log
     * @param model   the model the logs belong to (class names)
     * @return one row per ARV/DEP event, {@code [t, class (0-based), event code, jobId]}
     */
    private java.util.List<double[]> parseTranEvents(java.util.List<String[]> arvData,
                                                     java.util.List<String[]> depData, Network model) {
        final int arvCode = Ret.SampleResult.codeOf(jline.lang.constant.EventType.ARV);
        final int depCode = Ret.SampleResult.codeOf(jline.lang.constant.EventType.DEP);
        java.util.List<double[]> rows = new java.util.ArrayList<double[]>();
        for (String[] row : arvData) {
            if (row.length >= 4) {
                rows.add(new double[]{Double.parseDouble(row[1]), getClassIndex(model, row[3]),
                        arvCode, Double.parseDouble(row[2])});
            }
        }
        for (String[] row : depData) {
            if (row.length >= 4) {
                rows.add(new double[]{Double.parseDouble(row[1]), getClassIndex(model, row[3]),
                        depCode, Double.parseDouble(row[2])});
            }
        }
        // sortrows(state,1) is stable, and so is List.sort
        rows.sort((a, b) -> Double.compare(a[0], b[0]));

        // MATLAB's rows 2..n of evtype/evjob; row 1 is the INIT row at t = 0 with no job.
        // Here index k stands for MATLAB row k+2, and the INIT row is virtual: it is
        // a candidate "instantaneous" row only when the first event is at t = 0, and
        // then its job is NaN so no repair applies.
        int n = rows.size();
        // ev_inst = find(diff(state(:,1)) == 0) is taken ONCE, before any swap, as in MATLAB
        java.util.List<Integer> instantaneous = new java.util.ArrayList<Integer>();
        for (int k = 0; k + 1 < n; k++) {
            if (rows.get(k + 1)[0] == rows.get(k)[0]) {
                instantaneous.add(k);
            }
        }
        for (int k : instantaneous) {
            double ej = rows.get(k)[3];
            int et = (int) rows.get(k)[2];
            int prev = -1;
            for (int p = k - 1; p >= 0; p--) {
                if (rows.get(p)[3] == ej) {
                    prev = p;
                    break;
                }
            }
            int next = -1;
            for (int p = k + 1; p < n; p++) {
                if (rows.get(p)[3] == ej) {
                    next = p;
                    break;
                }
            }
            if (prev < 0 || next < 0) {
                // MATLAB would index an empty `next_ev_ej` here only when the
                // job has no later row, in which case there is nothing to swap with.
                continue;
            }
            int prevType = (int) rows.get(prev)[2];
            if ((et == arvCode && prevType == arvCode) || (et == depCode && prevType == depCode)) {
                double[] a = rows.get(k);
                double[] b = rows.get(next);
                // the whole state row is swapped in MATLAB, its timestamp included, as are
                // the job id and the type; the class column stays where it was
                double tTime = a[0];
                double tType = a[2];
                double tJob = a[3];
                a[0] = b[0];
                a[2] = b[2];
                a[3] = b[3];
                b[0] = tTime;
                b[2] = tType;
                b[3] = tJob;
            }
        }
        return rows;
    }

    /**
     * Active/passive view of a sampled event matrix, as the {@code markActivePassive}
     * branch of MATLAB sampleAggr/sampleSysAggr. Interval k is (t(k), t(k+1)] and is
     * closed by the events stamped t(k+1): the last ARV among them is its passive event
     * and the last event of any other type its active one (MATLAB overwrites, so the
     * last one wins). An event stamped t(1), or at no sampled epoch, closes no interval
     * and falls away. MATLAB returns one {active, passive} struct per interval; this
     * matrix carries the same view flattened as SolverSSA does, interval by interval,
     * the active row then the passive row, an empty slot contributing no row.
     *
     * @param ev the event matrix, one row per event with the time in column 0 and the
     *           event code in column 2
     * @param t  the sampled epochs (one column)
     * @return the flattened active/passive event matrix, with the columns of {@code ev}
     */
    private static Matrix markActivePassive(Matrix ev, Matrix t) {
        int numIntervals = t.getNumRows() - 1;
        int numCols = ev.getNumCols() > 0 ? ev.getNumCols() : 6;
        if (numIntervals <= 0) {
            return new Matrix(0, numCols);
        }
        final int arvCode = Ret.SampleResult.codeOf(jline.lang.constant.EventType.ARV);
        int[] active = new int[numIntervals];
        int[] passive = new int[numIntervals];
        java.util.Arrays.fill(active, -1);
        java.util.Arrays.fill(passive, -1);
        for (int e = 0; e < ev.getNumRows(); e++) {
            double te = ev.get(e, 0);
            for (int ti = 0; ti < numIntervals; ti++) {
                if (te == t.get(ti + 1, 0)) {
                    if ((int) ev.get(e, 2) == arvCode) {
                        passive[ti] = e;
                    } else {
                        active[ti] = e;
                    }
                    break;
                }
            }
        }
        java.util.List<Integer> order = new java.util.ArrayList<Integer>();
        for (int ti = 0; ti < numIntervals; ti++) {
            if (active[ti] >= 0) {
                order.add(active[ti]);
            }
            if (passive[ti] >= 0) {
                order.add(passive[ti]);
            }
        }
        Matrix out = new Matrix(new org.ejml.data.DMatrixRMaj(order.size(), numCols));
        for (int i = 0; i < order.size(); i++) {
            for (int c = 0; c < numCols; c++) {
                out.set(i, c, ev.get(order.get(i), c));
            }
        }
        return out;
    }

    /**
     * The six-column event matrix {@code [t, node, code, class, jobId, phase]} (0-based
     * node and class, the layout every sample* producer uses) of the JMT logs of the
     * given nodes, following MATLAB sampleAggr/sampleSysAggr: for each node the events
     * are taken class by class, and the lot is stably sorted on time.
     *
     * @param model       the logged copy of the model
     * @param isNodeLogged which nodes have logs
     * @param logNodes    node indices (in {@code model}) whose logs are read
     * @param reportNodes node index written in the node column for each of them
     * @param tMax        events later than this are dropped (MATLAB: {@code event_t <= max(t)})
     * @param cut         whether to apply {@code tMax}
     * @return the event matrix, 0 x 6 when nothing was logged
     */
    private Matrix traceEventMatrix(Network model, boolean[] isNodeLogged, int[] logNodes, int[] reportNodes,
                                    double tMax, boolean cut) {
        int nclasses = model.getNumberOfClasses();
        java.util.List<double[]> all = new java.util.ArrayList<double[]>();
        for (int k = 0; k < logNodes.length; k++) {
            int ind = logNodes[k];
            if (ind < 0 || ind >= isNodeLogged.length || !isNodeLogged[ind]) {
                continue;
            }
            String nodeName = model.getNodeNames().get(ind);
            String logFileArv = model.getLogPath() + "/" + nodeName + "-Arv.csv";
            String logFileDep = model.getLogPath() + "/" + nodeName + "-Dep.csv";
            if (!new java.io.File(logFileArv).exists() || !new java.io.File(logFileDep).exists()) {
                continue;
            }
            java.util.List<double[]> rows;
            try {
                rows = parseTranEvents(parseCSVLog(logFileArv), parseCSVLog(logFileDep), model);
            } catch (java.io.IOException e) {
                throw new RuntimeException("cannot read the JMT logs of node " + nodeName + ": " + e.getMessage(), e);
            }
            for (int r = 0; r < nclasses; r++) {
                for (double[] row : rows) {
                    if ((int) row[1] == r) {
                        all.add(new double[]{row[0], reportNodes[k], row[2], r, row[3], 0});
                    }
                }
            }
        }
        all.sort((a, b) -> Double.compare(a[0], b[0]));
        java.util.List<double[]> kept = new java.util.ArrayList<double[]>();
        for (double[] row : all) {
            if (!cut || row[0] <= tMax) {
                kept.add(row);
            }
        }
        Matrix m = new Matrix(new org.ejml.data.DMatrixRMaj(kept.size(), 6));
        for (int i = 0; i < kept.size(); i++) {
            for (int c = 0; c < 6; c++) {
                m.set(i, c, kept.get(i)[c]);
            }
        }
        return m;
    }

    /**
     * Parses transient queue length data from arrival and departure logs.
     * Computes queue length over time by tracking arrivals (+1) and departures (-1).
     *
     * @param arvData Arrival log data
     * @param depData Departure log data
     * @param model The network model
     * @return Array of matrices containing queue length data per class [time, qlen]
     */
    private Matrix[][] parseTranQLen(java.util.List<String[]> arvData, java.util.List<String[]> depData, Network model) {
        int nclasses = model.getNumberOfClasses();

        // Create lists to hold (timestamp, qlen_change) events per class
        java.util.List<java.util.List<double[]>> classEvents = new java.util.ArrayList<>();
        for (int r = 0; r < nclasses; r++) {
            classEvents.add(new java.util.ArrayList<>());
        }

        // Parse arrival data (queue length change = +1)
        for (String[] row : arvData) {
            if (row.length >= 4) {
                double timestamp = Double.parseDouble(row[1]);
                String className = row[3];
                int classId = getClassIndex(model, className);
                if (classId >= 0 && classId < nclasses) {
                    classEvents.get(classId).add(new double[]{timestamp, 1.0});
                }
            }
        }

        // Parse departure data (queue length change = -1)
        for (String[] row : depData) {
            if (row.length >= 4) {
                double timestamp = Double.parseDouble(row[1]);
                String className = row[3];
                int classId = getClassIndex(model, className);
                if (classId >= 0 && classId < nclasses) {
                    classEvents.get(classId).add(new double[]{timestamp, -1.0});
                }
            }
        }

        // Build result matrices for each class
        Matrix[][] classQLenData = new Matrix[nclasses][];

        for (int r = 0; r < nclasses; r++) {
            java.util.List<double[]> events = classEvents.get(r);

            if (events.isEmpty()) {
                continue;
            }

            // Sort events by timestamp
            events.sort((a, b) -> Double.compare(a[0], b[0]));

            // Compute cumulative queue length over time
            java.util.List<double[]> timeQLenPairs = new java.util.ArrayList<>();
            double currentQLen = 0.0;

            for (double[] event : events) {
                double timestamp = event[0];
                double change = event[1];
                currentQLen += change;
                if (currentQLen < 0) currentQLen = 0; // Safety check
                timeQLenPairs.add(new double[]{timestamp, currentQLen});
            }

            if (!timeQLenPairs.isEmpty()) {
                // Create time matrix and qlen matrix
                // DENSE: one row per logged event, so both columns are full.
                Matrix timeMatrix = Matrix.dense(timeQLenPairs.size(), 1);
                Matrix qlenMatrix = Matrix.dense(timeQLenPairs.size(), 1);

                for (int i = 0; i < timeQLenPairs.size(); i++) {
                    timeMatrix.set(i, 0, timeQLenPairs.get(i)[0]);
                    qlenMatrix.set(i, 0, timeQLenPairs.get(i)[1]);
                }

                classQLenData[r] = new Matrix[]{timeMatrix, qlenMatrix};
            }
        }

        return classQLenData;
    }

    /**
     * Parses transient metrics from JMT simulation logs for the specified metric type.
     * Extracts time-series data for transient analysis.
     * 
     * @param model The network model
     * @param isNodeLogged Array indicating which nodes are logged
     * @param isNodeClassLogged 2D array indicating which node-class pairs are logged  
     * @param metricType The type of metric to parse (QLen, Util, Tput)
     * @return 3D array of matrices [node][class][time_series_data]
     */
    private Matrix[][][] parseTransientLogs(Network model, boolean[] isNodeLogged, boolean[][] isNodeClassLogged, MetricType metricType) {
        NetworkStruct sn = model.getStruct(false);
        int nnodes = model.getNumberOfNodes();  // Use model.getNumberOfNodes() to match array size
        int nclasses = sn.nclasses;
        Matrix[][][] tranData = new Matrix[nnodes][nclasses][];
        
        // Iterate over all nodes that have logging enabled
        for (int ni = 0; ni < nnodes && ni < isNodeLogged.length; ni++) {
            if (!isNodeLogged[ni]) continue;
            
            String nodeName = model.getNodeNames().get(ni);
            String arvLogFile = model.getLogPath() + "/" + nodeName + "-Arv.csv";
            String depLogFile = model.getLogPath() + "/" + nodeName + "-Dep.csv";
            
            try {
                java.io.File arvFile = new java.io.File(arvLogFile);
                java.io.File depFile = new java.io.File(depLogFile);
                
                if (arvFile.exists() && depFile.exists()) {
                    // Parse both arrival and departure logs
                    java.util.List<String[]> arvData = parseCSVLog(arvLogFile);
                    java.util.List<String[]> depData = parseCSVLog(depLogFile);
                    
                    // Process transient data based on metric type
                    switch (metricType) {
                        case QLen:
                            tranData[ni] = parseTransientQueueLength(arvData, depData, model, isNodeClassLogged[ni]);
                            break;
                        case Util:
                            int istU = (int) sn.nodeToStation.get(ni);
                            double nsrvU = istU >= 0 ? sn.nservers.get(istU) : 1.0;
                            tranData[ni] = parseTransientUtilization(arvData, depData, model, isNodeClassLogged[ni], nsrvU);
                            break;
                        case Tput:
                            tranData[ni] = parseTransientThroughput(depData, model, isNodeClassLogged[ni]);
                            break;
                        default:
                            // Unsupported metric type, leave empty
                            break;
                    }
                }
            } catch (Exception e) {
                // Log error but continue with other nodes
                line_warning("SolverJMT", "Could not parse transient logs for node %d, metric %s: %s", ni, metricType, e.getMessage());
            }
        }
        
        return tranData;
    }
    
    /**
     * Parses transient queue length data from arrival and departure logs.
     */
    private Matrix[][] parseTransientQueueLength(java.util.List<String[]> arvData, java.util.List<String[]> depData, Network model, boolean[] isClassLogged) {
        int nclasses = model.getNumberOfClasses();
        Matrix[][] qlenData = new Matrix[nclasses][];
        
        try {
            // Create time-ordered event list for all classes
            java.util.List<TransientEvent> allEvents = new java.util.ArrayList<>();
            
            // Add arrivals (+1 for queue length)
            for (String[] row : arvData) {
                if (row.length >= 4) {
                    double timestamp = Double.parseDouble(row[1]);
                    String className = row[3];
                    int classId = getClassIndex(model, className);
                    if (classId < isClassLogged.length && isClassLogged[classId]) {
                        allEvents.add(new TransientEvent(timestamp, classId, 1));
                    }
                }
            }
            
            // Add departures (-1 for queue length)
            for (String[] row : depData) {
                if (row.length >= 4) {
                    double timestamp = Double.parseDouble(row[1]);
                    String className = row[3];
                    int classId = getClassIndex(model, className);
                    if (classId < isClassLogged.length && isClassLogged[classId]) {
                        allEvents.add(new TransientEvent(timestamp, classId, -1));
                    }
                }
            }
            
            // Sort events by timestamp
            allEvents.sort(java.util.Comparator.comparingDouble(e -> e.timestamp));
            
            // Apply timespan filter
            double startTime = this.options.timespan[0];
            double endTime = this.options.timespan[1];
            
            // Track queue lengths per class
            int[] queueLengths = new int[nclasses];
            java.util.List<java.util.List<Double>> timeSeries = new java.util.ArrayList<>();
            java.util.List<java.util.List<Double>> valueSeries = new java.util.ArrayList<>();
            
            for (int r = 0; r < nclasses; r++) {
                timeSeries.add(new java.util.ArrayList<>());
                valueSeries.add(new java.util.ArrayList<>());
                if (isClassLogged[r]) {
                    // Initialize with zero at start time
                    timeSeries.get(r).add(startTime);
                    valueSeries.get(r).add(0.0);
                }
            }
            
            // Process events to build queue length time series
            for (TransientEvent event : allEvents) {
                if (event.timestamp >= startTime && event.timestamp <= endTime) {
                    int r = event.classId;
                    if (r >= 0 && r < nclasses && isClassLogged[r]) {
                        queueLengths[r] = Math.max(0, queueLengths[r] + event.delta);
                        timeSeries.get(r).add(event.timestamp);
                        valueSeries.get(r).add((double) queueLengths[r]);
                    }
                }
            }
            
            // Convert to matrix format [value, time] as expected by LINE
            for (int r = 0; r < nclasses; r++) {
                if (isClassLogged[r] && !timeSeries.get(r).isEmpty()) {
                    int numPoints = timeSeries.get(r).size();
                    Matrix tranMatrix = new Matrix(numPoints, 2);
                    for (int i = 0; i < numPoints; i++) {
                        tranMatrix.set(i, 0, valueSeries.get(r).get(i)); // value
                        tranMatrix.set(i, 1, timeSeries.get(r).get(i));   // time
                    }
                    qlenData[r] = new Matrix[]{tranMatrix};
                }
            }

        } catch (Exception e) {
            line_warning("SolverJMT.parseTransientQueueLength", "Error parsing queue length transients: %s", e.getMessage());
        }

        return qlenData;
    }

    /**
     * Parses transient utilization data from the per-class queue-length trajectory,
     * with the occupancy rule of MATLAB @SolverJMT/runAnalyzer (transient branch):
     * at a station of c servers the class-r utilization at time t is
     * min(Q_r(t), c) / c, and at an infinite-server station it is Q_r(t).
     *
     * @param nservers number of servers of the logged station (Inf for a delay)
     */
    private Matrix[][] parseTransientUtilization(java.util.List<String[]> arvData, java.util.List<String[]> depData, Network model, boolean[] isClassLogged, double nservers) {
        boolean infServer = Double.isInfinite(nservers) || nservers >= Integer.MAX_VALUE;
        Matrix[][] qlenData = parseTransientQueueLength(arvData, depData, model, isClassLogged);
        
        if (qlenData != null) {
            for (int r = 0; r < qlenData.length; r++) {
                if (qlenData[r] != null && qlenData[r].length > 0) {
                    Matrix qMatrix = qlenData[r][0];
                    Matrix uMatrix = new Matrix(qMatrix.getNumRows(), qMatrix.getNumCols());
                    for (int i = 0; i < qMatrix.getNumRows(); i++) {
                        double qlen = qMatrix.get(i, 0);
                        double util = infServer ? qlen : Math.min(qlen, nservers) / nservers;
                        uMatrix.set(i, 0, util); // value
                        uMatrix.set(i, 1, qMatrix.get(i, 1)); // time
                    }
                    qlenData[r][0] = uMatrix;
                }
            }
        }
        
        return qlenData;
    }
    
    /**
     * Parses transient throughput data from departure events.
     */
    private Matrix[][] parseTransientThroughput(java.util.List<String[]> depData, Network model, boolean[] isClassLogged) {
        int nclasses = model.getNumberOfClasses();
        Matrix[][] tputData = new Matrix[nclasses][];
        
        try {
            double startTime = this.options.timespan[0];
            double endTime = this.options.timespan[1];
            double windowSize = Math.max(1.0, (endTime - startTime) / 100.0); // Adaptive window size
            
            // Count departures per class in time windows
            for (int r = 0; r < nclasses; r++) {
                if (!isClassLogged[r]) continue;
                
                java.util.List<Double> timePoints = new java.util.ArrayList<>();
                java.util.List<Double> tputValues = new java.util.ArrayList<>();
                
                // Create time windows
                for (double t = startTime; t < endTime; t += windowSize) {
                    double windowEnd = Math.min(t + windowSize, endTime);
                    int count = 0;
                    
                    // Count departures in this window for class r
                    for (String[] row : depData) {
                        if (row.length >= 4) {
                            double timestamp = Double.parseDouble(row[1]);
                            String className = row[3];
                            int classId = getClassIndex(model, className);
                            
                            if (classId == r && timestamp >= t && timestamp < windowEnd) {
                                count++;
                            }
                        }
                    }
                    
                    double throughput = count / windowSize; // Jobs per time unit
                    timePoints.add(t + windowSize / 2); // Middle of window
                    tputValues.add(throughput);
                }
                
                // Convert to matrix format
                if (!timePoints.isEmpty()) {
                    Matrix tranMatrix = new Matrix(timePoints.size(), 2);
                    for (int i = 0; i < timePoints.size(); i++) {
                        tranMatrix.set(i, 0, tputValues.get(i)); // value  
                        tranMatrix.set(i, 1, timePoints.get(i));  // time
                    }
                    tputData[r] = new Matrix[]{tranMatrix};
                }
            }

        } catch (Exception e) {
            line_warning("SolverJMT.parseTransientThroughput", "Error parsing throughput transients: %s", e.getMessage());
        }

        return tputData;
    }

    /**
     * Helper class for transient event processing.
     */
    private static class TransientEvent {
        double timestamp;
        int classId;
        int delta; // +1 for arrival, -1 for departure
        
        TransientEvent(double timestamp, int classId, int delta) {
            this.timestamp = timestamp;
            this.classId = classId;
            this.delta = delta;
        }
    }
    
    /**
     * Computes empirical cumulative distribution function from data.
     * 
     * @param data Input data array
     * @return Matrix with CDF values [F, X] where F is cumulative probability, X is sorted data
     */
    private Matrix computeEmpiricalCDF(double[] data) {
        if (data.length == 0) {
            return new Matrix(2, 0);
        }
        
        // Sort the data
        java.util.Arrays.sort(data);
        
        // Remove duplicates and compute CDF
        java.util.List<Double> uniqueValues = new java.util.ArrayList<>();
        java.util.List<Double> cdfValues = new java.util.ArrayList<>();
        
        uniqueValues.add(data[0]);
        double currentValue = data[0];
        int currentCount = 1;
        
        for (int i = 1; i < data.length; i++) {
            if (data[i] != currentValue) {
                cdfValues.add((double) currentCount / data.length);
                uniqueValues.add(data[i]);
                currentValue = data[i];
                currentCount = 1;
            } else {
                currentCount++;
            }
        }
        // Add the last point
        cdfValues.add(1.0);
        
        // Convert to matrix format [F; X]
        Matrix result = new Matrix(2, uniqueValues.size());
        for (int i = 0; i < uniqueValues.size(); i++) {
            result.set(0, i, cdfValues.get(i));
            result.set(1, i, uniqueValues.get(i));
        }
        
        return result;
    }


    protected boolean hasAvgResults() {
        return hasResults();
    }

    public void jsimgView() {
        jsimgView(jmtGetPath(), this.options);
    }

    public void jsimgView(SolverOptions options) {
        jsimgView(jmtGetPath(), options);
    }

    public void jsimgView(String jmtPath, SolverOptions options) {
        if (this.enableChecks && !supports(this.model)) {
            line_error(FeatureSet.refusalId(getFeatureSet(), this.model.getUsedLangFeatures(), null), mfilename(new Object() {
            }), "This model contains features not supported by the solver.");
            return;
        }

        if (options == null) {
            options = defaultOptions();
        }

        if (options.samples == 0) {
            options.samples = 10000;
        } else if (options.samples < 5000) {
            // line_warning
            line_error(mfilename(new Object(){}), "JMT requires at least 5000 samples for each metric. Setting the samples to 5000.");
            options.samples = 5000;
        }

        // set seed and maxSamples
        this.seed = options.seed;
        RandomManager.setMasterSeed(options.seed);
        this.maxSamples = options.samples;

        NetworkStruct sn = getStruct();
        try {
            this.writeJSIM(sn);
        } catch (ParserConfigurationException e) {
            line_error(mfilename(new Object() {
            }), "XML parsing error.");
        }

        String fileName = this.getFilePath() + File.separator + this.getFileName() + ".jsim";
        if (options.verbose!=VerboseLevel.SILENT){
        java.lang.System.out.println("JMT Model: " + fileName);
        java.lang.System.out.flush();
    }

        viewModel(jmtPath, fileName, ViewMode.JSIMG, options.verbose);
    }

    public void jsimgView(String jmtPath) {
        jsimgView(jmtPath, SolverJMT.defaultOptions());
    }

    public void jsimwView(String jmtPath) {
        jsimwView(jmtPath, SolverJMT.defaultOptions());
    }

    public void jsimwView(String jmtPath, SolverOptions options) {
        if (this.enableChecks && !supports(this.model)) {
            line_error(FeatureSet.refusalId(getFeatureSet(), this.model.getUsedLangFeatures(), null), mfilename(new Object() {
            }), "This model contains features not supported by the solver.");
            return;
        }

        if (options.samples < 5000) {
            line_error(mfilename(new Object(){}), "JMT requires at least 5000 samples for each metric. Setting the samples to 5000.");
            options.samples = 5000;
        }

        this.seed = options.seed;
        RandomManager.setMasterSeed(options.seed);
        this.maxSamples = options.samples;

        NetworkStruct sn = getStruct();
        try {
            this.writeJSIM(sn);
        } catch (ParserConfigurationException e) {
            line_error(mfilename(new Object() {
            }), "XML parsing error.");
        }

        String fileName = this.getFilePath() + File.separator + this.getFileName() + ".jsim";
        //java.lang.System.out.println("JMT Model: " + fileName);

        viewModel(jmtPath, fileName, ViewMode.JSIMW, options.verbose);
    }

    public void jsimwView() throws ParserConfigurationException {
        jsimwView(jmtGetPath(), this.options);
    }

    /**
     * The per-node aggregate state matrix of a system sample path, or null when
     * the path does not carry one for this station.
     *
     * <p>sampleSysAggr returns ONE station-major (time x stations*classes) matrix;
     * a class block of it is this station's state. Reading the whole matrix as
     * station 0 and null for the rest left every other station's series at zero.
     *
     * @param path     the sampled trajectory
     * @param ist      the station index
     * @param nclasses the number of classes, the width of one station's block
     * @return the (time x class) aggregate state, or null
     */
    @SuppressWarnings("unchecked")
    private static Matrix stateOf(Ret.SampleResult path, int ist, int nclasses) {
        if (path.state instanceof List) {
            List<Matrix> states = (List<Matrix>) path.state;
            return (ist < states.size()) ? states.get(ist) : null;
        }
        if (path.state instanceof Matrix) {
            Matrix all = (Matrix) path.state;
            if (all.getNumCols() == nclasses && ist == 0) {
                return all;
            }
            if ((ist + 1) * nclasses > all.getNumCols()) {
                return null;
            }
            Matrix block = new Matrix(all.getNumRows(), nclasses);
            for (int j = 0; j < all.getNumRows(); j++) {
                for (int r = 0; r < nclasses; r++) {
                    block.set(j, r, all.get(j, ist * nclasses + r));
                }
            }
            return block;
        }
        return null;
    }

    /**
     * Previous-neighbour interpolation of one class column onto a time grid,
     * i.e. MATLAB's {@code interp1(..., 'previous')}.
     *
     * <p>{@code servers} caps the value at the server count and normalises by it,
     * which is the occupancy the utilization is read from; pass a negative value
     * (or an infinite one) to take the raw queue length, as a delay station does.
     * A grid point before the first sample has no predecessor and reads 0, which
     * is what the reference's own NaN-to-zero step leaves.
     *
     * @param t       the sample times
     * @param state   the (time x class) state matrix
     * @param r       the class column
     * @param tu      the target grid
     * @param servers the server count, or a negative value for the raw state
     * @return the interpolated series
     */
    private static double[] interpPrevious(Matrix t, Matrix state, int r, double[] tu, double servers) {
        double[] out = new double[tu.length];
        int n = t.length();
        int k = 0;
        for (int j = 0; j < tu.length; j++) {
            while (k + 1 < n && t.get(k + 1) <= tu[j]) {
                k++;
            }
            if (n == 0 || tu[j] < t.get(0) || r >= state.getNumCols() || k >= state.getNumRows()) {
                out[j] = 0;
                continue;
            }
            double v = state.get(k, r);
            if (servers >= 0 && Double.isFinite(servers) && servers > 0) {
                v = FastMath.min(v, servers) / servers;
            }
            out[j] = Double.isNaN(v) ? 0 : v;
        }
        return out;
    }

    public List<String> listValidMethods() {
        return listValidMethods(null);
    }

    /**
     * The by-name refusal checkDeclaredMethod raises for a removed JMT method.
     *
     * @param method the requested method name
     * @return the migration sentence for 'replication', otherwise ""
     */
    @Override
    protected String unsupportedMethodReason(String method) {
        return "replication".equalsIgnoreCase(method) ? REPLICATION_REMOVED : "";
    }

    public List<String> listValidMethods(Network model) {
        // The names and their order are this solver's row of the method registry
        // (doc/line-methods.json, MethodRegistry).
        return MethodRegistry.methods("JMT");
    }

    @Override
    public boolean supportsTransientAnalysis() {
        // Transient averages are available (simulation restricted to options.timespan).
        return true;
    }


    @Override
    public void runAnalyzer() throws ParserConfigurationException {
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() throws ParserConfigurationException {
        long startTime = java.lang.System.nanoTime();

        if (this.model == null)
            throw new RuntimeException("Model is not provided");
        // Refused ahead of the feature gate, whose "features not supported" prefix would misstate it.
        if (this.options != null && "replication".equalsIgnoreCase(this.options.method)) {
            line_error(ErrorId.unsupported("Method"), mfilename(new Object() {
            }), REPLICATION_REMOVED);
        }

        // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: feature gate before solving)
        if (this.enableChecks) {
            FeatureSet featUsed = this.model.getUsedLangFeatures();
            String reason = FeatureSet.supportsReason(SolverJMT.getFeatureSet(), featUsed);
            if (!reason.isEmpty()) {
                line_error(FeatureSet.refusalId(SolverJMT.getFeatureSet(), featUsed, reason), mfilename(new Object() {
                }), "This model contains features not supported by the solver. " + reason);
            }
            // LoadDependence is declared in the re-encoded form only; the vector
            // itself is checked here, where supportsModelMethod can see it.
            reason = this.supportsModelMethod(this.options == null ? "default" : this.options.method);
            if (!reason.isEmpty()) {
                line_error(unsupportedRefusalId(this.options == null ? "default" : this.options.method, reason),
                        mfilename(new Object() {
                }), "This model contains features not supported by the solver. " + reason);
            }
        }
        // The structural half of the gate, asked again here so a caller who reaches
        // the analyzer with the checks disabled still gets the gate's own sentence
        // rather than an empty result table.
        String structural = jmtMethodRefusal(this.getStruct(),
                this.options == null ? "default" : this.options.method, this.options);
        if (!structural.isEmpty()) {
            line_error(jmtStructuralRefusalId(this.getStruct(), structural), mfilename(new Object() {
            }), "This model contains features not supported by the solver. " + structural);
        }
        String v150 = jmt150Refusal(this.getStruct(),
                this.options == null ? "default" : this.options.method, this.getJmtVersion());
        if (!v150.isEmpty()) {
            line_error(jmt150RefusalId(this.getStruct(), v150), mfilename(new Object() {
            }), "This model contains features not supported by the solver. " + v150);
        }
        if (this.options == null)
            this.options = new SolverOptions(SolverType.JMT);
        // The wall-clock budget (options.timeout) is armed by runAnalyzer: JSIM is
        // handed what is left of it as -maxtime (JmtBackend.localCommand), and the
        // subprocess is killed past that plus a grace (subprocessKillSeconds). It is
        // NOT written into simulationTimeoutSeconds, which would outlive this solve.
        if (options.verbose == null) {
            options.verbose = VerboseLevel.values()[0];
        }
        // Propagate solver verbose level to global
        GlobalConstants.Verbose = options.verbose;
        jline.io.InputOutput.line_ack(options.verbose, "JMT");
        line_debug(options.verbose, String.format("JMT solver starting: method=%s, samples=%d, seed=%d",
            options.method, options.samples, options.seed));
        if (options.samples == 0) {
            options.samples = 10000;
            line_debug(options.verbose, "JMT: samples not set, defaulting to 10000");
        } else if (options.samples < 5000) {
            line_warning(mfilename(new Object() {
            }), String.format("JMT requires at least 5000 samples for each metric, the current value is %d. Starting the simulation with 5000 samples.%n", options.samples));
            options.samples = 5000;
        }
        if (options.seed == 0) {
            options.seed = RandomManager.generateRandomSeed();
        }
        this.seed = options.seed;
        RandomManager.setMasterSeed(options.seed);
        if (options.timespan == null) {
            options.timespan = new double[]{0.0, Inf};
        } else {
            this.maxSimulatedTime = options.timespan[1];
        }

        if (!this.model.hasInitState()) {
            this.model.initDefault();
        }
        this.maxSamples = options.samples;

        // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: cache hit/miss defaults before export)
        for (Node node : this.model.getNodes()) {
            if (node instanceof Cache) {
                Cache cacheNode = (Cache) node;
                if (cacheNode.getCacheServer().actualHitProb.isEmpty()) {
                    Matrix hitClass = cacheNode.getHitClass();
                    Matrix hitProb = new Matrix(1, hitClass.length());
                    Matrix missProb = new Matrix(1, hitClass.length());
                    // Compute cache size as sum of all level capacities
                    double cacheSize = cacheNode.getItemLevelCap().elementSum();
                    int numItems = cacheNode.getNumberOfItems();
                    // Initial hit probability estimate: cache_size / number_of_items
                    double defaultHitProb = Math.min(cacheSize / numItems, 1.0);
                    for (int k = 0; k < hitClass.length(); k++) {
                        if (hitClass.get(k) >= 0) {
                            hitProb.set(k, defaultHitProb);
                            missProb.set(k, 1.0 - defaultHitProb);
                        }
                    }
                    cacheNode.setResultHitProb(hitProb);
                    cacheNode.setResultMissProb(missProb);
                    // Force struct refresh since cache probabilities affect routing
                    this.model.refreshStruct(true);
                    this.sn = null; // Clear cached struct to force refresh
                }
            }
        }

        NetworkStruct sn = this.getStruct();
        String fname = "";
        String cmd = "";
        String cmdOutput = "";
        long runTime = 0;
        SolverResult solverResult = null;


        switch (options.method) {
            case "jsim":
            case "default":
                // A finite horizon under 'default' is the transient ensemble. Explicit 'jsim' stays ONE
                // run: it is what each replication's logged copy executes, so it must not recurse here.
                if ("default".equals(options.method) && options.timespan != null
                        && options.timespan.length >= 2 && Double.isFinite(options.timespan[1])) {
                    runTransientReplications(sn, startTime);
                    break;
                }
                line_debug(options.verbose, "JMT: using JSIM discrete-event simulation engine");
                jline.io.LineConsole.step("writing the JSIM model file");
                fname = this.writeJSIM(sn);
                jline.io.LineConsole.substep("model written to %s", fname);
                jline.io.LineConsole.step("running the JMT simulation engine as a subprocess");
                // Local JVM by default; a JMT REST server when options.restUrl is
                // set, and Docker only when no JVM exists and the user consents.
                boolean jmtRanRemotely = JmtBackend.runRemote("sim", fname, options.seed, options);
                cmd = JmtBackend.localCommand(this.jmtPath, "sim", fname, options.seed);

                if (options.verbose != VerboseLevel.SILENT && !jline.io.LineConsole.isActive()) {
                    // the console already reported the file it wrote
                    java.lang.System.out.println("JMT Model: " + fname);
                }
                if (options.verbose == VerboseLevel.DEBUG) {
                    java.lang.System.out.println("JMT Command: " + cmd);
                }
                if (jmtRanRemotely) {
                    cmdOutput = "";
                } else if (options.verbose == VerboseLevel.DEBUG) {
                    cmdOutput = SysUtils.system(cmd, subprocessKillSeconds());
                } else {
                    // Suppress system command output unless in DEBUG mode
                    java.io.ByteArrayOutputStream devNull = new java.io.ByteArrayOutputStream();
                    java.io.PrintStream nullStream = new java.io.PrintStream(devNull);
                    java.io.PrintStream originalOut = System.out;
                    java.io.PrintStream originalErr = System.err;

                    try {
                        System.setOut(nullStream);
                        System.setErr(nullStream);
                        cmdOutput = SysUtils.system(cmd, subprocessKillSeconds());
                    } finally {
                        System.setOut(originalOut);
                        System.setErr(originalErr);
                        nullStream.close();
                    }
                }

                this.lastCommandOutput = cmdOutput; // Store for error reporting
                // Check for timeout: the simulation was killed and no result file
                // exists, so return an empty result flagged as timed out.
                if (cmdOutput.startsWith("TIMEOUT:")) {
                    // Killed by the hard bound: no result file exists, so there is no
                    // interim answer to return.
                    cleanupTempDir();
                    throw JmtBackend.killedError("sim");
                }
                // A JSIM run that reached the end of the budget was aborted by
                // -maxtime and wrote interim results: mark the budget tripped, which
                // flagTimeout turns into result.timedOut.
                jline.util.LineTimeout.exceeded();
                if (options.verbose != VerboseLevel.SILENT && !cmdOutput.isEmpty()) {
                    java.lang.System.out.println("JMT Command output: " + cmdOutput);
                }
                runTime = java.lang.System.nanoTime() - startTime;

                jline.io.LineConsole.step("parsing the JMT result files");
                solverResult = getResults();
                solverResult.runtime = runTime / 1000000000.0;
                this.result = solverResult;
                cleanupTempDir();
                
                if (this.options.verbose != VerboseLevel.SILENT) {
                    jline.io.LineConsole.deferPrint(
                            "%s analysis [method: %s; type: %s; lang: %s; env: %s] completed in %fs.\n",
                            this.name.replaceFirst("^Solver", ""),
                            this.result.method,
                            MethodType.of(this.name, this.result.method),   // accuracy and randomness
                            "java",
                            System.getProperty("java.version"),
                            this.result.runtime
                    );
                    System.out.flush();
                }
                break;
            case "jmva":
            case "jmva.amva":
            case "jmva.mva":
            case "jmva.recal":
            case "jmva.comom":
            case "jmva.chow":
            case "jmva.bs":
            case "jmva.aql":
            case "jmva.lin":
            case "jmva.dmlin":
            case "jmva.ls":
            case "jmt.jmva":
            case "jmt.jmva.mva":
            case "jmt.jmva.amva":
            case "jmt.jmva.recal":
            case "jmt.jmva.comom":
            case "jmt.jmva.chow":
            case "jmt.jmva.bs":
            case "jmt.jmva.aql":
            case "jmt.jmva.lin":
            case "jmt.jmva.dmlin":
            case "jmt.jmva.ls":
                line_debug(options.verbose, String.format("JMT: using JMVA analytical engine, method=%s", options.method));
                fname = writeJMVA(sn, getJMVATempPath(), this.options);
                // Same backend selection as the JSIM branch; see JmtBackend.
                boolean jmvaRanRemotely = JmtBackend.runRemote("mva", fname, this.options.seed, this.options);
                cmd = JmtBackend.localCommand(this.jmtPath, "mva", fname, this.options.seed);

                if (this.options.verbose != VerboseLevel.SILENT) {
                    java.lang.System.out.println("JMT Model: " + fname);
                }
                if (this.options.verbose == VerboseLevel.DEBUG) {
                    java.lang.System.out.println("JMT Command: " + cmd);
                }
                if (jmvaRanRemotely) {
                    cmdOutput = "";
                } else if (options.verbose == VerboseLevel.DEBUG) {
                    cmdOutput = SysUtils.system(cmd, subprocessKillSeconds());
                } else {
                    // Suppress system command output unless in DEBUG mode
                    java.io.ByteArrayOutputStream devNull = new java.io.ByteArrayOutputStream();
                    java.io.PrintStream nullStream = new java.io.PrintStream(devNull);
                    java.io.PrintStream originalOut = System.out;
                    java.io.PrintStream originalErr = System.err;

                    try {
                        System.setOut(nullStream);
                        System.setErr(nullStream);
                        cmdOutput = SysUtils.system(cmd, subprocessKillSeconds());
                    } finally {
                        System.setOut(originalOut);
                        System.setErr(originalErr);
                        nullStream.close();
                    }
                }

                this.lastCommandOutput = cmdOutput; // Store for error reporting
                // Check for timeout: JMVA was killed and no result file exists,
                // so return an empty result flagged as timed out.
                if (cmdOutput.startsWith("TIMEOUT:")) {
                    // Killed by the hard bound: JMVA wrote no result file.
                    cleanupTempDir();
                    throw JmtBackend.killedError("mva");
                }
                if (options.verbose != VerboseLevel.SILENT && !cmdOutput.isEmpty()) {
                    java.lang.System.out.println("JMT Command output: " + cmdOutput);
                }
                runTime = java.lang.System.nanoTime() - startTime;

                solverResult = getResults();
                if (solverResult != null) {
                    solverResult.runtime = runTime / 1000000000.0;
                }
                
                if (this.options.verbose != VerboseLevel.SILENT && this.result != null) {
                    jline.io.LineConsole.deferPrint(
                            "%s analysis [method: %s; type: %s; lang: %s; env: %s] completed in %fs.\n",
                            this.name.replaceFirst("^Solver", ""),
                            this.result.method,
                            MethodType.of(this.name, this.result.method),   // accuracy and randomness
                            "java",
                            System.getProperty("java.version"),
                            this.result.runtime
                    );
                    System.out.flush();
                }
                sn = this.model.getStruct();
                AvgHandle TH = getAvgTputHandles();
                Matrix AN = snGetArvRFromTput(sn, solverResult.TN, TH);
                this.setAvgResults(solverResult.QN, solverResult.UN, solverResult.RN, solverResult.TN, AN, solverResult.WN, solverResult.CN, solverResult.XN, solverResult.runtime, options.method, 1);
                cleanupTempDir();
                break;
            default:
                line_warning(mfilename(new Object() {
                }), "Warning: This solver does not support the specified method. Setting to default.");
                this.options.method = "default";
                runAnalyzer();
        }
    }

    /**
     * TRANSIENT AVERAGES BY INDEPENDENT REPLICATION, the finite-horizon arm of method 'default'.
     *
     * <p>A single sample path is not the transient mean E[N](t), there being no
     * time-ergodicity at a fixed t, so options.config.replications (default 10)
     * seeded JSIM runs are sampled through sampleSysAggr and averaged onto a
     * common time grid. Replication k (1-based) runs with seed + k - 1. Port of
     * the transient ensemble of @SolverJMT/runAnalyzer.m; it replaces the removed
     * 'replication' method and the undocumented JAR-only 'closing' one.
     *
     * @param sn        the network structure
     * @param startTime the analyzer start, System.nanoTime()
     */
    private void runTransientReplications(NetworkStruct sn, long startTime) {
        int reps = jmtReplications(this.options);
        line_debug(options.verbose, String.format(
                "JMT: finite timespan, transient ensemble of %d JSIM replications", reps));
        int initSeedRep = this.options.seed;
        double[] initTimeSpanRep = this.options.timespan.clone();
        // sampleSysAggr runs to the horizon, so the window starts there
        this.options.timespan[0] = this.options.timespan[1];

        List<Ret.SampleResult> paths = new ArrayList<Ret.SampleResult>();
        double tumax = Double.POSITIVE_INFINITY;
        TreeSet<Double> grid = new TreeSet<Double>();
        for (int it = 0; it < reps; it++) {
            this.options.seed = initSeedRep + it;
            Ret.SampleResult path;
            try {
                path = this.sampleSysAggr(options.samples);
            } catch (RuntimeException e) {
                line_warning(mfilename(new Object() {
                }), "Replication %d failed (%s), skipping.", it + 1, e.getMessage());
                continue;
            }
            if (path == null || path.t == null || path.t.length() == 0) {
                line_warning(mfilename(new Object() {
                }), "Replication %d produced empty/invalid time series, skipping.", it + 1);
                continue;
            }
            paths.add(path);
            double tmax = path.t.get(path.t.length() - 1);
            for (int j = 0; j < path.t.length(); j++) {
                tmax = FastMath.max(tmax, path.t.get(j));
            }
            // the series are limited at the MINIMUM of the maxima, or
            // the state predictor would run past the constraints the
            // shortest replication established
            tumax = FastMath.min(tumax, tmax);
            for (int j = 0; j < path.t.length(); j++) {
                grid.add(path.t.get(j));
            }
        }
        this.options.seed = initSeedRep;
        this.options.timespan = initTimeSpanRep;
        this.lastReplicationsRequested = reps;
        this.lastReplicationsValid = paths.size();
        int validReplications = paths.size();
        if (validReplications == 0) {
            line_error(mfilename(new Object() {
            }), "No valid replications produced. Cannot compute transient averages.");
        }
        List<Double> tuList = new ArrayList<Double>();
        for (Double tv : grid) {
            if (tv <= tumax) {
                tuList.add(tv);
            }
        }
        int nt = tuList.size();
        double[] tu = new double[nt];
        for (int j = 0; j < nt; j++) {
            tu[j] = tuList.get(j);
        }

        int Mrep = sn.nstations;
        int Krep = sn.nclasses;
        Matrix[][] QNtRep = new Matrix[Mrep][Krep];
        Matrix[][] UNtRep = new Matrix[Mrep][Krep];
        Matrix[][] TNtRep = new Matrix[Mrep][Krep];
        for (int jst = 0; jst < Mrep; jst++) {
            double c = sn.nservers.get(jst, 0);
            boolean isSource = sn.nodetype.get((int) sn.stationToNode.get(jst)) == NodeType.Source;
            for (int r = 0; r < Krep; r++) {
                Matrix q = new Matrix(nt, 2);
                Matrix u = new Matrix(nt, 2);
                Matrix tmat = new Matrix(nt, 2);
                for (int j = 0; j < nt; j++) {
                    q.set(j, 1, tu[j]);
                    u.set(j, 1, tu[j]);
                    tmat.set(j, 1, tu[j]);
                }
                if (isSource) {
                    // no queue is logged at a Source: it holds no jobs and emits at its arrival
                    // rate, as the MATLAB reference's transient arm reports it
                    double lambda = sn.rates.get(jst, r);
                    if (Double.isFinite(lambda) && lambda > 0) {
                        for (int j = 0; j < nt; j++) {
                            tmat.set(j, 0, lambda);
                        }
                    }
                    QNtRep[jst][r] = q;
                    UNtRep[jst][r] = u;
                    TNtRep[jst][r] = tmat;
                    continue;
                }
                for (int it = 0; it < validReplications; it++) {
                    Ret.SampleResult path = paths.get(it);
                    Matrix st = stateOf(path, jst, Krep);
                    if (st == null) {
                        continue;
                    }
                    double[] qAt = interpPrevious(path.t, st, r, tu, -1);
                    double[] uAt = interpPrevious(path.t, st, r, tu, c);
                    for (int j = 0; j < nt; j++) {
                        q.set(j, 0, q.get(j, 0) + qAt[j] / validReplications);
                        u.set(j, 0, u.get(j, 0) + uAt[j] / validReplications);
                    }
                }
                // departures are read off the occupancy, as the reference
                // does: T = U * c * mu at a finite server, U * mu at a delay
                double rate = sn.rates.get(jst, r);
                double scale = Double.isFinite(c) ? c * rate : rate;
                for (int j = 0; j < nt; j++) {
                    tmat.set(j, 0, u.get(j, 0) * scale);
                }
                QNtRep[jst][r] = q;
                UNtRep[jst][r] = u;
                TNtRep[jst][r] = tmat;
            }
        }
        this.setTranAvgResults(QNtRep, UNtRep, null, TNtRep, null, null,
                (java.lang.System.nanoTime() - startTime) / 1.0e9);
        this.result.solver = getName();
        cleanupTempDir();
    }

    /**
     * Replications the last transient ensemble (runAnalyzer or getTranProbAggr) asked for.
     *
     * @return options.config.replications as resolved at that run, or 0 before any ensemble ran
     */
    public int getLastReplicationsRequested() {
        return lastReplicationsRequested;
    }

    /**
     * The rows a JSIM sample run preloads, drawn from the state priors (decision of 2026-12-06,
     * TODO "JSIM preload follows stateprior"). The rule is shared by the four codebases (MATLAB
     * setDrawnPreload in @SolverJMT/sampleSysAggr.m and sampleAggr.m, python
     * solver_jmt.jmt_preload_draw, C++ jmt::jmt_preload_draw), so they preload the same states:
     * <ul>
     * <li>stream: MT19937 seeded with the run's JSIM seed by init_genrand (seed 0 is read as
     * 5489, as MATLAB's RandStream reads it), which is commons-math3 {@code MersenneTwister(int)};
     * each u from two 32-bit outputs a, b as genrand_res53,
     * u = ((a &gt;&gt;&gt; 5) * 2^26 + (b &gt;&gt;&gt; 6)) / 2^53 (NOT its nextDouble, which is not res53);
     * the transient ensemble steps the seed per replication;</li>
     * <li>order: the stateful nodes in ascending stateful index; a node takes ONE u when its
     * prior has more than one non-zero entry, and none otherwise;</li>
     * <li>inverse CDF: the row is the first k with u * sum(prior) &lt; cumsum(prior)[k].</li>
     * </ul>
     *
     * @param priors per stateful node in stateful order, its prior (null or empty for none)
     * @param seed   the run's JSIM seed
     * @return stateful index to the drawn 0-based row, only for the nodes that drew
     */
    public static Map<Integer, Integer> preloadDraw(List<Matrix> priors, long seed) {
        Map<Integer, Integer> out = new java.util.LinkedHashMap<Integer, Integer>();
        org.apache.commons.math3.random.MersenneTwister mt =
                new org.apache.commons.math3.random.MersenneTwister((int) (seed == 0 ? 5489L : seed));
        for (int isf = 0; isf < priors.size(); isf++) {
            Matrix p = priors.get(isf);
            if (p == null || p.getNumElements() == 0) {
                continue;
            }
            int nz = 0;
            double[] c = new double[p.getNumElements()];
            double acc = 0.0;
            for (int k = 0; k < c.length; k++) {
                if (p.get(k) > 0) {
                    nz++;
                }
                acc += p.get(k);
                c[k] = acc;
            }
            if (nz <= 1) {
                continue;
            }
            double a = (double) (mt.nextInt() >>> 5);
            double b = (double) (mt.nextInt() >>> 6);
            double u = (a * 67108864.0 + b) / 9007199254740992.0;
            int row = c.length - 1;
            for (int k = 0; k < c.length; k++) {
                if (u * c[c.length - 1] < c[k]) {
                    row = k;
                    break;
                }
            }
            out.put(isf, row);
        }
        return out;
    }

    /**
     * Gives every node of a sample run's logged copy that has several candidate initial rows a
     * single one, before the copy is written: the row a prior with one non-zero entry names, or
     * the row {@link #preloadDraw} draws from a prior with more, at this solver's seed. The JSIM
     * writer then preloads it and the log parser (snGetStateAggr of the copy) starts from it.
     *
     * @param sn        this solver's model struct
     * @param modelCopy the logged copy
     */
    private void setDrawnPreload(NetworkStruct sn, Network modelCopy) {
        if (sn.stateful == null || sn.state == null) {
            return;
        }
        List<Matrix> priors = new ArrayList<Matrix>();
        for (int isf = 0; isf < sn.stateful.size(); isf++) {
            StatefulNode nd = sn.stateful.get(isf);
            Matrix s0 = sn.state.get(nd);
            Matrix prior = sn.stateprior == null ? null : sn.stateprior.get(nd);
            boolean candidates = s0 != null && s0.getNumRows() > 1 && prior != null
                    && prior.getNumElements() == s0.getNumRows();
            priors.add(candidates ? prior : null);
        }
        Map<Integer, Integer> drawn = preloadDraw(priors, this.options.seed);
        for (int isf = 0; isf < sn.stateful.size(); isf++) {
            Matrix prior = priors.get(isf);
            if (prior == null) {
                continue;
            }
            int row;
            if (drawn.containsKey(isf)) {
                row = drawn.get(isf);
            } else {
                row = 0;
                for (int k = 0; k < prior.getNumElements(); k++) {
                    if (prior.get(k) > 0) {
                        row = k;
                        break;
                    }
                }
            }
            StatefulNode nd = sn.stateful.get(isf);
            Node target = modelCopy.getNodeByName(nd.getName());
            if (target instanceof StatefulNode) {
                ((StatefulNode) target).setState(sn.state.get(nd).getRow(row));
            }
        }
    }

    /**
     * Replications of the last transient ensemble that produced a usable sample path.
     *
     * @return the number of replications averaged, or 0 before any ensemble ran
     */
    public int getLastReplicationsValid() {
        return lastReplicationsValid;
    }

    public SampleResult sampleAggr(Node node, int numEvents, boolean markActivePassive) throws IOException {
        if (GlobalConstants.DummyMode) {
            return null;
        }
        
        NetworkStruct sn = this.getStruct();
        
        if (node == null) {
            throw new RuntimeException("sampleAggr requires to specify a node.");
        }
        
        if (numEvents > 0) {
            line_warning("SolverJMT", "JMT does not allow to fix the number of events for individual nodes. The number of returned events may be inaccurate.");
        }
        
        
        try {
            // Create a temp model (following the pattern used in MATLAB)
            Network modelCopy = this.model.copy();
            modelCopy.resetNetwork();
            
            // Determine the nodes to log - match MATLAB implementation
            boolean[][] isNodeClassLogged = new boolean[modelCopy.getNumberOfNodes()][modelCopy.getNumberOfClasses()];
            // Use the node index from the copied model, not the original
            int copyInd = modelCopy.getNodeIndex(node.getName());
            if (copyInd >= 0) {
                for (int r = 0; r < modelCopy.getNumberOfClasses(); r++) {
                    isNodeClassLogged[copyInd][r] = true;
                }
            }
            
            // Apply logging to the copied model (use original routing matrix like MATLAB sn.rtorig)
            RoutingMatrix Plinked = new RoutingMatrix(modelCopy, modelCopy.getClasses(), modelCopy.getNodes());
            // Copy the original routing values from sn.rtorig, THROUGH THE COPY'S
            // OWN CLASSES. `sn` is this model's struct, so its keys are the
            // original classes while Plinked is built over modelCopy; the
            // getCdfRespT path above maps them by index for the same reason.
            // The int-indexed set() is 1-based (RoutingMatrix.checkClassIndex),
            // so getIndex()-1 rejected class 1 outright, and addConnection
            // auto-registers a class it does not hold, so handing it a foreign
            // JobClass would have grown the matrix instead of filling it.
            for (JobClass origFromClass : sn.rtorig.keySet()) {
                for (JobClass origToClass : sn.rtorig.get(origFromClass).keySet()) {
                    JobClass fromClass = modelCopy.getClasses().get(origFromClass.getIndex() - 1);
                    JobClass toClass = modelCopy.getClasses().get(origToClass.getIndex() - 1);
                    Plinked.set(fromClass, toClass, sn.rtorig.get(origFromClass).get(origToClass));
                }
            }
            boolean[] isNodeLogged = new boolean[modelCopy.getNumberOfNodes()];
            for (int i = 0; i < modelCopy.getNumberOfNodes(); i++) {
                boolean nodeLogged = false;
                for (int j = 0; j < modelCopy.getNumberOfClasses(); j++) {
                    if (isNodeClassLogged[i][j]) {
                        nodeLogged = true;
                        break;
                    }
                }
                isNodeLogged[i] = nodeLogged;
            }
            
            String logPath = SysUtils.lineTempName("jmt_sample_aggr_logs");
            modelCopy.linkAndLog(Plinked, isNodeLogged, logPath, true);
            // start from the prior's row, drawn per run when the prior has several
            setDrawnPreload(sn, modelCopy);
            
            // Force the struct to be rebuilt after linkAndLog resets it
            modelCopy.refreshStruct(false);
            
            // Simulate the model copy and retrieve log data
            // one logged JSIM run; 'default' at a finite horizon would run the transient ensemble instead
            SolverOptions sampleOptions = this.getOptions();
            if ("default".equals(sampleOptions.method)) {
                sampleOptions = sampleOptions.copy();
                sampleOptions.method = "jsim";
            }
            SolverJMT solverjmt = new SolverJMT(modelCopy, sampleOptions);
            if (numEvents > 0) {
                // JSIM cannot cap events per node, so the budget scales by nodes and classes as in MATLAB sampleAggr
                solverjmt.setMaxEvents((long) numEvents * sn.nnodes * sn.nclasses);
            } else {
                solverjmt.setMaxEvents(-1);
                numEvents = this.options.samples;
            }
            // No hard cap: the sampling run draws on the caller's armed budget, if any.
            solverjmt.getAvg(); // log data
            
            Matrix[][][] logData = parseLogs(modelCopy, isNodeLogged, MetricType.QLen);
            
            // Convert from nodes in logData to stations - match MATLAB logic
            // Get the struct that was already refreshed after linkAndLog
            NetworkStruct copySn = modelCopy.getStruct(true);
            // Get node index from both models
            int copyNodeInd = modelCopy.getNodeIndex(node.getName());
            int nodeInd = this.model.getNodeIndex(node.getName());
            
            // The copy was re-linked (linkAndLog) and its struct rebuilt just above, so
            // its node-indexed fields cover every node of the copy: the logger nodes are
            // appended after the original ones, whose indices are therefore unchanged.
            if (copyNodeInd < 0 || copyNodeInd >= copySn.nnodes) {
                throw new IOException("Node '" + node.getName() + "' is not a node of the model being sampled");
            }
            if (copySn.isstateful.get(copyNodeInd) != 1.0) {
                throw new IOException("Node '" + node.getName() + "' cannot be sampled (not a stateful node)");
            }

            Matrix t = null;
            Matrix[] nir = new Matrix[sn.nclasses];
            List<List<Object>> eventLists = new ArrayList<List<Object>>();
            for (int r = 0; r < sn.nclasses; r++) {
                eventLists.add(new ArrayList<Object>());
            }
            
            for (int r = 0; r < sn.nclasses; r++) {
                if (copyNodeInd >= logData.length || logData[copyNodeInd][r] == null || logData[copyNodeInd][r].length == 0) {
                    nir[r] = new Matrix(0, 0);
                } else {
                    if (copyNodeInd < isNodeClassLogged.length && r < isNodeClassLogged[copyNodeInd].length && isNodeClassLogged[copyNodeInd][r]) {
                        // parseTranQLen returns TWO ONE-COLUMN matrices, {time, QLen},
                        // the same per-column shape parseTranRespT uses -- NOT one
                        // two-column matrix. Reading element [0] as [t, QLen] and
                        // guarding on getNumCols() >= 2 could never pass, so t stayed
                        // null and the "no data" branch below returned a one-row
                        // all-zero trajectory: getProbAggr answered 0 on every model
                        // (measured 0 against the reference's 0.3077 on
                        // statepr_allprobs_ps) and read as a state never seen.
                        Matrix[] logColumns = logData[copyNodeInd][r];
                        Matrix timeColumn = logColumns.length > 0 ? logColumns[0] : null;
                        Matrix qlenColumn = logColumns.length > 1 ? logColumns[1] : null;
                        if (timeColumn != null && qlenColumn != null && !timeColumn.isEmpty()) {
                            // Get unique timestamps (matching MATLAB's unique behavior)
                            List<Double> timeValues = new ArrayList<Double>();
                            List<Double> qlenValues = new ArrayList<Double>();

                            // Extract time and qlen data
                            int logRows = Math.min(timeColumn.getNumRows(), qlenColumn.getNumRows());
                            for (int i = 0; i < logRows; i++) {
                                timeValues.add(timeColumn.get(i, 0));
                                qlenValues.add(qlenColumn.get(i, 0));
                            }
                            
                            // Simple unique implementation - get first occurrence of each unique timestamp
                            List<Double> uniqueTimes = new ArrayList<Double>();
                            List<Double> uniqueQLens = new ArrayList<Double>();
                            Set<Double> seen = new HashSet<Double>();
                            
                            for (int i = 0; i < timeValues.size(); i++) {
                                double time = timeValues.get(i);
                                if (!seen.contains(time)) {
                                    seen.add(time);
                                    uniqueTimes.add(time);
                                    uniqueQLens.add(qlenValues.get(i));
                                }
                            }
                            
                            if (!uniqueTimes.isEmpty()) {
                                // Convert to matrix and shift time series like MATLAB
                                // DENSE: a time series is a full column.
                                Matrix timeMatrix = Matrix.dense(uniqueTimes.size(), 1);
                                Matrix qlenMatrix = Matrix.dense(uniqueQLens.size(), 1);
                                
                                for (int i = 0; i < uniqueTimes.size(); i++) {
                                    timeMatrix.set(i, 0, uniqueTimes.get(i));
                                    qlenMatrix.set(i, 0, uniqueQLens.get(i));
                                }
                                
                                // Shift time series: t = [t(2:end); t(end)]
                                if (timeMatrix.getNumRows() > 1) {
                                    Matrix shiftedTime = Matrix.dense(timeMatrix.getNumRows(), 1);
                                    for (int i = 0; i < timeMatrix.getNumRows() - 1; i++) {
                                        shiftedTime.set(i, 0, timeMatrix.get(i + 1, 0));
                                    }
                                    shiftedTime.set(timeMatrix.getNumRows() - 1, 0, timeMatrix.get(timeMatrix.getNumRows() - 1, 0));
                                    t = shiftedTime;
                                    nir[r] = qlenMatrix;
                                }
                            }
                        }
                    }
                }
            }
            
            // Handle timespan filtering if finite
            if (t != null && Double.isFinite(this.options.timespan[1])) {
                int stopAt = -1;
                for (int i = 0; i < t.getNumRows(); i++) {
                    if (t.get(i, 0) > this.options.timespan[1]) {
                        stopAt = i;
                        break;
                    }
                }
                if (stopAt >= 1) {
                    Matrix newT = new Matrix(stopAt, 1);
                    for (int i = 0; i < stopAt; i++) {
                        newT.set(i, 0, t.get(i, 0));
                    }
                    t = newT;
                    
                    for (int r = 0; r < nir.length; r++) {
                        if (nir[r] != null && nir[r].getNumRows() > stopAt) {
                            Matrix newNir = new Matrix(stopAt, 1);
                            for (int i = 0; i < stopAt; i++) {
                                newNir.set(i, 0, nir[r].get(i, 0));
                            }
                            nir[r] = newNir;
                        }
                    }
                }
            }
            
            // Warning if insufficient events
            if (t != null && t.getNumRows() < 1 + numEvents) {
                line_warning("SolverJMT", "LINE could not estimate correctly the JMT simulation length to return the desired number of events at the specified node. Try to re-run increasing the number of events.");
            }
            
            // Create station state aggregate result
            SampleResult stationStateAggr = new SampleResult();
            stationStateAggr.nodeIndex = nodeInd;
            stationStateAggr.isAggregate = true;
            
            if (t != null) {
                // Limit to requested number of events + 1
                int maxLength = Math.min(t.getNumRows(), 1 + numEvents);
                Matrix finalT = new Matrix(maxLength, 1);
                for (int i = 0; i < maxLength; i++) {
                    finalT.set(i, 0, t.get(i, 0));
                }
                
                // Adjust time: [0; t(1:end-1)]
                Matrix adjustedT = new Matrix(maxLength, 1);
                adjustedT.set(0, 0, 0.0);
                for (int i = 1; i < maxLength; i++) {
                    adjustedT.set(i, 0, finalT.get(i - 1, 0));
                }
                stationStateAggr.t = adjustedT;
                
                // Combine class data into state matrix
                Matrix stateMatrix = new Matrix(maxLength, sn.nclasses);
                for (int r = 0; r < sn.nclasses; r++) {
                    if (nir[r] != null) {
                        int copyLength = Math.min(maxLength, nir[r].getNumRows());
                        for (int i = 0; i < copyLength; i++) {
                            stateMatrix.set(i, r, nir[r].get(i, 0));
                        }
                    }
                }
                stationStateAggr.state = stateMatrix;
            } else {
                // No data case
                stationStateAggr.t = new Matrix(1, 1);
                stationStateAggr.t.set(0, 0, 0.0);
                stationStateAggr.state = new Matrix(1, sn.nclasses);
            }
            
            // The events come from the same per-node CSV logs (parseTranEvents), as in MATLAB
            // sampleAggr: class-major, sorted on time, and cut at the last sampled epoch.
            stationStateAggr.event = traceEventMatrix(modelCopy, isNodeLogged, new int[]{copyNodeInd}, new int[]{nodeInd},
                    t != null ? stationStateAggr.t.elementMax() : Double.NEGATIVE_INFINITY, true);
            if (markActivePassive) {
                stationStateAggr.event = markActivePassive(stationStateAggr.event, stationStateAggr.t);
            }

            cleanupDir(logPath);
            return stationStateAggr;

        } catch (Exception e) {
            line_warning("SolverJMT.sampleAggr", "Error: %s", e.getMessage());
            throw new IOException("Failed to sample node state: " + e.getMessage(), e);
        }
    }

    public SampleResult sampleAggr(Node node, int numEvents) throws IOException {
        return sampleAggr(node, numEvents, false);
    }

    public SampleResult sampleAggr(Node node) throws IOException {
        line_warning("SolverJMT", "JMT does not allow to fix the number of events for individual nodes. The number of returned events may be inaccurate.");
        return sampleAggr(node, this.options.samples, false);
    }

    public SampleResult sampleSysAggr(long numEvents, boolean markActivePassive) {
        if (GlobalConstants.DummyMode) {
            return null;
        }

        try {
            NetworkStruct sn = this.getStruct();
            numEvents = numEvents - 1; // Include initialization as an event

            // Use the existing model for sampling
            Network modelCopy = this.model.copy();
            modelCopy.resetNetwork();

            // Set up logging for all non-source stations
            boolean[][] isNodeClassLogged = new boolean[modelCopy.getNumberOfNodes()][modelCopy.getNumberOfClasses()];

            for (int i = 0; i < modelCopy.getNumberOfStations(); i++) {
                int nodeIndex = this.model.getNodeIndex(modelCopy.getStationNames().get(i));
                if (sn.nodetype.get(nodeIndex) != NodeType.Source) {
                    for (int r = 0; r < modelCopy.getNumberOfClasses(); r++) {
                        isNodeClassLogged[nodeIndex][r] = true;
                    }
                }
            }

            // Set up routing and logging (use original routing matrix like MATLAB sn.rtorig)
            String logPath = SysUtils.lineTempName("jmt_sys_sample_logs");
            RoutingMatrix P = new RoutingMatrix(modelCopy, modelCopy.getClasses(), modelCopy.getNodes());
            // Copy the original routing values from sn.rtorig, through the copy's
            // own classes and by the 1-based contract of set(); see sampleAggr.
            for (JobClass origFromClass : sn.rtorig.keySet()) {
                for (JobClass origToClass : sn.rtorig.get(origFromClass).keySet()) {
                    JobClass fromClass = modelCopy.getClasses().get(origFromClass.getIndex() - 1);
                    JobClass toClass = modelCopy.getClasses().get(origToClass.getIndex() - 1);
                    P.set(fromClass, toClass, sn.rtorig.get(origFromClass).get(origToClass));
                }
            }

            // Convert boolean[][] to boolean[] for isNodeLogged
            boolean[] isNodeLogged = new boolean[modelCopy.getNumberOfNodes()];
            for (int i = 0; i < modelCopy.getNumberOfNodes(); i++) {
                boolean nodeLogged = false;
                for (int r = 0; r < modelCopy.getNumberOfClasses(); r++) {
                    if (isNodeClassLogged[i][r]) {
                        nodeLogged = true;
                        break;
                    }
                }
                isNodeLogged[i] = nodeLogged;
            }

            modelCopy.linkAndLog(P, isNodeLogged, logPath, true);
            // start from the prior's row, drawn per run when the prior has several
            setDrawnPreload(sn, modelCopy);

            // Create solver options for the copy. ONE JSIM run: 'default' at a finite horizon would
            // start the transient ensemble, which calls back here once per replication.
            SolverOptions copyOptions = this.options.copy();
            copyOptions.method = "jsim";

            // Create solver for the copy and run simulation
            SolverJMT sampleSolver = new SolverJMT(modelCopy, copyOptions);
            // JSIM cannot cap events per node, so the budget scales by nodes and classes as in MATLAB sampleSysAggr
            sampleSolver.setMaxEvents(numEvents * sn.nnodes * sn.nclasses);
            // No hard cap: the sampling run draws on the caller's armed budget, if any.
            sampleSolver.runAnalyzer(); // Generate log data

            // Process log data with efficient approach - parse all events together
            NetworkStruct sampleSn = modelCopy.getStruct();
            // Get initial state aggregation like MATLAB's sn_get_state_aggr
            java.util.Map<StatefulNode, Matrix> initialStateAggr = jline.api.sn.SnGetStateAggr.snGetStateAggr(sampleSn);
            SampleResult result = parseSystemStateFromLogs(modelCopy, isNodeLogged, sampleSn, initialStateAggr);
            if (result != null && markActivePassive) {
                result.event = markActivePassive(result.event, result.t);
            }
            // Remove the sampling log folder (kept out of getFilePath) unless the
            // user opted to keep intermediate files.
            cleanupDir(logPath);
            return result;

        } catch (Exception e) {
            line_warning("SolverJMT.sampleSysAggr", "Error: %s", e.getMessage());
            return null;
        }
    }

    /**
     * Efficiently parses system state from logs by processing all events together.
     * This approach avoids the expensive time series merging and interpolation.
     *
     * @param model The network model
     * @param isNodeLogged Array indicating which nodes are logged
     * @param sn Network structure
     * @param initialStateAggr Map of stateful node to initial state (nir matrix)
     */
    private SampleResult parseSystemStateFromLogs(Network model, boolean[] isNodeLogged, NetworkStruct sn,
                                                   java.util.Map<StatefulNode, Matrix> initialStateAggr) {
        String logPath = model.getLogPath();
        int nstations = sn.nstations;
        int nclasses = sn.nclasses;

        // Read cap, a MEMORY guard and nothing else. It scales with the sample
        // budget because a run that asked for `samples` events must be able to
        // read them back; a fixed 10000 would be reached by any run above ~1e4 samples.
        final int MAX_EVENTS_PER_FILE = Math.max(10000, this.options != null ? this.options.samples : 0);

        // THE COMMON HORIZON, and the reason the cap is not a correctness knob.
        // This trajectory is reconstructed from +1/-1 arrival and departure
        // events, so it is only valid while EVERY file still has rows: an
        // arrival whose departure was cut (or the reverse) unbalances the
        // closed population, and the answer then describes a model with a
        // different number of jobs in it. Each file that the cap TRUNCATES
        // contributes the timestamp of its last row here, and the earliest of
        // them ends the trajectory -- the same rule the MATLAB reference
        // applies as `tumax = min(max(t_i))` in sampleSysAggr.m. Do not drop it:
        // past the horizon the closed population drifts, and the state
        // probabilities go wrong by orders of magnitude with no warning.
        double horizon = Double.POSITIVE_INFINITY;

        // Collect all events from all logged stations
        java.util.List<SystemEvent> allEvents = new java.util.ArrayList<>();

        for (int ist = 0; ist < nstations; ist++) {
            int nodeIndex = (int) sn.stationToNode.get(ist);
            if (nodeIndex >= isNodeLogged.length || !isNodeLogged[nodeIndex]) continue;
            if (sn.nodetype.get(nodeIndex) == NodeType.Source) continue;

            String nodeName = model.getNodeNames().get(nodeIndex);
            String logFileArv = logPath + "/" + nodeName + "-Arv.csv";
            String logFileDep = logPath + "/" + nodeName + "-Dep.csv";

            try {
                java.io.File arvFile = new java.io.File(logFileArv);
                java.io.File depFile = new java.io.File(logFileDep);

                if (arvFile.exists() && depFile.exists()) {
                    int eventsRead = 0;
                    double lastRead = Double.NEGATIVE_INFINITY;
                    boolean truncated = false;
                    // Parse arrivals
                    try (java.io.BufferedReader br = new java.io.BufferedReader(new java.io.FileReader(arvFile))) {
                        String line;
                        br.readLine(); // Skip header
                        while ((line = br.readLine()) != null) {
                            if (eventsRead >= MAX_EVENTS_PER_FILE) {
                                truncated = true;
                                break;
                            }
                            String[] parts = line.split(";");
                            if (parts.length >= 4) {
                                double timestamp = Double.parseDouble(parts[1]);
                                String className = parts[3];
                                int classId = getClassIndex(model, className);
                                allEvents.add(new SystemEvent(timestamp, ist, classId, 1)); // +1 for arrival
                                lastRead = timestamp;
                                eventsRead++;
                            }
                        }
                    }
                    if (truncated && lastRead > Double.NEGATIVE_INFINITY) {
                        horizon = Math.min(horizon, lastRead);
                    }

                    eventsRead = 0;
                    lastRead = Double.NEGATIVE_INFINITY;
                    truncated = false;
                    // Parse departures
                    try (java.io.BufferedReader br = new java.io.BufferedReader(new java.io.FileReader(depFile))) {
                        String line;
                        br.readLine(); // Skip header
                        while ((line = br.readLine()) != null) {
                            if (eventsRead >= MAX_EVENTS_PER_FILE) {
                                truncated = true;
                                break;
                            }
                            String[] parts = line.split(";");
                            if (parts.length >= 4) {
                                double timestamp = Double.parseDouble(parts[1]);
                                String className = parts[3];
                                int classId = getClassIndex(model, className);
                                allEvents.add(new SystemEvent(timestamp, ist, classId, -1)); // -1 for departure
                                lastRead = timestamp;
                                eventsRead++;
                            }
                        }
                    }
                    if (truncated && lastRead > Double.NEGATIVE_INFINITY) {
                        horizon = Math.min(horizon, lastRead);
                    }
                }
            } catch (Exception e) {
                line_warning("SolverJMT.parseSystemStateFromLogs", "Error parsing logs for station %d: %s", ist, e.getMessage());
            }
        }

        if (allEvents.isEmpty()) {
            return null;
        }

        // Sort all events by timestamp
        allEvents.sort((a, b) -> Double.compare(a.timestamp, b.timestamp));

        // Drop everything past the earliest truncated file; see `horizon` above.
        if (!Double.isInfinite(horizon)) {
            java.util.List<SystemEvent> withinHorizon = new java.util.ArrayList<>();
            for (SystemEvent e : allEvents) {
                if (e.timestamp <= horizon) {
                    withinHorizon.add(e);
                }
            }
            allEvents = withinHorizon;
            if (allEvents.isEmpty()) {
                return null;
            }
        }

        // Track current state for all stations/classes - initialize from preload
        int[][] currentState = new int[nstations][nclasses];
        // Initialize from initial state aggregation (like MATLAB's nodePreload)
        if (initialStateAggr != null) {
            for (int ist = 0; ist < nstations; ist++) {
                int isf = (int) sn.stationToStateful.get(ist);
                StatefulNode statefulNode = sn.stateful.get(isf);
                if (statefulNode != null && initialStateAggr.containsKey(statefulNode)) {
                    Matrix nirMatrix = initialStateAggr.get(statefulNode);
                    // nirMatrix is a row vector with nclasses columns
                    for (int r = 0; r < nclasses && r < nirMatrix.length(); r++) {
                        currentState[ist][r] = (int) nirMatrix.get(r);
                    }
                }
            }
        }

        // Collect sampled states - group events by timestamp to avoid
        // intermediate invalid states when multiple events happen at same time
        java.util.List<double[]> sampledTimes = new java.util.ArrayList<>();
        java.util.List<int[][]> sampledStates = new java.util.ArrayList<>();
        // The initial state is the first sample, at t = 0, as in MATLAB sampleSysAggr (its INIT row) and Python
        if (allEvents.get(0).timestamp > 0) {
            sampledTimes.add(new double[]{0.0});
            int[][] initCopy = new int[nstations][nclasses];
            for (int i = 0; i < nstations; i++) {
                initCopy[i] = currentState[i].clone();
            }
            sampledStates.add(initCopy);
        }

        // Group events by timestamp and process each group together
        int eventIdx = 0;
        while (eventIdx < allEvents.size()) {
            double currentTimestamp = allEvents.get(eventIdx).timestamp;

            // Process all events at this timestamp
            while (eventIdx < allEvents.size() && allEvents.get(eventIdx).timestamp == currentTimestamp) {
                SystemEvent event = allEvents.get(eventIdx);
                if (event.classId >= 0 && event.classId < nclasses &&
                    event.stationIndex >= 0 && event.stationIndex < nstations) {
                    // NO CLAMP. A negative count here means the event stream is
                    // inconsistent, and pinning it to zero turned that into a
                    // plausible-looking trajectory with the wrong population in
                    // it. With the horizon above the reconstruction is exact, so
                    // the arithmetic is left to speak.
                    currentState[event.stationIndex][event.classId] += event.change;
                }
                eventIdx++;
            }

            // Sample state after processing all events at this timestamp
            sampledTimes.add(new double[]{currentTimestamp});
            int[][] stateCopy = new int[nstations][nclasses];
            for (int i = 0; i < nstations; i++) {
                stateCopy[i] = currentState[i].clone();
            }
            sampledStates.add(stateCopy);
        }

        // Convert to result matrices
        int numSamples = sampledTimes.size();
        if (numSamples == 0) {
            return null;
        }

        // DENSE: one row per sample with every column written, and the state
        // block was filled row-interleaved, the worst case for a CSC insert.
        Matrix timeMatrix = Matrix.dense(numSamples, 1);
        Matrix stateMatrix = Matrix.dense(numSamples, nstations * nclasses);

        for (int i = 0; i < numSamples; i++) {
            timeMatrix.set(i, 0, sampledTimes.get(i)[0]);
            int[][] state = sampledStates.get(i);
            for (int ist = 0; ist < nstations; ist++) {
                for (int r = 0; r < nclasses; r++) {
                    stateMatrix.set(i, ist * nclasses + r, state[ist][r]);
                }
            }
        }

        SampleResult result = new SampleResult();
        result.t = timeMatrix;
        result.state = stateMatrix;
        result.isAggregate = true;
        // Event list of MATLAB sampleSysAggr: every logged non-Source station, class by class,
        // sorted on time and not cut (that method applies no horizon to its events).
        java.util.List<Integer> eventNodes = new java.util.ArrayList<Integer>();
        for (int ist = 0; ist < nstations; ist++) {
            int nodeIndex = (int) sn.stationToNode.get(ist);
            if (nodeIndex < isNodeLogged.length && isNodeLogged[nodeIndex]
                    && sn.nodetype.get(nodeIndex) != NodeType.Source) {
                eventNodes.add(nodeIndex);
            }
        }
        int[] evNodes = new int[eventNodes.size()];
        for (int k = 0; k < evNodes.length; k++) {
            evNodes[k] = eventNodes.get(k);
        }
        result.event = traceEventMatrix(model, isNodeLogged, evNodes, evNodes, 0.0, false);

        return result;
    }

    // Helper class for system events
    private static class SystemEvent {
        double timestamp;
        int stationIndex;
        int classId;
        int change; // +1 for arrival, -1 for departure

        SystemEvent(double timestamp, int stationIndex, int classId, int change) {
            this.timestamp = timestamp;
            this.stationIndex = stationIndex;
            this.classId = classId;
            this.change = change;
        }
    }

    private Matrix mergeTimeSeries(Matrix time1, Matrix time2) {
        // Simple merge - combine unique time points and sort
        java.util.Set<Double> timeSet = new java.util.TreeSet<>();
        
        for (int i = 0; i < time1.getNumRows(); i++) {
            timeSet.add(time1.get(i, 0));
        }
        for (int i = 0; i < time2.getNumRows(); i++) {
            timeSet.add(time2.get(i, 0));
        }
        
        Matrix merged = new Matrix(timeSet.size(), 1);
        int idx = 0;
        for (Double time : timeSet) {
            merged.set(idx++, 0, time);
        }
        
        return merged;
    }
    
    private double interpolateState(Matrix timeData, Matrix stateData, int classIdx, double targetTime) {
        // Simple previous-value interpolation (step function)
        if (timeData == null || stateData == null || timeData.getNumRows() == 0) {
            return 0.0;
        }
        
        // Find the last time point <= targetTime
        int lastIdx = -1;
        for (int i = 0; i < timeData.getNumRows(); i++) {
            if (timeData.get(i, 0) <= targetTime) {
                lastIdx = i;
            } else {
                break;
            }
        }
        
        if (lastIdx >= 0 && lastIdx < stateData.getNumRows() && classIdx < stateData.getNumCols()) {
            return stateData.get(lastIdx, classIdx);
        } else {
            return 0.0;
        }
    }

    public SampleResult sampleSysAggr(long numEvents) {
        boolean markActivePassive = false;
        return sampleSysAggr(numEvents, markActivePassive);
    }

    /**
     * The int overload NetworkSolver declares, which refused outright: sampleSysAggr(options.samples)
     * bound here rather than to the long overload, so every transient replication failed.
     */
    @Override
    public SampleResult sampleSysAggr(int numEvents) {
        return sampleSysAggr((long) numEvents);
    }

    public SampleResult sampleSysAggr() {
        long numEvents = this.options.samples;
        return sampleSysAggr(numEvents);
    }

    /**
     * Empirical transient probability of the per-class aggregate states at a station.
     *
     * <p>Port of @SolverJMT/getTranProbAggr.m: options.config.replications (default
     * 10) seeded sampleSysAggr runs, replication k (1-based) at seed + k - 1, are read
     * on the union of their event times with previous-neighbour interpolation, and
     * pi_t(k,j) is the fraction of replications whose aggregate state at t(k) is row j
     * of SSnode_a. The grid runs from the latest first event to the earliest last event
     * (the transient ensemble applies the upper rule), so every row averages every
     * usable replication and sums to 1; the divisor is the usable count.
     *
     * @param node The station of interest (not a Source)
     * @return Pi_t = [t, pi_t] and SSnode_a, the observed aggregate states (sorted, one column per class)
     */
    public JMTResult.TransientProbabilityResult getTranProbAggr(Node node) {
        if (GlobalConstants.DummyMode) {
            return new JMTResult.TransientProbabilityResult();
        }

        if (node == null) {
            throw new RuntimeException("getTranProbAggr requires to specify a node.");
        }

        if (this.options.timespan == null || this.options.timespan.length < 2
                || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "getTranProbAggr in SolverJMT requires to specify a finite timespan T, e.g., SolverJMT(model, \"timespan\", new double[]{0, T}).");
        }
        NetworkStruct sn = this.getStruct();
        int nodeIdx = this.model.getNodeIndex(node);
        int ist = (int) sn.nodeToStation.get(nodeIdx);
        if (ist < 0) {
            throw new LineInputException(ErrorId.input("Argument"), "getTranProbAggr in SolverJMT requires the input node to be a station.");
        }
        if (sn.nodetype.get(nodeIdx) == NodeType.Source) {
            throw new LineInputException(ErrorId.input("Argument"), "getTranProbAggr in SolverJMT does not apply to Source nodes.");
        }
        int reps = jmtReplications(this.options);
        int nclasses = sn.nclasses;
        int initSeed = this.options.seed;
        List<Matrix> times = new ArrayList<Matrix>();
        List<Matrix> blocks = new ArrayList<Matrix>();
        double tumax = Double.POSITIVE_INFINITY;
        double tumin = Double.NEGATIVE_INFINITY;
        TreeSet<Double> grid = new TreeSet<Double>();
        try {
            for (int it = 0; it < reps; it++) {
                this.options.seed = initSeed + it;
                Ret.SampleResult path = this.sampleSysAggr();
                Matrix block = (path == null || path.t == null) ? null : stateOf(path, ist, nclasses);
                if (block == null || block.isEmpty() || path.t.length() == 0 || block.hasInfinite()) {
                    line_warning(mfilename(new Object() {
                    }), "Replication %d produced empty/invalid time series, skipping.", it + 1);
                    continue;
                }
                double tmax = Double.NEGATIVE_INFINITY;
                for (int j = 0; j < path.t.length(); j++) {
                    tmax = FastMath.max(tmax, path.t.get(j));
                    grid.add(path.t.get(j));
                }
                tumax = FastMath.min(tumax, tmax);
                // a path starts at its first logged event, so earlier grid times would miss it
                tumin = FastMath.max(tumin, path.t.get(0));
                times.add(path.t);
                blocks.add(block);
            }
        } finally {
            this.options.seed = initSeed; // restore in case of interruption
        }
        int valid = blocks.size();
        this.lastReplicationsRequested = reps;
        this.lastReplicationsValid = valid;
        if (valid == 0) {
            line_error(mfilename(new Object() {
            }), "No valid replications produced. Cannot compute transient probabilities.");
        }
        List<Double> tuList = new ArrayList<Double>();
        for (Double tv : grid) {
            if (tv >= tumin && tv <= tumax) {
                tuList.add(tv);
            }
        }
        int nT = tuList.size();

        // per replication, the aggregate state at each grid time; null before its first event
        double[][][] nodeStates = new double[valid][nT][];
        for (int it = 0; it < valid; it++) {
            Matrix tit = times.get(it);
            Matrix block = blocks.get(it);
            int n = tit.length();
            int k = 0;
            for (int j = 0; j < nT; j++) {
                double tj = tuList.get(j);
                while (k + 1 < n && tit.get(k + 1) <= tj) {
                    k++;
                }
                if (tj < tit.get(0) || k >= block.getNumRows()) {
                    continue;
                }
                double[] row = new double[nclasses];
                boolean ok = true;
                for (int r = 0; r < nclasses; r++) {
                    row[r] = r < block.getNumCols() ? block.get(k, r) : 0.0;
                    ok = ok && !Double.isNaN(row[r]);
                }
                if (ok) {
                    nodeStates[it][j] = row;
                }
            }
        }

        // the observed states, sorted lexicographically as MATLAB's unique(...,'rows')
        TreeMap<List<Double>, Integer> stateIndex = new TreeMap<List<Double>, Integer>(new Comparator<List<Double>>() {
            public int compare(List<Double> x, List<Double> y) {
                for (int r = 0; r < x.size(); r++) {
                    int c = Double.compare(x.get(r), y.get(r));
                    if (c != 0) {
                        return c;
                    }
                }
                return 0;
            }
        });
        for (int it = 0; it < valid; it++) {
            for (int j = 0; j < nT; j++) {
                if (nodeStates[it][j] != null) {
                    stateIndex.put(asList(nodeStates[it][j]), 0);
                }
            }
        }
        int nStates = stateIndex.size();
        Matrix SSnode_a = new Matrix(nStates, nclasses);
        int idx = 0;
        for (Map.Entry<List<Double>, Integer> e : stateIndex.entrySet()) {
            e.setValue(idx);
            for (int r = 0; r < nclasses; r++) {
                SSnode_a.set(idx, r, e.getKey().get(r));
            }
            idx++;
        }

        Matrix Pi_t = new Matrix(nT, 1 + nStates);
        for (int j = 0; j < nT; j++) {
            Pi_t.set(j, 0, tuList.get(j));
            for (int it = 0; it < valid; it++) {
                if (nodeStates[it][j] != null) {
                    int col = 1 + stateIndex.get(asList(nodeStates[it][j]));
                    Pi_t.set(j, col, Pi_t.get(j, col) + 1.0 / valid);
                }
            }
        }
        return new JMTResult.TransientProbabilityResult(Pi_t, SSnode_a);
    }

    private static List<Double> asList(double[] row) {
        List<Double> out = new ArrayList<Double>(row.length);
        for (double v : row) {
            out.add(v);
        }
        return out;
    }

    /**
     * Gets probability of the current system state in aggregated form.
     * Uses simulation sampling to estimate the probability.
     *
     * @return Probability of the current system state
     */
    public ProbabilityResult getProbSysAggr() {
        if (GlobalConstants.DummyMode) {
            return new ProbabilityResult(Double.NaN);
        }

        try {
            NetworkStruct sn = getStruct();

            // Get system state samples
            SampleResult tranSysStateAggr = this.sampleSysAggr();
            if (tranSysStateAggr == null || tranSysStateAggr.state == null) {
                line_warning("SolverJMT.getProbSysAggr", "Unable to extract state samples from JMT simulation. This feature requires simulation logging which may not be supported for all model types.");
                return new ProbabilityResult(0.0);
            }

            // Build time-state matrix similar to MATLAB's TSS
            int numSamples = tranSysStateAggr.t.length();
            int numStatefulNodes = (int) sn.nstateful;
            int numClasses = (int) sn.nclasses;

            // Calculate current system state in aggregated form (nir format)
            Matrix currentNir = new Matrix(numStatefulNodes, numClasses);
            for (int isf = 0; isf < numStatefulNodes; isf++) {
                int ind = (int) sn.statefulToNode.get(isf);
                StatefulNode statefulNode = sn.stateful.get(isf);
                Matrix nodeState = sn.state.get(statefulNode);
                if (nodeState != null) {
                    State.StateMarginalStatistics stats = ToMarginal.toMarginal(sn, ind, nodeState, null, null, null, null, null);
                    if (stats != null && stats.nir != null) {
                        for (int r = 0; r < numClasses; r++) {
                            currentNir.set(isf, r, stats.nir.get(0, r));
                        }
                    }
                }
            }

            // Calculate time differences (duration each state was observed)
            Matrix timeDiffs = new Matrix(numSamples, 1);
            for (int i = 0; i < numSamples - 1; i++) {
                timeDiffs.set(i, 0, tranSysStateAggr.t.get(i + 1, 0) - tranSysStateAggr.t.get(i, 0));
            }
            timeDiffs.set(numSamples - 1, 0, 0.0); // Last sample has 0 duration

            double totalTime = timeDiffs.elementSum();
            double matchingTime = 0.0;

            // state is a Matrix with rows=samples, columns=station*class combinations
            Matrix stateMatrix = (Matrix) tranSysStateAggr.state;

            // Find samples that match current system state
            for (int sample = 0; sample < numSamples; sample++) {
                boolean matches = true;

                // Check if this sample matches current state
                for (int isf = 0; isf < numStatefulNodes && matches; isf++) {
                    for (int r = 0; r < numClasses && matches; r++) {
                        double sampleValue = stateMatrix.get(sample, isf * numClasses + r);
                        double currentValue = currentNir.get(isf, r);
                        if (Math.abs(sampleValue - currentValue) > 1e-10) {
                            matches = false;
                        }
                    }
                }

                if (matches) {
                    matchingTime += timeDiffs.get(sample, 0);
                }
            }

            if (totalTime > 0) {
                double prob = matchingTime / totalTime;
                return new ProbabilityResult(prob);
            } else {
                line_warning("SolverJMT", "The state was not seen during the simulation.");
                return new ProbabilityResult(0.0);
            }

        } catch (Exception e) {
            line_warning("SolverJMT.getProbSysAggr", "Error: %s", e.getMessage());
            return new ProbabilityResult(0.0);
        }
    }

    // XML serialization methods have been moved to SaveHandlers class
    // Use getSaveHandlers().saveXxx() for all XML generation operations

    /**
     * Population of the closed chain holding class r, summed over its classes with a
     * finite population. The recurrence test of a closed-class JMT measure compares
     * analyzedSamples against this value.
     */
    private static double jmtChainPopulation(NetworkStruct sn, int r) {
        for (int c = 0; c < sn.nchains; c++) {
            if (sn.chains.get(c, r) > 0) {
                double pop = 0.0;
                for (int k = 0; k < sn.nclasses; k++) {
                    double n = sn.njobs.get(k);
                    if (sn.chains.get(c, k) > 0 && !Double.isInfinite(n) && !Double.isNaN(n)) {
                        pop += n;
                    }
                }
                return pop;
            }
        }
        return sn.njobs.get(r);
    }

    /**
     * True when class r has zero visits in its chain, so its steady-state measures
     * are exactly zero (a class only the initial state holds).
     */
    private static boolean jmtClassTransient(NetworkStruct sn, int r) {
        for (int c = 0; c < sn.nchains; c++) {
            if (sn.chains.get(c, r) > 0) {
                Matrix v = sn.visits.get(c);
                double tot = 0.0;
                for (int i = 0; i < v.getNumRows(); i++) {
                    tot += v.get(i, r);
                }
                return tot == 0.0;
            }
        }
        return false;
    }

    /**
     * True when class r has zero visits AT station ist, so an unmeasured cell there is
     * exactly zero even though the class circulates elsewhere (closed Class2 at the
     * Source of test_OQN_1). Only a class that visits the station and went unconverged
     * is NaN (matches MATLAB getResults.m unmeasuredCell, 2026-11-16). A negative ist
     * (a measure with no station) falls back to the class-level rule.
     */
    private static boolean jmtAbsentAtStation(NetworkStruct sn, int ist, int r) {
        if (ist < 0) {
            return false;
        }
        for (int c = 0; c < sn.nchains; c++) {
            if (sn.chains.get(c, r) > 0) {
                Matrix v = sn.visits.get(c);
                if (ist < v.getNumRows() && v.get(ist, r) == 0.0) {
                    return true;
                }
                return ist < v.getNumRows() && !jmtClassArrivesAtJoin(sn, c, ist, r);
            }
        }
        return false;
    }

    /**
     * False only at a Join that class r departs without ever arriving in (getResults.m).
     * A Join is the one station where visits and presence part: sn.visits counts the
     * parents it RELEASES, while the jobs it holds are the siblings that ARRIVE. When the
     * parent's class differs from the class its siblings arrive in (a class switch after
     * the Fork, fj_cs_postfork), the parent's class departs the Join without ever waiting
     * there, so its unmeasured queue measures are exactly 0. A class arrives iff a station
     * it visits routes into the Join in that class.
     */
    private static boolean jmtClassArrivesAtJoin(NetworkStruct sn, int c, int ist, int r) {
        int nd = (int) sn.stationToNode.get(ist);
        if (sn.nodetype.get(nd) != NodeType.Join) {
            return true;
        }
        int K = sn.nclasses;
        Matrix v = sn.visits.get(c);
        int jsf = (int) sn.stationToStateful.get(ist);
        for (int s = 0; s < K; s++) {
            if (!(sn.chains.get(c, s) > 0)) {
                continue;
            }
            for (int src = 0; src < v.getNumRows(); src++) {
                if (v.get(src, s) > 0 && sn.rt.get(src * K + s, jsf * K + r) > 0) {
                    return true;
                }
            }
        }
        return false;
    }

    private Matrix setValues(Matrix matrix, List<Integer> istStations, List<Integer> rList, double value) {
        for (int i : istStations) {
            for (int r : rList) {
                matrix.set(i, r, value);
            }
        }
        return matrix;
    }

    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverJMT.getFeatureSet();
        // The structural rules the default (JSIM) run refuses, so a model this answers true for is one JMT will run
        // (MATLAB SolverJMT.supports; a FIFO cache of capacity 2 used to pass here and die in the writer).
        return FeatureSet.supports(featSupported, featUsed)
                && jmtMethodRefusal(model.getStruct(), "default", null).isEmpty()
                && jmt150Refusal(model.getStruct(), "default", this.getJmtVersion()).isEmpty();
    }

    @Override
    public ErrorId unsupportedRefusalId(String method, String reason) {
        if (reason != null && jmtStructuralRefusalId(this.getStruct(), reason).equals(ErrorId.unsupported("Cache"))) {
            return ErrorId.unsupported("Cache");
        }
        if (reason != null && !reason.isEmpty()
                && reason.equals(jmt150Refusal(this.getStruct(), method, this.getJmtVersion()))) {
            return jmt150RefusalId(this.getStruct(), reason);
        }
        return super.unsupportedRefusalId(method, reason);
    }

    /**
     * SolverJMT drives TWO ENGINES, and they accept different models.
     *
     * <p>'default' and 'jsim' run the JSIM SIMULATOR (at a finite timespan
     * 'default' runs its transient ensemble), whose
     * envelope is {@link #getFeatureSet()}. The 'jmva.*' names run the JMVA
     * ANALYTICAL engine, whose envelope is {@link #getJMVAFeatureSet()}: it
     * reads a document carrying only a station type, a per-chain demand, a
     * per-chain visit count, the populations or arrival rates and a reference
     * station, so declaring the JSIM envelope for jmva was a promise the writer
     * could not keep.
     *
     * <p>Defining this is also what lets the base gate NAME the offending
     * features: with a null method feature set it falls back to the coarse
     * supports(model), which returns "Some features are not supported" without
     * saying which.
     *
     * @param method the concrete method name
     * @return the per-method FeatureSet
     */
    @Override
    public FeatureSet getMethodFeatureSet(String method) {
        if (method != null && method.toLowerCase().startsWith("jmva")) {
            FeatureSet featSupported = SolverJMT.getJMVAFeatureSet();
            if (jmvaIsClosedOnly(method)) {
                // RECAL, CoMoM, Chow, Bard-Schweitzer, AQL, Linearizer and De
                // Souza-Muntz Linearizer are closed-network algorithms: JMT
                // answers an open or a mixed model with "The selected solver
                // cannot handle open classes" and a load-dependent one with the
                // matching refusal. Exact MVA, which 'jmva' and 'jmva.mva'
                // select, serves both.
                featSupported.setFalse(new String[]{"OpenClass", "LoadDependence"});
                // the eight closed-form algorithms are single-server ones
                // (jmtMethodRefusal words it); exact MVA carries the count
                featSupported.setFalse(new String[]{"MultiServer"});
            }
            return featSupported;
        }
        return SolverJMT.getFeatureSet();
    }

    /**
     * 'default' runs JSIM: the steady-state arm, or on a finite timespan the
     * transient ensemble of JSIM runs. Both are the JSIM engine and its feature
     * set, so the gate asks about 'jsim' and names it when it refuses, and
     * findSolver reports jmt.default as running as jsim. Mirrors MATLAB
     * {@code SolverJMT.resolveMethod}.
     *
     * @param options the solver options
     * @return the concrete method
     */
    @Override
    public String resolveMethod(SolverOptions options) {
        String method = options == null ? "default" : options.method;
        return "default".equalsIgnoreCase(method) ? "jsim" : method;
    }

    /**
     * Structural gate for the one feature JMT admits in a RE-ENCODED form only.
     * Limited load dependence has no representation of its own in either JMT
     * document: saveNumberOfServers turns it into a server count and the JMVA
     * writer into the matching &lt;ldstation&gt;, so alpha(n) = min(n,c) with an
     * integer c is written exactly and any other scaling would be solved at a
     * service rate JMT never saw.
     *
     * @param method the concrete method name
     * @return an empty string when supported, otherwise the reason
     */
    @Override
    public String supportsModelMethod(String method) {
        NetworkStruct sn = this.getStruct();
        // The same predicate the JMVA writer and runAnalyzer ask, so
        // this gate and those runs cannot answer differently.
        String structural = jmtMethodRefusal(sn, method, this.options);
        if (!structural.isEmpty()) {
            return structural;
        }
        // JMT >= 1.5.0 runs a different code path (jmt150Refusal); releases
        // before it are unaffected because the predicate is empty for them.
        String v150 = jmt150Refusal(sn, method, this.getJmtVersion());
        if (!v150.isEmpty()) {
            return v150;
        }
        if (sn.lldscaling != null && !sn.lldscaling.isEmpty()) {
            int nrows = FastMath.min(sn.nstations, sn.lldscaling.getNumRows());
            for (int i = 0; i < nrows; i++) {
                double c = 0.0;
                for (int j = 0; j < sn.lldscaling.getNumCols(); j++) {
                    c = FastMath.max(c, sn.lldscaling.get(i, j));
                }
                if (c == 1.0) {
                    continue;
                }
                boolean ok = c >= 1.0 && c == FastMath.floor(c);
                for (int j = 0; ok && j < sn.lldscaling.getNumCols(); j++) {
                    ok = FastMath.abs(sn.lldscaling.get(i, j) - FastMath.min(j + 1, c))
                            <= GlobalConstants.Zero;
                }
                if (!ok) {
                    return "Station " + (i + 1) + " uses a load-dependent scaling that is not the "
                            + "multiserver encoding alpha(n) = min(n,c): JMT has no representation "
                            + "for it, since both the JSIM and the JMVA writer carry the scaling as "
                            + "a server count, and the model would be solved at the nominal service "
                            + "rate. Use SolverCTMC, SolverNC, SolverMVA or SolverSSA, which read "
                            + "sn.lldscaling directly.";
                }
            }
        }
        return super.supportsModelMethod(method);
    }

    /**
     * Simulation-based methods (default, jsim) return stochastic
     * estimates. The analytical JMVA methods do not, except for the
     * sampling-based variants (e.g. jmva.ls).
     *
     * @param method the method name to classify
     * @return true if the method returns stochastic estimates
     */
    @Override
    public boolean isStochasticMethod(String method) {
        if (method == null || method.isEmpty()) {
            return true; // default resolves to jsim simulation
        }
        String[] tokens = method.toLowerCase().split("[./]");
        boolean isJmva = false;
        for (String tok : tokens) {
            if (tok.equals("jmva")) {
                isJmva = true;
                break;
            }
        }
        if (isJmva) {
            for (String tok : tokens) {
                if (tok.equals("ls") || tok.equals("mci") || tok.equals("imci") || tok.equals("sampling")) {
                    return true;
                }
            }
            return false;
        }
        return true;
    }

    /**
     * Check if any class at the given node index has retrial configured.
     */
    private boolean hasRetrialAtStation(NetworkStruct sn, int nodeIdx) {
        if (sn.retrialType == null) return false;
        int stationIdx = (int) sn.nodeToStation.get(nodeIdx);
        if (stationIdx < 0 || stationIdx >= sn.stations.size()) return false;
        Station station = sn.stations.get(stationIdx);
        if (!sn.retrialType.containsKey(station)) return false;
        Map<JobClass, ProcessType> classMap = sn.retrialType.get(station);
        if (classMap == null) return false;
        for (ProcessType pt : classMap.values()) {
            if (pt != null && pt != ProcessType.DISABLED) return true;
        }
        return false;
    }

    /*
     * Writes the model to a JSIM file and returns the path to the file.
     * The file is written to the directory specified by the logPath attribute of the model.
     * The file name is the name of the model.
     * The file is written in the JSIM format.
     * @return the path to the JSIM file
     */
    public String writeJSIM(NetworkStruct sn, String outputFileName) throws ParserConfigurationException {
        jline.io.QN2JSIMG.refuseRoundRobin(sn);
        // Update SaveHandlers with the current network structure
        getSaveHandlers().updateNetworkStruct(sn);
        
        ElementDocumentPair xml = getSaveHandlers().saveXMLHeader(this.model.getLogPath());
        xml = getSaveHandlers().saveClasses(xml);
        int numOfClasses = sn.nclasses;
        int numOfNodes = sn.nnodes;

        for (int i = 0; i < numOfNodes; i++) {
            Node currentNode = this.model.getNodes().get(i);
            Element node = xml.simDoc.createElement("node");
            node.setAttribute("name", currentNode.getName());
            // Ahead of the sections, as SIMmodeldefinition.xsd sequences <node>: the due dates an
            // EDD or EDF buffer is ordered by. A no-op at every other station.
            getSaveHandlers().saveClassSoftDeadlines(xml.simDoc, node, i);
            List<Section> nodeSections = Arrays.asList(currentNode.getInput(), currentNode.getServer(), currentNode.getOutput());
            for (int j = 0; j < nodeSections.size(); j++) {
                Element xml_section = xml.simDoc.createElement("section");
                Section currentSection = nodeSections.get(j);
                // For Logger nodes, we need to include Generic sections too
                boolean isLogger = currentNode instanceof Logger;
                if (currentSection != null && (isLogger || !currentSection.getClassName().startsWith("Generic "))) {
                    xml_section.setAttribute("className", currentSection.getClassName());

                    // Override className for preemptive strategies - JMT requires PreemptiveServer
                    if (currentSection.getClassName().equals("Server") && currentNode instanceof jline.lang.nodes.Queue) {
                        jline.lang.nodes.Queue queue = (jline.lang.nodes.Queue) currentNode;
                        SchedStrategy sched = queue.getSchedStrategy();
                        if (jmtIsPreemptiveServerSched(sched)) {
                            // EDF and not EDD: EDFStrategy implements PreemptiveStrategy, so JMT's
                            // Queue.process casts the server to PreemptiveServer and a plain Server aborts.
                            xml_section.setAttribute("className", "PreemptiveServer");
                        }
                    }

                    DocumentSectionPair simXML = new DocumentSectionPair(xml.simDoc, xml_section);
                    switch (currentSection.getClassName()) {
                        case "Buffer":
                            simXML.section.setAttribute("className", "Queue"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveBufferCapacity(simXML, i);
                            simXML = getSaveHandlers().saveDropStrategy(simXML, i);
                            // see _kb/12-interfaces-and-docs.md (Wrappers: JAR subprocess-bridge notes: retrial vs impatience Queue constructors)
                            if (hasRetrialAtStation(sn, i)) {
                                simXML = getSaveHandlers().saveRetrialDistributions(simXML, i);
                                simXML = getSaveHandlers().saveGetStrategy(simXML, i);
                                simXML = getSaveHandlers().savePutStrategy(simXML, i);
                            } else {
                                simXML = getSaveHandlers().saveGetStrategy(simXML, i);
                                simXML = getSaveHandlers().savePutStrategy(simXML, i);
                                simXML = getSaveHandlers().saveImpatience(simXML, i);
                            }
                            break;
                        case "Server":
                        case "jline.Server":
                            simXML = getSaveHandlers().saveNumberOfServers(simXML, i);
                            simXML = getSaveHandlers().saveServerVisits(simXML);
                            simXML = getSaveHandlers().saveServiceStrategy(simXML, i);
                            simXML = getSaveHandlers().saveDelayOffStrategy(simXML, i);
                            // Job parallelism and heterogeneous pools. SimLoader picks the
                            // Server constructor by the positional types of the parameters,
                            // so these must follow the service strategies as one block.
                            simXML = getSaveHandlers().saveHeterogeneousServerConfig(simXML, i);
                            break;
                        case "PreemptiveServer":
                            simXML = getSaveHandlers().saveNumberOfServers(simXML, i);
                            simXML = getSaveHandlers().saveServerVisits(simXML);
                            simXML = getSaveHandlers().saveServiceStrategy(simXML, i);
                            simXML = getSaveHandlers().saveDelayOffStrategy(simXML, i);
                            break;
                        case "PollingServer":
                            simXML = getSaveHandlers().setPollingServerClassName(simXML, i);
                            simXML = getSaveHandlers().saveNumberOfServers(simXML, i);
                            simXML = getSaveHandlers().saveServerVisits(simXML);
                            simXML = getSaveHandlers().saveServiceStrategy(simXML, i);
                            simXML = getSaveHandlers().saveSwitchoverStrategy(simXML, i);
                            break;
                        case "SharedServer":
                            simXML.section.setAttribute("className", "PSServer"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveNumberOfServers(simXML, i);
                            simXML = getSaveHandlers().saveServerVisits(simXML);
                            simXML = getSaveHandlers().saveServiceStrategy(simXML, i);
                            simXML = getSaveHandlers().saveDelayOffStrategy(simXML, i);
                            simXML = getSaveHandlers().savePreemptiveStrategy(simXML, i);
                            simXML = getSaveHandlers().savePreemptiveWeights(simXML, i);
                            break;
                        case "InfiniteServer":
                        case "jline.InfiniteServer":
                            simXML.section.setAttribute("className", "Delay"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveServiceStrategy(simXML, i);
                            break;
                        case "RandomSource":
                        case "jline.RandomSource":
                            simXML = getSaveHandlers().saveArrivalStrategy(simXML, i);
                            break;
                        case "Dispatcher":
                        case "jline.Dispatcher":
                        case "ClassSwitchDispatcher":
                            simXML.section.setAttribute("className", "Router"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveRoutingStrategy(simXML, i);
                            break;
                        case "StatelessClassSwitcher":
                        case "jline.StatelessClassSwitcher":
                            simXML.section.setAttribute("className", "ClassSwitch"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveClassSwitchStrategy(simXML, i);
                            break;
                        case "Cache":
                            simXML.section.setAttribute("className", "Cache"); // overwrite with JMT class name
                            //System.out.println("simXML: " + simXML + "; i:" + i);
                            simXML = getSaveHandlers().saveCacheStrategy(simXML, i);
                            break;
                        case "LogTunnel":
                            simXML = getSaveHandlers().saveLogTunnel(simXML, i);
                            break;
                        case "Joiner":
                            simXML.section.setAttribute("className", "Join"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveJoinStrategy(simXML, i);
                            break;
                        case "Forker":
                            simXML.section.setAttribute("className", "Fork"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveForkStrategy(simXML, i);
                            break;
                        case "Storage":
                            simXML.section.setAttribute("className", "Storage"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveTotalCapacity(simXML, i);
                            simXML = getSaveHandlers().savePlaceCapacities(simXML, i);
                            simXML = getSaveHandlers().saveDropRule(simXML, i);
                            simXML = getSaveHandlers().saveGetStrategy(simXML);
                            simXML = getSaveHandlers().savePutStrategies(simXML, i);
                            break;
                        case "Enabling":
                            simXML.section.setAttribute("className", "Enabling"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveEnablingConditions(simXML, i);
                            simXML = getSaveHandlers().saveInhibitingConditions(simXML, i);
                            break;
                        case "Firing":
                            simXML.section.setAttribute("className", "Firing"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveFiringOutcomes(simXML, i);
                            break;
                        case "Timing":
                            simXML.section.setAttribute("className", "Timing"); // overwrite with JMT class name
                            simXML = getSaveHandlers().saveModeNames(simXML, i);
                            simXML = getSaveHandlers().saveNumbersOfServers(simXML, i);
                            simXML = getSaveHandlers().saveTimingStrategies(simXML, i);
                            simXML = getSaveHandlers().saveFiringPriorities(simXML, i);
                            simXML = getSaveHandlers().saveFiringWeights(simXML, i);
                            break;
                        case "Generic Input":
                            // For Logger nodes, create a Queue section for the input
                            if (currentNode instanceof Logger) {
                                simXML.section.setAttribute("className", "Queue");
                                simXML = getSaveHandlers().saveBufferCapacity(simXML, i);
                                simXML = getSaveHandlers().saveDropStrategy(simXML, i);
                                if (hasRetrialAtStation(sn, i)) {
                                    simXML = getSaveHandlers().saveRetrialDistributions(simXML, i);
                                    simXML = getSaveHandlers().saveGetStrategy(simXML, i);
                                    simXML = getSaveHandlers().savePutStrategy(simXML, i);
                                } else {
                                    simXML = getSaveHandlers().saveGetStrategy(simXML, i);
                                    simXML = getSaveHandlers().savePutStrategy(simXML, i);
                                    simXML = getSaveHandlers().saveImpatience(simXML, i);
                                }
                            }
                            break;
                        case "Generic Output":
                            // For Logger nodes, output section is handled by Router section below
                            if (currentNode instanceof Logger) {
                                continue; // Skip adding this section, Router will be added separately
                            }
                            break;
                    }
                    node.appendChild(simXML.section);
                }
            }
            
            // Special handling for Logger nodes - they need Router sections even with Generic Output
            if (currentNode instanceof Logger) {
                Element routerSection = xml.simDoc.createElement("section");
                routerSection.setAttribute("className", "Router");
                DocumentSectionPair routerXML = new DocumentSectionPair(xml.simDoc, routerSection);
                routerXML = getSaveHandlers().saveRoutingStrategy(routerXML, i);
                node.appendChild(routerXML.section);
            }
            
            xml.simElem.appendChild(node);
        }
        xml = getSaveHandlers().saveMetrics(xml);
        xml = getSaveHandlers().saveLinks(xml);
        xml = getSaveHandlers().saveRegions(xml);

        boolean hasReferenceNodes = false;
        Element preloadNode = xml.simDoc.createElement("preload");
        Map<StatefulNode, Matrix> s0 = sn.state;
        int numOfStations = sn.nstations;

        for (int i = 0; i < numOfStations; i++) {
            boolean isReferenceNode = false;
            int nodeIndex = (int) sn.stationToNode.get(i);
            int isf = (int) sn.stationToStateful.get(i);
            Element stationPopulationsNode = null;

            if (sn.nodetype.get(nodeIndex) != NodeType.Source && sn.nodetype.get(nodeIndex) != NodeType.Join) {
                StatefulNode sfNode = this.model.getStatefulNodes().get(isf);
                Matrix row = jline.io.QN2JSIMG.preloadRow(sn, nodeIndex, s0.get(sfNode),
                        sn.stateprior == null ? null : sn.stateprior.get(sfNode));
                State.StateMarginalStatistics sms = ToMarginal.toMarginal(sn, nodeIndex, row, null, null, null, null, null);
                stationPopulationsNode = xml.simDoc.createElement("stationPopulations");
                stationPopulationsNode.setAttribute("stationName", sn.nodenames.get(nodeIndex));

                for (int r = 0; r < numOfClasses; r++) {
                    Element classPopulationNode = xml.simDoc.createElement("classPopulation");

                    if (Double.isInfinite(sn.njobs.get(r)) || sn.njobs.get(r) == Integer.MAX_VALUE) {
                        isReferenceNode = true;
                        classPopulationNode.setAttribute("population", String.valueOf(Math.round(sms.nir.get(0, r))));
                        classPopulationNode.setAttribute("refClass", sn.classnames.get(r));
                        stationPopulationsNode.appendChild(classPopulationNode);
                    } else {
                        isReferenceNode = true;
                        classPopulationNode.setAttribute("population", String.valueOf(Math.round(sms.nir.get(0, r))));
                        classPopulationNode.setAttribute("refClass", sn.classnames.get(r));
                        stationPopulationsNode.appendChild(classPopulationNode);
                    }
                }
            }

            if (isReferenceNode) {
                preloadNode.appendChild(stationPopulationsNode);
            }
            hasReferenceNodes = hasReferenceNodes || isReferenceNode;
        }

        if (hasReferenceNodes) {
            xml.simElem.appendChild(preloadNode);
        }
        try {
            InputOutput.writeXML(outputFileName, xml.simDoc);
        } catch (Exception e) {
            e.printStackTrace();
            try {
                InputOutput.writeXML(outputFileName, xml.simDoc);
            } catch (Exception retryException) {
                retryException.printStackTrace();
            }
        }
        return outputFileName;
    }

    public String writeJSIM(NetworkStruct sn) throws ParserConfigurationException {
        String outputFileName = getJSIMTempPath();
        return writeJSIM(sn, outputFileName);
    }

    /**
     * Writes queueing network model to JMT JSIMG format.
     * Delegates to the standalone QN2JSIMG class in the io package.
     * @param sn the network structure
     * @return the path to the JSIM file
     * @throws ParserConfigurationException if XML parsing fails
     */
    public String QN2JSIMG(NetworkStruct sn, String outputFileName) throws ParserConfigurationException {
        return jline.io.QN2JSIMG.writeJSIM(this.model, sn, outputFileName, getSaveHandlers());
    }

    /**
     * Writes queueing network model to JMT JSIMG format.
     * Delegates to the standalone QN2JSIMG class in the io package.
     * @param sn the network structure
     * @return the path to the JSIM file
     * @throws ParserConfigurationException if XML parsing fails
     */
    public String QN2JSIMG(NetworkStruct sn) throws ParserConfigurationException {
        return jline.io.QN2JSIMG.writeJSIM(this.model, sn, null, getSaveHandlers());
    }


    public enum ViewMode {
        JSIMW,
        JSIMG
    }
    
    public static class EventInfo {
        public int node;
        public int jobclass;
        public double t;
    }
}

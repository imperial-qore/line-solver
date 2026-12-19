/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes;

import jline.solvers.MethodRegistry;

import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.io.LineException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.io.M2M;
import jline.lang.FeatureSet;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.lang.constant.NodeType;
import jline.lang.nodes.Cache;
import jline.lang.nodeparam.CacheNodeParam;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.LayeredNetworkElement;
import jline.lang.layered.LayeredNetworkStruct;
import jline.solvers.AvgHandle;
import jline.solvers.LayeredNetworkAvgTable;
import jline.solvers.NetworkAvgCacheTable;
import jline.solvers.NetworkSolver;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;
import jline.streaming.Collector;
import jline.streaming.StreamingOptions;
import jline.io.Ret.ProbabilityResult;
import jline.io.Ret.DistributionResult;
import jline.lang.nodes.StatefulNode;
import jline.lang.reward.RewardFunction;

import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import jline.io.LDESResultIO;
import jline.io.LineModelIO;

import javax.xml.parsers.ParserConfigurationException;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.net.HttpURLConnection;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.LinkedHashMap;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;

import static jline.api.sn.SnGetArvRFromTput.snGetArvRFromTput;
import static jline.io.InputOutput.line_debug;
import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;
import static jline.solvers.ldes.analyzers.Solver_ldes_analyzer.solver_ldes_analyzer;
import static jline.solvers.ldes.analyzers.Solver_ldes_analyzer_parallel.solver_ldes_analyzer_parallel;
import static jline.solvers.ldes.analyzers.Solver_ldes_ln_analyzer.solver_ldes_ln_analyzer;

/**
 * @brief LDES solver using SSJ library.
 *
 * @details SolverLDES implements a discrete-event simulation solver that uses the SSJ
 * (Stochastic Simulation in Java) library to analyze queueing networks and
 * stochastic Petri nets.
 *
 * @section des_features Supported Features
 * The authoritative list of what LDES simulates (node types, scheduling and
 * routing strategies, distributions and processes, class types, and the
 * advanced features such as load and global dependence, finite capacity,
 * server parallelism, breakdowns, caches and stochastic Petri nets) is
 * {@link #getFeatureSet()} for a Network and {@link #getLNFeatureSet()} for a
 * LayeredNetwork; the comments there say how each entry is served and what is
 * refused. {@link #supports(Network)} checks a model against that set. This
 * header deliberately does not copy the list, which would lag the feature set.
 *
 * The same engine is driven from the command line by {@code jline.cli.LdesCLI}
 * ({@code ldes.jar}), which reads a JSON model and writes the
 * {@code ldes-result} document; the MATLAB and native Python SolverLDES are
 * clients of that CLI, and the native C++ engine ({@code common/ldes}) answers
 * to the same arguments.
 *
 * @section des_lqn LayeredNetwork (LQN) Support
 * LDES simulates LayeredNetwork models directly from the LayeredNetworkStruct
 * (hosts, tasks, entries, activities, sync/async/forwarding calls, seq/AND/OR
 * precedences, two-phase entries). It also supports layered cache-queueing
 * models: a CacheTask holds a segmented cache of ItemEntry items with a
 * replacement policy (RR/FIFO/SFIFO/LRU/HLRU/CLIMB/QLRU); a read is a
 * synchronous or asynchronous call to an ItemEntry whose bound activity carries
 * a POST_CACHE precedence. On each read the simulator draws an item from the
 * item popularity distribution, tests it against the live cache content and
 * updates the content per the replacement policy, then routes the request to the
 * hit or the miss continuation activity. Hits/misses are exact sample-path
 * events, in contrast to the characteristic-time approximation used by the
 * analytic LN(MVA)/LN(NC) cache decomposition.
 *
 * getTranAvg() on a LayeredNetwork (2026-12-14) simulates [0, timespan[1]] from
 * the empty start state and stores per-element series on the LNLDESResult
 * (t, QLNt, ULNt, TLNt: rows are time points, columns the LQN element index of
 * QLN), averaged over LDESOptions.replications independent paths when R >= 2.
 *
 * Replication is materialised rather than pooled: a processor or task declared
 * with replication r is simulated as r copies, each holding its own threads,
 * its own queue, its own processor share and its own cache content, since r
 * separate queues cannot absorb what one queue of r times the capacity can. A
 * call reaches the fan-out block of the callee's copies -- an unset fan-out
 * being the smallest one consistent with repl(caller)*fanout =
 * repl(callee)*fanin -- and takes one member of that block, which is the rule
 * LQN2QN materialisation applies. A replicated reference task is r separate
 * populations of its multiplicity. Every reported measure is the TOTAL over the
 * copies, so throughput stays conserved across a call and a task's utilization
 * remains its throughput times its mean demand.
 *
 * @section des_analysis Analysis Modes
 * - **Steady-state**: Long-run average performance metrics (default)
 * - **Transient**: Time-varying metrics over specified time horizon
 *
 * @section des_warmstart Warm Start
 * Passing an auxiliary solver to the constructor, e.g.
 * {@code new SolverLDES(model, new SolverMVA(model))}, or calling
 * {@link #initFromSolver(NetworkSolver)}, warm-starts the simulation from that
 * solver's steady-state solution: SolverCTMC yields the mode of the exact
 * aggregate stationary distribution, any other solver a rounded mean
 * queue-length placement conserving the closed populations. The placement is
 * applied as the model initial state (Network.initFromMarginal), which LDES
 * starts from like every other state-driven solver, and the transient filter
 * is disabled, removing the initialization bias (see
 * jline.examples.java.advanced.LDESWarmStartExample). A job-level initial
 * state, which also keeps each job's residual work, is set with
 * {@link #initFromJobs(Matrix)} and read back with {@link #getFinalJobs()}.
 *
 * @section des_metrics Output Metrics
 * - Queue length (QN): Average number of jobs at each station
 * - Utilization (UN): Fraction of time servers are busy
 * - Response time (RN): Average time from arrival to departure
 * - Throughput (TN): Average job completion rate
 * - Arrival rate (AN): Average job arrival rate
 *
 * @section des_example Example Usage
 * @code{.java}
 * Network model = new Network("M/M/1");
 * Source source = new Source(model, "Source");
 * Queue queue = new Queue(model, "Queue", SchedStrategy.FCFS);
 * Sink sink = new Sink(model, "Sink");
 *
 * OpenClass jobClass = new OpenClass(model, "Jobs");
 * source.setArrival(jobClass, Exp.fitMean(1.0));
 * queue.setService(jobClass, Exp.fitMean(0.5));
 *
 * model.link(Network.serialRouting(source, queue, sink));
 *
 * SolverLDES solver = new SolverLDES(model, "seed", 12345, "samples", 100000);
 * SolverResult result = solver.getAvg();
 * @endcode
 *
 * @see LDESResult Result container for LDES metrics
 * @see LDESOptions Configuration options for LDES solver
 * @see NetworkSolver Base class for network solvers
 * @since 1.0
 * @author QORE Lab, Imperial College London
 */
public class SolverLDES extends NetworkSolver {

    /** LayeredNetwork model (non-null if solving LQN) */
    private LayeredNetwork lnModel;

    /** LayeredNetwork structure (populated if solving LQN) */
    private LayeredNetworkStruct lsn;

    /** Streaming collector for pushing metrics via OTLP */
    private Collector stream;

    /** Thread pool for parallel replication execution */
    public ExecutorService threadPool;

    /** Number of parallel threads for replication execution */
    private int numThreads;

    /**
     * Constructs a SolverLDES with the given model using default options.
     *
     * @param model the queueing network model to solve
     */
    public SolverLDES(Network model) {
        this(model, new LDESOptions());
        this.result = new LDESResult();
    }

    /**
     * Constructs a SolverLDES with the given LayeredNetwork model using default options.
     *
     * @param model the layered queueing network model to solve
     */
    public SolverLDES(LayeredNetwork model) {
        this(model, new LDESOptions());
    }

    /**
     * Constructs a SolverLDES with the given LayeredNetwork model and variable arguments.
     *
     * @param model the layered queueing network model to solve
     * @param args variable arguments for solver options
     */
    public SolverLDES(LayeredNetwork model, Object... args) {
        super(null, "SolverLDES");
        this.lnModel = model;
        this.lsn = model.getStruct(true);
        this.setOptions(Solver.parseOptions(new LDESOptions(), args));
        this.result = new LNLDESResult();
    }

    /**
     * Constructs a SolverLDES with the given LayeredNetwork model and options.
     *
     * @param model the layered queueing network model to solve
     * @param options solver configuration options
     */
    public SolverLDES(LayeredNetwork model, SolverOptions options) {
        super(null, "SolverLDES", options);
        this.lnModel = model;
        this.lsn = model.getStruct(true);
        this.result = new LNLDESResult();
    }

    /**
     * Constructs a SolverLDES with the given model and variable arguments.
     *
     * @param model the queueing network model to solve
     * @param args variable arguments for solver options
     */
    public SolverLDES(Network model, Object... args) {
        super(model, "SolverLDES");
        this.setOptions(Solver.parseOptions(new LDESOptions(), args));
        this.result = new LDESResult();
    }

    /**
     * Constructs a SolverLDES with the given model and method.
     *
     * @param model the queueing network model to solve
     * @param method the solution method to use
     */
    public SolverLDES(Network model, String method) {
        super(model, "SolverLDES", new LDESOptions().method(method));
        this.result = new LDESResult();
    }

    /**
     * Constructs a SolverLDES with the given model and options.
     *
     * @param model the queueing network model to solve
     * @param options solver configuration options
     */
    public SolverLDES(Network model, SolverOptions options) {
        super(model, "SolverLDES", options);
        this.result = new LDESResult();
    }

    /**
     * Load a JMT model file (.jsimg/.jsim/.jsimw/.jmva) and simulate with LDES.
     *
     * @param filename path to the JMT model file
     */
    public SolverLDES(String filename) {
        this(new M2M().JMT2LINE(filename));
    }

    /**
     * Load a JMT model file (.jsimg/.jsim/.jsimw/.jmva) and simulate with LDES,
     * accepting variable option arguments (e.g., "seed", 23000, "samples", 50000).
     *
     * @param filename path to the JMT model file
     * @param args variable arguments for solver options
     */
    public SolverLDES(String filename, Object... args) {
        this(new M2M().JMT2LINE(filename), args);
    }

    /**
     * Constructs a SolverLDES that warm-starts the simulation from the steady-state
     * distribution computed by another solver. The auxiliary solver is used to find the
     * stationary distribution of the model; the resulting distribution decides the
     * initial state of the simulation (see {@link #initFromSolver(NetworkSolver)}).
     *
     * @param model the queueing network model to solve
     * @param initSolver auxiliary solver used to compute the steady-state distribution
     * @param args variable arguments for solver options
     */
    public SolverLDES(Network model, NetworkSolver initSolver, Object... args) {
        this(model, args);
        this.initFromSolver(initSolver);
    }

    /**
     * Warm-start the simulation from the steady-state solution of an auxiliary solver.
     *
     * If the auxiliary solver is a {@link SolverCTMC}, the exact stationary distribution
     * over the aggregate state space is computed and the initial state is set to the
     * mode of that distribution (the most probable aggregate state). For any other
     * network solver, the steady-state mean queue lengths are used instead and rounded
     * to an integer placement that conserves each closed-class population.
     *
     * The placement is applied as the model initial state via initFromMarginal, as
     * for every other state-driven solver, and LDES starts the run from it. Note that
     * this modifies the initial state of the model object shared with any other
     * solver instance.
     *
     * Since the simulation starts (approximately) in steady state, the transient
     * removal filter is disabled (tranfilter = "fixed" with warmupfrac = 0), so every
     * simulated sample contributes to the estimators.
     *
     * @param initSolver auxiliary solver used to compute the steady-state distribution
     * @return this solver, for chaining
     */
    @Override
    public SolverLDES initFromSolver(NetworkSolver initSolver) {
        super.initFromSolver(initSolver);
        if (this.options instanceof LDESOptions) {
            LDESOptions ldesOptions = (LDESOptions) this.options;
            ldesOptions.tranfilter = "fixed";
            ldesOptions.warmupfrac = 0.0;
        }
        return this;
    }

    /**
     * Start the simulation from a job-level initial state.
     *
     * <p>{@code jobs} has one row per job, {@code [station, class, remaining, elapsed,
     * qage, sage, order, id]}, with 0-based station and class indexes. {@code remaining}
     * is the service work the job still owes (-1 draws a fresh service time, -2 the
     * residual given the attained service {@code elapsed}); {@code qage} and {@code sage}
     * are the times already spent at the station and in the system; {@code order} ranks
     * the jobs of a station, the first ones taking the servers; and {@code id} is an
     * optional tag (-1 untagged). The layout is the one {@link #getFinalJobs()} returns,
     * so a run can be continued exactly where an earlier one stopped:
     * {@code s2.initFromJobs(s1.getFinalJobs())}.
     *
     * <p>Unlike {@code Network.initFromMarginal}, which restores counts only and so
     * restarts every job with a fresh service, this keeps each job's residual work. It is
     * LDES-specific, so it is held by the solver ({@code options.init_jobs}) rather than
     * by the model, takes precedence over the model initial state and over
     * {@code options.init_sol}, and enables {@code options.track_jobs}. Supported at FCFS
     * queues, the PS family and Delays.
     *
     * @param jobs one row per job, at least the first seven columns
     * @return this solver, for chaining
     */
    public SolverLDES initFromJobs(Matrix jobs) {
        if (jobs == null || jobs.isEmpty() || jobs.getNumCols() < 7) {
            throw new IllegalArgumentException("initFromJobs needs one row per job with the columns "
                    + "[station, class, remaining, elapsed, qage, sage, order, id], id optional.");
        }
        this.options.init_jobs = jobs.copy();
        this.options.track_jobs = true;
        this.result = new LDESResult();
        return this;
    }

    /**
     * The jobs present at the end of the run, in the layout of {@link #initFromJobs(Matrix)},
     * so passing the result back restarts each job with its residual service work.
     *
     * <p>Runs the analyzer with {@code options.track_jobs} when the current result carries
     * no job state. A transient run ({@code options.timespan}) is read at its horizon.
     * The departures of the tagged jobs are returned by {@link #getJobDepartures()}.
     *
     * @return one row {@code [station, class, remaining, elapsed, qage, sage, order, id]} per job
     */
    public Matrix getFinalJobs() {
        return trackedJobResult().finalJobs;
    }

    /**
     * One row {@code [id, station, class, time]} per departure of a tagged
     * {@link #initFromJobs(Matrix)} job from the station it was placed at.
     *
     * @return the departures of the tagged jobs, empty when none was tagged
     */
    public Matrix getJobDepartures() {
        return trackedJobResult().jobDepartures;
    }

    private LDESResult trackedJobResult() {
        if (!(this.result instanceof LDESResult) || ((LDESResult) this.result).finalJobs == null) {
            this.options.track_jobs = true;
            try {
                this.runAnalyzer();
            } catch (IllegalAccessException | ParserConfigurationException | IOException e) {
                throw new RuntimeException("SolverLDES: the run for the job-level state failed", e);
            }
        }
        LDESResult r = (LDESResult) this.result;
        if (r.finalJobs == null) {
            throw new RuntimeException("SolverLDES: the LDES engine returned no job-level state.");
        }
        return r;
    }

    /**
     * Turn an absolute warmup sample count into the fraction the engine takes.
     *
     * <p>{@code options.config.warmup} is a count of samples to discard, which
     * is how a user thinks about a warmup, while the engine only accepts a
     * fraction of the run. The conversion happens here rather than at parse
     * time because the count and the sample budget may be supplied in either
     * order. Setting a count switches the transient filter to "fixed": leaving
     * it on the adaptive MSER-5 default would ignore the fraction entirely and
     * the requested warmup would silently have no effect.</p>
     */
    private static void resolveWarmupCount(LDESOptions o) {
        if (o.config == null || o.config.warmup == null) {
            return;
        }
        double count = o.config.warmup.doubleValue();
        if (count < 0) {
            line_error(mfilename(new Object() {
            }), String.format("Warmup sample count must not be negative (got %g).", count));
        }
        if (o.samples <= 0) {
            line_error(mfilename(new Object() {
            }), "A warmup sample count needs a positive 'samples' budget to be a fraction of.");
        }
        if (count >= o.samples) {
            line_error(mfilename(new Object() {
            }), String.format("Warmup of %g samples discards the whole run of %g samples.",
                    count, (double) o.samples));
        }
        o.tranfilter = "fixed";
        o.warmupfrac = count / o.samples;
        o.config.warmup = null;   // applied; a second call must not re-apply it
    }

    // =====================================================
    // Thread Pool Management for Parallel Replications
    // =====================================================

    /**
     * Returns the thread pool for parallel replication execution.
     *
     * @return the thread pool
     */
    public ExecutorService getThreadPool() {
        return threadPool;
    }

    /**
     * Returns the number of threads for parallel execution.
     *
     * @return the number of threads
     */
    public int getNumThreads() {
        return numThreads;
    }

    /**
     * Sets the parallelism level for replication execution.
     *
     * @param numThreads number of parallel threads
     */
    public void setNumThreads(int numThreads) {
        this.numThreads = numThreads;
    }

    /**
     * Returns the feature set supported by the LDES solver.
     * Supports multiclass Jackson queueing networks with FCFS queues.
     *
     * @return the feature set supported by the LDES solver
     */
    public static FeatureSet getFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Sink", "Source",
                "Queue", "Delay",
                "Fork", "Join", "Forker", "Joiner",  // Fork-Join node support
                "JoinPartial", // quorum join: fires at the k-th sibling, stragglers discarded on arrival
                // Variable forking levels: the engine reads fanOutLink/fanOutProb/fanOutDist
                // (Solver_ssj.isVariableFork) and draws the degree at the fork epoch, per
                // destination, per class and per forked job; the C++ engine does the same
                // through fan_out_link/_prob/_dist.
                "ForkFanoutVector", "ForkFanoutRandom", "ForkBranchProbability",
                "Place", "Transition",  // Stochastic Petri Net support
                "QueueingPlace",  // Queueing place (QPN embedded queue): FCFS/LCFS/SIRO/INF, renewal service
                "Linkage", "Enabling", "Inhibiting", "Timing", "Firing", "Storage",  // Petri net section support
                "Logger", "LogTunnel",  // Logger node support
                "Cache", "CacheClassSwitcher", "CacheRetrieval",  // Cache node support with hit/miss class switching
                "CacheItemSize",  // per-item storage costs with per-list cost caps, simulated as the RR-C(m) swap-rejection rule
                "ReplacementStrategy_LRU", "ReplacementStrategy_FIFO", "ReplacementStrategy_RR", "ReplacementStrategy_SFIFO",  // Cache replacement strategies
                "ReplacementStrategy_HLRU", "ReplacementStrategy_CLIMB", "ReplacementStrategy_QLRU",
                "Buffer",  // Finite buffer capacity support
                "Region",  // Finite capacity region support
                "Exp", "Erlang", "HyperExp", "PH", "APH", "Coxian", "Cox2", "MAP", "DMAP", "MMAP", "BMAP", "MMPP2", "ME", "RAP", "Immediate", "Disabled", "Replayer", "Trace",  // Trace is an alias of Replayer
                "MPH",   // Marked PH: the RENEWAL marked family, D0 = S and D1k = s_k*alpha.
                         // It lowers to the same M3A cell as an MMAP, so the marked sampler
                         // and the mark->class routing at a Source serve it unchanged.
                "Det", "Uniform", "Gamma", "Pareto", "Weibull", "Lognormal", "LogLogistic", "MassAtOrigin",  // Additional continuous distributions
                "Geometric",  // Lattice-valued interarrival/service time on {1,2,...} (Geo/Geo/1 and slotted models)
                "Bernoulli", "Binomial", "Poisson",  // Counting distributions; their zero atom becomes an immediate interval (continuous mode only)
                "DiscreteUniform",  // Lattice-valued on {min..max}: sampled through SSJ's
                                    // UniformIntDist inverse, with the bounds recovered from
                                    // the (mean, SCV) pair sn.proc carries
                "NHPP",  // Piecewise-constant-intensity non-homogeneous Poisson process
                "NNPP",  // Nonstationary non-Poisson arrivals: Lewis-Shedler thinning (C = 1)
                         // or SCIATA (C != 1) of an EPTMP or piecewise-linear intensity.
                         // ARRIVAL only: the engine refuses it as a service process.
                "MAPt",  // Time-inhomogeneous MAP: the piecewise-constant (D0,D1) schedule
                         // is simulated exactly by carrying the phase across a breakpoint and
                         // resampling the clock there. Serves both as an ARRIVAL process and
                         // as a SERVICE process; as service the phase also carries across
                         // successive services, so the stream is correlated as well as
                         // non-stationary, and the same runtime restriction as PHt applies.
                "MMAPt", // Time-inhomogeneous MARKED MAP: MAPt and MMAP crossed. Same schedule
                         // walk as MAPt with its arrival arm split across the mark blocks, at
                         // no extra draw, so a K = 1 MMAPt reproduces the MAPt with the same
                         // matrices sample path for sample path. At a Source the mark selects
                         // the class of the arriving job; as SERVICE the mark is discarded and
                         // the same restriction as MAPt applies.
                "MPHt",  // Time-inhomogeneous MARKED phase-type, stored lowered to MMAPt form
                         // segment by segment (D0 = S, D1k = s_k*alpha), so one walk serves
                         // both exactly as one MAPt walk serves MAPt and PHt.
                "BMMAPt",// Batch MARKED time-inhomogeneous MAP: the same schedule walk again,
                         // with the arrival arm split across (mark, batch) blocks accumulated
                         // destination-major then mark-minor then batch-minor, so neither label
                         // costs a draw and a B = 1 BMMAPt reproduces the MMAPt sample path for
                         // sample path. At a Source one epoch releases a batch of jobs that all
                         // carry the mark's class; as SERVICE it is a bulk server (BMSP)
                         // completing a batch per firing with the mark discarded, so it inherits
                         // BOTH the BMAP single-server/single-class/FCFS restriction and the
                         // MAPt service-start-epoch one.
                "PHt",   // Time-inhomogeneous phase-type service, sampled by walking the phase
                         // process from the SERVICE START epoch. Exact only where service runs
                         // continuously at unit rate, so processor sharing, preemption, load
                         // dependence and heterogeneous servers are rejected at runtime by
                         // Solver_ssj.assertMatrixScheduleServiceSupported (which guards MAPt
                         // service too): a matrix schedule has no operational-time transform
                         // to fall back on.
                "Server", "JobSink", "RandomSource",
                "InfiniteServer", "SharedServer", "ServiceTunnel", "DelayStation",  // internal station-section markers
                "SchedStrategy_FCFS", "SchedStrategy_INF",
                "SchedStrategy_HOL",  // Priority scheduling (FCFS with priorities)
                "SchedStrategy_FCFSPRIO",  // FCFS with priorities (non-preemptive), handled via priorityComparator
                "SchedStrategy_PS",   // Processor Sharing
                "SchedStrategy_DPS",  // Discriminatory Processor Sharing
                "SchedStrategy_GPS",  // Generalized Processor Sharing
                "SchedStrategy_PSPRIO",   // PS with priorities
                "SchedStrategy_DPSPRIO",  // DPS with priorities
                "SchedStrategy_GPSPRIO",  // GPS with priorities
                "SchedStrategy_LCFS",     // Last Come First Served (non-preemptive)
                "SchedStrategy_LCFSPR",   // LCFS Preemptive Resume
                "SchedStrategy_LCFSPI",   // LCFS Preemptive Independent
                "SchedStrategy_LCFSPRIO",     // LCFS with priorities (non-preemptive)
                "SchedStrategy_LCFSPRPRIO",   // LCFSPR with priorities
                "SchedStrategy_LCFSPIPRIO",   // LCFSPI with priorities
                "SchedStrategy_SIRO",
                "SchedStrategy_SJF",  // Shortest Job First
                "SchedStrategy_LJF",  // Longest Job First
                "SchedStrategy_LEPT",
                "SchedStrategy_SEPT",
                "SchedStrategy_SRPT",  // Shortest Remaining Processing Time (preemptive)
                "SchedStrategy_SRPTPRIO",  // SRPT with priorities
                "SchedStrategy_PSJF",  // Preemptive Shortest Job First
                "SchedStrategy_FB",  // Feedback / Least Attained Service
                "SchedStrategy_LRPT",  // Longest Remaining Processing Time
                "SchedStrategy_FSP",  // Fair Sojourn Protocol (virtual PS finish time ranking)
                "SchedStrategy_EDD",  // Earliest Due Date (non-preemptive, deadline ordering)
                "SchedStrategy_EDF",  // Earliest Deadline First (preemptive-resume by deadline)
                "SchedStrategy_SETF",  // Shortest Elapsed Time First (attained-service ordering)
                "SchedStrategy_FCFSPR",    // FCFS Preemptive Resume
                "SchedStrategy_FCFSPI",    // FCFS Preemptive Independent
                "SchedStrategy_FCFSPRPRIO",   // FCFSPR with priorities
                "SchedStrategy_FCFSPIPRIO",   // FCFSPI with priorities
                "SchedStrategy_LPS",       // Limited Processor Sharing
                "SchedStrategy_EXT",
                "SchedStrategy_POLLING",  // Polling scheduling (GATED, EXHAUSTIVE, KLIMITED, DECREMENTING, GLIMITED)
                "PollingTable", "PollingOrder", "PollingTimer", // polling table, load-dependent order, visit timers
                "SchedStrategy_PAS",      // Pass-and-swap (order-independent) queue
                "SchedStrategy_OI",       // Order-independent queue (PAS specialization, empty swap graph)
                "SchedStrategy_RR",       // Round robin with a finite quantum (Haverkort 6.4), Det quantum included
                "Router", "Dispatcher",  // Router node support (Dispatcher is the internal router section)
                "ClassSwitch", "StatelessClassSwitcher",  // Class switching node support
                "RoutingStrategy_PROB", "RoutingStrategy_RAND",
                "RoutingStrategy_RROBIN", "RoutingStrategy_WRROBIN",
                "RoutingStrategy_JSQ",  // Join Shortest Queue routing
                "RoutingStrategy_SQ",  // Power of K Choices routing
                "RoutingStrategy_SDR",  // Krzesinski (1987) product-form state-dependent routing
                "OpenClass",
                "ClosedClass",
                "SelfLoopingClass",
                "OpenSignal",           // G-network signal class in open networks
                "ClosedSignal",         // G-network signal class in closed networks
                "SignalType_NEGATIVE",
                "SignalType_REPLY",
                "SignalType_CATASTROPHE",
                "BatchArrival",          // Engine reads sn.arrivalbatch (Geo^X and other batch arrival streams)
                "SignalBatchRemoval",    // Engine reads sn.signalremdist
                "SignalRemovalPolicy",   // Engine reads sn.signalrempolicy
                "LoadDependence",  // Load-dependent service rates
                "ClassDependence", // Class-dependent service rate handles (setLimitedClassDependence)
                "JointDependence", // Joint-dependent (non-product-form) service rate handles (setJointDependence)
                // Network.setGlobalDependence: phi(n) is read at the FULL population, so
                // it couples the stations. The engine caches phi and re-times every
                // completion in flight at the event boundary after the population moves
                // (Solver_ssj flushGdRetiming), which is exact for memoryless service and
                // the same approximation as load/class dependence otherwise.
                "GlobalDependence",
                // Queue.setServerParallelism: a class-r job seizes n servers at once and
                // holds them for the whole of its service, so the station runs at most
                // floor(c/n) of them and reports n occupied servers per job.
                "ServerParallelism",
                "SetupDelayOff",   // Engine simulates the SETUP/DELAYOFF server states
                "Balking",         // Engine reads sn.balkingStrategy / balkingThresholds
                "Reneging",        // Engine collects renegingRate / avgRenegingWaitTime
                "Retrial",         // Engine collects retrialDropped and successful retries
                // Queue.addServerType: the engine keeps one pool per server type
                // (Solver_ssj numServerTypes / serverTypeOrder), assigns each job
                // an assignedServerType from the pools compatible with its class
                // and serves it at that pool's own rate, so the pools are an
                // exact sample-path feature rather than a flattened nservers.
                // NOT declared by the C++ engine, which has no pool support.
                "HeteroServers",
                "Breakdown",       // Queue.setBreakdown: the server alternates up/down on the
                                   // sn.breakdownMu / repairMu clocks, a job in service holds its
                                   // residual work across the outage (preemptive resume), and
                                   // sn.downServiceRates runs the server at a degraded speed
                                   // instead of stopping it. Rejected at runtime with slotted mode
                                   // and with time-inhomogeneous service (MAPt/PHt/NHPP), whose
                                   // residual is not expressible as a wall-clock delay.
                // c-server stations (sn.nservers) and finite buffers with their
                // drop rule (sn.cap/classcap, the "Buffer" marker above) are
                // simulated directly by both engines
                "MultiServer", "FiniteCapacity"
        });
        return featSupported;
    }

    /**
     * Returns the network structure for this solver.
     *
     * @return the network structure
     */
    public NetworkStruct getStruct() {
        return this.model.getStruct(true);
    }

    /**
     * Performs a transient analysis of the model using discrete event simulation.
     * The simulation is run for the time horizon specified in options.timespan.
     * If options.timespan is not specified, it defaults to [0, 30/min_rate].
     * The number of replications is determined by LDESOptions.replications.
     */
    public void getTranAvg() {
        // A LAYEREDNETWORK (2026-12-14) is simulated over [0, timespan[1]] by the layered
        // engine from its own initial state (empty, every reference user thinking), and
        // the series land on the LNLDESResult: result.t, QLNt, ULNt and TLNt, one ROW per
        // time point and one COLUMN per LQN element in the index space of QLN, ULNt raw
        // like ULN (busy servers, undivided by the host multiplicity). LDESOptions.
        // replications >= 2 averages that many independent paths bucket by bucket (with
        // half-widths in QLNtCI/ULNtCI/TLNtCI). See LNLDESResult.
        if (this.lnModel != null) {
            if (this.options.timespan == null || this.options.timespan.length < 2
                    || !Double.isFinite(this.options.timespan[1])) {
                this.options.timespan = new double[]{0.0, defaultLayeredHorizon(this.lsn)};
            }
            try {
                runAnalyzer();
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e),
                        "LDES LN transient analysis failed: " + e.getMessage(), e);
            }
            return;
        }
        // Ensure sn is initialized
        this.sn = this.model.getStruct(true);

        // Default timespan if not set or infinite
        if (this.options.timespan == null || Double.isInfinite(this.options.timespan[1])) {
            double minRate = Double.MAX_VALUE;
            // Check service rates and arrival rates
            for (int i = 0; i < this.sn.rates.length(); i++) {
                double r = this.sn.rates.get(i);
                if (r > 0 && r < minRate) {
                    minRate = r;
                }
            }
            if (minRate == Double.MAX_VALUE) {
                minRate = 1.0;
            }
            this.options.timespan = new double[]{0.0, 30.0 / minRate};
        }

        try {
            runAnalyzer();
        } catch (Exception e) {
            throw new RuntimeException("Transient analysis failed.", e);
        }
    }

    /**
     * The default transient horizon of a layered model, the Network rule 30/min rate
     * read on the layered means: 30 times the largest mean think time, host demand,
     * activity think time or open interarrival time (30 when none is positive).
     */
    private static double defaultLayeredHorizon(LayeredNetworkStruct lsn) {
        double maxMean = 0.0;
        java.util.List<java.util.Map<Integer, Double>> means = new java.util.ArrayList<java.util.Map<Integer, Double>>();
        means.add(lsn.think_mean);
        means.add(lsn.hostdem_mean);
        means.add(lsn.actthink_mean);
        means.add(lsn.arrival_mean);
        for (java.util.Map<Integer, Double> m : means) {
            if (m == null) {
                continue;
            }
            for (Double v : m.values()) {
                if (v != null && Double.isFinite(v) && v > maxMean) {
                    maxMean = v;
                }
            }
        }
        return 30.0 * (maxMean > 0 ? maxMean : 1.0);
    }

    /**
     * Computes and returns average station metrics at steady-state.
     * For LayeredNetwork models, this delegates to the LN-specific analyzer.
     *
     * @return solver result containing average metrics
     */
    @Override
    public SolverResult getAvg() {
        // For LayeredNetwork models, use dedicated LN analyzer
        if (this.lnModel != null) {
            try {
                runAnalyzer();
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e), "LDES LN analysis failed: " + e.getMessage(), e);
            }
            return this.result;
        }
        // For Network models, use parent implementation
        SolverResult res = super.getAvg();
        rescaleResidenceTimeCI();
        return res;
    }

    /**
     * Response times as the simulator measured them, before {@link #getAvg()}
     * derives WN from them and caps unstable open stations. Kept so the WN
     * half-width can be scaled by the same WN/RN ratio the native engine uses.
     */
    private Matrix measuredRNForWNCI = null;

    /**
     * WN is RN*V/Vref (then flow-balanced at state-dependent routers), so its
     * confidence half-width scales by the same factor: WNCI = RNCI*WN/RN, read
     * against the MEASURED RN, before the instability cap turns it into Inf.
     * Where that ratio is undefined (RN zero or non-finite, WN non-finite) the
     * half-width stays RNCI. Mirrors cpp/src/cli/ldes_cli.cpp, which forms the
     * same ratio before ldes_cap_unstable_open_stations.
     */
    private void rescaleResidenceTimeCI() {
        if (!(this.result instanceof LDESResult)) {
            return;
        }
        LDESResult r = (LDESResult) this.result;
        Matrix RNCI = r.RNCI;
        Matrix WN = r.WN;
        Matrix RN = measuredRNForWNCI;
        if (RNCI == null || RNCI.isEmpty() || WN == null || WN.isEmpty() || RN == null || RN.isEmpty()) {
            return;
        }
        Matrix WNCI = new Matrix(RNCI.getNumRows(), RNCI.getNumCols());
        for (int i = 0; i < RNCI.getNumRows(); i++) {
            for (int k = 0; k < RNCI.getNumCols(); k++) {
                double ci = RNCI.get(i, k);
                double rn = (i < RN.getNumRows() && k < RN.getNumCols()) ? RN.get(i, k) : Double.NaN;
                double wn = (i < WN.getNumRows() && k < WN.getNumCols()) ? WN.get(i, k) : Double.NaN;
                if (rn > 0 && Double.isFinite(rn) && Double.isFinite(wn)) {
                    WNCI.set(i, k, ci * (wn / rn));
                } else {
                    WNCI.set(i, k, ci);
                }
            }
        }
        r.WNCI = WNCI;
    }

    /**
     * Returns the list of valid solution methods for LDES.
     *
     * @return list of valid method names
     */
    public List<String> listValidMethods() {
        return listValidMethods(null);
    }

    /**
     * Returns the list of valid solution methods for LDES.
     *
     * @param model the network model (unused, for interface compatibility)
     * @return list of valid method names
     */
    public List<String> listValidMethods(Network model) {
        // The names and their order are this solver's row of the method registry
        // (doc/line-methods.json, MethodRegistry).
        return MethodRegistry.methods("LDES");
    }

    /**
     * Simulates the model on a remote LDES REST server instead of in this JVM.
     *
     * The exchange is the same pair of documents the command line uses: the
     * model is serialized with {@link LineModelIO} and POSTed to
     * &lt;restUrl&gt;/api/v1/solve, and the ldes-result document that comes back is
     * read with {@link LDESResultIO}. The network struct is not part of that
     * document, so the local one is attached to the result.
     *
     * @param restUrl base URL of the server, e.g. "http://localhost:29203"
     * @param ldesOptions the LDES options, or null if only base options are set
     * @return the deserialized simulation result
     * @throws IOException if the model cannot be serialized or the server fails
     */
    private LDESResult solveRemote(String restUrl, LDESOptions ldesOptions) throws IOException {
        String url = restUrl.replaceAll("/+$", "");
        if (!url.matches(".*/api/v\\d+/solve$")) {
            url = url + "/api/v1/solve";
        }

        java.nio.file.Path work = java.nio.file.Files.createTempDirectory("jline_ldes_rest_");
        try {
            jline.io.LineConsole.step("serializing the model to JSON for the LDES engine");
            java.nio.file.Path modelPath = work.resolve("model.json");
            LineModelIO.save(this.model, modelPath.toString());
            String modelText = new String(java.nio.file.Files.readAllBytes(modelPath),
                    java.nio.charset.StandardCharsets.UTF_8);

            JsonObject modelNode = new JsonObject();
            modelNode.addProperty("content", modelText);
            modelNode.addProperty("base64", false);
            JsonArray flagNode = new JsonArray();
            for (String flag : buildRemoteFlags(ldesOptions)) {
                flagNode.add(flag);
            }
            JsonObject request = new JsonObject();
            request.add("model", modelNode);
            request.add("flags", flagNode);

            line_debug(options.verbose, "LDES REST: POST " + url + " " + flagNode);
            int readTimeout = remoteTimeoutMillis();
            JsonObject response;
            try {
                response = postJson(url, request.toString(), readTimeout);
            } catch (java.net.SocketTimeoutException e) {
                if (jline.util.LineTimeout.exceeded()) {
                    throw new jline.io.LineNumericalException(ErrorId.numerical("Timeout"),
                            "The LDES REST request exceeded the wall-clock budget without a result.", e);
                }
                throw new jline.io.LineExternalException(ErrorId.external("LDES"),
                        "LDES REST connection timed out: " + e.getMessage(), e);
            } catch (IOException e) {
                throw new jline.io.LineExternalException(ErrorId.external("LDES"),
                        "LDES REST request failed: " + e.getMessage(), e);
            }

            String status = response.has("status") ? response.get("status").getAsString() : "";
            if (!"ok".equals(status) || !response.has("result")) {
                String message = response.has("message") ? response.get("message").getAsString()
                        : "unspecified error";
                String stderr = response.has("stderr") ? response.get("stderr").getAsString() : "";
                ErrorId id = response.has("errorId") && !response.get("errorId").isJsonNull()
                        ? ErrorId.parse(response.get("errorId").getAsString()) : ErrorId.external("LDES");
                throw LineException.create(id, "LDES REST solve failed: " + message
                        + (stderr.isEmpty() ? "" : (" Engine stderr: " + stderr.trim())), null);
            }

            jline.io.LineConsole.step("parsing the LDES result document");
            java.nio.file.Path resultPath = work.resolve("result.json");
            java.nio.file.Files.write(resultPath,
                    response.get("result").toString().getBytes(java.nio.charset.StandardCharsets.UTF_8));
            LDESResult result = LDESResultIO.load(resultPath.toString());
            // The result document carries metrics only; the struct stays local.
            result.sn = this.sn;
            if (result.fj != null) {
                result.fj = result.fj.bindTo(this.sn); // forkJoin rows are keyed by node name
            }
            return result;
        } finally {
            deleteRecursively(work);
        }
    }

    /**
     * Maps the solver options onto the LDES long-form flags that follow
     * "solve &lt;model&gt; -o &lt;result&gt;" on the command line. The REST server accepts
     * the same tokens, so the remote and local runs are configured identically.
     *
     * @param o the LDES options, or null if only base options are set
     * @return the flag tokens, in command-line order
     */
    private List<String> buildRemoteFlags(LDESOptions o) {
        List<String> flags = new ArrayList<String>();
        flags.add("--samples");
        flags.add(String.valueOf(options.samples));
        // Always emitted: the CLI default is a random seed, so omitting it would
        // make the remote run irreproducible against the local one.
        flags.add("--seed");
        flags.add(String.valueOf(options.seed));
        if (options.method != null && !"default".equals(options.method)) {
            flags.add("--method");
            flags.add(options.method);
        }
        // Cooperative wall-clock budget: the engine is handed what is LEFT of the
        // armed budget (options.timeout, or a caller's), never the whole budget
        // again, and an explicit maxTime only ever tightens it. At least 1 ms: a
        // zero --maxtime is read as "no limit" by the engine.
        double maxTime = jline.util.LineTimeout.remaining();
        if (o != null && !Double.isInfinite(o.maxTime) && o.maxTime > 0) {
            maxTime = Math.min(maxTime, o.maxTime);
        }
        if (!Double.isInfinite(maxTime)) {
            flags.add("--maxtime");
            flags.add(String.valueOf(Math.max(maxTime, 1e-3)));
        }
        if (o == null) {
            return flags;
        }
        if (o.cnvgon) {
            flags.add("--cnvgon");
            flags.add("--cnvgtol");
            flags.add(String.valueOf(o.cnvgtol));
        }
        resolveWarmupCount(o);   // idempotent: clears config.warmup once applied
        if (!"mser5".equals(o.tranfilter)) {
            flags.add("--tranfilter");
            flags.add(o.tranfilter);
        }
        if (o.warmupfrac != LDESOptions.DEFAULT_WARMUP_FRAC) {
            flags.add("--warmupfrac");
            flags.add(String.valueOf(o.warmupfrac));
        }
        if (o.tranobs != LDESOptions.DEFAULT_TRAN_OBS) {
            flags.add("--tranobs");
            flags.add(String.valueOf(o.tranobs));
        }
        if (!"obm".equals(o.cimethod)) {
            flags.add("--cimethod");
            flags.add(o.cimethod);
        }
        if (jline.solvers.SlottedRequest.ldesSlotted(o)) {
            flags.add("--slotted");
            double slotLength = jline.solvers.SlottedRequest.ldesSlotLength(o);
            if (slotLength != LDESOptions.DEFAULT_SLOT_LENGTH) {
                flags.add("--slotlength");
                flags.add(String.valueOf(slotLength));
            }
        }
        if (o.replications > 1) {
            flags.add("--replications");
            flags.add(String.valueOf(o.replications));
            flags.add("--numthreads");
            flags.add(String.valueOf(o.numThreads));
        }
        if (o.samplePathEvents > 0) {
            flags.add("--sample-path");
            flags.add(String.valueOf(o.samplePathEvents));
        }
        if (o.maxSimEvents > 0) {
            flags.add("--maxevents");
            flags.add(String.valueOf(o.maxSimEvents));
        }
        return flags;
    }

    /**
     * Socket read timeout for a remote solve: the REMAINING wall-clock budget
     * (the server stops the engine itself at --maxtime) plus a 30 s grace for it
     * to serialize its result. Without a budget there is no deadline at all: 0,
     * which HttpURLConnection reads as infinite.
     *
     * @return the timeout in milliseconds, 0 for none
     */
    private int remoteTimeoutMillis() {
        double remaining = jline.util.LineTimeout.remaining();
        if (Double.isInfinite(remaining)) {
            return 0;
        }
        return (int) Math.max(1, Math.min(Integer.MAX_VALUE, (Math.max(remaining, 0.0) + 30.0) * 1000.0));
    }

    /**
     * POSTs a JSON document and returns the parsed JSON response, whether the
     * server answered 2xx or an error status (the error body is itself JSON and
     * carries the engine diagnostics).
     *
     * @param url the endpoint
     * @param body the request document
     * @param timeoutMillis connect and read timeout
     * @return the parsed response document
     * @throws IOException if the exchange fails or the response is not JSON
     */
    private static JsonObject postJson(String url, String body, int timeoutMillis) throws IOException {
        HttpURLConnection conn = (HttpURLConnection) new java.net.URL(url).openConnection();
        try {
            conn.setRequestMethod("POST");
            conn.setDoOutput(true);
            conn.setConnectTimeout(timeoutMillis <= 0 ? 30000 : Math.min(timeoutMillis, 30000));
            conn.setReadTimeout(timeoutMillis);
            conn.setRequestProperty("Content-Type", "application/json; charset=utf-8");
            byte[] payload = body.getBytes(java.nio.charset.StandardCharsets.UTF_8);
            conn.setFixedLengthStreamingMode(payload.length);
            OutputStream os = conn.getOutputStream();
            try {
                os.write(payload);
            } finally {
                os.close();
            }

            InputStream in = (conn.getResponseCode() >= 400) ? conn.getErrorStream() : conn.getInputStream();
            if (in == null) {
                throw new IOException("LDES REST server returned HTTP " + conn.getResponseCode()
                        + " with no body");
            }
            StringBuilder sb = new StringBuilder();
            BufferedReader reader = new BufferedReader(
                    new InputStreamReader(in, java.nio.charset.StandardCharsets.UTF_8));
            try {
                String line;
                while ((line = reader.readLine()) != null) {
                    sb.append(line);
                }
            } finally {
                reader.close();
            }
            try {
                return JsonParser.parseString(sb.toString()).getAsJsonObject();
            } catch (RuntimeException e) {
                throw new IOException("LDES REST server returned a non-JSON body: " + sb, e);
            }
        } finally {
            conn.disconnect();
        }
    }

    /**
     * Removes a temporary directory and its contents, ignoring failures: a
     * leaked scratch directory is not worth failing a completed solve.
     *
     * @param root the directory to remove
     */
    private static void deleteRecursively(java.nio.file.Path root) {
        if (root == null) {
            return;
        }
        try {
            java.util.stream.Stream<java.nio.file.Path> walk = java.nio.file.Files.walk(root);
            try {
                walk.sorted(java.util.Comparator.reverseOrder()).forEach(p -> {
                    try {
                        java.nio.file.Files.deleteIfExists(p);
                    } catch (IOException ignored) {
                        // best-effort temp-dir cleanup: a leftover file must not fail a finished solve
                    }
                });
            } finally {
                walk.close();
            }
        } catch (IOException ignored) {
            // same best-effort cleanup: the directory may already be gone
        }
    }
    @Override
    public boolean supportsTransientAnalysis() {
        // Transient averages are available (simulation restricted to options.timespan).
        return true;
    }


    /**
     * True when a transition mode fires a different number of tokens of some class than it consumes (an
     * AND-fork or AND-join mode, a token minted or destroyed, as LQN2PN generates), so that class is not
     * conserved by the net.
     *
     * @param sn the model's network struct
     * @return whether some transition mode changes the token count of a class
     */
    static boolean spnChangesTokenCount(NetworkStruct sn) {
        if (sn.nodetype == null || sn.nodeparam == null) {
            return false;
        }
        for (int ind = 0; ind < sn.nodetype.size(); ind++) {
            if (sn.nodetype.get(ind) != NodeType.Transition) {
                continue;
            }
            jline.lang.NodeParam np = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(np instanceof TransitionNodeParam)) {
                continue;
            }
            TransitionNodeParam tp = (TransitionNodeParam) np;
            if (tp.enabling == null || tp.firing == null) {
                continue;
            }
            for (int m = 0; m < Math.min(tp.enabling.size(), tp.firing.size()); m++) {
                Matrix en = tp.enabling.get(m);
                Matrix fi = tp.firing.get(m);
                int K = Math.max(en.getNumCols(), fi.getNumCols());
                for (int k = 0; k < K; k++) {
                    double se = 0;
                    double sf = 0;
                    if (k < en.getNumCols()) {
                        for (int i = 0; i < en.getNumRows(); i++) {
                            se += en.get(i, k);
                        }
                    }
                    if (k < fi.getNumCols()) {
                        for (int i = 0; i < fi.getNumRows(); i++) {
                            sf += fi.get(i, k);
                        }
                    }
                    if (se != sf) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * Closed-chain population conservation check on a steady-state QN, ported from MATLAB's parseSteady.
     * <p>
     * A closed chain must conserve its population in the reported queue lengths. Engine builds that drop
     * blocked closed jobs at a finite-capacity station (pre-guard ldes.jar) leak population silently, and
     * the reported means then describe a different model. FCR models are excluded (a WAITQ waiter is parked
     * outside the station rows), and so are fork-join models (a forked job is counted once per sibling
     * task, so the rows sum to more than the population by construction), and so are Petri nets whose
     * transitions do not conserve a class. A chain is flagged when
     * |sum(QN) - N| &gt; max(0.05*N, 0.05), NaN entries being omitted from the sum.
     *
     * @param sn the model's network struct
     * @param QN the (stations x classes) mean queue lengths returned by the engine
     * @return one warning message per chain that fails the check, empty when none does
     */
    public static List<String> closedPopulationWarnings(NetworkStruct sn, Matrix QN) {
        List<String> out = new ArrayList<String>();
        if (sn == null || QN == null || QN.isEmpty() || sn.nregions != 0) {
            return out;
        }
        if (sn.nodetype != null && sn.nodetype.contains(NodeType.Fork)) {
            return out;
        }
        if (spnChangesTokenCount(sn)) {
            return out;
        }
        if (sn.chains == null || sn.njobs == null) {
            return out;
        }
        for (int nc = 0; nc < sn.nchains; nc++) {
            double njobsChain = 0;
            List<Integer> inchain = new ArrayList<Integer>();
            for (int r = 0; r < sn.nclasses; r++) {
                if (sn.chains.get(nc, r) != 0) {
                    inchain.add(r);
                    njobsChain += sn.njobs.get(r);
                }
            }
            if (Double.isFinite(njobsChain) && njobsChain > 0) {
                double qtot = 0;
                for (int i = 0; i < QN.getNumRows(); i++) {
                    for (int r : inchain) {
                        if (r < QN.getNumCols()) {
                            double q = QN.get(i, r);
                            if (!Double.isNaN(q)) {
                                qtot += q;
                            }
                        }
                    }
                }
                if (Math.abs(qtot - njobsChain) > Math.max(0.05 * njobsChain, 0.05)) {
                    out.add(String.format(java.util.Locale.ROOT, "LDES returned %.3f jobs for closed chain %d, whose population is %s: "
                            + "the engine dropped blocked jobs at a finite-capacity station, so these averages describe a different "
                            + "model. Use SolverCTMC/SolverSSA for capped closed networks, or rebuild common/ldes.jar.",
                            qtot, nc + 1, formatShortG(njobsChain)));
                }
            }
        }
        return out;
    }

    /** MATLAB's %g: six significant digits, trailing zeros dropped. */
    private static String formatShortG(double v) {
        if (v == Math.rint(v) && Math.abs(v) < 1e6) {
            return String.valueOf((long) v);
        }
        return new java.math.BigDecimal(String.format(java.util.Locale.ROOT, "%.6g", v)).stripTrailingZeros().toPlainString();
    }

    @Override
    public void runAnalyzer() throws IllegalAccessException, ParserConfigurationException, IOException {
        // One frame on the per-thread deadline stack for the whole solve:
        // nested solves draw on it, and the result flag comes from its latch.
        try (jline.util.LineTimeout.Scope tmo = armTimeout()) {
            runAnalyzerUnderBudget();
            flagTimeout(tmo);
        }
    }

    private void runAnalyzerUnderBudget() throws IllegalAccessException, ParserConfigurationException, IOException {
        long T0 = System.nanoTime();
        if (this.options == null) {
            this.options = new SolverOptions(SolverType.LDES);
        }
        // options.events (DES event budget) overrides options.samples when set;
        // samples remains accepted as a deprecated alias for the event budget.
        if (this.options.events > 0) {
            this.options.samples = this.options.events;
        }
        // The generic wall-clock budget (options.timeout) is armed by runAnalyzer on
        // the per-thread deadline stack and read by the SSJ event loop from there;
        // it is NOT written into maxTime, which would make a timeout outlive this
        // solve (LDESOptions.maxTime stays the caller's own per-run limit).
        if (this.options instanceof LDESOptions) {
            LDESOptions _lo = (LDESOptions) this.options;
            // an absolute warmup count becomes the fraction the engine takes;
            // done here so the in-process engine sees it, not only the CLI flags
            resolveWarmupCount(_lo);
        }
        // Propagate solver verbose level to global
        GlobalConstants.Verbose = options.verbose;

        // Check if we're solving a LayeredNetwork model
        if (this.lnModel != null) {
            runLNAnalyzer();
            return;
        }

        if (this.enableChecks && !supports(this.model)) {
            throw new LineUnsupportedException(unsupportedRefusalId(options.method, null), "This model is not supported by the LDES solver.");
        }
        this.resetRandomGeneratorSeed(options.seed);

        // Clear any cache hit/miss/delayed/latency split left on the cache nodes by
        // a previously run solver. The struct rebuild bakes a populated actualHitProb
        // into the cache routing (Network.getRoutingMatrix), which the simulator then
        // reads; a stale value from another solver (e.g. SSA) would otherwise make the
        // cache node metrics order-dependent. The simulator repopulates its own split.
        // Mirrors the equivalent clear in SolverCTMC.
        for (int ci = 0; ci < this.model.getNodes().size(); ci++) {
            if (this.model.getNodes().get(ci) instanceof Cache) {
                Cache cacheNode = (Cache) this.model.getNodes().get(ci);
                cacheNode.setResultHitProb(new Matrix(0, 0));
                cacheNode.setResultMissProb(new Matrix(0, 0));
                cacheNode.setResultDelayedHitProb(new Matrix(0, 0));
                cacheNode.setResultResidT(new Matrix(0, 0));
                cacheNode.setResultHitProbList(new Matrix(0, 0));
                cacheNode.setResultItemProb(new Matrix(0, 0));
            }
        }
        String method = options.method;

        // Check for parallel replication mode (only if options is LDESOptions)
        LDESOptions ldesOptions = null;
        boolean useParallel = false;
        if (this.options instanceof LDESOptions) {
            ldesOptions = (LDESOptions) this.options;
            // METHOD='PARALLEL' IS A REPLICATION COUNT, not a second engine, and
            // it has to resolve to one: the parallel analyzer was selected by
            // replications > 1 and by nothing else, so the name listValidMethods
            // advertises was inert. It takes the count the caller supplied and 8
            // otherwise, the same default solver_ssa_analyzer_parallel.m uses.
            if (("parallel".equals(method) || "para".equals(method)) && ldesOptions.replications <= 1) {
                ldesOptions.replications = 8;
            }
            useParallel = ldesOptions.replications > 1;
            if (ldesOptions.samplePathEvents > 0) {
                // A sample path is one realisation: never an average of replications.
                ldesOptions.replications = 1;
                useParallel = false;
            }
        }

        if (useParallel) {
            // Initialize thread pool for parallel replications
            this.numThreads = Math.min(ldesOptions.numThreads, ldesOptions.replications);
            this.threadPool = Executors.newFixedThreadPool(this.numThreads);
            line_debug(options.verbose, String.format("LDES solver starting (parallel): replications=%d, threads=%d, samples=%d, seed=%d",
                    ldesOptions.replications, this.numThreads, options.samples, options.seed));
        } else {
            line_debug(options.verbose, String.format("LDES solver starting: method=%s, samples=%d, seed=%d",
                    method, options.samples, options.seed));
        }
        line_debug(options.verbose, "Running LDES simulation, calling solver_ldes_analyzer");

        // Remote engine, if options.restUrl names an LDES REST server: the
        // container simulates the model and returns the same ldes-result
        // document the CLI writes, so the metrics are identical for a fixed
        // seed and event budget.
        String restUrl = (ldesOptions != null) ? ldesOptions.restUrl : null;

        LDESResult result;
        try {
            if (restUrl != null && !restUrl.isEmpty()) {
                result = solveRemote(restUrl, ldesOptions);
            } else if (useParallel) {
                result = solver_ldes_analyzer_parallel(this.sn, ldesOptions, this);
            } else {
                result = solver_ldes_analyzer(this.sn, this.options, this);
            }
        } catch (RuntimeException e) {
            // Carry the cause's message forward: the engine rejects unsupported
            // configurations (e.g. heterogeneous-server NHPP service, non-cyclic
            // NHPP in steady state) with an actionable diagnostic, and the
            // outer getAvg wrapper reports only getMessage(), so a bare
            // "LDES simulation failed." would discard it. A classified cause keeps
            // its vocabulary id, so a refusal reaches the caller as
            // LINE:unsupported:<Kind>, as the native engine reports it.
            String detail = (e.getMessage() != null) ? e.getMessage() : e.toString();
            if (e instanceof jline.io.LineException) {
                throw jline.io.LineException.create(((jline.io.LineException) e).getErrorId(),
                        "LDES simulation failed: " + detail, e);
            }
            throw new RuntimeException("LDES simulation failed: " + detail, e);
        } finally {
            // Shutdown thread pool if it was used
            if (this.threadPool != null) {
                this.threadPool.shutdown();
                try {
                    this.threadPool.awaitTermination(10, TimeUnit.SECONDS);
                } catch (InterruptedException ex) {
                    this.threadPool.shutdownNow();
                }
                this.threadPool = null;
            }
        }

        // An engine that stopped on its wall-clock limit returned interim
        // estimates: mark the armed budget tripped so flagTimeout sets the flag.
        if ("max_time".equals(result.stoppingReason)) {
            jline.util.LineTimeout.trip();
        }

        // Extract result matrices
        Matrix QN = result.QN;
        Matrix UN = result.UN;
        Matrix RN = result.RN;
        Matrix TN = result.TN;
        Matrix TardN = result.TardN;
        Matrix SysTardN = result.SysTardN;
        Matrix CN = result.CN;
        Matrix XN = result.XN;

        NetworkStruct sn = result.sn;

        // Propagate cache hit/miss ratios (set on the Cache nodes by the
        // simulator) into this.sn.nodeparam so the node-level hit/miss
        // throughput table is computed from the actual probabilities rather
        // than the uniform nodevisits fallback.
        if (this.sn != null && this.sn.nodeparam != null) {
            for (int ind = 0; ind < this.sn.nnodes; ind++) {
                if (this.sn.nodetype.get(ind) == NodeType.Cache) {
                    Cache cacheNode = (Cache) this.model.getNodes().get(ind);
                    CacheNodeParam cnp = (CacheNodeParam) this.sn.nodeparam.get(cacheNode);
                    if (cnp != null) {
                        Matrix hp = cacheNode.getHitRatio();
                        Matrix mp = cacheNode.getMissRatio();
                        if (hp != null && !hp.isEmpty()) cnp.actualhitprob = hp;
                        if (mp != null && !mp.isEmpty()) cnp.actualmissprob = mp;
                    }
                }
            }
        }

        double runtime = result.runtime;
        int M = sn.nstations;
        int R = sn.nclasses;
        // Use arrival rate from LDES result (includes dropped jobs), fallback to computed if null
        Matrix AN = result.AN != null ? result.AN : snGetArvRFromTput(sn, TN, getAvgTputHandles());
        Matrix WN = new Matrix(0, 0);

        // Closed-chain population check, steady state only, as MATLAB's parseSteady runs it.
        boolean isTransient = options.timespan != null && options.timespan.length >= 2
                && Double.isFinite(options.timespan[1]);
        if (!isTransient) {
            for (String msg : closedPopulationWarnings(sn, QN)) {
                jline.io.InputOutput.line_warning("runAnalyzer", "%s", msg);
            }
        }

        this.result.method = result.method;
        this.measuredRNForWNCI = RN == null ? null : RN.copy();
        this.setAvgResults(QN, UN, RN, TN, AN, WN, CN, XN, runtime, this.result.method, options.samples);

        // Set tardiness results
        this.result.TardN = TardN;
        this.result.SysTardN = SysTardN;

        // Transfer confidence interval and convergence data if available
        if (result instanceof LDESResult) {
            LDESResult ldesResult = (LDESResult) result;
            ((LDESResult) this.result).QNCI = ldesResult.QNCI;
            ((LDESResult) this.result).UNCI = ldesResult.UNCI;
            ((LDESResult) this.result).RNCI = ldesResult.RNCI;
            ((LDESResult) this.result).TNCI = ldesResult.TNCI;
            ((LDESResult) this.result).ANCI = ldesResult.ANCI;
            ((LDESResult) this.result).WNCI = ldesResult.WNCI;
            ((LDESResult) this.result).finalJobs = ldesResult.finalJobs;
            ((LDESResult) this.result).jobDepartures = ldesResult.jobDepartures;
            ((LDESResult) this.result).samplePath = ldesResult.samplePath;
            // Transfer convergence data
            ((LDESResult) this.result).converged = ldesResult.converged;
            ((LDESResult) this.result).stoppingReason = ldesResult.stoppingReason;
            ((LDESResult) this.result).warnings = ldesResult.warnings;
            ((LDESResult) this.result).convergenceBatches = ldesResult.convergenceBatches;
            // HOW LONG THE RUN SHOULD HAVE BEEN, when the caller asked; the
            // same rule the SSA solver applies to its batch-means half-widths.
            // The ACTUAL number of events simulated, not the budget: LDES stops
            // early on convergence, and planning from a budget it never spent
            // would overstate N and so overstate the asymptotic variance.
            this.result.runLengthPlan = jline.solvers.ssa.SolverSSA.planRunLength(
                    options, this.result.QN, ldesResult.QNCI,
                    ldesResult.totalSimulatedEvents > 0 ? ldesResult.totalSimulatedEvents
                                                        : options.samples);
            ((LDESResult) this.result).QNRelPrec = ldesResult.QNRelPrec;
            ((LDESResult) this.result).UNRelPrec = ldesResult.UNRelPrec;
            ((LDESResult) this.result).RNRelPrec = ldesResult.RNRelPrec;
            ((LDESResult) this.result).TNRelPrec = ldesResult.TNRelPrec;
            // Transfer impatience statistics
            ((LDESResult) this.result).renegedCustomers = ldesResult.renegedCustomers;
            ((LDESResult) this.result).avgRenegingWaitTime = ldesResult.avgRenegingWaitTime;
            ((LDESResult) this.result).renegingRate = ldesResult.renegingRate;
            ((LDESResult) this.result).balkedCustomers = ldesResult.balkedCustomers;
            ((LDESResult) this.result).balkingProbability = ldesResult.balkingProbability;
            ((LDESResult) this.result).retriedCustomers = ldesResult.retriedCustomers;
            ((LDESResult) this.result).retrialDropped = ldesResult.retrialDropped;
            ((LDESResult) this.result).avgOrbitSize = ldesResult.avgOrbitSize;
            // Transfer simulation statistics
            ((LDESResult) this.result).totalSimulatedEvents = ldesResult.totalSimulatedEvents;
            ((LDESResult) this.result).QNSamples = ldesResult.QNSamples;
            ((LDESResult) this.result).UNSamples = ldesResult.UNSamples;
            ((LDESResult) this.result).RNSamples = ldesResult.RNSamples;
            ((LDESResult) this.result).TNSamples = ldesResult.TNSamples;
            // Transfer Markov reward metrics
            ((LDESResult) this.result).avgReward = ldesResult.avgReward;
            ((LDESResult) this.result).tranReward = ldesResult.tranReward;
            ((LDESResult) this.result).rewardTime = ldesResult.rewardTime;
            ((LDESResult) this.result).rewardNames = ldesResult.rewardNames;
            ((LDESResult) this.result).stateHistogramSpace = ldesResult.stateHistogramSpace;
            ((LDESResult) this.result).stateHistogramTime = ldesResult.stateHistogramTime;
            // Transfer busy period measurements
            ((LDESResult) this.result).busyPeriodMean = ldesResult.busyPeriodMean;
            ((LDESResult) this.result).busyPeriodCount = ldesResult.busyPeriodCount;
            ((LDESResult) this.result).busyPeriodNames = ldesResult.busyPeriodNames;
            ((LDESResult) this.result).busyPeriodStations = ldesResult.busyPeriodStations;
            ((LDESResult) this.result).busyPeriodClass = ldesResult.busyPeriodClass;
            // The per-job response time samples are the empirical CDF input of
            // getCdfRespT and of the --respt-samples JSON export. runAnalyzer
            // publishes a fresh LDESResult and copies fields onto it one by
            // one, so omitting this line left the samples in the handler's
            // result and both consumers saw null.
            ((LDESResult) this.result).respTimeSamples = ldesResult.respTimeSamples;
            ((LDESResult) this.result).respTimeSamplesRep = ldesResult.respTimeSamplesRep;
            ((LDESResult) this.result).stateTrajectorySpace = ldesResult.stateTrajectorySpace;
            ((LDESResult) this.result).stateTrajectoryTime = ldesResult.stateTrajectoryTime;
        }

        // Transfer FCR (Finite Capacity Region) metrics if available
        this.result.QNfcr = result.QNfcr;
        this.result.UNfcr = result.UNfcr;
        this.result.RNfcr = result.RNfcr;
        this.result.TNfcr = result.TNfcr;
        this.result.ANfcr = result.ANfcr;
        this.result.WNfcr = result.WNfcr;
        this.result.WeightNfcr = result.WeightNfcr;
        this.result.MemOccNfcr = result.MemOccNfcr;
        this.result.DropRateNfcr = result.DropRateNfcr;
        this.result.DropRateJoin = result.DropRateJoin;
        // Fork-join section metrics (FJQLen, FJRespT, FJTput) for getAvgFJ
        this.result.fj = result.fj;

        // Handle transient results if available
        if (result.QNt != null && result.QNt.length > 0) {
            // Create empty response time transient matrices (not computed by LDES)
            Matrix[][] RNt = new Matrix[M][R];
            Matrix[][] CNt = new Matrix[1][R];
            Matrix[][] XNt = new Matrix[1][R];
            for (int i = 0; i < M; i++) {
                for (int r = 0; r < R; r++) {
                    RNt[i][r] = new Matrix(0, 0);
                }
            }
            for (int r = 0; r < R; r++) {
                CNt[0][r] = new Matrix(0, 0);
                XNt[0][r] = new Matrix(0, 0);
            }
            this.setTranAvgResults(result.QNt, result.UNt, RNt, result.TNt, CNt, XNt, runtime);
            if (result.t != null) {
                this.result.t = result.t;
            }
        }
    }

    /**
     * Runs the LDES analyzer for LayeredNetwork models.
     */
    private void runLNAnalyzer() {
        this.resetRandomGeneratorSeed(options.seed);
        String method = options.method;
        line_debug(options.verbose, String.format("LDES LN solver starting: method=%s, samples=%d, seed=%d",
                method, options.samples, options.seed));
        line_debug(options.verbose, "Running LDES LN simulation, calling solver_ldes_ln_analyzer");

        LNLDESResult lnResult;
        try {
            lnResult = solver_ldes_ln_analyzer(this.lsn, this.options, this);
        } catch (RuntimeException e) {
            // Carry the cause's message: the engine rejects an unsupported
            // discipline or process by name, and a bare "simulation failed"
            // leaves the caller with nothing to act on.
            throw LineException.create(LineException.errorIdOf(e), "LDES LN simulation failed: " + e.getMessage(), e);
        }

        // An engine that stopped on its wall-clock limit returned interim
        // estimates: mark the armed budget tripped so flagTimeout sets the flag,
        // as the Network path does.
        if ("max_time".equals(lnResult.stoppingReason)) {
            jline.util.LineTimeout.trip();
        }

        // Store results
        this.result = lnResult;
        this.result.method = lnResult.method;
        this.result.runtime = lnResult.runtime;
    }

    /**
     * Run the LDES analyzer with current options including init_sol.
     * Called by SolverENV for transient analysis with initial conditions.
     *
     * @return SolverResult containing transient metrics (QNt, UNt, TNt, t)
     */
    public SolverResult runMethodSpecificAnalyzer() {
        // Re-initialize sn with current model state (may have been modified by SolverENV)
        this.sn = this.model.getStruct(false);

        // Ensure transient mode by setting finite timespan if not already set
        if (this.options.timespan == null || Double.isInfinite(this.options.timespan[1])) {
            // Calculate default timespan based on minimum rate
            double minRate = Double.MAX_VALUE;
            for (int i = 0; i < this.sn.rates.length(); i++) {
                double r = this.sn.rates.get(i);
                if (r > 0 && r < minRate) {
                    minRate = r;
                }
            }
            if (minRate == Double.MAX_VALUE) {
                minRate = 1.0;
            }
            this.options.timespan = new double[]{0.0, 30.0 / minRate};
        }

        // Call runAnalyzer which delegates to solver_ldes_analyzer
        try {
            runAnalyzer();
        } catch (Exception e) {
            throw new RuntimeException("LDES transient analysis failed", e);
        }

        return this.result;
    }

    @Override
    public boolean supports(Network model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverLDES.getFeatureSet();
        return FeatureSet.supports(featSupported, featUsed);
    }

    /**
     * LDES is a discrete-event simulator; all methods are stochastic.
     *
     * @param method the method name to classify
     * @return true always
     */
    @Override
    public boolean isStochasticMethod(String method) {
        return true;
    }

    /**
     * Checks if the solver supports the given LayeredNetwork model.
     *
     * @param model the LayeredNetwork model to check
     * @return true if the model is supported
     */
    public boolean supports(LayeredNetwork model) {
        FeatureSet featUsed = model.getUsedLangFeatures();
        FeatureSet featSupported = SolverLDES.getLNFeatureSet();
        return FeatureSet.supports(featSupported, featUsed);
    }

    /**
     * Returns the feature set supported by the LDES solver for LayeredNetwork models.
     *
     * @return the feature set supported for LQN models
     */
    public static FeatureSet getLNFeatureSet() {
        FeatureSet featSupported = new FeatureSet();
        featSupported.setTrue(new String[]{
                "Host", "Processor",
                "Task", "Entry", "Activity",
                "SyncCall", "AsyncCall",
                // Replication (Processor/Task.setReplication) is materialised:
                // r copies, each with its own threads, queue, processor share
                // and cache content. A call reaches the fan-out block of the
                // callee's copies and takes one of them, the rule LQN2QN
                // applies; the reported measures are totals over the copies.
                "ActivityPrecedence_PRE_SEQ", "ActivityPrecedence_POST_SEQ",
                "ActivityPrecedence_PRE_AND", "ActivityPrecedence_POST_AND",
                "ActivityPrecedence_PRE_OR", "ActivityPrecedence_POST_OR",
                // Processor scheduling: FCFS, LCFS, SIRO (uniform key per waiting
                // request), HOL (non-preemptive priority, taken from the priority of
                // the task holding the processor), PS and INF. A task admits the same
                // set minus PS: a task holds threads, it does not divide them, and the
                // engine rejects a PS task rather than serving it FCFS. HOL at a task
                // orders by the priority of the CALLING task, since every request
                // waiting there belongs to the same task.
                "SchedStrategy_REF", "SchedStrategy_FCFS", "SchedStrategy_PS", "SchedStrategy_INF",
                "SchedStrategy_LCFS", "SchedStrategy_SIRO", "SchedStrategy_HOL",
                // SetupTask: a thread that goes idle counts down its delay-off time and
                // then powers off; the next request to pick it pays a setup before
                // service, and one arriving during the countdown cancels it and pays
                // nothing. Refused on an INF task, which holds no thread to power down.
                "SetupDelayOff",
                // Processor.addServerType: the servers of a processor are POOLS with
                // their own counts, rates and compatible tasks (lsn.pools). The engine
                // holds them concretely -- a request occupies one server of one
                // compatible pool for its whole service, a queued request is skipped
                // when no free pool can take it, and under PS the per-job rates are the
                // max-min fair allocation of SnCompatShare. That is the MATCHING, which
                // the activated-server law of SnCompatRate (what SolverLN lowers a
                // declaration to) deliberately does not model, so LDES and SolverLN
                // answer differently on the same declaration BY DESIGN. Pools on a TASK
                // over its entries are THREAD POOLS (both layered engines, since
                // 2026-12-11): a request waits FCFS for the lowest idle thread of a pool
                // compatible with its entry, and every host demand drawn while it holds
                // pool p's thread is divided by rate_p (a dedicated seize with rate, no
                // extra variate). Such pools are refused by name
                // (LINE:unsupported:HeteroServers) on a reference, non-FCFS or
                // infinite-multiplicity task and on one with setup/delay-off; a
                // non-positive rate, or counts that do not sum to the multiplicity, is an
                // input error.
                "HeteroServers",
                // Layered cache-queueing models (CacheTask + ItemEntry): the read is a
                // sync/async call to an ItemEntry resolved to a hit or miss branch by
                // simulating the replacement policy directly over the item popularity.
                "CacheTask", "ItemEntry", "Cache", "ActivityPrecedence_POST_CACHE",
                "ReplacementStrategy_RR", "ReplacementStrategy_FIFO", "ReplacementStrategy_SFIFO",
                "ReplacementStrategy_LRU", "ReplacementStrategy_HLRU", "ReplacementStrategy_CLIMB",
                "ReplacementStrategy_QLRU",
                "Exp", "Erlang", "HyperExp", "PH", "APH", "Coxian", "Cox2", "Det", "Uniform", "Gamma",
                "Lognormal", "Weibull", "Pareto",  // i.i.d. renewal host-demand distributions (generic sampler)
                "Immediate",  // zero host demand: the activity holds no processor at all
                "Geometric", "Bernoulli", "Binomial", "Poisson",  // lattice-valued demands
                "ME",         // matrix-exponential renewal demand, sampled by inverse CDF
                // Correlated demands: the sampler carries the modulating phase across
                // successive activity executions, so the autocorrelation of the demand
                // sequence is reproduced rather than flattened to its marginal.
                "MAP", "MMPP2", "RAP",
                "Replayer", "Trace"  // trace-driven demand, replayed in order (Trace is an alias)
        });
        return featSupported;
    }

    /**
     * Returns the LayeredNetwork model (if solving an LQN).
     *
     * @return the LayeredNetwork model, or null if solving a regular Network
     */
    public LayeredNetwork getLNModel() {
        return this.lnModel;
    }

    /**
     * Returns the LayeredNetworkStruct (if solving an LQN).
     *
     * @return the LayeredNetworkStruct, or null if solving a regular Network
     */
    public LayeredNetworkStruct getLNStruct() {
        return this.lsn;
    }

    /**
     * Cache performance table for a layered cache-queueing (LCQ) model: one row per
     * CacheTask read (ItemEntry), reporting hit / delayed-hit / miss probabilities and
     * rates. Mirrors the flat-network {@link jline.solvers.NetworkSolver#getAvgCacheTable}
     * convention (delayed hits reported in their own column; reads = hits + misses +
     * delayed hits). Returns an empty table for LQNs without a CacheTask.
     */
    public NetworkAvgCacheTable getAvgCacheTable() {
        if (this.lnModel == null) {
            // A FLAT network with a Cache node, which the base class already
            // reports. This override exists for the LAYERED case only, and
            // throwing here made it SHADOW the inherited getter: SolverLDES was
            // the one solver that could not report the cache table of a
            // Network, so every retrieval-system example lost its LDES column.
            return super.getAvgCacheTable();
        }
        if (!(this.result instanceof LNLDESResult) || ((LNLDESResult) this.result).TLN == null) {
            getAvg();
        }
        LNLDESResult r = (LNLDESResult) this.result;

        List<Double> List_ = new ArrayList<Double>(), ListCap = new ArrayList<Double>(), Items = new ArrayList<Double>();
        List<Double> HitProb = new ArrayList<Double>(), DelayedHitProb = new ArrayList<Double>(), MissProb = new ArrayList<Double>();
        List<Double> HitRate = new ArrayList<Double>(), DelayedHitRate = new ArrayList<Double>(), MissRate = new ArrayList<Double>();
        List<Double> ArvR = new ArrayList<Double>(), ResidT = new ArrayList<Double>();
        // A CacheTask carries no per-list storage cost, so the column is NaN
        // rather than 0 -- the same convention getAvgCacheTable uses when a
        // Cache node has no item sizes set.
        List<Double> ListCost = new ArrayList<Double>();
        List<String> nodeNames = new ArrayList<String>(), classNames = new ArrayList<String>();

        for (int k = 0; k < r.cacheTaskIdx.size(); k++) {
            int tidx = r.cacheTaskIdx.get(k);
            int eidx = r.cacheItemEntryIdx.get(k);
            double ph = r.cacheHitProb.get(k), pd = r.cacheDelayedProb.get(k), pm = r.cacheMissProb.get(k);
            double rate = r.cacheReadRate.get(k);
            int[] cap = (lsn.itemcap != null) ? lsn.itemcap.get(tidx) : null;
            double totcap = 0.0;
            if (cap != null) for (int c : cap) totcap += c;
            List_.add(0.0);
            ListCap.add(totcap);
            Items.add(lsn.nitems.get(0, tidx));
            HitProb.add(ph); DelayedHitProb.add(pd); MissProb.add(pm);
            HitRate.add(rate * ph); DelayedHitRate.add(rate * pd); MissRate.add(rate * pm);
            ArvR.add(rate);   // total read rate (hits + delayed hits + misses), as in the flat getAvgCacheTable total row
            ResidT.add(0.0);
            ListCost.add(Double.NaN);
            nodeNames.add(lsn.names.get(tidx));
            classNames.add(lsn.names.get(eidx));
        }

        NetworkAvgCacheTable table = new NetworkAvgCacheTable(List_, ListCap, Items,
                HitProb, DelayedHitProb, MissProb, HitRate, DelayedHitRate, MissRate, ArvR, ResidT,
                ListCost);
        table.setNodeNames(nodeNames);
        table.setClassNames(classNames);
        table.setOptions(this.options);
        return table;
    }

    /**
     * Mean think time of every LQN element, at task indices and zero elsewhere.
     *
     * <p>The time a thread of the task holds no request, per completion. The
     * thread pool of a task is a closed cycle of one delay stage and one service
     * stage, so its Little's law reads
     * {@code X(t)*Z(t) + sum_k B(t,k) = N(t)}; the simulation measures the
     * occupancy {@code B} and the throughput {@code X} and this returns the
     * {@code Z} that closes it. SolverLN arrives at the same quantity by
     * iterating {@code updateThinkTimes}, which makes this the natural reference
     * for it. Zero at a task whose threads are unbounded, which has no pool for
     * the law to close on.</p>
     *
     * @return [1 x nidx] think times, indexed as the LQN struct is
     * @throws RuntimeException if not solving a LayeredNetwork model or results not available
     */
    public Matrix getLNAvgThinkTime() {
        return lnResultOrThrow("getLNAvgThinkTime").ZLN;
    }

    /**
     * Per-call occupancy of the called task's thread pool, in job units.
     *
     * <p>Entry {@code c} is the mean number of threads of the callee held on
     * behalf of call {@code c}: the {@code B(t,k)} term of the thread-pool law,
     * whose caller classes are the calls reaching the task. Indexed by the call's
     * own index in {@code 0..ncalls-1} -- the one keying {@code lsn.calltype} and
     * listed by {@code lsn.callsof} -- because calls sit outside the element
     * index space that {@code getLNAvgTable} covers.</p>
     *
     * @return [1 x ncalls] occupancies
     * @throws RuntimeException if not solving a LayeredNetwork model or results not available
     */
    public Matrix getLNAvgCallUtil() {
        return lnResultOrThrow("getLNAvgCallUtil").UCallLN;
    }

    /**
     * Rate at which each call is dispatched, counted at the caller.
     *
     * <p>Counting at the caller rather than the callee is what lets an
     * asynchronous call register: nobody waits for it, so it never returns. This
     * is {@code X(c)} in the call-flow law {@code X(c) = X(src(c))*y(c)}.</p>
     *
     * @return [1 x ncalls] throughputs
     * @throws RuntimeException if not solving a LayeredNetwork model or results not available
     */
    public Matrix getLNAvgCallTput() {
        return lnResultOrThrow("getLNAvgCallTput").TCallLN;
    }

    /**
     * Occupancy contributed by each entry's own request stream, in job units.
     *
     * <p>A reference task cycles on its own entries and an open arrival drives an
     * entry from outside the model; the request that results holds a thread just
     * as a call does, and so enters the thread-pool law as a caller class of its
     * own. Indexed by local entry index, {@code 0..nentries-1}. Together with
     * {@link #getLNAvgCallUtil} over the calls into a task, these are all the
     * {@code B(t,k)} that task has.</p>
     *
     * @return [1 x nentries] occupancies
     * @throws RuntimeException if not solving a LayeredNetwork model or results not available
     */
    public Matrix getLNAvgEntryClassUtil() {
        return lnResultOrThrow("getLNAvgEntryClassUtil").UEntryClassLN;
    }

    /**
     * {@inheritDoc}
     *
     * <p>Refused for a LayeredNetwork: the AvgTable is indexed by STATION and this
     * solver holds LQN elements. The inherited implementation reaches for a
     * {@code NetworkStruct} that an LQN solve never built, so without this the
     * caller met a NullPointerException naming a field rather than the mistake.
     * Its return type is {@code NetworkAvgTable}, so the layered table cannot be
     * returned in its place -- ask {@link #getLNAvgTable()} for that.</p>
     */
    @Override
    public jline.solvers.NetworkAvgTable getAvgTable() {
        if (this.lnModel != null) {
            throw new RuntimeException("getAvgTable is indexed by station and this solver holds a "
                    + "LayeredNetwork, whose rows are LQN elements. Use getLNAvgTable().");
        }
        return super.getAvgTable();
    }

    /**
     * Refuses the (station, class) response time CDF for a LayeredNetwork.
     *
     * <p>Called from BOTH entry points: the no-argument form resolves its handles
     * before delegating, and doing that on a layered solver dereferences an
     * {@code avgHandles} it never built -- so the caller met a
     * NullPointerException naming a field instead of the mistake.</p>
     */
    private void requireNetworkForCdfRespT() {
        if (this.lnModel != null) {
            throw new RuntimeException("getCdfRespT is indexed by (station, class) and this solver "
                    + "holds a LayeredNetwork, whose response times belong to entries. Use "
                    + "getCdfRespTLN().");
        }
    }

    /**
     * Empirical response time distribution of every entry of a LayeredNetwork,
     * measured on the simulated sample path.
     *
     * <p>Counterpart of {@code SolverLN.getCdfRespT()}, and the SIMULATED answer
     * to the same question: where SolverLN's {@code moment3} pass fits an APH to
     * three moments and convolves, this is the ecdf of the response times the run
     * actually observed, so its tail is measured rather than extrapolated. The
     * engine times each request from the instant the entry acquires a thread to
     * the instant it replies -- the same interval {@code RLN} averages, which is
     * why the mean of this law reproduces that row.</p>
     *
     * @return one entry per entry of the LQN, in the entry-local index space
     *         ({@code lsn.eshift + i}). Each element is an (n x 2) matrix whose
     *         columns are [F(t), t], the column order every CDF getter in LINE
     *         uses, or null for an entry the run observed nothing at -- left
     *         empty rather than filled with a guess.
     * @throws RuntimeException if not solving a LayeredNetwork model, or if the
     *         run retained no samples
     */
    public List<Matrix> getCdfRespTLN() {
        LNLDESResult ldesResult = lnResultOrThrow("getCdfRespTLN");
        if (ldesResult.entryRespTimeSamples == null) {
            throw new RuntimeException("The LDES run returned no entry response time samples, so an "
                    + "empirical CDF cannot be built. Increase options.samples, or shorten the warmup.");
        }
        int nentries = (int) this.lsn.nentries;
        List<Matrix> cdfRespT = new ArrayList<Matrix>();
        for (int e = 0; e < nentries; e++) {
            List<Double> samples = (e < ldesResult.entryRespTimeSamples.length)
                    ? ldesResult.entryRespTimeSamples[e] : null;
            if (samples == null || samples.isEmpty()) {
                cdfRespT.add(null);
            } else {
                cdfRespT.add(computeEmpiricalCDF(samples));
            }
        }
        return cdfRespT;
    }

    private LNLDESResult lnResultOrThrow(String caller) {
        if (this.lnModel == null) {
            throw new RuntimeException(caller + " requires a LayeredNetwork model");
        }
        if (!(this.result instanceof LNLDESResult)) {
            throw new RuntimeException(caller + " requires LNLDESResult - call getAvg() first");
        }
        return (LNLDESResult) this.result;
    }

    /**
     * Returns average metrics for a LayeredNetwork model as a table.
     * This method should be called after getAvg() for LayeredNetwork models.
     *
     * @return LayeredNetworkAvgTable containing average metrics per LQN element
     * @throws RuntimeException if not solving a LayeredNetwork model or results not available
     */
    /*
     * THE NaN MASK OF AN LQN TABLE IS PART OF THE ANSWER, and it belongs to the
     * table rather than to any one solver. A NaN says the quantity is not
     * defined for that element kind, and SolverLN and LQNS report the same one:
     *
     *   Processor   QLen NaN, Util value, RespT NaN, ResidT NaN, ArvR NaN, Tput NaN
     *   Task        QLen value, Util value, RespT NaN, ResidT value, ArvR NaN, Tput value
     *   Entry       QLen value, Util value, RespT value, ResidT NaN, ArvR NaN, Tput value
     *   Activity    everything but ArvR
     *
     * This engine MEASURES more than that -- a processor's completion rate, a
     * task's response time, an entry's arrival rate are all in `lnResult` -- and
     * reported them where every other solver says NaN, so the same column meant
     * different things depending on who filled it. The measurements are not
     * discarded: they stay on LNLDESResult (QLN/RLN/TLN/ALN) and on the
     * getLNAvg* accessors for a caller who wants them by name. Only the shared
     * table is masked, so that it can be compared cell for cell.
     *
     * Guard: jar/src/test/java/jline/solvers/ln/LqnNaNMaskParityTest.java.
     */
    public LayeredNetworkAvgTable getLNAvgTable() {
        if (this.lnModel == null) {
            throw new RuntimeException("getLNAvgTable requires a LayeredNetwork model");
        }
        // The constructor leaves an EMPTY LNLDESResult, so a type test alone let a fresh solver
        // print an all-NaN table without simulating anything; solve on first use instead.
        if (!(this.result instanceof LNLDESResult) || ((LNLDESResult) this.result).QLN == null) {
            this.getAvg();
        }

        LNLDESResult lnResult = (LNLDESResult) this.result;

        List<Double> Qval = new ArrayList<Double>();
        List<Double> Uval = new ArrayList<Double>();
        List<Double> Rval = new ArrayList<Double>();
        List<Double> Wval = new ArrayList<Double>();
        List<Double> Aval = new ArrayList<Double>();
        List<Double> Tval = new ArrayList<Double>();

        List<String> nodeNames = new ArrayList<String>();
        List<String> nodeTypes = new ArrayList<String>();

        // Populate from lnResult matrices - iterate through all LQN elements
        for (int i = 0; i < this.lsn.nidx; i++) {
            int kind = (int) this.lsn.type.get(0, i);
            boolean isProcessor = kind == LayeredNetworkElement.PROCESSOR;
            boolean isTask = kind == LayeredNetworkElement.TASK;
            boolean isEntry = kind == LayeredNetworkElement.ENTRY;

            Qval.add(isProcessor ? Double.NaN
                    : (lnResult.QLN != null ? lnResult.QLN.get(0, i) : Double.NaN));
            // LINE convention: utilization of a non-infinite-server station is a
            // per-server fraction in [0,1]. The simulator accumulates mean busy
            // servers (0..multiplicity); rescale by the servers of the host that the
            // work can reach, lsn.maxmult, as SolverLN and SolverLQNS do.
            // Infinite-server processors return mult 1.0 here and keep mean-busy-servers.
            // A REPLICATED processor is divided by its multiplicity only: its busy servers
            // are summed over the r copies, so Util is the total over the copies per server
            // of one copy (U = X*D/m with X the total throughput, up to r), as SolverLN
            // reports it by scaling its one representative replica by r.
            double uRaw = lnResult.ULN != null ? lnResult.ULN.get(0, i) : 0.0;
            double m = hostProcessorMult(this.lsn, i);
            Uval.add(m > 1.0 ? uRaw / m : uRaw);
            Rval.add((isProcessor || isTask) ? Double.NaN
                    : (lnResult.RLN != null ? lnResult.RLN.get(0, i) : Double.NaN));
            Wval.add(lnResult.WLN != null ? lnResult.WLN.get(0, i) : Double.NaN);
            Aval.add(Double.NaN);
            Tval.add(isProcessor ? Double.NaN
                    : (lnResult.TLN != null ? lnResult.TLN.get(0, i) : Double.NaN));

            nodeNames.add(this.lsn.names.get(i));
            nodeTypes.add(getNodeTypeName(kind, i));
        }

        LayeredNetworkAvgTable table = new LayeredNetworkAvgTable(Qval, Uval, Rval, Wval, Aval, Tval);
        table.setNodeNames(nodeNames);
        table.setNodeTypes(nodeTypes);
        table.setOptions(this.options);

        return table;
    }

    /**
     * Returns the reachable multiplicity (lsn.maxmult, capped by the declared one) of the
     * host processor on which the given LQN element resides, walking up the parent chain.
     * Returns 1.0 for infinite-server processors (infinite multiplicity), so that
     * their utilization keeps the mean-busy-servers value (which may exceed 1),
     * matching the LINE convention and SolverLQNS normalization.
     *
     * @param lqn the LayeredNetworkStruct
     * @param idx the absolute element index
     * @return the host processor multiplicity, or 1.0 if none / infinite
     */
    private static double hostProcessorMult(LayeredNetworkStruct lqn, int idx) {
        return lqn.hostReachMult(idx);
    }

    /**
     * Returns the NodeType label for a LayeredNetworkElement type constant.
     *
     * <p>THE LABELS ARE SolverLN's, NOT THIS SOLVER'S. The NodeType column is
     * read across solvers -- a golden row, a parity table, a caller filtering
     * the table by element kind -- so a processor that reads "Host" here and
     * "Processor" from SolverLN and from the C++ LN engine is one element kind
     * with two names. Reference tasks are told apart for the same reason: LQNS,
     * SolverLN and the C++ engine all mark them, and the reference task is the
     * row a reader looks for first.</p>
     *
     * @param type the type constant
     * @param idx  the element's index, which is what carries the scheduling of a
     *             task and so whether it is the reference one
     * @return the type name string
     */
    private String getNodeTypeName(int type, int idx) {
        switch (type) {
            case LayeredNetworkElement.PROCESSOR:
                return "Processor";
            case LayeredNetworkElement.TASK:
                return (this.lsn.sched != null && this.lsn.sched.get(idx) == SchedStrategy.REF)
                        ? "RefTask" : "Task";
            case LayeredNetworkElement.ENTRY:
                return "Entry";
            case LayeredNetworkElement.ACTIVITY:
                return "Activity";
            case LayeredNetworkElement.CALL:
                return "Call";
            default:
                return "Unknown";
        }
    }

    /**
     * Returns the default solver options for the LDES solver.
     *
     * @return Default solver options with SolverType.LDES
     */
    public static SolverOptions defaultOptions() {
        return new LDESOptions();
    }

    // =====================================================
    // Sample Methods - State Trajectory Generation
    // =====================================================

    /**
     * Runs the model once with the exact sample-path export on and returns its
     * {@code samplePath} block. The run is a single replication with no warmup
     * removal; the solver's previous result is restored afterwards, since a run
     * cut at {@code numEvents} rows is not a steady-state estimate.
     *
     * @param numEvents rows to record; non-positive means {@code options.samples}
     */
    private LDESResult.SamplePath runSamplePath(int numEvents) {
        LDESOptions ldesOptions = (LDESOptions) this.options;
        int origRows = ldesOptions.samplePathEvents;
        int origRepl = ldesOptions.replications;
        double[] origSpan = ldesOptions.timespan;
        SolverResult prev = this.result;
        ldesOptions.samplePathEvents = (numEvents > 0) ? numEvents : (int) Math.min(Integer.MAX_VALUE, ldesOptions.samples);
        ldesOptions.replications = 1;
        ldesOptions.timespan = null;
        try {
            this.result = new LDESResult();
            try {
                runAnalyzer();
            } catch (IllegalAccessException | ParserConfigurationException | IOException e) {
                throw new LineException("SolverLDES: sample-path run failed: " + e.getMessage(), e);
            }
            LDESResult res = (LDESResult) this.result;
            if (res == null || res.samplePath == null) {
                throw new LineException("SolverLDES: the run returned no sample path.");
            }
            return res.samplePath;
        } finally {
            ldesOptions.samplePathEvents = origRows;
            ldesOptions.replications = origRepl;
            ldesOptions.timespan = origSpan;
            this.result = prev;
        }
    }

    /** Event matrix of a sample path in the Ret.SampleResult layout: [t, node, type, class, jobId, phase]. */
    private static Matrix samplePathEventMatrix(LDESResult.SamplePath sp, int nodeFilter) {
        int n = 0;
        for (int r = 0; r < sp.events.getNumRows(); r++) {
            if (nodeFilter < 0 || (int) sp.events.get(r, 3) == nodeFilter) {
                n++;
            }
        }
        // dense-backed: a sparse Matrix is O(n) per set along a column (see SamplePathRecorder.fill)
        Matrix m = new Matrix(new org.ejml.data.DMatrixRMaj(n, 6));
        int i = 0;
        for (int r = 0; r < sp.events.getNumRows(); r++) {
            if (nodeFilter >= 0 && (int) sp.events.get(r, 3) != nodeFilter) {
                continue;
            }
            m.set(i, 0, sp.events.get(r, 1));
            m.set(i, 1, sp.events.get(r, 3));
            m.set(i, 2, jline.io.Ret.SampleResult.codeOf(wireEventType((int) sp.events.get(r, 2))));
            m.set(i, 3, sp.events.get(r, 4));
            m.set(i, 4, sp.events.get(r, 5));
            m.set(i, 5, sp.events.get(r, 6));
            i++;
        }
        return m;
    }

    /** EventType of a wire code (MATLAB's EventType numbering, shared with the C++ engine). */
    private static jline.lang.constant.EventType wireEventType(int code) {
        switch (code) {
            case 1: return jline.lang.constant.EventType.ARV;
            case 2: return jline.lang.constant.EventType.DEP;
            case 3: return jline.lang.constant.EventType.PHASE;
            case 15: return jline.lang.constant.EventType.START;
            case 16: return jline.lang.constant.EventType.PREEMPT;
            case 17: return jline.lang.constant.EventType.DROP;
            default:
                throw new IllegalArgumentException("SolverLDES: unknown sample-path event code " + code);
        }
    }

    /** Stateful index of {@code node}, or a refusal when the node holds no state. */
    private int samplePathStateful(LDESResult.SamplePath sp, int nodeIdx) {
        for (int isf = 0; isf < sp.statefulNodes.length; isf++) {
            if (sp.statefulNodes[isf] == nodeIdx) {
                return isf;
            }
        }
        throw new LineException("SolverLDES: node " + nodeIdx + " is not stateful and has no sample path.");
    }

    /** Detailed rows of stateful node {@code isf}, or the named refusal when they cannot be encoded. */
    private Matrix samplePathDetail(LDESResult.SamplePath sp, int isf) {
        if (sp.state[isf] == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("SamplePath"),
                    "SolverLDES: detailed sample-path rows are not available at node '"
                            + sn.nodenames.get(sp.statefulNodes[isf]) + "' (" + sp.refusals[isf]
                            + "); sampleAggr and sampleSysAggr still apply.");
        }
        return sp.state[isf];
    }

    /**
     * Exact sample path of one node: one row per step, holding the LINE State of
     * the node OCCUPIED UNTIL {@code t[k]}, with the events of the node tagged at
     * {@code t[k]}, as in SolverSSA. Phase-level rows follow the LDES phase map
     * ({@code samplePath.phases}), which is one phase for a law with no phase
     * structure.
     *
     * @param node      the stateful node to sample
     * @param numEvents number of rows (steps) to record
     * @return the node's state rows, times and events
     */
    public jline.io.Ret.SampleResult sample(jline.lang.nodes.StatefulNode node, int numEvents) {
        LDESResult.SamplePath sp = runSamplePath(numEvents);
        int nodeIdx = node.getNodeIndex();
        int isf = samplePathStateful(sp, nodeIdx);
        Matrix state = samplePathDetail(sp, isf);
        return new jline.io.Ret.SampleResult("des", sp.t, state, samplePathEventMatrix(sp, nodeIdx),
                false, nodeIdx, sp.t.getNumRows());
    }

    /**
     * Exact sample path of one node as per-class job counts (always available,
     * also where the detailed rows are refused).
     *
     * @param node      the stateful node to sample
     * @param numEvents number of rows (steps) to record
     * @return the node's per-class counts, times and events
     */
    public jline.io.Ret.SampleResult sampleAggr(jline.lang.nodes.StatefulNode node, int numEvents) {
        LDESResult.SamplePath sp = runSamplePath(numEvents);
        int nodeIdx = node.getNodeIndex();
        int isf = samplePathStateful(sp, nodeIdx);
        return new jline.io.Ret.SampleResult("des", sp.t, sp.aggr[isf], samplePathEventMatrix(sp, nodeIdx),
                true, nodeIdx, sp.t.getNumRows());
    }

    /**
     * Exact system sample path: one LINE State matrix per stateful node, all
     * sharing the step times, and every event of the run.
     *
     * @param numEvents number of rows (steps) to record
     * @return the state rows of every stateful node, times and events
     */
    public jline.io.Ret.SampleResult sampleSys(int numEvents) {
        LDESResult.SamplePath sp = runSamplePath(numEvents);
        List<Matrix> states = new ArrayList<>();
        for (int isf = 0; isf < sp.statefulNodes.length; isf++) {
            states.add(samplePathDetail(sp, isf));
        }
        return new jline.io.Ret.SampleResult("des", sp.t, states, samplePathEventMatrix(sp, -1),
                false, sp.t.getNumRows());
    }

    /**
     * Exact system sample path as per-class job counts per stateful node.
     *
     * @param numEvents number of rows (steps) to record
     * @return the per-class counts of every stateful node, times and events
     */
    public jline.io.Ret.SampleResult sampleSysAggr(int numEvents) {
        LDESResult.SamplePath sp = runSamplePath(numEvents);
        List<Matrix> states = new ArrayList<>();
        for (int isf = 0; isf < sp.statefulNodes.length; isf++) {
            states.add(sp.aggr[isf]);
        }
        return new jline.io.Ret.SampleResult("des", sp.t, states, samplePathEventMatrix(sp, -1),
                true, sp.t.getNumRows());
    }

    /**
     * Generates a sample path with streaming metrics pushed via OTLP.
     *
     * @param node The stateful node to sample
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return SampleResult containing the state trajectory for the node
     */
    public jline.io.Ret.SampleResult stream(jline.lang.nodes.StatefulNode node, StreamingOptions streamingOptions) {
        return stream(node, this.options.samples, streamingOptions);
    }

    /**
     * Generates a sample path with streaming metrics pushed via OTLP.
     *
     * @param node The stateful node to sample
     * @param numEvents Number of time points to sample
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return SampleResult containing the state trajectory for the node
     */
    public jline.io.Ret.SampleResult stream(jline.lang.nodes.StatefulNode node, int numEvents, StreamingOptions streamingOptions) {
        try {
            // Initialize streaming collector
            this.sn = this.model.getStruct(true);
            this.stream = new Collector(streamingOptions, this.sn);

            // Run sample with streaming active
            jline.io.Ret.SampleResult result = sample(node, numEvents);

            // Flush any remaining metrics
            if (result != null && result.t != null && result.t.length() > 0) {
                double finalTime = result.t.get(result.t.length() - 1);
                this.stream.flush(finalTime);
            }

            return result;
        } finally {
            // Cleanup streaming collector
            if (this.stream != null) {
                this.stream.shutdown();
                this.stream = null;
            }
        }
    }

    /**
     * Generates an aggregated sample path with streaming metrics pushed via OTLP.
     *
     * @param node The stateful node to sample
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return SampleResult containing the aggregated state trajectory
     */
    public jline.io.Ret.SampleResult streamAggr(jline.lang.nodes.StatefulNode node, StreamingOptions streamingOptions) {
        return streamAggr(node, this.options.samples, streamingOptions);
    }

    /**
     * Generates an aggregated sample path with streaming metrics pushed via OTLP.
     *
     * @param node The stateful node to sample
     * @param numEvents Number of time points to sample
     * @param streamingOptions Configuration for streaming (endpoint, mode, frequency)
     * @return SampleResult containing the aggregated state trajectory
     */
    public jline.io.Ret.SampleResult streamAggr(jline.lang.nodes.StatefulNode node, int numEvents, StreamingOptions streamingOptions) {
        try {
            // Initialize streaming collector
            this.sn = this.model.getStruct(true);
            this.stream = new Collector(streamingOptions, this.sn);

            // Run sampleAggr with streaming active
            jline.io.Ret.SampleResult result = sampleAggr(node, numEvents);

            // Flush any remaining metrics
            if (result != null && result.t != null && result.t.length() > 0) {
                double finalTime = result.t.get(result.t.length() - 1);
                this.stream.flush(finalTime);
            }

            return result;
        } finally {
            // Cleanup streaming collector
            if (this.stream != null) {
                this.stream.shutdown();
                this.stream = null;
            }
        }
    }

    /**
     * Returns the current streaming collector, or null if not streaming.
     *
     * @return the streaming collector
     */
    public Collector getStream() {
        return this.stream;
    }

    // =====================================================
    // Probability Methods - State Probability Estimation
    // =====================================================

    /**
     * The station of a stateful node, refused by name when the node is not one: the
     * engine's state histogram records station queue lengths only.
     */
    private int histStation(NetworkStruct sn, int nodeIdx, String accessor) {
        int ist = (int) sn.nodeToStation.get(nodeIdx);
        if (ist < 0) {
            throw new LineInputException(ErrorId.input("Argument"), "SolverLDES." + accessor + ": node "
                    + sn.nodenames.get(nodeIdx) + " is not a station; the LDES state histogram records station queue lengths only.");
        }
        return ist;
    }

    /** The model's current state of a stateful node, refused by name when it carries none. */
    private Matrix histCurrentState(NetworkStruct sn, int nodeIdx, String accessor) {
        int isf = (int) sn.nodeToStateful.get(nodeIdx);
        Matrix st = (sn.state == null || isf < 0) ? null : sn.state.get(this.model.getStatefulNodes().get(isf));
        if (st == null || st.isEmpty()) {
            throw new LineInputException(ErrorId.input("Argument"), "SolverLDES." + accessor
                    + ": no state was given and the model carries none for node " + sn.nodenames.get(nodeIdx) + ".");
        }
        return st;
    }

    /**
     * Fraction of simulated time the engine's exact residence-time histogram spends in
     * states whose per-class counts at each of {@code stations} equal the matching row
     * of {@code targets}, as the reference ldesHistProb. The histogram is the
     * {@code stateSpaceAggr} layout, station-major and class-minor.
     */
    private double histProb(NetworkStruct sn, int[] stations, Matrix[] targets) {
        Matrix[] hist = getStateHistogram();
        Matrix space = hist[0], time = hist[1];
        if (space == null || time == null || space.isEmpty() || time.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                    "SolverLDES: the engine returned no state histogram, so no state probability can be read from this run.");
        }
        int R = sn.nclasses;
        double total = 0.0, hit = 0.0;
        for (int row = 0; row < space.getNumRows(); row++) {
            double dt = time.get(row);
            total += dt;
            boolean match = true;
            for (int s = 0; s < stations.length && match; s++) {
                int L = Math.min(targets[s].length(), R);
                for (int r = 0; r < L; r++) {
                    int col = stations[s] * R + r;
                    if (col >= space.getNumCols()) {
                        throw new LineInputException(ErrorId.input("Argument"), "SolverLDES: station " + stations[s]
                                + " is past the end of the state histogram, which holds " + space.getNumCols()
                                + " columns for " + R + " classes.");
                    }
                    if (Math.abs(space.get(row, col) - targets[s].get(r)) >= 1e-9) {
                        match = false;
                        break;
                    }
                }
            }
            if (match) {
                hit += dt;
            }
        }
        return total > 0 ? hit / total : 0.0;
    }

    /** Sum of histProb over the rows of {@code nir}, each a per-class count vector at station {@code ist}. */
    private double histProbRows(NetworkStruct sn, int ist, Matrix nir) {
        double p = 0.0;
        for (int row = 0; row < nir.getNumRows(); row++) {
            Matrix tgt = new Matrix(1, nir.getNumCols());
            for (int c = 0; c < nir.getNumCols(); c++) {
                tgt.set(0, c, nir.get(row, c));
            }
            p += histProb(sn, new int[]{ist}, new Matrix[]{tgt});
        }
        return p;
    }

    /**
     * Steady-state probability of a state at a node, read from the engine's exact
     * joint-state residence-time histogram as the reference {@code getProb.m}. The
     * state is marginalized to per-class counts, which is what the histogram records.
     *
     * @param node  the stateful node to analyze; must be a station
     * @param state the state to evaluate (one per row, probabilities summed); null uses the model's current state
     * @return fraction of simulated time spent in the state
     */
    public ProbabilityResult getProb(jline.lang.nodes.StatefulNode node, Matrix state) {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        int nodeIdx = node.getNodeIndex();
        int ist = histStation(sn, nodeIdx, "getProb");
        Matrix st = state != null ? state : histCurrentState(sn, nodeIdx, "getProb");
        Matrix nir = jline.lang.state.ToMarginal.toMarginal(sn, nodeIdx, st, null, null, null, null, null).nir;
        return new ProbabilityResult(histProbRows(sn, ist, nir));
    }

    /**
     * Estimates state probability using node index.
     *
     * @param nodeIndex Index of the stateful node
     * @param state The state vector to compute probability for
     * @return Estimated probability of the specified state
     */
    @Override
    public ProbabilityResult getProb(int nodeIndex, Matrix state) {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        int isf = (int) sn.nodeToStateful.get(0, nodeIndex);
        jline.lang.nodes.StatefulNode node = this.model.getStatefulNodes().get(isf);
        return getProb(node, state);
    }

    /**
     * Estimates state probability using current network state.
     *
     * @param node The stateful node to analyze
     * @return Estimated probability of current network state at the node
     */
    public ProbabilityResult getProb(jline.lang.nodes.StatefulNode node) {
        return getProb(node, null);
    }

    /**
     * Steady-state probability of a per-class job distribution at a node, read from the
     * engine's exact residence-time histogram as the reference {@code getProbAggr.m}.
     *
     * @param node      the stateful node to analyze; must be a station
     * @param stateAggr per-class job counts (one per row, probabilities summed); null aggregates the model's current state
     * @return fraction of simulated time spent in the aggregated state
     */
    public ProbabilityResult getProbAggr(jline.lang.nodes.StatefulNode node, Matrix stateAggr) {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        int nodeIdx = node.getNodeIndex();
        int ist = histStation(sn, nodeIdx, "getProbAggr");
        Matrix nir = stateAggr;
        if (nir == null) {
            nir = jline.lang.state.ToMarginal.toMarginal(sn, nodeIdx, histCurrentState(sn, nodeIdx, "getProbAggr"),
                    null, null, null, null, null).nir;
        }
        return new ProbabilityResult(histProbRows(sn, ist, nir));
    }

    /**
     * Estimates aggregated state probability using node index.
     *
     * @param nodeIndex Index of the stateful node
     * @param stateAggr The aggregated state vector to compute probability for
     * @return Estimated probability of the specified aggregated state
     */
    @Override
    public ProbabilityResult getProbAggr(int nodeIndex, Matrix stateAggr) {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        int isf = (int) sn.nodeToStateful.get(0, nodeIndex);
        jline.lang.nodes.StatefulNode node = this.model.getStatefulNodes().get(isf);
        return getProbAggr(node, stateAggr);
    }

    /**
     * Estimates aggregated state probability using current network state.
     *
     * @param node The stateful node to analyze
     * @return Estimated probability of current aggregated network state at the node
     */
    public ProbabilityResult getProbAggr(jline.lang.nodes.StatefulNode node) {
        return getProbAggr(node, null);
    }

    /**
     * Joint steady-state probability of the model's current state over every station,
     * read from the engine's exact residence-time histogram as the reference
     * {@code getProbSys.m}. The histogram records per-class counts, so this equals
     * {@link #getProbSysAggr()}.
     *
     * @return fraction of simulated time spent in the current joint state
     */
    @Override
    public ProbabilityResult getProbSys() {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        List<Integer> stations = new ArrayList<>();
        List<Matrix> targets = new ArrayList<>();
        for (int ind = 0; ind < sn.nnodes; ind++) {
            int ist = (int) sn.nodeToStation.get(ind);
            if (ist < 0) {
                continue;
            }
            Matrix nir = jline.lang.state.ToMarginal.toMarginal(sn, ind, histCurrentState(sn, ind, "getProbSys"),
                    null, null, null, null, null).nir;
            Matrix tgt = new Matrix(1, nir.getNumCols());
            for (int c = 0; c < nir.getNumCols(); c++) {
                tgt.set(0, c, nir.get(0, c));
            }
            stations.add(ist);
            targets.add(tgt);
        }
        if (stations.isEmpty()) {
            return new ProbabilityResult(0.0);
        }
        int[] st = new int[stations.size()];
        for (int s = 0; s < st.length; s++) {
            st[s] = stations.get(s);
        }
        return new ProbabilityResult(histProb(sn, st, targets.toArray(new Matrix[0])));
    }

    /**
     * Joint steady-state probability of the model's current aggregated state; the
     * histogram is already per-class, so this is {@link #getProbSys()}, as in the reference.
     *
     * @return fraction of simulated time spent in the current aggregated joint state
     */
    @Override
    public ProbabilityResult getProbSysAggr() {
        return getProbSys();
    }

    // =====================================================
    // Markov reward methods
    // =====================================================

    /**
     * Mean busy period of order n for a set of stations, measured along the
     * simulated sample path.
     *
     * A busy period of order n runs from the instant an arrival raises the jobs
     * held by the set to n up to the instant the set falls back below n
     * (H. Daduna, "Busy Periods for Subnetworks in Stochastic Networks: Mean
     * Value Analysis", J. ACM 35(3), 1988). Periods in progress when the warmup
     * ends are discarded, since their start is not observable.
     *
     * @param stations station indexes forming the subnetwork
     * @param jobClass class index, or -1 to count every class
     * @param order    busy period order, 1 for the ordinary busy period
     * @return mean busy period duration, NaN if no such period completed
     */
    public double getAvgBusyPeriod(int[] stations, int jobClass, int order) {
        if (order < 1) {
            throw new IllegalArgumentException("The busy period order must be positive.");
        }
        LDESOptions opts = (this.options instanceof LDESOptions)
                ? (LDESOptions) this.options : null;
        if (opts == null) {
            throw new LineInputException(ErrorId.input("Option"), "SolverLDES requires LDESOptions to measure busy periods.");
        }
        int[] target = stations.clone();
        java.util.Arrays.sort(target);
        if (opts.busyPeriodOrders < order) {
            opts.busyPeriodOrders = order;
            this.result = new LDESResult();
        }
        if (target.length > 1 && !hasBusyPeriodSubnet(opts, target)) {
            opts.busyPeriodSubnets.add(target);
            this.result = new LDESResult();
        }
        if (((LDESResult) this.result).busyPeriodMean == null) {
            try {
                runAnalyzer();
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e), "LDES busy period analysis failed: " + e.getMessage(), e);
            }
        }
        LDESResult r = (LDESResult) this.result;
        if (r.busyPeriodMean == null) {
            throw new RuntimeException("LDES busy period measurement produced no result.");
        }
        for (int ti = 0; ti < r.busyPeriodStations.size(); ti++) {
            int[] cand = r.busyPeriodStations.get(ti).clone();
            java.util.Arrays.sort(cand);
            if (java.util.Arrays.equals(cand, target) && r.busyPeriodClass[ti] == jobClass) {
                if (r.busyPeriodCount.get(ti, order - 1) <= 0) {
                    return Double.NaN;
                }
                return r.busyPeriodMean.get(ti, order - 1);
            }
        }
        throw new IllegalArgumentException("No busy period target matches the requested stations and class.");
    }

    private static boolean hasBusyPeriodSubnet(LDESOptions opts, int[] target) {
        for (int[] subnet : opts.busyPeriodSubnets) {
            int[] cand = subnet.clone();
            java.util.Arrays.sort(cand);
            if (java.util.Arrays.equals(cand, target)) {
                return true;
            }
        }
        return false;
    }

    /**
     * Steady-state expected reward for every reward function defined on the model.
     *
     * The reward integral E[r] = (1/T) integral_0^T r(X(t)) dt is accumulated inside
     * the discrete-event simulation on the exact integer joint state, so it is correct
     * for nonlinear rewards (e.g. E[n^2]) and converges to the stationary expectation
     * sum_s pi(s) r(s) computed exactly by the CTMC solver.
     *
     * @return map from reward name to expected reward value in steady state
     * @throws IllegalStateException if no rewards are defined on the model
     */
    public Map<String, Double> getAvgReward() {
        // Refresh the struct so the reward functions are visible to the simulation.
        this.sn = this.model.getStruct(true);
        NetworkStruct sn = this.sn;
        if (sn.reward == null || sn.reward.isEmpty()) {
            throw new IllegalStateException(
                "No rewards defined. Use model.setReward(name, rewardFn) before calling reward analysis.");
        }
        try {
            runAnalyzer();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "LDES reward analysis failed: " + e.getMessage(), e);
        }
        if (this.result instanceof LDESResult) {
            LDESResult r = (LDESResult) this.result;
            if (r.avgReward != null) {
                return new LinkedHashMap<String, Double>(r.avgReward);
            }
        }
        throw new RuntimeException("LDES reward computation produced no result.");
    }

    /**
     * Steady-state expected reward for a single named reward function.
     *
     * @return the expected reward value in steady state
     * @throws IllegalArgumentException if the reward name is not defined
     */
    public double getAvgReward(String rewardName) {
        Map<String, Double> all = getAvgReward();
        Double value = all.get(rewardName);
        if (value == null) {
            throw new IllegalArgumentException("Reward '" + rewardName + "' not found.");
        }
        return value;
    }

    /**
     * Single-run transient reward trajectory r(X(t)) recorded along the simulated path.
     *
     * The associated time vector is available via {@link #getRewardTimeVector()}.
     *
     * @param rewardName optional reward name to filter; if null, all rewards are returned
     * @return map from reward name to the reward time series
     * @throws IllegalStateException if no rewards are defined on the model
     */
    public Map<String, double[]> getTranReward(String rewardName) {
        this.sn = this.model.getStruct(true);
        NetworkStruct sn = this.sn;
        if (sn.reward == null || sn.reward.isEmpty()) {
            throw new IllegalStateException(
                "No rewards defined. Use model.setReward(name, rewardFn) before calling getTranReward.");
        }
        try {
            runAnalyzer();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "LDES transient reward analysis failed: " + e.getMessage(), e);
        }
        Map<String, double[]> result = new LinkedHashMap<String, double[]>();
        if (this.result instanceof LDESResult) {
            LDESResult r = (LDESResult) this.result;
            if (r.tranReward != null) {
                for (Map.Entry<String, double[]> e : r.tranReward.entrySet()) {
                    if (rewardName == null || rewardName.equals(e.getKey())) {
                        result.put(e.getKey(), e.getValue());
                    }
                }
                return result;
            }
        }
        throw new RuntimeException("LDES transient reward computation produced no result.");
    }

    /**
     * Transient reward trajectory for all reward functions.
     *
     * @return map from reward name to the reward time series
     */
    public Map<String, double[]> getTranReward() {
        return getTranReward(null);
    }

    /**
     * Time vector associated with {@link #getTranReward()}.
     *
     * @return the time points, or null if not available
     */
    public Matrix getRewardTimeVector() {
        if (this.result instanceof LDESResult) {
            return ((LDESResult) this.result).rewardTime;
        }
        return null;
    }

    /**
     * Names of the reward functions defined on the model.
     *
     * @return list of reward names (empty if none are defined)
     */
    public List<String> getRewardNames() {
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);
        if (sn.reward == null) {
            return new ArrayList<String>();
        }
        return new ArrayList<String>(sn.reward.keySet());
    }

    /**
     * Runs the simulation with state-histogram export enabled and returns the exact
     * joint-state residence-time histogram. Row {@code i} of the returned space matrix
     * is an aggregated system state (CTMC {@code stateSpaceAggr} layout, station-major)
     * and entry {@code i} of the time vector is its residence time. Host languages that
     * cannot pass a Java reward function into the simulation use this to evaluate
     * arbitrary Markov rewards: E[r] = sum_i (time_i / sum(time)) * r(state_i).
     *
     * @return a two-element array {space, time}; both null if the histogram is empty
     */
    public Matrix[] getStateHistogram() {
        if (this.options instanceof LDESOptions) {
            ((LDESOptions) this.options).exportStateHistogram = true;
        }
        this.sn = this.model.getStruct(true);
        try {
            runAnalyzer();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "LDES state-histogram analysis failed: " + e.getMessage(), e);
        }
        if (this.result instanceof LDESResult) {
            LDESResult r = (LDESResult) this.result;
            return new Matrix[] { r.stateHistogramSpace, r.stateHistogramTime };
        }
        return new Matrix[] { null, null };
    }

    /**
     * Runs the simulation with state export enabled and returns the integer joint-state
     * trajectory along the sampled path: {@code {space, time}} where row {@code i} of
     * space is the aggregated state (CTMC {@code stateSpaceAggr} layout) at {@code time[i]}.
     * Host languages evaluate their reward functions on each state to obtain the
     * transient reward trajectory r(X(t)).
     *
     * @return a two-element array {space, time}; both null if unavailable
     */
    public Matrix[] getStateTrajectory() {
        if (this.options instanceof LDESOptions) {
            ((LDESOptions) this.options).exportStateHistogram = true;
        }
        this.sn = this.model.getStruct(true);
        try {
            runAnalyzer();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "LDES state-trajectory analysis failed: " + e.getMessage(), e);
        }
        if (this.result instanceof LDESResult) {
            LDESResult r = (LDESResult) this.result;
            return new Matrix[] { r.stateTrajectorySpace, r.stateTrajectoryTime };
        }
        return new Matrix[] { null, null };
    }

    // =====================================================
    // Empirical CDF Methods
    // =====================================================

    /**
     * Empirical response time CDF, measured on the simulated sample path.
     *
     * <p>A simulator must report what it observed: the base NetworkSolver
     * implementation fabricates an exponential law with the right mean, which is
     * an analytical fallback and says nothing about the tail. The LDES engine
     * records every per-job response time, so the CDF here is the ecdf of those
     * samples, exactly as the reference {@code @SolverLDES/getCdfRespT.m}. Each
     * populated cell is an (n x 2) matrix of [F(t), t]; a (station, class) pair
     * with no observation is left empty rather than filled with a guess.</p>
     *
     * <p>The reference dispatches a LayeredNetwork to {@code getCdfRespTLN};
     * here the two return types differ ({@code DistributionResult} versus a
     * per-entry {@code List<Matrix>}), so a layered model is refused by name
     * with the same redirection instead.</p>
     *
     * @return DistributionResult containing empirical CDFs for each station-class pair
     */
    @Override
    public DistributionResult getCdfRespT() {
        requireNetworkForCdfRespT();
        return getCdfRespT(getAvgRespTHandles());
    }

    /**
     * Empirical response time CDF, handle form. The handle only names which
     * metrics the caller wants; the engine records every (station, class)
     * anyway, so it is accepted for signature compatibility and not read.
     *
     * @param R response time handles, accepted for signature compatibility
     * @return DistributionResult containing empirical CDFs for each station-class pair
     */
    @Override
    public DistributionResult getCdfRespT(AvgHandle R) {
        requireNetworkForCdfRespT();
        // Ensure simulation has been run. EVERY constructor installs an empty
        // LDESResult, so "is there a result object" is always true and is not
        // the question -- the question is whether the analyzer has filled it.
        // The instanceof arm must stay first: it short-circuits before
        // hasResults() can dereference a null result.
        if (!(this.result instanceof LDESResult) || !hasResults()) {
            try {
                runAnalyzer();
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e), "Failed to run LDES simulation for response time CDF: "
                        + e.getMessage(), e);
            }
        }

        LDESResult ldesResult = (LDESResult) this.result;
        NetworkStruct sn = this.sn != null ? this.sn : this.model.getStruct(true);

        if (ldesResult.respTimeSamples == null) {
            throw new RuntimeException("The LDES run returned no response time samples, so an empirical "
                    + "CDF cannot be built. Increase options.samples, or use "
                    + "getPerctRespT(...,'forktail') for the analytical fork-join tail.");
        }

        DistributionResult distResult = new DistributionResult(sn.nstations, sn.nclasses, "response_time");

        // Compute empirical CDF for each station-class pair
        for (int i = 0; i < sn.nstations; i++) {
            for (int r = 0; r < sn.nclasses; r++) {
                if (i < ldesResult.respTimeSamples.length && r < ldesResult.respTimeSamples[i].length) {
                    List<Double> samples = ldesResult.respTimeSamples[i][r];
                    if (samples != null && !samples.isEmpty()) {
                        Matrix cdf = computeEmpiricalCDF(samples);
                        distResult.setCdf(i, r, cdf);
                    }
                }
            }
        }

        return distResult;
    }

    // =====================================================
    // Response time percentiles with confidence intervals
    // =====================================================

    /**
     * Response time percentiles with the default levels 10, 25, 50, 75, 90, 95 and 99.
     *
     * @return one entry per (station, class) pair with recorded response times
     * @see #getPerctRespT(double[])
     */
    public List<LDESPercentileResult> getPerctRespT() {
        return getPerctRespT(new double[]{10, 25, 50, 75, 90, 95, 99});
    }

    /**
     * Steady-state response time percentiles measured on the simulated sample
     * path, each with a confidence interval.
     *
     * <p>The input is the departure-ordered sequence of per-job response times of
     * each (station, class), warmup included, since the procedures detect and
     * delete the warmup themselves. A single run is analysed by FQUEST (Lolos et
     * al., WSC 2023). A replicated run ({@code replications >= 2}, or method
     * {@code parallel}) is analysed by FIRQUEST (Lolos et al., WSC 2025) on the
     * per-replication sequences, each trimmed at the END to the shortest of them,
     * because FIRQUEST needs equal lengths and cutting the tail leaves the
     * warmup at the start and the replications independent.
     *
     * <p>The confidence level is {@code options.confint} when it is set, 0.95
     * otherwise. A pair with too few observations for the procedure gets the
     * empirical quantile of all its samples and NaN interval fields, with a
     * warning; a pair with no observation (e.g. the Source) is omitted.
     *
     * @param percentiles percentile levels, fractions in (0,1) or percentages in (0,100)
     * @return one entry per (station, class) pair with recorded response times
     */
    public List<LDESPercentileResult> getPerctRespT(double[] percentiles) {
        requireNetworkForCdfRespT();
        if (percentiles == null || percentiles.length == 0) {
            percentiles = new double[]{10, 25, 50, 75, 90, 95, 99};
        }
        double[] p = percentiles.clone();
        boolean percent = false;
        for (double v : p) {
            if (v > 1) {
                percent = true;
                break;
            }
        }
        for (int j = 0; j < p.length; j++) {
            if (percent) {
                p[j] = p[j] / 100.0;
            }
            if (!(p[j] > 0.0) || !(p[j] < 1.0)) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "Percentile " + percentiles[j] + " is outside (0,1) and (0,100).");
            }
        }
        if (!(this.result instanceof LDESResult) || !hasResults()
                || ((LDESResult) this.result).respTimeSamples == null) {
            try {
                runAnalyzer();
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e),
                        "Failed to run LDES simulation for response time percentiles: " + e.getMessage(), e);
            }
        }
        LDESResult res = (LDESResult) this.result;
        if (res.respTimeSamples == null) {
            throw new LineUnsupportedException(ErrorId.unsupported("Analysis"),
                    "The LDES run returned no response time samples, so percentiles cannot be "
                    + "estimated. Increase options.samples, or use getPerctRespT(percentiles, \"forktail\") "
                    + "for the analytical fork-join tail.");
        }
        NetworkStruct snp = this.sn != null ? this.sn : this.model.getStruct(true);
        double level = (this.options.confint > 0 && this.options.confint < 1) ? this.options.confint : 0.95;
        double alpha = 1.0 - level;
        boolean replicated = res.respTimeSamplesRep != null && res.respTimeSamplesRep.size() >= 2;
        String method = replicated ? "firquest" : "fquest";
        this.lastPerctMethod = method;
        jline.api.sim.QuestOptions dflt = new jline.api.sim.QuestOptions();

        List<LDESPercentileResult> out = new ArrayList<LDESPercentileResult>();
        for (int i = 0; i < snp.nstations; i++) {
            for (int r = 0; r < snp.nclasses; r++) {
                if (i >= res.respTimeSamples.length || r >= res.respTimeSamples[i].length
                        || res.respTimeSamples[i][r] == null || res.respTimeSamples[i][r].isEmpty()) {
                    continue;
                }
                double[] pooled = toArray(res.respTimeSamples[i][r]);
                double[][] reps = null;
                int nUsed;
                boolean enough;
                if (replicated) {
                    int R = res.respTimeSamplesRep.size();
                    int n = Integer.MAX_VALUE;
                    for (List<Double>[][] rep : res.respTimeSamplesRep) {
                        int len = (i < rep.length && r < rep[i].length && rep[i][r] != null) ? rep[i][r].size() : 0;
                        n = Math.min(n, len);
                    }
                    reps = new double[R][];
                    for (int q = 0; q < R; q++) {
                        reps[q] = n > 0
                                ? Arrays.copyOf(toArray(res.respTimeSamplesRep.get(q)[i][r]), n)
                                : new double[0];
                    }
                    nUsed = R * n;
                    // FIRQUEST starts from b0 = 25 batches of at least one observation per replication
                    enough = n >= 25;
                } else {
                    nUsed = pooled.length;
                    // FQUEST starts from b0 batches and its stage tests need 2*min(s) observations
                    enough = nUsed >= Math.max(dflt.b0, 2 * dflt.s[dflt.s.length - 1]);
                }
                double[] values = new double[p.length];
                double[] lower = new double[p.length];
                double[] upper = new double[p.length];
                double[] hw = new double[p.length];
                boolean[] heur = new boolean[p.length];
                String stationName = snp.nodenames.get((int) snp.stationToNode.get(i));
                String className = snp.classnames.get(r);
                if (!enough) {
                    double[] sorted = pooled.clone();
                    Arrays.sort(sorted);
                    for (int j = 0; j < p.length; j++) {
                        values[j] = sorted[Math.max(0, (int) Math.ceil(sorted.length * p[j]) - 1)];
                        lower[j] = Double.NaN;
                        upper[j] = Double.NaN;
                        hw[j] = Double.NaN;
                    }
                    jline.io.InputOutput.line_warning(mfilename(new Object() {}),
                            "Station %s, class %s: %d response time observations are too few for %s, "
                            + "so its percentiles are empirical quantiles without a confidence interval.\n",
                            stationName, className, replicated ? nUsed : pooled.length, method.toUpperCase());
                    nUsed = pooled.length;
                } else {
                    for (int j = 0; j < p.length; j++) {
                        jline.api.sim.QuantileCIResult ci = replicated
                                ? jline.api.sim.Sim_firquest.sim_firquest(reps, p[j], alpha)
                                : jline.api.sim.Sim_fquest.sim_fquest(pooled, p[j], alpha);
                        values[j] = ci.estimate;
                        lower[j] = ci.lower;
                        upper[j] = ci.upper;
                        hw[j] = ci.halfwidth;
                        heur[j] = ci.heuristic;
                    }
                }
                out.add(new LDESPercentileResult(stationName, className, i, r, p, values, lower, upper,
                        hw, heur, level, method, nUsed));
            }
        }
        if (out.isEmpty()) {
            jline.io.InputOutput.line_warning(mfilename(new Object() {}),
                    "The LDES run recorded no response time at any station.\n");
        }
        return out;
    }

    /**
     * Percentiles by a named method. Only {@code forktail} is served here, by the
     * base implementation, because its {@code Matrix} return type cannot carry an
     * interval; the measured percentiles with FQUEST/FIRQUEST confidence
     * intervals are {@link #getPerctRespT(double[])}.
     *
     * @param percentiles percentile levels, fractions in (0,1) or percentages in (0,100)
     * @param method      "forktail"
     * @return matrix [classes x percentiles] of ForkTail predictions
     */
    @Override
    public Matrix getPerctRespT(double[] percentiles, String method) {
        if (method != null && !"forktail".equalsIgnoreCase(method)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"),
                    "SolverLDES serves method '" + method + "' through getPerctRespT(percentiles), which "
                    + "returns the measured percentiles with FQUEST (one run) or FIRQUEST (replications) "
                    + "confidence intervals; only 'forktail' is taken by this overload.");
        }
        return super.getPerctRespT(percentiles, method);
    }

    private static double[] toArray(List<Double> xs) {
        double[] a = new double[xs.size()];
        for (int j = 0; j < a.length; j++) {
            a[j] = xs.get(j);
        }
        return a;
    }

    // =====================================================
    // Transient CDF Methods
    // =====================================================

    /**
     * Returns cumulative distribution functions of response times during transient analysis.
     * The engine keeps one set of per-job response time samples, so this is the same
     * measured ecdf {@link #getCdfRespT()} reports, under the transient getter's name.
     *
     * @return DistributionResult containing empirical CDFs for each station-class pair
     */
    @Override
    public DistributionResult getTranCdfRespT() {
        requireNetworkForCdfRespT();
        return getTranCdfRespT(getAvgRespTHandles());
    }

    /**
     * Returns cumulative distribution functions of response times during transient analysis.
     *
     * @param R response time handles specifying which metrics to compute
     * @return DistributionResult containing empirical CDFs for each station-class pair
     */
    @Override
    public DistributionResult getTranCdfRespT(AvgHandle R) {
        return getCdfRespT(R);
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     * For LDES, passage times are equivalent to response times in single-visit networks.
     *
     * @return DistributionResult containing empirical CDFs for passage times
     */
    @Override
    public DistributionResult getTranCdfPassT() {
        return getTranCdfPassT(getAvgRespTHandles());
    }

    /**
     * Returns cumulative distribution functions of passage times during transient analysis.
     *
     * @param R response time handles specifying which metrics to compute
     * @return DistributionResult containing empirical CDFs for passage times
     */
    @Override
    public DistributionResult getTranCdfPassT(AvgHandle R) {
        // For single-visit networks, passage time equals response time
        // Use the same implementation as getTranCdfRespT
        return getTranCdfRespT(R);
    }

    /**
     * Computes empirical CDF from a list of samples.
     *
     * @param samples list of response time observations
     * @return Matrix with columns [F, X] where F is CDF values and X is data values
     */
    private Matrix computeEmpiricalCDF(List<Double> samples) {
        if (samples == null || samples.isEmpty()) {
            return new Matrix(0, 2);
        }

        // Sort samples
        double[] sortedSamples = samples.stream().mapToDouble(Double::doubleValue).sorted().toArray();
        int n = sortedSamples.length;

        // Build unique values with their CDF
        List<Double> uniqueX = new ArrayList<>();
        List<Double> cdfF = new ArrayList<>();

        double prevVal = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < n; i++) {
            double val = sortedSamples[i];
            if (val != prevVal) {
                uniqueX.add(val);
                cdfF.add((i + 1.0) / n);
                prevVal = val;
            } else {
                // Update the CDF value for this duplicate
                cdfF.set(cdfF.size() - 1, (i + 1.0) / n);
            }
        }

        // Create result matrix [F, X]
        Matrix result = new Matrix(uniqueX.size(), 2);
        for (int i = 0; i < uniqueX.size(); i++) {
            result.set(i, 0, cdfF.get(i));  // F (CDF value)
            result.set(i, 1, uniqueX.get(i));  // X (data value)
        }

        return result;
    }

    // =====================================================
    // Transient Probability Methods
    // =====================================================

    /**
     * Computes transient state probabilities at a specific node over time using LDES simulation.
     *
     * @param node the stateful node to analyze
     * @return ProbabilityResult containing transient probability data
     */
    public ProbabilityResult getTranProb(StatefulNode node) {
        // Ensure finite timespan
        if (this.options.timespan == null || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "getTranProb in SolverLDES requires a finite timespan. " +
                    "Use: SolverLDES(model, \"timespan\", new double[]{0, T})");
        }

        // Run transient simulation
        try {
            getTranAvg();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Failed to run transient LDES simulation: " + e.getMessage(), e);
        }

        // Get sample path for this node
        jline.io.Ret.SampleResult sampleResult = sample(node, this.options.samples);

        if (sampleResult == null || sampleResult.t == null) {
            return new ProbabilityResult();
        }

        // Return probability result with the sampled state trajectory stored in probability field
        ProbabilityResult result = new ProbabilityResult();
        if (sampleResult.state instanceof Matrix) {
            result.probability = (Matrix) sampleResult.state;
        }
        result.state = sampleResult.t;
        return result;
    }

    /**
     * Computes transient aggregated state probabilities at a specific node over time.
     *
     * @param node the stateful node to analyze
     * @return ProbabilityResult containing transient aggregated probability data
     */
    public ProbabilityResult getTranProbAggr(StatefulNode node) {
        // Ensure finite timespan
        if (this.options.timespan == null || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "getTranProbAggr in SolverLDES requires a finite timespan. " +
                    "Use: SolverLDES(model, \"timespan\", new double[]{0, T})");
        }

        // Run transient simulation
        try {
            getTranAvg();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Failed to run transient LDES simulation: " + e.getMessage(), e);
        }

        // Get aggregated sample path for this node
        jline.io.Ret.SampleResult sampleResult = sampleAggr(node, this.options.samples);

        if (sampleResult == null || sampleResult.t == null) {
            return new ProbabilityResult();
        }

        // Return probability result with the sampled state trajectory
        ProbabilityResult result = new ProbabilityResult();
        if (sampleResult.state instanceof Matrix) {
            result.probability = (Matrix) sampleResult.state;
        }
        result.state = sampleResult.t;
        result.isAggregated = true;
        return result;
    }

    /**
     * Computes transient system-wide state probabilities over time using LDES simulation.
     *
     * @return ProbabilityResult containing transient system probability data
     */
    public ProbabilityResult getTranProbSys() {
        // Ensure finite timespan
        if (this.options.timespan == null || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "getTranProbSys in SolverLDES requires a finite timespan. " +
                    "Use: SolverLDES(model, \"timespan\", new double[]{0, T})");
        }

        // Run transient simulation
        try {
            getTranAvg();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Failed to run transient LDES simulation: " + e.getMessage(), e);
        }

        // Get system-wide sample path
        jline.io.Ret.SampleResult sampleResult = sampleSys(this.options.samples);

        if (sampleResult == null || sampleResult.t == null) {
            return new ProbabilityResult();
        }

        // Return probability result with time stored in state field
        ProbabilityResult result = new ProbabilityResult();
        result.state = sampleResult.t;
        return result;
    }

    /**
     * Computes transient system-wide aggregated state probabilities over time.
     *
     * @return ProbabilityResult containing transient system aggregated probability data
     */
    public ProbabilityResult getTranProbSysAggr() {
        // Ensure finite timespan
        if (this.options.timespan == null || !Double.isFinite(this.options.timespan[1])) {
            throw new LineInputException(ErrorId.input("Option"), "getTranProbSysAggr in SolverLDES requires a finite timespan. " +
                    "Use: SolverLDES(model, \"timespan\", new double[]{0, T})");
        }

        // Run transient simulation
        try {
            getTranAvg();
        } catch (Exception e) {
            throw LineException.create(LineException.errorIdOf(e), "Failed to run transient LDES simulation: " + e.getMessage(), e);
        }

        // Get aggregated system-wide sample path
        jline.io.Ret.SampleResult sampleResult = sampleSysAggr(this.options.samples);

        if (sampleResult == null || sampleResult.t == null) {
            return new ProbabilityResult();
        }

        // Return probability result with time stored in state field
        ProbabilityResult result = new ProbabilityResult();
        result.state = sampleResult.t;
        result.isAggregated = true;
        return result;
    }
}

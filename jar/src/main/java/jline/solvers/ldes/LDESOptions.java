/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes;

import jline.VerboseLevel;
import jline.lang.constant.SolverType;
import jline.solvers.SolverOptions;

/**
 * Configuration options for the LDES solver.
 *
 * <p>LDESOptions extends the base solver options to provide LDES-specific
 * configuration parameters. LDES uses the SSJ library for discrete-event simulation
 * that generates sample paths of the queueing network state evolution over time.</p>
 *
 * <p>Key LDES characteristics:
 * <ul>
 *   <li>Discrete event simulation approach using SSJ library</li>
 *   <li>Handles multiclass Jackson queueing networks</li>
 *   <li>Supports steady-state analysis</li>
 *   <li>Provides statistical estimates with confidence intervals</li>
 *   <li>Uses event-count based stopping (samples = max service completions)</li>
 *   <li>Default: 200,000 service completion events</li>
 * </ul>
 * </p>
 *
 * <p><b>Default Configuration (based on benchmark analysis):</b>
 * <pre>
 * samples     = 200,000   (good accuracy/speed balance, ~5% mean error)
 * tranfilter  = "mser5"   (adaptive warmup detection)
 * warmupfrac  = 0.20      (20% warmup for fixed filter)
 * cimethod    = "obm"     (overlapping batch means)
 * obmoverlap  = 0.50      (50% overlap)
 * cnvgon      = false     (fixed event count)
 * </pre>
 * For heavy-tailed workloads (high SCV), consider increasing samples to 500,000+.
 * </p>
 *
 * @see SolverLDES
 * @see SolverOptions
 * @since 1.0
 */
public class LDESOptions extends SolverOptions {

    /** Default number of service completion events for LDES solver (200,000) */
    public static final int DEFAULT_SAMPLES = 200000;

    /** Default convergence tolerance (5% relative precision) */
    public static final double DEFAULT_CNVG_TOL = 0.05;

    /** Default minimum number of batches before checking convergence */
    public static final int DEFAULT_CNVG_BATCH = 20;

    /**
     * Enable convergence-based stopping.
     * When enabled, simulation stops when confidence interval half-width relative
     * to mean falls below the convergence tolerance for all metrics.
     * Default: false (disabled to maintain backward compatibility with existing tests)
     */
    public boolean cnvgon = false;

    /**
     * Convergence tolerance - stop when (CI half-width / mean) is below this threshold.
     * A value of 0.05 means 5% relative precision.
     * Default: 0.05
     */
    public double cnvgtol = DEFAULT_CNVG_TOL;

    /**
     * Minimum number of batches required before checking for convergence.
     * More batches provide more reliable confidence interval estimates.
     * Default: 20
     */
    public int cnvgbatch = DEFAULT_CNVG_BATCH;

    /**
     * Number of events between convergence checks.
     * A value of 0 means auto-calculate (samples / 50).
     * Default: 0 (auto)
     */
    public int cnvgchk = 0;

    // ==================== Transient Detection Options ====================

    /** Default MSER batch size (MSER-5 standard) */
    public static final int DEFAULT_MSER_BATCH = 5;

    /** Default warmup fraction when using fixed method */
    public static final double DEFAULT_WARMUP_FRAC = 0.2;

    /**
     * Transient filter method for warmup detection and removal.
     * Valid values: "mser5" (automatic MSER-5), "fixed" (fixed fraction), "none" (no filtering).
     * Default: "mser5"
     */
    public String tranfilter = "mser5";

    /**
     * Batch size for MSER transient detection algorithm.
     * Only used when tranfilter = "mser5".
     * Default: 5 (standard MSER-5)
     */
    public int mserbatch = DEFAULT_MSER_BATCH;

    /**
     * Warmup fraction when using fixed transient filter.
     * Fraction of total events discarded as warmup (0.0 to 1.0).
     * Only used when tranfilter = "fixed".
     * Default: 0.2 (20% warmup)
     */
    public double warmupfrac = DEFAULT_WARMUP_FRAC;

    /** Default number of transient observation points (see {@link #tranobs}). */
    public static final int DEFAULT_TRAN_OBS = 1000;

    /**
     * Number of equally spaced observation points of a transient trajectory
     * (analysis over options.timespan). The horizon is split into tranobs
     * intervals of equal length and the state is recorded at each boundary.
     * It fixes the time grid only: the simulated event budget is unaffected.
     * Default: 1000, the native C++ engine's value
     */
    public int tranobs = DEFAULT_TRAN_OBS;

    // ==================== Confidence Interval Options ====================

    /** Default OBM overlap fraction (50% overlap) */
    public static final double DEFAULT_OBM_OVERLAP = 0.5;

    /** Default minimum batch size for CI computation */
    public static final int DEFAULT_CI_MIN_BATCH = 10;

    /** Default minimum observations required for CI computation */
    public static final int DEFAULT_CI_MIN_OBS = 100;

    /**
     * Confidence interval computation method.
     * Valid values: "obm" (overlapping batch means), "bm" (batch means),
     * "spectral" (Heidelberger-Welch spectral analysis), "none" (no CI).
     * Default: "obm"
     */
    public String cimethod = "obm";

    /**
     * Overlap fraction for OBM confidence intervals (0.0 to 1.0).
     * 0.5 = 50% overlap (standard), 0.0 = non-overlapping (same as bm).
     * Only used when cimethod = "obm".
     * Default: 0.5
     */
    public double obmoverlap = DEFAULT_OBM_OVERLAP;

    /**
     * Minimum batch size for confidence interval computation.
     * Actual batch size is max(ciminbatch, sqrt(n)) where n is sample count.
     * Default: 10
     */
    public int ciminbatch = DEFAULT_CI_MIN_BATCH;

    /**
     * Minimum number of post-warmup observations required before computing CIs.
     * If fewer observations available, CI is set to 0 (unavailable).
     * Default: 100
     */
    public int ciminobs = DEFAULT_CI_MIN_OBS;

    /** Default fraction of lowest frequencies used for spectral regression */
    public static final double DEFAULT_SPECTRAL_LOW_FREQ_FRAC = 0.25;

    /**
     * Fraction of lowest frequencies to use for log-periodogram regression
     * in the Heidelberger-Welch spectral method.
     * Only used when cimethod = "spectral".
     * Default: 0.25 (lowest 25% of frequencies)
     */
    public double spectralLowFreqFrac = DEFAULT_SPECTRAL_LOW_FREQ_FRAC;

    /**
     * Enable detailed BAS (Blocking After Service) tracing for debugging.
     * Default: false
     */
    public boolean basTrace = false;

    /**
     * When true, the simulator accumulates the exact joint-state residence-time
     * histogram and exposes it via {@code LDESResult}. Host languages that cannot
     * pass a Java reward function into the simulation (MATLAB, native Python) use
     * it to evaluate arbitrary Markov rewards on the empirical state distribution.
     * Default: false
     */
    public boolean exportStateHistogram = false;

    /**
     * Number of events of the exact sample path to record, 0 to record none.
     * When positive the simulator runs a single replication without warmup
     * removal and stops after this many path events, logging every arrival,
     * service start, departure, drop and phase change with its time, node,
     * class, job id and phase, together with the LINE state of every stateful
     * node before each event. Recording consumes no random draw from any
     * simulation stream, so the path is the one the run would take anyway.
     * Default: 0
     */
    public int samplePathEvents = 0;

    /**
     * Highest busy period order measured along the sample path. A busy period of
     * order n for a set of stations runs from the instant an arrival raises the
     * jobs held by the set to n up to the instant the set falls back below n
     * (H. Daduna, J. ACM 35(3), 1988). When positive, the simulator measures the
     * orders 1..busyPeriodOrders for every station, for every station-class pair,
     * and for every set declared in {@link #busyPeriodSubnets}.
     * Default: 0 (no busy period measurement)
     */
    public int busyPeriodOrders = 0;

    /**
     * Station sets whose joint busy periods are measured, each given as station
     * indexes. Empty unless the caller declares a subnetwork; the per-station and
     * per-class busy periods are always measured when {@link #busyPeriodOrders}
     * is positive.
     */
    public java.util.List<int[]> busyPeriodSubnets = new java.util.ArrayList<int[]>();

    /**
     * Measures the busy periods of orders 1..orders.
     * @param orders highest order measured, 0 disables the measurement
     * @return this options object
     */
    public LDESOptions busyPeriods(int orders) {
        this.busyPeriodOrders = orders;
        return this;
    }

    /**
     * Adds a station set whose joint busy period is measured.
     * @param stations station indexes forming the subnetwork
     * @return this options object
     */
    public LDESOptions busyPeriodSubnet(int... stations) {
        this.busyPeriodSubnets.add(stations.clone());
        return this;
    }

    // ==================== Event Limit Options ====================

    /**
     * Maximum number of total simulation events (all types: arrivals, departures,
     * routing, setup, etc.). When set to a positive value, the simulation stops
     * when this limit is reached, regardless of service completion count.
     * A value of -1 means no limit (only service completion count is used).
     * Default: -1 (no limit)
     */
    public int maxSimEvents = -1;

    /**
     * Wall-clock time budget in seconds for the simulation. When set to a
     * positive, finite value, the SSJ event loop stops early once the elapsed
     * wall-clock time exceeds this budget (stopping_reason = "max_time"). A value
     * of Double.POSITIVE_INFINITY (default) means no wall-clock limit.
     */
    public double maxTime = Double.POSITIVE_INFINITY;

    // ==================== Discrete-Time (Slotted) Options ====================

    /** Default slot length used when slotted mode is enabled without an explicit length. */
    public static final double DEFAULT_SLOT_LENGTH = 1.0;

    /**
     * Runs the simulation on a discrete time scale: every sampled interval must
     * fall on the lattice {@code {slotLength, 2*slotLength, ...}}, events within
     * one slot boundary are ordered by a fixed phase (completions, then internal
     * routing, then external arrivals, then bookkeeping), and the warmup and
     * time-horizon cuts are snapped to slot boundaries.
     *
     * <p>The mode does not discretize a continuous model. A sample that is not a
     * lattice point is an error, not something to round, because rounding would
     * silently replace the modelled distribution with a different one.
     *
     * <p>Default: false (continuous time).
     */
    public boolean slotted = false;

    /**
     * Length of one slot in model time units. Only meaningful when
     * {@link #slotted} is true. Default: 1.0.
     */
    public double slotLength = DEFAULT_SLOT_LENGTH;

    // ==================== Parallel Replication Options ====================

    /** Default number of replications (1 = single run, backward compatible) */
    public static final int DEFAULT_REPLICATIONS = 1;

    /**
     * Number of independent replications to run.
     * When > 1, enables parallel replication mode where each replication
     * runs independently with its own RNG stream, and results are aggregated
     * using cross-replication variance for confidence intervals.
     * Default: 1 (single long run with batch means, backward compatible)
     */
    public int replications = DEFAULT_REPLICATIONS;

    /**
     * Number of parallel threads for replication execution.
     * Default: Runtime.getRuntime().availableProcessors() / 2
     * Only used when replications > 1.
     */
    public int numThreads = (int) Math.ceil(Runtime.getRuntime().availableProcessors() / 2.0);

    /**
     * Base URL of an LDES REST server, e.g. "http://localhost:29203" (the
     * imperialqore/ldes container). When set, the model is serialized to
     * model.json and POSTed to &lt;url&gt;/api/v1/solve instead of being simulated
     * in this JVM; the returned ldes-result document is deserialized into an
     * {@link LDESResult}. Null or empty means solve locally.
     */
    public String restUrl = null;

    /**
     * Constructs a new LDESOptions instance with default LDES solver configuration.
     * Sets the maximum service completion events to 200,000 by default.
     * Verbose output is disabled by default for LDES.
     */
    public LDESOptions() {
        super(SolverType.LDES);
        this.samples = DEFAULT_SAMPLES;
        // see _kb/09-ldes-and-cache.md (SolverLDES.java notes: verbose defaults to GlobalConstants)
        this.confint = 0.95; // enable 95% confidence intervals by default
    }

    /**
     * Sets the LDES REST server that will run the simulation.
     * @param url base URL, e.g. "http://localhost:29203"; null or empty solves locally
     * @return this options instance for method chaining
     */
    public LDESOptions setRestUrl(String url) {
        this.restUrl = url;
        return this;
    }

    /**
     * Sets whether convergence-based stopping is enabled.
     * @param enabled true to enable convergence checking
     * @return this options instance for method chaining
     */
    public LDESOptions setCnvgon(boolean enabled) {
        this.cnvgon = enabled;
        return this;
    }

    /**
     * Sets the convergence tolerance.
     * @param tolerance the relative precision threshold (e.g., 0.05 for 5%)
     * @return this options instance for method chaining
     */
    public LDESOptions setCnvgtol(double tolerance) {
        this.cnvgtol = tolerance;
        return this;
    }

    /**
     * Sets the minimum number of batches before checking convergence.
     * @param minBatches the minimum number of batches required
     * @return this options instance for method chaining
     */
    public LDESOptions setCnvgbatch(int minBatches) {
        this.cnvgbatch = minBatches;
        return this;
    }

    /**
     * Sets the number of events between convergence checks.
     * @param interval the number of events (0 for auto-calculation)
     * @return this options instance for method chaining
     */
    public LDESOptions setCnvgchk(int interval) {
        this.cnvgchk = interval;
        return this;
    }

    // ==================== Transient Detection Setters ====================

    /**
     * Sets the transient filter method.
     * @param method the transient filter method ("mser5", "fixed", or "none")
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if method is not valid
     */
    public LDESOptions setTranfilter(String method) {
        if (!"mser5".equals(method) && !"fixed".equals(method) && !"none".equals(method)) {
            throw new IllegalArgumentException("tranfilter must be 'mser5', 'fixed', or 'none'");
        }
        this.tranfilter = method;
        return this;
    }

    /**
     * Sets the number of equally spaced transient observation points.
     * @param n the number of observation intervals over the timespan (positive)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if n is not positive
     */
    public LDESOptions setTranobs(int n) {
        if (n <= 0) {
            throw new IllegalArgumentException("tranobs must be positive");
        }
        this.tranobs = n;
        return this;
    }

    /**
     * Sets the MSER batch size.
     * @param batchSize the batch size for MSER algorithm (must be >= 1)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if batchSize is less than 1
     */
    public LDESOptions setMserbatch(int batchSize) {
        if (batchSize < 1) {
            throw new IllegalArgumentException("mserbatch must be at least 1");
        }
        this.mserbatch = batchSize;
        return this;
    }

    /**
     * Sets the warmup fraction for fixed transient filter.
     * @param fraction the warmup fraction (0.0 to 1.0, exclusive)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if fraction is not in [0, 1)
     */
    public LDESOptions setWarmupfrac(double fraction) {
        if (fraction < 0.0 || fraction >= 1.0) {
            throw new IllegalArgumentException("warmupfrac must be in [0, 1)");
        }
        this.warmupfrac = fraction;
        return this;
    }

    // ==================== Confidence Interval Setters ====================

    /**
     * Sets the confidence interval computation method.
     * @param method the CI method ("obm", "bm", or "none")
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if method is not valid
     */
    public LDESOptions setCimethod(String method) {
        if (!"obm".equals(method) && !"bm".equals(method) && !"spectral".equals(method) && !"none".equals(method)) {
            throw new IllegalArgumentException("cimethod must be 'obm', 'bm', 'spectral', or 'none'");
        }
        this.cimethod = method;
        return this;
    }

    /**
     * Sets the fraction of lowest frequencies for spectral log-periodogram regression.
     * @param fraction the fraction (0.0 to 1.0, exclusive of 0)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if fraction is not in (0, 1]
     */
    public LDESOptions setSpectralLowFreqFrac(double fraction) {
        if (fraction <= 0.0 || fraction > 1.0) {
            throw new IllegalArgumentException("spectralLowFreqFrac must be in (0, 1]");
        }
        this.spectralLowFreqFrac = fraction;
        return this;
    }

    /**
     * Sets the OBM overlap fraction.
     * @param overlap the overlap fraction (0.0 to 1.0)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if overlap is not in [0, 1]
     */
    public LDESOptions setObmoverlap(double overlap) {
        if (overlap < 0.0 || overlap > 1.0) {
            throw new IllegalArgumentException("obmoverlap must be in [0, 1]");
        }
        this.obmoverlap = overlap;
        return this;
    }

    /**
     * Sets the minimum batch size for CI computation.
     * @param minSize the minimum batch size (must be >= 2)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if minSize is less than 2
     */
    public LDESOptions setCiminbatch(int minSize) {
        if (minSize < 2) {
            throw new IllegalArgumentException("ciminbatch must be at least 2");
        }
        this.ciminbatch = minSize;
        return this;
    }

    /**
     * Sets the minimum observations required for CI computation.
     * @param minObs the minimum number of observations (must be >= 10)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if minObs is less than 10
     */
    public LDESOptions setCiminobs(int minObs) {
        if (minObs < 10) {
            throw new IllegalArgumentException("ciminobs must be at least 10");
        }
        this.ciminobs = minObs;
        return this;
    }

    // ==================== Event Limit Setters ====================

    /**
     * Sets the maximum number of total simulation events.
     * @param maxEvents the maximum number of events (-1 for no limit, must be >= 1 or -1)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if maxEvents is less than 1 and not -1
     */
    public LDESOptions setMaxSimEvents(int maxEvents) {
        if (maxEvents < 1 && maxEvents != -1) {
            throw new IllegalArgumentException("maxSimEvents must be >= 1 or -1 (no limit)");
        }
        this.maxSimEvents = maxEvents;
        return this;
    }

    // ==================== Parallel Replication Setters ====================

    /**
     * Sets the number of independent replications to run.
     * When > 1, enables parallel replication mode with cross-replication CI.
     * @param numReps number of replications (must be >= 1)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if numReps is less than 1
     */
    public LDESOptions setReplications(int numReps) {
        if (numReps < 1) {
            throw new IllegalArgumentException("replications must be at least 1");
        }
        this.replications = numReps;
        return this;
    }

    /**
     * Sets the number of parallel threads for replication execution.
     * @param threads number of threads (must be >= 1)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if threads is less than 1
     */
    public LDESOptions setNumThreads(int threads) {
        if (threads < 1) {
            throw new IllegalArgumentException("numThreads must be at least 1");
        }
        this.numThreads = threads;
        return this;
    }

    /**
     * Enables or disables discrete-time (slotted) simulation.
     * @param enabled true to run on a discrete time scale
     * @return this options instance for method chaining
     */
    public LDESOptions setSlotted(boolean enabled) {
        this.slotted = enabled;
        return this;
    }

    /**
     * Sets the slot length and enables slotted mode.
     * @param length slot length in model time units (must be positive and finite)
     * @return this options instance for method chaining
     * @throws IllegalArgumentException if length is not positive and finite
     */
    public LDESOptions setSlotLength(double length) {
        if (!(length > 0.0) || Double.isInfinite(length)) {
            throw new IllegalArgumentException("slotLength must be positive and finite");
        }
        this.slotLength = length;
        this.slotted = true;
        return this;
    }

    /**
     * Creates a deep copy of this LDESOptions object.
     * Overrides the base class copy() to preserve LDES-specific fields.
     *
     * @return a deep copy of this LDESOptions object
     */
    @Override
    public LDESOptions copy() {
        LDESOptions cloned = new LDESOptions();

        // Copy base class fields
        cloned.cache = this.cache;
        cloned.cutoff = this.cutoff != null ? this.cutoff.copy() : null;

        if (this.config != null) {
            cloned.config = this.config.copy();
        }

        cloned.force = this.force;
        cloned.hide_immediate = this.hide_immediate;
        cloned.init_sol = this.init_sol != null ? this.init_sol : new jline.util.matrix.Matrix(0, 0);
        cloned.init_jobs = this.init_jobs != null ? this.init_jobs : new jline.util.matrix.Matrix(0, 0);
        cloned.track_jobs = this.track_jobs;
        cloned.iter_max = this.iter_max;
        cloned.iter_tol = this.iter_tol;
        cloned.tol = this.tol;
        cloned.keep = this.keep;
        cloned.lang = this.lang;
        cloned.method = this.method;
        cloned.remote = this.remote;
        cloned.remote_endpoint = this.remote_endpoint;

        if (this.odesolvers != null) {
            cloned.odesolvers = new ODESolvers();
            cloned.odesolvers.odeminstep = this.odesolvers.odeminstep;
            cloned.odesolvers.odemaxstep = this.odesolvers.odemaxstep;
            cloned.odesolvers.fastODESolver = this.odesolvers.fastODESolver;
            cloned.odesolvers.accurateODESolver = this.odesolvers.accurateODESolver;
            cloned.odesolvers.fastStiffODESolver = this.odesolvers.fastStiffODESolver;
            cloned.odesolvers.accurateStiffODESolver = this.odesolvers.accurateStiffODESolver;
        }

        cloned.samples = this.samples;
        cloned.exportStateHistogram = this.exportStateHistogram;
        cloned.samplePathEvents = this.samplePathEvents;
        cloned.busyPeriodOrders = this.busyPeriodOrders;
        cloned.busyPeriodSubnets = new java.util.ArrayList<int[]>();
        for (int[] subnet : this.busyPeriodSubnets) {
            cloned.busyPeriodSubnets.add(subnet.clone());
        }
        cloned.seed = this.seed;
        cloned.stiff = this.stiff;
        cloned.timespan = this.timespan != null ? this.timespan.clone() : new double[]{Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY};
        cloned.timestep = this.timestep;
        cloned.verbose = this.verbose;
        cloned.confint = this.confint;
        cloned.timeout = this.timeout;
        cloned.ctmc_max_states = this.ctmc_max_states;

        // Copy LDES-specific fields
        cloned.cnvgon = this.cnvgon;
        cloned.cnvgtol = this.cnvgtol;
        cloned.cnvgbatch = this.cnvgbatch;
        cloned.cnvgchk = this.cnvgchk;

        // Copy transient detection options
        cloned.tranfilter = this.tranfilter;
        cloned.mserbatch = this.mserbatch;
        cloned.warmupfrac = this.warmupfrac;
        cloned.tranobs = this.tranobs;

        // Copy confidence interval options
        cloned.cimethod = this.cimethod;
        cloned.obmoverlap = this.obmoverlap;
        cloned.ciminbatch = this.ciminbatch;
        cloned.ciminobs = this.ciminobs;
        cloned.spectralLowFreqFrac = this.spectralLowFreqFrac;

        // Copy event limit options
        cloned.maxSimEvents = this.maxSimEvents;
        cloned.maxTime = this.maxTime;

        // Copy parallel replication options
        cloned.replications = this.replications;
        cloned.numThreads = this.numThreads;
        cloned.slotted = this.slotted;
        cloned.slotLength = this.slotLength;

        // Copy remote engine endpoint
        cloned.restUrl = this.restUrl;

        return cloned;
    }
}

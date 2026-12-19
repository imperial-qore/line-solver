/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

/**
 * SSJ-based discrete event simulation engine for LayeredNetwork (LQN) models.
 *
 * Mechanically translated from Solver_ssj_ln.kt.
 */
package jline.solvers.ldes.handlers;

import jline.GlobalConstants;
import jline.api.mam.Map_sample;
import jline.api.mam.Me_sample;
import jline.api.mam.Rap_sample;
import jline.lang.constant.ActivityPrecedenceType;
import jline.lang.constant.CallType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.ReplacementStrategy;
import jline.lang.constant.RoutingStrategy;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.processes.Distribution;
import jline.lang.processes.DiscreteDistribution;
import jline.lang.processes.Replayer;
import jline.util.matrix.MatrixCell;
import jline.solvers.SolverOptions;
import jline.solvers.ldes.LNLDESResult;
import jline.util.matrix.Matrix;
import jline.util.Pair;
import umontreal.ssj.simevents.Event;
import umontreal.ssj.simevents.Simulator;
import umontreal.ssj.stat.Tally;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedList;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Random;
import java.util.Set;

public final class Solver_ssj_ln {

    private Solver_ssj_ln() {}

    /**
     * Steady-state LayeredNetwork simulation using SSJ library.
     */
    public static LNLDESResult solver_ssj_ln(LayeredNetworkStruct lsn, SolverOptions options) {
        // INDEPENDENT REPLICATIONS (LDESOptions.replications, CLI --replications) since
        // 2026-12-11, with the rules of the native layered engine (ldes_ln_engine_solve).
        // One replication, or none requested, is the single path below, unchanged.
        if (options instanceof jline.solvers.ldes.LDESOptions
                && ((jline.solvers.ldes.LDESOptions) options).replications >= 2) {
            return solveReplicated(lsn, (jline.solvers.ldes.LDESOptions) options);
        }
        return solveOnePath(lsn, options);
    }

    /**
     * The run's budget in activity completions. An explicit event budget
     * (LDESOptions.maxSimEvents, CLI -e/--maxevents) takes precedence over
     * options.samples, as the native C++ engine has always read it; before
     * 2026-11-14 this engine ignored -e on a layered model.
     */
    private static double budgetOf(SolverOptions options) {
        double maxEvents = (double) options.samples;
        if (options instanceof jline.solvers.ldes.LDESOptions
                && ((jline.solvers.ldes.LDESOptions) options).maxSimEvents > 0) {
            maxEvents = (double) ((jline.solvers.ldes.LDESOptions) options).maxSimEvents;
        }
        return maxEvents;
    }

    /**
     * The horizon of a TRANSIENT run, timespan[1], or -1 for the steady-state run (no
     * timespan, or an infinite end). As on the Network path the series always starts at
     * time 0 from the engine's initial state; timespan[0] is not read.
     */
    public static double transientHorizon(SolverOptions options) {
        if (options.timespan == null || options.timespan.length < 2
                || !Double.isFinite(options.timespan[1])) {
            return -1.0;
        }
        if (!(options.timespan[1] > 0)) {
            throw new jline.io.LineInputException("SolverLDES (layered engine): the transient horizon "
                    + "timespan[1] must be positive, got " + options.timespan[1]);
        }
        return options.timespan[1];
    }

    /** The seed of path R of a replicated transient: splitmix64 of (seed, r), as a non-negative int. */
    static int transientPathSeed(long seed, int r) {
        long z = seed * 0x9E3779B97F4A7C15L + (r + 1L) * 0xBF58476D1CE4E5B9L;
        z = (z ^ (z >>> 30)) * 0xBF58476D1CE4E5B9L;
        z = (z ^ (z >>> 27)) * 0x94D049BB133111EBL;
        z = z ^ (z >>> 31);
        return (int) (z & 0x7FFFFFFFL);
    }

    /** Observation points of a transient run: LDESOptions.tranobs, else the default. */
    private static int transientObs(SolverOptions options) {
        return (options instanceof jline.solvers.ldes.LDESOptions)
                ? ((jline.solvers.ldes.LDESOptions) options).tranobs
                : jline.solvers.ldes.LDESOptions.DEFAULT_TRAN_OBS;
    }

    /** One simulated path: the engine as it ran before replications existed. */
    private static LNLDESResult solveOnePath(LayeredNetworkStruct lsn, SolverOptions options) {
        LNSSJSimulator simulator = new LNSSJSimulator(lsn, options);
        double horizon = transientHorizon(options);
        if (horizon > 0) {
            simulator.simulateTransient(horizon, transientObs(options));
            LNLDESResult result = simulator.getLNLDESResult();
            simulator.attachTransient(result);
            result.timedOut = simulator.stoppedByWallClock;
            result.stoppingReason = simulator.stoppedByWallClock ? "max_time" : "max_events";
            return result;
        }
        simulator.simulate(budgetOf(options));
        LNLDESResult result = simulator.getLNLDESResult();
        result.timedOut = simulator.stoppedByWallClock;
        result.stoppingReason = simulator.stoppedByWallClock ? "max_time" : "max_events";
        return result;
    }

    /**
     * R >= 2 INDEPENDENT REPLICATIONS of a layered model, the native layered engine's
     * rules (ldes_ln_engine_solve): path r runs with seed {@code seed + r} (a negative seed
     * gives each path its own fresh random seed) and a budget of
     * max(1000, ceil(budget / R)) activity completions, its own interval switched off
     * ({@code cimethod = none}), and the paths run one after another. Every reported mean
     * is the plain average of the R path means (a NaN ResidT stays NaN); the half-widths of
     * QLN, ULN, RLN and TLN are t_{R-1} * sd / sqrt(R) of the path means; the entry
     * response-time samples are concatenated in path order; a cache row, keyed by
     * (task, entry), averages its probabilities over the paths that report it and its
     * read rate over all R. The run timed out when any path did. A wall-clock budget
     * (--maxtime) is shared: each path gets what the earlier ones left.
     */
    private static LNLDESResult solveReplicated(LayeredNetworkStruct lsn,
                                                jline.solvers.ldes.LDESOptions o) {
        final int R = o.replications;
        final long budget = (long) budgetOf(o);
        final long repBudget = Math.max(1000L, (budget + R - 1) / R);
        final boolean timed = !Double.isInfinite(o.maxTime) && o.maxTime > 0;
        final long wallStart = System.nanoTime();
        LNLDESResult[] reps = new LNLDESResult[R];
        for (int r = 0; r < R; r++) {
            jline.solvers.ldes.LDESOptions ro = o.copy();
            ro.replications = 1;
            ro.cimethod = "none";
            ro.samples = (int) repBudget;
            if (o.maxSimEvents > 0) {
                ro.maxSimEvents = (int) repBudget;
            }
            // A negative (unset) seed gives every path a FRESH random seed, as the native
            // engine draws std::random_device per path; reusing the negative value would seed
            // every path's java.util.Random alike and give R identical paths (zero half-widths).
            ro.seed = (o.seed >= 0) ? (o.seed + r) : jline.util.RandomManager.generateRandomSeed();
            if (o.seed >= 0 && transientHorizon(o) > 0) {
                // A TRANSIENT path is seeded through splitmix64 of (seed, r), not seed + r. Every
                // draw of a path comes from one java.util.Random, and the first outputs of
                // Randoms built from CONSECUTIVE seeds are strongly correlated: on a one-user
                // loop the 300 first think times came out alike, and the ensemble mean of the
                // early buckets missed the exact transient by several half-widths (server
                // occupancy 0.40 against 0.16 over (0, 0.5]). A steady-state run washes that
                // start out in its warmup, so its seeds are left as they were.
                ro.seed = transientPathSeed(o.seed, r);
            }
            if (timed) {
                double used = (System.nanoTime() - wallStart) / 1e9;
                ro.maxTime = Math.max(1e-9, o.maxTime - used);
            }
            reps[r] = solveOnePath(lsn, ro);
            // A path with no measured span carries no matrices (getLNLDESResult); the
            // pooled run has nothing to average either, and says so the same way.
            if (reps[r].QLN == null) {
                return reps[r];
            }
        }
        LNLDESResult res = reps[0];
        final double Rd = (double) R;
        final double tcrit = Solver_ssj.getTCriticalValue(o.confint > 0 ? o.confint : 0.95, R - 1);
        Matrix[] q = new Matrix[R], u = new Matrix[R], rr = new Matrix[R], t = new Matrix[R];
        Matrix[] w = new Matrix[R], a = new Matrix[R], z = new Matrix[R];
        Matrix[] uc = new Matrix[R], tc = new Matrix[R], ue = new Matrix[R];
        for (int r = 0; r < R; r++) {
            q[r] = reps[r].QLN;
            u[r] = reps[r].ULN;
            rr[r] = reps[r].RLN;
            t[r] = reps[r].TLN;
            w[r] = reps[r].WLN;
            a[r] = reps[r].ALN;
            z[r] = reps[r].ZLN;
            uc[r] = reps[r].UCallLN;
            tc[r] = reps[r].TCallLN;
            ue[r] = reps[r].UEntryClassLN;
        }
        LNLDESResult out = new LNLDESResult();
        out.lsn = res.lsn;
        out.QLNCI = new Matrix(1, q[0].getNumCols());
        out.ULNCI = new Matrix(1, u[0].getNumCols());
        out.RLNCI = new Matrix(1, rr[0].getNumCols());
        out.TLNCI = new Matrix(1, t[0].getNumCols());
        out.QLN = poolPaths(q, out.QLNCI, tcrit);
        out.ULN = poolPaths(u, out.ULNCI, tcrit);
        out.RLN = poolPaths(rr, out.RLNCI, tcrit);
        out.TLN = poolPaths(t, out.TLNCI, tcrit);
        out.WLN = poolPaths(w, null, tcrit);
        out.ALN = poolPaths(a, null, tcrit);
        out.ZLN = poolPaths(z, null, tcrit);
        out.UCallLN = poolPaths(uc, null, tcrit);
        out.TCallLN = poolPaths(tc, null, tcrit);
        out.UEntryClassLN = poolPaths(ue, null, tcrit);

        // THE TRANSIENT ENSEMBLE: the mean over the R paths of every bucket, which is the
        // Monte-Carlo estimate of E[.](t) (one path is a realisation, not the mean), with
        // half-widths t_{R-1} * sd / sqrt(R) across the paths. The grid is the same on
        // every path, so bucket k is the same instant in all of them.
        if (res.QLNt != null) {
            Matrix[] tq = new Matrix[R], tu = new Matrix[R], tt = new Matrix[R];
            for (int r = 0; r < R; r++) {
                tq[r] = reps[r].QLNt;
                tu[r] = reps[r].ULNt;
                tt[r] = reps[r].TLNt;
            }
            final double level = o.confint > 0 ? o.confint : 0.95;
            out.t = res.t;
            out.QLNt = poolSeries(tq, null, level);
            out.ULNt = poolSeries(tu, null, level);
            out.TLNt = poolSeries(tt, null, level);
            out.QLNtCI = new Matrix(res.QLNt.getNumRows(), res.QLNt.getNumCols());
            out.ULNtCI = new Matrix(res.ULNt.getNumRows(), res.ULNt.getNumCols());
            out.TLNtCI = new Matrix(res.TLNt.getNumRows(), res.TLNt.getNumCols());
            poolSeries(tq, out.QLNtCI, level);
            poolSeries(tu, out.ULNtCI, level);
            poolSeries(tt, out.TLNtCI, level);
            out.tranReplications = R;
        }

        if (res.entryRespTimeSamples != null) {
            int ne = res.entryRespTimeSamples.length;
            @SuppressWarnings("unchecked")
            List<Double>[] samples = (List<Double>[]) new List<?>[ne];
            for (int e = 0; e < ne; e++) {
                samples[e] = new ArrayList<Double>();
                for (int r = 0; r < R; r++) {
                    if (reps[r].entryRespTimeSamples != null && reps[r].entryRespTimeSamples[e] != null) {
                        samples[e].addAll(reps[r].entryRespTimeSamples[e]);
                    }
                }
            }
            out.entryRespTimeSamples = samples;
        }

        List<Double> nrep = new ArrayList<Double>();
        for (int r = 0; r < R; r++) {
            LNLDESResult p = reps[r];
            for (int i = 0; i < p.cacheTaskIdx.size(); i++) {
                int at = -1;
                for (int j = 0; j < out.cacheTaskIdx.size(); j++) {
                    if (out.cacheTaskIdx.get(j).intValue() == p.cacheTaskIdx.get(i).intValue()
                            && out.cacheItemEntryIdx.get(j).intValue() == p.cacheItemEntryIdx.get(i).intValue()) {
                        at = j;
                        break;
                    }
                }
                if (at < 0) {
                    at = out.cacheTaskIdx.size();
                    out.cacheTaskIdx.add(p.cacheTaskIdx.get(i));
                    out.cacheItemEntryIdx.add(p.cacheItemEntryIdx.get(i));
                    out.cacheHitProb.add(0.0);
                    out.cacheMissProb.add(0.0);
                    out.cacheDelayedProb.add(0.0);
                    out.cacheReadRate.add(0.0);
                    nrep.add(0.0);
                }
                out.cacheHitProb.set(at, out.cacheHitProb.get(at) + p.cacheHitProb.get(i));
                out.cacheMissProb.set(at, out.cacheMissProb.get(at) + p.cacheMissProb.get(i));
                out.cacheDelayedProb.set(at, out.cacheDelayedProb.get(at) + p.cacheDelayedProb.get(i));
                out.cacheReadRate.set(at, out.cacheReadRate.get(at) + p.cacheReadRate.get(i) / Rd);
                nrep.set(at, nrep.get(at) + 1.0);
            }
        }
        for (int j = 0; j < out.cacheTaskIdx.size(); j++) {
            out.cacheHitProb.set(j, out.cacheHitProb.get(j) / nrep.get(j));
            out.cacheMissProb.set(j, out.cacheMissProb.get(j) / nrep.get(j));
            out.cacheDelayedProb.set(j, out.cacheDelayedProb.get(j) / nrep.get(j));
        }

        boolean timedOut = false;
        for (int r = 0; r < R; r++) {
            if (reps[r].timedOut) {
                timedOut = true;
            }
        }
        out.timedOut = timedOut;
        out.stoppingReason = timedOut ? "max_time" : "max_events";
        return out;
    }

    /**
     * Cell-wise mean of one transient series over the paths, and, when CI is not null,
     * its half-width t_{m-1} * sd / sqrt(m) written into CI, m being the number of paths
     * that reached the cell (a bucket a wall-clock budget cut off is NaN on its path and
     * left out; a cell no path reached stays NaN, and one reached by a single path has a
     * NaN half-width).
     */
    private static Matrix poolSeries(Matrix[] paths, Matrix ci, double level) {
        int rows = paths[0].getNumRows();
        int cols = paths[0].getNumCols();
        Matrix out = new Matrix(rows, cols);
        double[] tcrit = new double[paths.length + 1];  // by path count, solved once each
        java.util.Arrays.fill(tcrit, Double.NaN);
        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                double sum = 0.0;
                int m = 0;
                for (Matrix p : paths) {
                    double v = p.get(i, j);
                    if (!Double.isNaN(v)) {
                        sum += v;
                        m++;
                    }
                }
                double mean = (m > 0) ? sum / m : Double.NaN;
                out.set(i, j, mean);
                if (ci != null) {
                    if (m < 2) {
                        ci.set(i, j, Double.NaN);
                        continue;
                    }
                    double ss = 0.0;
                    for (Matrix p : paths) {
                        double v = p.get(i, j);
                        if (!Double.isNaN(v)) {
                            ss += (v - mean) * (v - mean);
                        }
                    }
                    if (Double.isNaN(tcrit[m])) {
                        tcrit[m] = Solver_ssj.getTCriticalValue(level, m - 1);
                    }
                    ci.set(i, j, tcrit[m] * Math.sqrt((ss / (m - 1.0)) / m));
                }
            }
        }
        return out;
    }

    /**
     * Element-wise mean of one 1 x n metric row over the paths, and, when CI is not
     * null, its half-width TCRIT * sd / sqrt(R) written into CI.
     */
    private static Matrix poolPaths(Matrix[] paths, Matrix ci, double tcrit) {
        if (paths[0] == null) {
            return null;
        }
        int R = paths.length;
        int n = paths[0].getNumCols();
        Matrix out = new Matrix(1, n);
        for (int k = 0; k < n; k++) {
            double sum = 0.0;
            for (int r = 0; r < R; r++) {
                sum += paths[r].get(0, k);
            }
            double mean = sum / R;
            out.set(0, k, mean);
            if (ci != null) {
                double ss = 0.0;
                for (int r = 0; r < R; r++) {
                    double d = paths[r].get(0, k) - mean;
                    ss += d * d;
                }
                ci.set(0, k, tcrit * Math.sqrt((ss / (R - 1.0)) / R));
            }
        }
        return out;
    }

    /**
     * Core discrete event simulation engine for LayeredNetwork models using SSJ library.
     */
    static class LNSSJSimulator {

        // see _kb/09-ldes-and-cache.md (Solver_ssj engine notes: SSJ engine infrastructure)
        private final Simulator ssjSim = new Simulator();

        /**
         * Base class of every event scheduled by this simulator, binding the event
         * to the enclosing run's {@link #ssjSim} rather than to SSJ's JVM-wide
         * default simulator. All event classes below must extend this, not Event.
         */
        private abstract class SimEvent extends Event {
            SimEvent() {
                super(LNSSJSimulator.this.ssjSim);
                // SSJ orders the event list by (time, priority): in slotted mode the
                // events of one slot boundary fire in a fixed order of kind, the native
                // layered engine's (t, kind, seq). Continuous time keeps SSJ's default.
                if (LNSSJSimulator.this.slotted) {
                    setPriority(slotPhase());
                }
            }

            /**
             * Order of this kind within a slot boundary: host completions, think ends,
             * cold starts, delay-off expiries, activity think ends, open arrivals.
             */
            protected double slotPhase() {
                return 0.0;
            }
        }

        private final LayeredNetworkStruct lsn;
        private final SolverOptions options;

        // LQN dimensions
        private final int nhosts;
        private final int ntasks;
        private final int nentries;
        private final int nacts;
        private final int ncalls;

        // Index shifts
        private final int hshift;
        private final int tshift;
        private final int eshift;
        private final int ashift;
        private final int cshift;

        // Random
        private final long seed;
        private final Random random;

        // Stateful samplers for the correlated and trace-driven processes, keyed by
        // processKey(kind, lsn index). A MAP, an MMPP2 or a RAP carries its phase
        // across successive samples, which is what produces the autocorrelation;
        // resampling from the marginal each time would silently return a renewal
        // process of the same mean. A Replayer replays its trace in order.
        private final Map<Long, Map_sample.MapSampler> mapSamplers =
                new HashMap<Long, Map_sample.MapSampler>();
        private final Map<Long, Rap_sample.RapSampler> rapSamplers =
                new HashMap<Long, Rap_sample.RapSampler>();
        private final Map<Long, Me_sample.MeSampler> meSamplers =
                new HashMap<Long, Me_sample.MeSampler>();
        private final Map<Long, Integer> traceCursors = new HashMap<Long, Integer>();

        /** Process kinds sharing the activity and task index spaces of the struct. */
        private static final int PROC_HOSTDEM = 0;
        private static final int PROC_THINK = 1;
        private static final int PROC_ACTTHINK = 2;
        private static final int PROC_ARRIVAL = 3;
        private static final int PROC_SETUP = 4;
        private static final int PROC_DELAYOFF = 5;

        /** Power state of one task thread, mirroring Solver_ssj's ServerState. */
        private static final int THREAD_ACTIVE = 0;
        private static final int THREAD_DELAYOFF = 1;
        private static final int THREAD_OFF = 2;
        private static final int THREAD_SETUP = 3;

        /**
         * Task scheduling priority, indexed by task index. LARGER is served first, the lqns
         * convention the .lqnx `priority` attribute carries and SolverLN follows
         * (ln_host_task_priorities); the default 0 is the lowest.
         */
        private int[] taskPriority;

        // Replication. A processor or task declared with replication r is r
        // identical copies of itself, and a copy is a SERVER OF ITS OWN: its own
        // threads, its own queue, its own processor share and, for a CacheTask,
        // its own content. Pooling the copies into one server of r times the
        // capacity would let one queue absorb what r separate queues cannot, so
        // every per-server array below is indexed by a SLOT -- the element
        // position plus the replica -- rather than by the element. What stays
        // indexed by the element is what the replicas share by definition:
        // multiplicity, scheduling, priority and the rows of an admission
        // constraint. Reported metrics are summed over the replicas of an
        // element, so throughput, utilization and queue length are totals and
        // flow balance across a call holds as it does without replication.
        private final int[] taskRepl;
        private final int[] hostRepl;
        private final int[] taskSlot0;
        private final int[] hostSlot0;
        private final int ntaskSlots;
        private final int nhostSlots;

        // Host state (per host, entity-indexed)
        private final int[] hostServers;
        private SchedStrategy[] hostSchedStrategy;

        // Host state (per host replica, slot-indexed)
        private final int[] hostBusy;
        private PriorityQueue<HostRequest>[] hostQueues;

        // Heterogeneous server pools declared on a processor
        // (Processor.addServerType, lsn.pools), whose operands are the TASKS on
        // that host. Null for a host that declares none, and every path below
        // then reads hostServers exactly as before, so an undeclared model is
        // bit-identical to the pre-pool engine. Unlike SnCompatRate, which the
        // mean-value solvers lower a declaration to, the simulator holds the
        // pools concretely: a request occupies ONE server of ONE compatible
        // pool for its whole service, which is the matching the activated-server
        // law deliberately does not model.
        private final int[][] hostPoolCount;
        private final double[][] hostPoolRate;
        private final boolean[][][] hostPoolServes;
        /** Absolute task index -> its column in this host's pool matrices. */
        private final Map<Integer, Integer>[] hostOperandCol;

        // Task state (per task, entity-indexed)
        private final int[] taskMultiplicity;
        private SchedStrategy[] taskSchedStrategy;

        // Task state (per task replica, slot-indexed)
        private final int[] taskBusy;
        private PriorityQueue<LNRequest>[] taskQueues;

        // SetupTask power states (Task.setSetupTime / setDelayOffTime, lsn.hassetup).
        // A thread that goes idle starts a delay-off timer; when it expires the thread
        // is OFF and the next request that picks it pays a setup before service. A
        // request arriving while the thread is still in DELAYOFF cancels the timer and
        // is served at once. Threads are tracked individually because each carries its
        // own timer; taskBusy stays the count of threads actually serving, so a thread
        // in SETUP is not utilization. Mirrors Solver_ssj's flat-network machine.
        private boolean[] taskHasSetup;
        private int[][] taskThreadState;
        private boolean[][] taskThreadBusy;
        private Event[][] taskPendingDelayoff;
        private double[][] taskSetupStart;

        // Admission constraints (Task.setConstraint / Host.setConstraint): A n <= b
        // on the jobs the server holds, columns in tasksof/entriesof order. A request
        // that would breach a row waits in a FIFO outside the server, exactly as a
        // finite capacity region blocks one, so it is held at no station meanwhile.
        private double[][][] hostLinconA;
        private double[][] hostLinconB;
        private int[][] hostLinconOcc;
        private Map<Integer, Integer>[] hostLinconCol;
        private Deque<HostRequest>[] hostAdmission;
        private double[][][] taskLinconA;
        private double[][] taskLinconB;
        private int[][] taskLinconOcc;
        private Map<Integer, Integer>[] taskLinconCol;
        private Deque<LNRequest>[] taskAdmission;
        private boolean hasAdmissionConstraint = false;

        // PS state
        private List<PSJob>[] hostPSJobs;
        /** Requests in service on a queueing (not PS, not INF) host replica, for preemption. */
        private List<HostRequest>[] hostInService;
        private PSUpdateEvent[] hostPSEvent;

        private final double psTimeSlice = 0.001;

        // Request tracking
        private long nextRequestId = 0L;
        private final Map<Long, LNRequest> activeRequests = new HashMap<Long, LNRequest>();

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Integer, Integer> joinRequiredCount = new HashMap<Integer, Integer>();
        /** The PRE_AND input activities of each join, keyed by the join activity. */
        private final Map<Integer, List<Integer>> joinInputs = new HashMap<Integer, List<Integer>>();
        private final Map<Long, JoinProgress> joinProgress = new HashMap<Long, JoinProgress>();
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Long, Integer> pendingWork = new HashMap<Long, Integer>();

        // Sync call tracking
        // Synchronous calls an activity still owes, as CALL indices: the target entry
        // follows from the call, and keeping the call is what lets the time the callee
        // holds a thread be charged back to it.
        private final Map<Long, LinkedList<Integer>> pendingSyncCallQueue = new HashMap<Long, LinkedList<Integer>>();
        private final Map<Long, Integer> syncCallActivity = new HashMap<Long, Integer>();
        private final Map<Long, Boolean> syncCallInFlight = new HashMap<Long, Boolean>();

        // Statistics per host replica
        private final double[] hostBusyTime;
        private final int[] hostCompletions;
        private final double[] lastHostUpdateTime;

        // Statistics per task replica
        private final double[] taskUtilTime;
        private final double[] taskCompletions;
        private final double[] lastTaskUpdateTime;

        // Per-CLASS occupancy of the task thread pools, in job units: the time a
        // thread is held, summed over the requests of one class and divided by the
        // measurement window. A class is either a CALL into the task (callBusyTime,
        // by call index) or an ENTRY stream of its own -- a reference-task cycle or
        // an open arrival -- which holds a thread just as a call does
        // (entryClassBusyTime, by local entry index). Over the classes of a task
        // these sum to taskUtilTime, which is the Little's law of its thread pool.
        private final double[] callBusyTime;
        private final double[] entryClassBusyTime;
        // Dispatches of each call, counted where the CALLER issues it. Divided by
        // the window this is X(c), the left side of the call-flow conservation law
        // X(c) = X(src(c)) * y(c); it is counted at the caller and not at the callee
        // so that an asynchronous call, which nobody waits for, still registers.
        private final double[] callDispatches;

        // Statistics per entry
        private final double[] entryThroughput;
        private final Tally[] entryResponseTimeTally;
        /**
         * Every per-request entry response time, kept beside the tally that means
         * them. The tally answers RLN; this answers getCdfRespT, which a simulator
         * must serve from what it OBSERVED rather than from a law fitted to the
         * mean. Indexed by the entry's local index, 0..nentries-1.
         */
        private final List<Double>[] entryRespTimeSamples;
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final double[] entryResidenceTime;

        // Statistics per activity
        private final double[] activityThroughput;
        private final Tally[] activityServiceTimeTally;
        private final double[] activityBusyTime;
        private final double[] lastActivityUpdateTime;
        private final int[] activityBusy;
        /**
         * Total time the executions of the activity spend AT ITS HOST PROCESSOR
         * -- queueing there plus running. Over the elapsed time this is the mean
         * occupancy at the host, which is what ResidT is built from (see
         * getLNLDESResult).
         *
         * MEASURED rather than derived from `lsn.hostdem_mean`: the nominal
         * demand is the SERVICE time, and on a contended processor the residence
         * is that plus the wait, so a derived figure would report an
         * uncontended residence at exactly the models where it matters.
         */
        private final double[] activityHostResidenceTime;

        private final Map<Pair<Long, Integer>, Double> activityStartTimes = new HashMap<Pair<Long, Integer>, Double>();

        /** Requests at each task replica, waiting plus in service; read by JSQ. */
        private final int[] taskQueueLength;

        private final int[] hostQueueLength;
        private final double[] hostQueueLengthTime;
        private final double[] lastHostQueueUpdateTime;

        private long totalEventCount = 0L;
        private long maxEvents = 0L;
        /**
         * LDESOptions.maxTime (CLI --maxtime): the caller's own wall-clock budget in
         * seconds, read every event like the Network engine's. Infinite = no limit.
         */
        private double maxTimeLimit = Double.POSITIVE_INFINITY;
        private long simStartNanos = 0L;
        /** True once a wall-clock budget, not the event count, ended the run. */
        private boolean stoppedByWallClock = false;
        private long warmupEventThreshold = 0L;
        private boolean warmupDone = false;
        private double warmupEndTime = 0.0;
        /**
         * Wall-clock instant (System.nanoTime) at which 20% of the run's wall-clock
         * budget is spent, the budget being the smaller of --maxtime and the armed
         * LineTimeout. Warmup ends at the first activity completion at which EITHER
         * budget is 20% spent, so a run that its clock cuts short still measures the
         * last 80% of what it simulated instead of reporting zeros. hasWarmupDeadline
         * is false when no wall-clock budget is set, which leaves the event rule alone.
         */
        private boolean hasWarmupDeadline = false;
        private long warmupDeadlineNanos = 0L;
        /** totalEventCount at the warmup reset: completions after it are the measured ones. */
        private long warmupEventCount = 0L;

        /**
         * THE TRANSIENT FILTER (LDESOptions.tranfilter / warmupfrac, CLI --tranfilter,
         * --warmupfrac), the native layered engine's rule: the warmup is
         * W = floor(f * budget) activity completions, with f = 0.2 under mser5 (the
         * default, this engine's historical 20%: the per-observation measures count only
         * requests whose root starts after the reset, so a truncation point chosen after
         * the fact cannot be applied to them), f = warmupfrac under fixed and f = 0 under
         * none. f = 0 resets the statistics at time 0, before any root starts.
         */
        private double warmFrac = 0.2;

        /**
         * CONFIDENCE INTERVALS OF ONE PATH (LDESOptions.cimethod and its knobs, CLI
         * --cimethod). From the warmup reset on, every obsEvery activity completions the
         * cumulative time integrals and completion counts of every element are recorded
         * (observe); the reset is observation 0. Reading them closes no integral and draws
         * nothing, so the means and the sample path are those of a run without them.
         */
        private boolean wantCi = false;
        private String ciMethod = "obm";
        private double ciLevel = 0.0;
        private double ciObmOverlap = jline.solvers.ldes.LDESOptions.DEFAULT_OBM_OVERLAP;
        private int ciMinBatch = jline.solvers.ldes.LDESOptions.DEFAULT_CI_MIN_BATCH;
        private int ciMinObs = jline.solvers.ldes.LDESOptions.DEFAULT_CI_MIN_OBS;
        private double ciSpectralFrac = jline.solvers.ldes.LDESOptions.DEFAULT_SPECTRAL_LOW_FREQ_FRAC;
        private long obsEvery = 1L;
        private final List<Double> obsT = new ArrayList<Double>();
        private final List<double[]> obsQ = new ArrayList<double[]>();
        private final List<double[]> obsU = new ArrayList<double[]>();
        private final List<double[]> obsC = new ArrayList<double[]>();

        /**
         * TRANSIENT MODE (options.timespan finite, CLI --timespan; 2026-12-14). The run
         * starts from the engine's own initial state (an empty system, every reference
         * user thinking), measures from time 0 (no warmup, no CI series) and stops at
         * the horizon T = timespan[1], whatever the event budget. At every instant
         * k*T/tranObs (k = 1..tranObs) the cumulative measures are read without closing
         * anything (cumulativeSnapshot); bucket k of the series is the difference of two
         * consecutive reads over the bucket width, so it carries the same definitions as
         * the steady-state means. tranHorizon <= 0 is the steady-state run.
         */
        private double tranHorizon = -1.0;
        private int tranObs = 0;
        private final List<Double> tranT = new ArrayList<Double>();
        private final List<double[][]> tranSnap = new ArrayList<double[][]>();

        /**
         * SLOTTED TIME (LDESOptions.slotted / slotLength, or a discrete request through
         * options.config, as SlottedRequest resolves it for the flat engine). Every drawn
         * duration must be a positive multiple of the slot (a zero draw stays 0) and is
         * snapped to it (lnSnap); an off-lattice draw is an input error, never rounded.
         * Same-time events fire in a fixed order of kind (slotPhaseOf).
         */
        private boolean slotted = false;
        private double slotLength = 1.0;

        // Heterogeneous THREAD pools on a task (Task.addServerType, lsn.pools keyed by
        // the task), served as a DEDICATED SEIZE WITH RATE, the ruling of 2026-12-06
        // that the native layered engine implements: pool p holds counts[p] threads,
        // numbered consecutively in declaration order within every replica; a request
        // for entry e takes the lowest-numbered idle thread of a pool compatible with e
        // (so the first such pool in declaration order) or waits FCFS for one; a freed
        // thread goes to the first waiting request its pool may serve and stays idle when
        // none is; and every host demand run on a thread of pool p is the drawn demand
        // divided by rates[p]. Null for a task that declares no pools.
        private boolean[] tpooled;
        private int[][] tpoolOf;              // [task][thread] -> pool
        private double[][] tpoolRate;         // [task][pool]
        private boolean[][][] tpoolServes;    // [task][pool][operand column]
        private final Map<Integer, Integer> tpoolEntryCol = new HashMap<Integer, Integer>();
        private boolean[][] tpoolThreadBusy;  // [task slot][thread]
        private LinkedList<LNRequest>[] tpoolWait;  // [task slot], FCFS

        private final Map<Integer, Integer> entryBoundActivity = new HashMap<Integer, Integer>();
        private final Map<Integer, Integer> entryReplyActivity = new HashMap<Integer, Integer>();
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Integer, List<Pair<Integer, Double>>> entryForwards = new HashMap<Integer, List<Pair<Integer, Double>>>();

        /*
         * Routed call groups (synchCallRoundRobin, synchCallJSQ). Group g issues
         * callGroupMean[g] calls per invocation, the sum of its member calls' means,
         * each one dispatched to a member when it is made: the next in the order of
         * the group's targets (RROBIN, one pointer per caller replica) or the member
         * whose callee replica holds the fewest requests (JSQ, ties uniform). The
         * sync call queue carries a group's calls as -(g+1) until they are made.
         */
        private final List<List<Integer>> callGroupMembers = new ArrayList<List<Integer>>();
        private final List<RoutingStrategy> callGroupStrategy = new ArrayList<RoutingStrategy>();
        private final List<Double> callGroupMean = new ArrayList<Double>();
        private final List<int[]> callGroupPointer = new ArrayList<int[]>();
        private final Map<Integer, Integer> callGroupOf = new HashMap<Integer, Integer>();
        private final Map<Integer, Integer> activityToEntry = new HashMap<Integer, Integer>();
        private final Map<Integer, List<Integer>> activitySuccessors = new HashMap<Integer, List<Integer>>();
        private final Map<Integer, List<Pair<Integer, Double>>> orForkProbs = new HashMap<Integer, List<Pair<Integer, Double>>>();

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private LNCacheState[] cacheStateByTask;
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Integer, CacheAccess> cacheAccessByDriver = new HashMap<Integer, CacheAccess>();
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Integer, Integer> cacheBranchReply = new HashMap<Integer, Integer>();
        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private final Map<Long, FetchKey> fetcherItem = new HashMap<Long, FetchKey>();
        // Sentinel returned by accessCache when a read is parked as a delayed hit.
        private static final int LN_CACHE_HELD = Integer.MIN_VALUE;

        // Comparators
        private final Comparator<LNRequest> fcfsComparator = new Comparator<LNRequest>() {
            @Override
            public int compare(LNRequest r1, LNRequest r2) {
                return Double.compare(r1.taskArrivalTime, r2.taskArrivalTime);
            }
        };

        private final Comparator<LNRequest> lcfsComparator = new Comparator<LNRequest>() {
            @Override
            public int compare(LNRequest r1, LNRequest r2) {
                return Double.compare(r2.taskArrivalTime, r1.taskArrivalTime);
            }
        };

        private final Comparator<HostRequest> hostFcfsComparator = new Comparator<HostRequest>() {
            @Override
            public int compare(HostRequest h1, HostRequest h2) {
                return Double.compare(h1.queueArrivalTime, h2.queueArrivalTime);
            }
        };

        private final Comparator<HostRequest> hostLcfsComparator = new Comparator<HostRequest>() {
            @Override
            public int compare(HostRequest h1, HostRequest h2) {
                return Double.compare(h2.queueArrivalTime, h1.queueArrivalTime);
            }
        };

        // Random order of service: each request carries a uniform key drawn on
        // arrival and the smallest key is served next. The minimum of exchangeable
        // uniform keys is uniform over the waiting set, so this is exact SIRO and
        // not merely a shuffle of the arrival order.
        private final Comparator<LNRequest> siroComparator = new Comparator<LNRequest>() {
            @Override
            public int compare(LNRequest r1, LNRequest r2) {
                return Double.compare(r1.siroKey, r2.siroKey);
            }
        };

        private final Comparator<HostRequest> hostSiroComparator = new Comparator<HostRequest>() {
            @Override
            public int compare(HostRequest h1, HostRequest h2) {
                return Double.compare(h1.siroKey, h2.siroKey);
            }
        };

        // Priority queues (HOL, FCFSPRIO and the FCFS preemptive variants): the larger task
        // priority first, FIFO within a level. The LCFS variants below are LIFO within a level.
        private final Comparator<LNRequest> holComparator = new Comparator<LNRequest>() {
            @Override
            public int compare(LNRequest r1, LNRequest r2) {
                int p1 = taskRequestPriority(r1);
                int p2 = taskRequestPriority(r2);
                if (p1 != p2) {
                    return Integer.compare(p2, p1);
                }
                return Double.compare(r1.taskArrivalTime, r2.taskArrivalTime);
            }
        };

        private final Comparator<LNRequest> prioLcfsComparator = new Comparator<LNRequest>() {
            @Override
            public int compare(LNRequest r1, LNRequest r2) {
                int p1 = taskRequestPriority(r1);
                int p2 = taskRequestPriority(r2);
                if (p1 != p2) {
                    return Integer.compare(p2, p1);
                }
                return Double.compare(r2.taskArrivalTime, r1.taskArrivalTime);
            }
        };

        private final Comparator<HostRequest> hostHolComparator = new Comparator<HostRequest>() {
            @Override
            public int compare(HostRequest h1, HostRequest h2) {
                int p1 = hostRequestPriority(h1);
                int p2 = hostRequestPriority(h2);
                if (p1 != p2) {
                    return Integer.compare(p2, p1);
                }
                return Double.compare(h1.queueArrivalTime, h2.queueArrivalTime);
            }
        };

        private final Comparator<HostRequest> hostPrioLcfsComparator = new Comparator<HostRequest>() {
            @Override
            public int compare(HostRequest h1, HostRequest h2) {
                int p1 = hostRequestPriority(h1);
                int p2 = hostRequestPriority(h2);
                if (p1 != p2) {
                    return Integer.compare(p2, p1);
                }
                return Double.compare(h2.queueArrivalTime, h1.queueArrivalTime);
            }
        };

        // Debug flag
        private final boolean DEBUG_FORK_JOIN = false;

        public static class PSJob {
            public final HostRequest hostRequest;
            public double remainingService;
            public double lastUpdateTime;
            /** Pool operand column of this job, -1 when its host declares no pools. */
            public int operandCol = -1;

            public PSJob(HostRequest hostRequest, double remainingService, double lastUpdateTime) {
                this.hostRequest = hostRequest;
                this.remainingService = remainingService;
                this.lastUpdateTime = lastUpdateTime;
            }
        }

        /** One forwarding arc of an entry: which call it is, where it goes, how often. */
        public static class Forward {
            public final int cidx;
            public final int targetEntryIdx;
            public final double prob;

            public Forward(int cidx, int targetEntryIdx, double prob) {
                this.cidx = cidx;
                this.targetEntryIdx = targetEntryIdx;
                this.prob = prob;
            }
        }

        public static class LNRequest {
            public final long requestId;
            public final int entryIdx;
            public final CallType callType;
            public final double arrivalTime;
            public double taskArrivalTime;
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            public double serviceStartTime;
            public final long callerRequestId;
            public final int callerTaskIdx;
            public int currentActivityIdx;
            public long parentForkId;
            /** Column this request occupies in its task's admission constraint, -1 if none. */
            public int linconCol = -1;
            /**
             * Replica of the task serving this request, in [0, repl). Fixed when
             * the call is issued and carried until the reply: a request is served
             * by one replica throughout, and its activities run on the processor
             * replica paired with that one.
             */
            public int taskReplica;
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            public boolean replied;
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            public LNRequest rootRequest;
            /** Uniform key ordering this request under SIRO. */
            public double siroKey;
            /** Thread of the task serving this request, -1 when the task has no setup. */
            public int taskThreadId = -1;
            /**
             * The request queued at a SetupTask while a thread was free but powered down, so
             * its whole wait is a cold start, whichever thread ends it. See admitWithSetup.
             */
            public boolean coldWait;
            /**
             * Call that created this request, in [0, ncalls), or -1 when nothing
             * called it -- a reference-task cycle or an open arrival. This is the
             * CALLER CLASS of the thread the request holds, so the per-class
             * occupancy B(t,k) of the callee thread pool accumulates against it.
             */
            public int callIdx = -1;
            /**
             * Simulated time at which this request took a thread of its task, or -1
             * when it holds none. Its holding times sum to the time-integral of the
             * busy-thread count, which is what makes the per-class occupancies add
             * up to the task's own.
             */
            public double threadHoldStart = -1.0;
            /**
             * The request belongs to a root (a reference cycle or an open arrival) that began
             * before the warmup reset, so none of its observations -- completions, response
             * times, host residences, call dispatches, cache reads -- is counted. Set at
             * creation and inherited by every call, fork branch, forward and asynchronous
             * request it makes, so a cycle straddling the reset is counted nowhere rather
             * than at some of its counters, and flow balance holds exactly.
             */
            public boolean preWarmup;

            public LNRequest(long requestId, int entryIdx, CallType callType, double arrivalTime,
                             double taskArrivalTime, long callerRequestId, int callerTaskIdx,
                             int currentActivityIdx, long parentForkId) {
                this.requestId = requestId;
                this.entryIdx = entryIdx;
                this.callType = callType;
                this.arrivalTime = arrivalTime;
                this.taskArrivalTime = taskArrivalTime;
                this.serviceStartTime = taskArrivalTime;
                this.callerRequestId = callerRequestId;
                this.callerTaskIdx = callerTaskIdx;
                this.currentActivityIdx = currentActivityIdx;
                this.parentForkId = parentForkId;
            }

            public LNRequest getRoot() {
                return rootRequest != null ? rootRequest : this;
            }

            public LNRequest copyWith(long requestId, int currentActivityIdx, long parentForkId) {
                LNRequest r = new LNRequest(requestId, this.entryIdx, this.callType, this.arrivalTime,
                        this.taskArrivalTime, this.callerRequestId, this.callerTaskIdx,
                        currentActivityIdx, parentForkId);
                r.rootRequest = this.getRoot();
                // A forked branch runs inside the same task replica as its parent.
                r.taskReplica = this.taskReplica;
                r.preWarmup = this.preWarmup;
                return r;
            }
        }

        public static class HostRequest {
            public final LNRequest request;
            public final int activityIdx;
            public final double serviceTime;
            public final double queueArrivalTime;
            /** Uniform key ordering this request under SIRO. */
            public double siroKey;
            /** Column this request occupies in its host's admission constraint, -1 if none. */
            public int linconCol = -1;
            /** Replica of the host serving this demand, in [0, repl). */
            public int hostReplica;
            /** Work still to serve: the demand, less what ran before a preempt-resume. */
            public double remainingWork;
            /** When the current stretch of service began, -1 while not in service. */
            public double serviceStartTime = -1.0;
            /** Pending completion of the current stretch, cancelled if the request is preempted. */
            Event completionEvent;
            /** Preempted under a PI discipline: the demand is drawn afresh when service resumes. */
            public boolean resampleOnResume;

            public HostRequest(LNRequest request, int activityIdx, double serviceTime, double queueArrivalTime) {
                this.request = request;
                this.activityIdx = activityIdx;
                this.serviceTime = serviceTime;
                this.remainingWork = serviceTime;
                this.queueArrivalTime = queueArrivalTime;
            }
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        public static class JoinProgress {
            /** Fork instance meaning "any": the late inputs of a round fed by more than one fork. */
            public static final long ANY_FORK = Long.MIN_VALUE;
            public final Set<Integer> arrivedInputs = new HashSet<Integer>();
            public final List<Double> completionTimes = new ArrayList<Double>();
            /** Fork instance (parentForkId) each arrived input of the current round came from. */
            public final Map<Integer, Long> arrivedFork = new HashMap<Integer, Long>();
            /**
             * Late inputs of rounds that already fired on a QUORUM, by (input activity, fork
             * instance): they are discarded when they arrive instead of counting towards the next
             * round, so a straggler of one round is never taken for an input of the next.
             */
            public final Map<Pair<Integer, Long>, Integer> discards = new HashMap<Pair<Integer, Long>, Integer>();

            /** Consume one pending discard for input AIDX of fork FORKID; true if the input is late. */
            boolean takeDiscard(int aidx, long forkId) {
                Pair<Integer, Long> k = new Pair<Integer, Long>(aidx, forkId);
                Integer n = discards.get(k);
                if (n == null) {
                    k = new Pair<Integer, Long>(aidx, ANY_FORK);
                    n = discards.get(k);
                }
                if (n == null) return false;
                if (n <= 1) discards.remove(k); else discards.put(k, n - 1);
                return true;
            }

            /** Close the current round: every input that has not arrived is a late one. */
            void closeRound(List<Integer> inputs) {
                Long rf = null;
                for (Long f : arrivedFork.values()) {
                    if (rf == null) rf = f;
                    else if (!rf.equals(f)) rf = ANY_FORK;
                }
                long roundFork = (rf == null) ? ANY_FORK : rf;
                if (inputs != null) {
                    for (Integer in : inputs) {
                        if (!arrivedInputs.contains(in)) {
                            Pair<Integer, Long> k = new Pair<Integer, Long>(in, roundFork);
                            Integer n = discards.get(k);
                            discards.put(k, (n == null) ? 1 : n + 1);
                        }
                    }
                }
                arrivedInputs.clear();
                arrivedFork.clear();
                completionTimes.clear();
            }

            boolean isIdle() {
                return arrivedInputs.isEmpty() && discards.isEmpty();
            }
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private static final class LNCacheState {
            final int numItems;
            final int[] levelCapacities;
            final ReplacementStrategy replacementStrategy;
            final LinkedList<Integer>[] levels;
            long totalHits;
            long totalMisses;
            long totalReads;
            // --- delayed-hit retrieval (coalescing) ---
            final boolean hasRetrieval;
            final boolean[] inFlight;                 // [item] -> a fetch for this item is in progress
            final List<HeldLN>[] heldDelayedHits;     // [item] -> reads parked while item is in flight
            long totalDelayedHits;

            @SuppressWarnings("unchecked")
            LNCacheState(int numItems, int[] levelCapacities, ReplacementStrategy rs, boolean hasRetrieval) {
                this.numItems = numItems;
                this.levelCapacities = levelCapacities;
                this.replacementStrategy = rs;
                this.levels = new LinkedList[levelCapacities.length];
                for (int l = 0; l < levelCapacities.length; l++) {
                    this.levels[l] = new LinkedList<Integer>();
                }
                this.hasRetrieval = hasRetrieval;
                if (hasRetrieval) {
                    this.inFlight = new boolean[numItems];
                    this.heldDelayedHits = (List<HeldLN>[]) new List<?>[numItems];
                } else {
                    this.inFlight = null;
                    this.heldDelayedHits = null;
                }
            }
        }

        // A read parked as a delayed hit while its item is being fetched. On release
        // it reads the now-cached item via the hit branch of its own cache access.
        private static final class HeldLN {
            final LNRequest request;
            final CacheAccess access;
            HeldLN(LNRequest request, CacheAccess access) {
                this.request = request;
                this.access = access;
            }
        }

        // Identifies the in-flight fetch triggered by a fetcher request: the cache,
        // the item being fetched, and the cache access that triggered it.
        private static final class FetchKey {
            final LNCacheState cache;
            final int item;
            FetchKey(LNCacheState cache, int item) {
                this.cache = cache;
                this.item = item;
            }
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private static final class CacheAccess {
            /** One content per replica of the CacheTask holding the ItemEntry. */
            final LNCacheState[] caches;
            final double[] cdf;
            final int hitAidx;
            final int missAidx;
            final int itemEntryIdx;

            CacheAccess(LNCacheState[] caches, double[] cdf, int hitAidx, int missAidx, int itemEntryIdx) {
                this.caches = caches;
                this.cdf = cdf;
                this.hitAidx = hitAidx;
                this.missAidx = missAidx;
                this.itemEntryIdx = itemEntryIdx;
            }
        }

        @SuppressWarnings("unchecked")
        public LNSSJSimulator(LayeredNetworkStruct lsn, SolverOptions options) {
            this.lsn = lsn;
            this.options = options;
            this.nhosts = lsn.nhosts;
            this.ntasks = lsn.ntasks;
            this.nentries = lsn.nentries;
            this.nacts = lsn.nacts;
            this.ncalls = lsn.ncalls;
            this.hshift = lsn.hshift;
            this.tshift = lsn.tshift;
            this.eshift = lsn.eshift;
            this.ashift = lsn.ashift;
            this.cshift = lsn.cshift;
            this.seed = (long) options.seed;
            this.random = new Random(this.seed);

            // Replica layout first: every per-server array below is slot-sized.
            this.hostRepl = new int[nhosts];
            this.hostSlot0 = new int[nhosts];
            int hslots = 0;
            for (int h = 0; h < nhosts; h++) {
                hostSlot0[h] = hslots;
                hostRepl[h] = replicationOf(hshift + h);
                hslots += hostRepl[h];
            }
            this.nhostSlots = hslots;

            this.taskRepl = new int[ntasks];
            this.taskSlot0 = new int[ntasks];
            int tslots = 0;
            for (int t = 0; t < ntasks; t++) {
                taskSlot0[t] = tslots;
                // A task inherits its processor's replication when it declares
                // none of its own; LayeredNetwork.getStruct has already lifted
                // lsn.repl of a task to max(task, host), so this only reads it.
                taskRepl[t] = replicationOf(tshift + t);
                tslots += taskRepl[t];
            }
            this.ntaskSlots = tslots;

            this.hostBusy = new int[nhostSlots];
            this.hostServers = new int[nhosts];
            this.hostPoolCount = new int[nhosts][];
            this.hostPoolRate = new double[nhosts][];
            this.hostPoolServes = new boolean[nhosts][][];
            @SuppressWarnings("unchecked")
            Map<Integer, Integer>[] opCols = (Map<Integer, Integer>[]) new Map<?, ?>[nhosts];
            this.hostOperandCol = opCols;

            this.taskBusy = new int[ntaskSlots];
            this.taskMultiplicity = new int[ntasks];

            this.hostBusyTime = new double[nhostSlots];
            this.hostCompletions = new int[nhostSlots];
            this.lastHostUpdateTime = new double[nhostSlots];

            this.taskUtilTime = new double[ntaskSlots];
            this.taskCompletions = new double[ntaskSlots];
            this.callBusyTime = new double[Math.max(0, ncalls)];
            this.callDispatches = new double[Math.max(0, ncalls)];
            this.entryClassBusyTime = new double[nentries];
            this.lastTaskUpdateTime = new double[ntaskSlots];

            this.entryThroughput = new double[nentries];
            this.entryResidenceTime = new double[nentries];
            this.entryResponseTimeTally = new Tally[nentries];
            @SuppressWarnings("unchecked")
            List<Double>[] respSamples = (List<Double>[]) new List<?>[nentries];
            this.entryRespTimeSamples = respSamples;
            for (int i = 0; i < nentries; i++) {
                this.entryResponseTimeTally[i] = new Tally();
                this.entryRespTimeSamples[i] = new ArrayList<Double>();
            }

            this.activityThroughput = new double[nacts];
            this.activityServiceTimeTally = new Tally[nacts];
            for (int i = 0; i < nacts; i++) {
                this.activityServiceTimeTally[i] = new Tally();
            }
            this.activityBusyTime = new double[nacts];
            this.lastActivityUpdateTime = new double[nacts];
            this.activityBusy = new int[nacts];
            this.activityHostResidenceTime = new double[nacts];

            this.taskQueueLength = new int[ntaskSlots];

            this.hostQueueLength = new int[nhostSlots];
            this.hostQueueLengthTime = new double[nhostSlots];
            this.lastHostQueueUpdateTime = new double[nhostSlots];

            initialize();
            readLayeredFlags();
        }

        /**
         * Read and validate the transient filter, the CI method and slotted time
         * (the layered flags of 2026-12-11, the native layered engine's rules). With
         * none of them set the run is the one this engine always made: f = 0.2, the
         * same draws, and only the CI observations added, which draw nothing.
         */
        private void readLayeredFlags() {
            jline.solvers.ldes.LDESOptions lo = (options instanceof jline.solvers.ldes.LDESOptions)
                    ? (jline.solvers.ldes.LDESOptions) options : null;
            String tranfilter = (lo != null && lo.tranfilter != null) ? lo.tranfilter : "mser5";
            if (!"mser5".equals(tranfilter) && !"fixed".equals(tranfilter) && !"none".equals(tranfilter)) {
                throw new jline.io.LineInputException("SolverLDES (layered engine): unknown transient filter '"
                        + tranfilter + "'; use mser5, fixed or none");
            }
            if ("fixed".equals(tranfilter) && !(lo.warmupfrac >= 0.0 && lo.warmupfrac < 1.0)) {
                throw new jline.io.LineInputException("SolverLDES (layered engine): --warmupfrac must lie in "
                        + "[0, 1) with --tranfilter fixed");
            }
            ciMethod = (lo != null && lo.cimethod != null) ? lo.cimethod : "obm";
            if (!"obm".equals(ciMethod) && !"bm".equals(ciMethod) && !"spectral".equals(ciMethod)
                    && !"none".equals(ciMethod)) {
                throw new jline.io.LineInputException("SolverLDES (layered engine): unknown CI method '"
                        + ciMethod + "'; use obm, bm, spectral or none");
            }
            warmFrac = "none".equals(tranfilter) ? 0.0 : "fixed".equals(tranfilter) ? lo.warmupfrac : 0.2;
            ciLevel = options.confint;
            wantCi = !"none".equals(ciMethod) && ciLevel > 0.0;
            if (lo != null) {
                ciObmOverlap = lo.obmoverlap;
                ciMinBatch = lo.ciminbatch;
                ciMinObs = lo.ciminobs;
                ciSpectralFrac = lo.spectralLowFreqFrac;
            }

            slotted = jline.solvers.SlottedRequest.ldesSlotted(options);
            slotLength = jline.solvers.SlottedRequest.ldesSlotLength(options);
            if (!slotted) {
                return;
            }
            if (!(slotLength > 0.0) || Double.isInfinite(slotLength) || Double.isNaN(slotLength)) {
                throw new jline.io.LineInputException(
                        "SolverLDES (layered engine): the slot length must be positive and finite");
            }
            for (int h = 0; h < nhosts; h++) {
                int hidx = hshift + h;
                if (hostSchedStrategy[h] == SchedStrategy.PS || hostSchedStrategy[h] == SchedStrategy.PSPRIO) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Slotted"),
                            "SolverLDES (layered engine): processor '" + lsn.names.get(hidx)
                            + "' shares its servers continuously, which slotted mode has no counterpart for");
                }
                if (hasHostPools(h)) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Slotted"),
                            "SolverLDES (layered engine): processor '" + lsn.names.get(hidx)
                            + "' declares heterogeneous server pools, whose rate sharing moves completions "
                            + "off the slot lattice");
                }
            }
            for (int k = 0; k < lsn.nidx; k++) {
                if (isRateSchedule(lsn.hostdem_type, k) || isRateSchedule(lsn.think_type, k)
                        || isRateSchedule(lsn.actthink_type, k) || isRateSchedule(lsn.setuptime_type, k)
                        || isRateSchedule(lsn.delayofftime_type, k) || isRateSchedule(lsn.arrival_type, k)) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Slotted"),
                            "SolverLDES (layered engine): '" + lsn.names.get(k)
                            + "' carries a law with a rate schedule (NHPP, MAPt, PHt or NNPP), whose epochs are "
                            + "integrated over continuous time and do not land on the slot lattice");
                }
            }
        }

        /** Is the process of element IDX in TYPES a rate schedule (NHPP, MAPt, PHt, NNPP)? */
        private static boolean isRateSchedule(Map<Integer, ProcessType> types, int idx) {
            if (types == null) {
                return false;
            }
            ProcessType pt = types.get(idx);
            return pt == ProcessType.NHPP || pt == ProcessType.MAPT
                    || pt == ProcessType.PHT || pt == ProcessType.NNPP;
        }

        /**
         * A drawn duration in slotted mode: a positive multiple of the slot, returned
         * without its floating-point drift; zero stays zero. Anything else is an input
         * error, never rounded, as the native layered engine's ln_snap. Continuous time
         * passes the value through untouched.
         */
        private double lnSnap(double v, String what) {
            if (!slotted || v == 0.0) {
                return v;
            }
            double slots = v / slotLength;
            double rounded = Math.floor(slots + 0.5);
            if (rounded < 1.0 || Math.abs(slots - rounded) > 1e-9 * Math.max(1.0, slots)) {
                throw new jline.io.LineInputException("SolverLDES (layered engine): slotted mode sampled a "
                        + what + " of " + v + ", which is not a positive multiple of the slot length "
                        + slotLength + "; a discrete-time model needs lattice-valued durations, e.g. "
                        + "Geometric or Det on an integral slot count");
            }
            return rounded * slotLength;
        }

        /** Declared replication of an lsn element, at least 1. */
        private int replicationOf(int idx) {
            if (lsn.repl == null || idx >= lsn.repl.getNumCols()) {
                return 1;
            }
            return Math.max(1, (int) Math.round(lsn.repl.get(0, idx)));
        }

        /** Slot of replica rep of task position t. */
        private int tslot(int t, int rep) {
            return taskSlot0[t] + rep;
        }

        /** Slot of replica rep of host position h. */
        private int hslot(int h, int rep) {
            return hostSlot0[h] + rep;
        }

        /**
         * Processor replica running replica trep of a task on host h. LQN requires
         * the task replication to be a multiple of its processor's, so the replicas
         * pair cyclically and every processor replica carries the same number of
         * task replicas.
         */
        private int hostReplicaOf(int h, int trep) {
            return trep % hostRepl[h];
        }

        /**
         * Callee replicas reached by one caller replica. An unset fan-out is the
         * smallest value consistent with repl(caller)*fanout = repl(callee)*fanin,
         * the same rule LQN2QN materialisation applies.
         */
        private int fanOutOf(int callerTidx, int calleeTidx, int rb) {
            if (rb <= 1) {
                return 1;
            }
            int f = 0;
            if (lsn.fanout != null && callerTidx < lsn.fanout.getNumRows()
                    && calleeTidx < lsn.fanout.getNumCols()) {
                f = (int) lsn.fanout.get(callerTidx, calleeTidx);
            }
            if (f <= 0) {
                int ra = replicationOf(callerTidx);
                f = rb > ra ? Math.max(1, rb / ra) : 1;
            }
            return Math.min(Math.max(1, f), rb);
        }

        /**
         * Replica of the callee that receives one call issued by replica callerRep
         * of the caller. The caller reaches the fan-out block {(i*f+k) mod r}, and
         * a call is one indivisible unit of work, so it goes to one member of that
         * block drawn uniformly: over many calls each member of the block carries
         * the 1/f share LQN2QN splits the call mean into. Deterministic pairing at
         * f=1, a uniform spread over all replicas at f=r.
         */
        private int chooseReplica(int callerTidx, int callerRep, int calleeTidx) {
            int rb = replicationOf(calleeTidx);
            if (rb <= 1) {
                return 0;
            }
            int f = fanOutOf(callerTidx, calleeTidx, rb);
            int k = (f > 1) ? random.nextInt(f) : 0;
            return ((callerRep * f) + k) % rb;
        }

        /** Replica of the callee reached by a request issued by callerRequest. */
        private int calleeReplicaOf(LNRequest callerRequest, int calleeEntryIdx) {
            int calleeTidx = (int) lsn.parent.get(0, calleeEntryIdx);
            if (callerRequest == null) {
                return 0;
            }
            int callerTidx = (int) lsn.parent.get(0, callerRequest.entryIdx);
            return chooseReplica(callerTidx, callerRequest.taskReplica, calleeTidx);
        }

        @SuppressWarnings("unchecked")
        private void initialize() {
            hostSchedStrategy = new SchedStrategy[nhosts];
            for (int i = 0; i < nhosts; i++) hostSchedStrategy[i] = SchedStrategy.FCFS;
            hostPSJobs = new List[nhostSlots];
            hostInService = new List[nhostSlots];
            for (int i = 0; i < nhostSlots; i++) hostInService[i] = new ArrayList<HostRequest>();
            for (int i = 0; i < nhostSlots; i++) hostPSJobs[i] = new ArrayList<PSJob>();
            hostPSEvent = new PSUpdateEvent[nhostSlots];

            for (int h = 0; h < nhosts; h++) {
                int hidx = hshift + h;
                hostServers[h] = Math.max(1, (int) lsn.mult.get(0, hidx));
                SchedStrategy s = lsn.sched.get(hidx);
                hostSchedStrategy[h] = (s != null) ? s : SchedStrategy.FCFS;
                assertSchedulingIsSupported(hostSchedStrategy[h], true, lsn.names.get(hidx));
                initHostPools(h, hidx);
            }

            hostQueues = new PriorityQueue[nhostSlots];
            for (int h = 0; h < nhosts; h++) {
                for (int m = 0; m < hostRepl[h]; m++) {
                    hostQueues[hslot(h, m)] =
                            new PriorityQueue<HostRequest>(11, getHostComparator(hostSchedStrategy[h]));
                }
            }

            taskSchedStrategy = new SchedStrategy[ntasks];
            for (int i = 0; i < ntasks; i++) taskSchedStrategy[i] = SchedStrategy.FCFS;

            taskPriority = new int[ntasks];
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                taskMultiplicity[t] = Math.max(1, (int) lsn.mult.get(0, tidx));
                // Pools on a TASK (operands: its entries) are thread pools, set up in
                // buildTaskPools once the setup state is known.
                SchedStrategy sched = lsn.sched.get(tidx);
                if (sched == null) sched = SchedStrategy.FCFS;
                assertSchedulingIsSupported(sched, false, lsn.names.get(tidx));
                taskSchedStrategy[t] = (sched == SchedStrategy.REF) ? SchedStrategy.FCFS : sched;
                taskPriority[t] = (lsn.prio != null && tidx < lsn.prio.getNumCols())
                        ? (int) lsn.prio.get(0, tidx) : 0;
            }

            taskQueues = new PriorityQueue[ntaskSlots];
            for (int t = 0; t < ntasks; t++) {
                for (int m = 0; m < taskRepl[t]; m++) {
                    taskQueues[tslot(t, m)] =
                            new PriorityQueue<LNRequest>(11, getTaskComparator(taskSchedStrategy[t]));
                }
            }

            buildSetupState();
            buildTaskPools();
            buildEntryActivityMappings();
            buildActivityGraph();
            buildCacheState();
            buildAdmissionConstraints();
        }

        /**
         * Read the setup and delay-off times of every SetupTask into per-thread state.
         *
         * <p>A task declares the pair through {@code Task.setSetupTime} and
         * {@code setDelayOffTime}, which reach the struct as {@code lsn.hassetup} plus
         * the {@code setuptime_*} and {@code delayofftime_*} maps. Both must be
         * present and positive for the power cycle to exist: a setup with no
         * delay-off would never fire, because nothing would ever power a thread
         * down.</p>
         *
         * <p>An INF task is refused rather than served without the cycle. Its threads
         * are unbounded, so there is no thread to power down and no queue to wake it,
         * and answering anyway would silently drop the feature -- which is exactly the
         * defect this method exists to remove.</p>
         */
        private void buildSetupState() {
            taskHasSetup = new boolean[ntasks];
            taskThreadState = new int[ntaskSlots][];
            taskThreadBusy = new boolean[ntaskSlots][];
            taskPendingDelayoff = new Event[ntaskSlots][];
            taskSetupStart = new double[ntaskSlots][];
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                boolean flagged = lsn.hassetup != null
                        && tidx < lsn.hassetup.getNumCols()
                        && lsn.hassetup.get(0, tidx) != 0;
                double su = meanOf(lsn.setuptime_mean, lsn.setuptime, tidx);
                double doff = meanOf(lsn.delayofftime_mean, lsn.delayofftime, tidx);
                boolean on = flagged && su > GlobalConstants.FineTol && doff > GlobalConstants.FineTol;
                if (on && isINFScheduling(taskSchedStrategy[t])) {
                    throw new RuntimeException("SolverLDES: task '" + lsn.names.get(tidx)
                            + "' declares a setup time on an infinite-server task, which holds no"
                            + " thread to power down; give it a finite multiplicity");
                }
                taskHasSetup[t] = on;
                // Per-thread state serves setup/delay-off only, and an INF task's
                // multiplicity is the integer infinity: allocate it only when needed
                if (!on) {
                    continue;
                }
                for (int m = 0; m < taskRepl[t]; m++) {
                    int ts = tslot(t, m);
                    int mult = taskMultiplicity[t];
                    taskThreadState[ts] = new int[mult];
                    taskThreadBusy[ts] = new boolean[mult];
                    taskPendingDelayoff[ts] = new Event[mult];
                    taskSetupStart[ts] = new double[mult];
                }
            }
        }

        /**
         * Read the thread pools a task declares (lsn.pools keyed by the task, operand
         * columns = its entries in lsn.entriesof order) into the tables of the dedicated
         * seize with rate. The ruling defines them for an FCFS thread queue with finitely
         * many threads and no power cycling; anything else is refused by name, with the
         * native layered engine's wording, rather than read one way here and another there.
         */
        @SuppressWarnings("unchecked")
        private void buildTaskPools() {
            tpooled = new boolean[ntasks];
            tpoolOf = new int[ntasks][];
            tpoolRate = new double[ntasks][];
            tpoolServes = new boolean[ntasks][][];
            tpoolThreadBusy = new boolean[ntaskSlots][];
            tpoolWait = (LinkedList<LNRequest>[]) new LinkedList<?>[ntaskSlots];
            if (lsn.pools == null) {
                return;
            }
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                LayeredNetworkStruct.ServerPools pools = lsn.pools.get(tidx);
                if (pools == null || pools.counts == null || pools.counts.getNumCols() == 0) {
                    continue;
                }
                boolean ref = lsn.sched.get(tidx) == SchedStrategy.REF;
                if (ref || taskSchedStrategy[t] != SchedStrategy.FCFS
                        || Double.isInfinite(lsn.mult.get(0, tidx)) || taskHasSetup[t]) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("HeteroServers"),
                            "SolverLDES (layered engine): task '" + lsn.names.get(tidx)
                            + "' declares heterogeneous thread pools, which LDES serves only on a"
                            + " non-reference FCFS task with finitely many threads and no"
                            + " setup/delay-off");
                }
                int npools = pools.counts.getNumCols();
                int ncols = pools.compat.getNumCols();
                List<Integer> threadPool = new ArrayList<Integer>();
                tpoolRate[t] = new double[npools];
                tpoolServes[t] = new boolean[npools][ncols];
                for (int p = 0; p < npools; p++) {
                    double cnt = pools.counts.get(0, p);
                    int c = cnt > 0 ? (int) (cnt + 0.5) : 0;
                    double r = pools.rates.get(0, p);
                    if (!(r > 0) || Double.isInfinite(r)) {
                        throw new jline.io.LineInputException("SolverLDES (layered engine): thread pool '"
                                + pools.names.get(p) + "' of task '" + lsn.names.get(tidx)
                                + "' has a non-positive rate");
                    }
                    for (int k = 0; k < c; k++) {
                        threadPool.add(p);
                    }
                    tpoolRate[t][p] = r;
                    for (int j = 0; j < ncols; j++) {
                        tpoolServes[t][p][j] = pools.compat.get(p, j) != 0;
                    }
                }
                if (threadPool.size() != taskMultiplicity[t]) {
                    throw new jline.io.LineInputException("SolverLDES (layered engine): task '"
                            + lsn.names.get(tidx) + "' declares thread pools holding "
                            + threadPool.size() + " threads but has multiplicity "
                            + taskMultiplicity[t] + "; the pools must partition the threads");
                }
                tpoolOf[t] = new int[threadPool.size()];
                for (int k = 0; k < threadPool.size(); k++) {
                    tpoolOf[t][k] = threadPool.get(k);
                }
                List<Integer> es = lsn.entriesof.get(tidx);
                if (es != null) {
                    for (int j = 0; j < es.size() && j < ncols; j++) {
                        tpoolEntryCol.put(es.get(j), j);
                    }
                }
                for (int m = 0; m < taskRepl[t]; m++) {
                    int ts = tslot(t, m);
                    tpoolThreadBusy[ts] = new boolean[taskMultiplicity[t]];
                    tpoolWait[ts] = new LinkedList<LNRequest>();
                }
                tpooled[t] = true;
            }
        }

        /** May thread TH of pooled task position T serve a request for entry ENTRYIDX? */
        private boolean threadCompatible(int t, int th, int entryIdx) {
            Integer col = tpoolEntryCol.get(entryIdx);
            if (col == null || th < 0 || th >= tpoolOf[t].length) {
                return false;
            }
            boolean[] serves = tpoolServes[t][tpoolOf[t][th]];
            return col < serves.length && serves[col];
        }

        /**
         * A host demand drawn for REQUEST's activity, divided by the rate of the thread
         * pool whose thread the request's root holds. The same draw as without pools: no
         * extra variate is taken, so an unpooled task is unchanged.
         */
        private double tpoolDiv(LNRequest request, double raw) {
            LNRequest root = request.getRoot();
            int t = (int) lsn.parent.get(0, root.entryIdx) - tshift;
            if (t < 0 || t >= ntasks || !tpooled[t] || root.taskThreadId < 0
                    || root.taskThreadId >= tpoolOf[t].length) {
                return raw;
            }
            return raw / tpoolRate[t][tpoolOf[t][root.taskThreadId]];
        }

        /** Mean of a struct process, preferring the primitive map over the object one. */
        private double meanOf(Map<Integer, Double> means, Map<Integer, Distribution> dists, int idx) {
            if (means != null && means.get(idx) != null) {
                double v = means.get(idx);
                if (!Double.isNaN(v)) return v;
            }
            if (dists != null && dists.get(idx) != null) {
                return dists.get(idx).getMean();
            }
            return 0.0;
        }

        /**
         * Read the admission constraints of lsn.lincon into per-server tables.
         *
         * The columns of A are the operands of the server, which are the tasks of a
         * host and the entries of a task, in the tasksof/entriesof order that
         * LayeredNetwork.getStruct used when it resolved the constraint. The maps
         * built here take the operand index back to its column, so a request can be
         * scored in O(1) when it asks to enter.
         */
        @SuppressWarnings("unchecked")
        private void buildAdmissionConstraints() {
            // The rows of a constraint are declared once for the element and hold
            // separately inside each of its replicas, so A/b/columns are indexed
            // by element while the occupancy and the blocked queue are per replica.
            hostLinconA = new double[nhosts][][];
            hostLinconB = new double[nhosts][];
            hostLinconOcc = new int[nhostSlots][];
            hostLinconCol = new Map[nhosts];
            hostAdmission = new Deque[nhostSlots];
            taskLinconA = new double[ntasks][][];
            taskLinconB = new double[ntasks][];
            taskLinconOcc = new int[ntaskSlots][];
            taskLinconCol = new Map[ntasks];
            taskAdmission = new Deque[ntaskSlots];
            if (lsn.lincon == null || lsn.lincon.isEmpty()) {
                return;
            }
            for (int h = 0; h < nhosts; h++) {
                int hidx = hshift + h;
                List<Integer> operands = (lsn.tasksof != null) ? lsn.tasksof.get(hidx) : null;
                if (!loadConstraint(lsn.lincon.get(hidx), operands, lsn.names.get(hidx))) {
                    continue;
                }
                Matrix[] con = lsn.lincon.get(hidx);
                hostLinconA[h] = toRows(con[0]);
                hostLinconB[h] = toVector(con[1], hostLinconA[h].length);
                hostLinconCol[h] = columnIndex(operands);
                for (int m = 0; m < hostRepl[h]; m++) {
                    hostLinconOcc[hslot(h, m)] = new int[operands.size()];
                    hostAdmission[hslot(h, m)] = new ArrayDeque<HostRequest>();
                }
                hasAdmissionConstraint = true;
            }
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                List<Integer> operands = (lsn.entriesof != null) ? lsn.entriesof.get(tidx) : null;
                if (!loadConstraint(lsn.lincon.get(tidx), operands, lsn.names.get(tidx))) {
                    continue;
                }
                Matrix[] con = lsn.lincon.get(tidx);
                taskLinconA[t] = toRows(con[0]);
                taskLinconB[t] = toVector(con[1], taskLinconA[t].length);
                taskLinconCol[t] = columnIndex(operands);
                for (int m = 0; m < taskRepl[t]; m++) {
                    taskLinconOcc[tslot(t, m)] = new int[operands.size()];
                    taskAdmission[tslot(t, m)] = new ArrayDeque<LNRequest>();
                }
                hasAdmissionConstraint = true;
            }
        }

        /** True when this server carries a usable constraint; errors on a malformed one. */
        private boolean loadConstraint(Matrix[] con, List<Integer> operands, String serverName) {
            if (con == null || con.length < 2 || con[0] == null || con[1] == null
                    || con[0].getNumRows() == 0) {
                return false;
            }
            int ncols = (operands != null) ? operands.size() : 0;
            if (con[0].getNumCols() != ncols) {
                throw new RuntimeException("admission constraint on " + serverName + " has "
                        + con[0].getNumCols() + " columns but the server has " + ncols + " operands");
            }
            return ncols > 0;
        }

        private double[][] toRows(Matrix A) {
            double[][] rows = new double[A.getNumRows()][A.getNumCols()];
            for (int c = 0; c < A.getNumRows(); c++) {
                for (int k = 0; k < A.getNumCols(); k++) {
                    rows[c][k] = A.get(c, k);
                }
            }
            return rows;
        }

        private double[] toVector(Matrix b, int nrows) {
            double[] v = new double[nrows];
            for (int c = 0; c < nrows; c++) {
                v[c] = (c < b.length()) ? b.get(c) : Double.POSITIVE_INFINITY;
            }
            return v;
        }

        private Map<Integer, Integer> columnIndex(List<Integer> operands) {
            Map<Integer, Integer> index = new HashMap<Integer, Integer>();
            for (int k = 0; k < operands.size(); k++) {
                index.put(operands.get(k), k);
            }
            return index;
        }

        /** True when one more job in column col still satisfies every row of A n <= b. */
        private boolean admits(double[][] A, double[] b, int[] occ, int col) {
            for (int c = 0; c < A.length; c++) {
                double lhs = A[c][col];
                for (int k = 0; k < occ.length; k++) {
                    lhs += A[c][k] * occ[k];
                }
                if (lhs > b[c] + 1e-9) {
                    return false;
                }
            }
            return true;
        }

        /** Column of the host constraint charged by an activity, through its task. */
        private int hostColumnOf(int h, int aidx) {
            if (hostLinconCol[h] == null) {
                return -1;
            }
            int tidx = (int) lsn.parent.get(0, aidx);
            Integer col = hostLinconCol[h].get(tidx);
            return (col != null) ? col : -1;
        }

        /** Column of the task constraint charged by a request, through its entry. */
        private int taskColumnOf(int t, int entryIdx) {
            if (taskLinconCol[t] == null) {
                return -1;
            }
            Integer col = taskLinconCol[t].get(entryIdx);
            return (col != null) ? col : -1;
        }

        /** Release the head of a host admission queue for as long as the head fits. */
        private void drainHostAdmission(int h, int hs, int hidx) {
            Deque<HostRequest> queue = hostAdmission[hs];
            if (queue == null) {
                return;
            }
            while (!queue.isEmpty()) {
                HostRequest head = queue.peekFirst();
                if (!admits(hostLinconA[h], hostLinconB[h], hostLinconOcc[hs], head.linconCol)) {
                    return;
                }
                queue.pollFirst();
                hostLinconOcc[hs][head.linconCol]++;
                startHostService(hidx, head);
            }
        }

        /** Release the head of a task admission queue for as long as the head fits. */
        private void drainTaskAdmission(int t, int ts, int tidx) {
            Deque<LNRequest> queue = taskAdmission[ts];
            if (queue == null) {
                return;
            }
            while (!queue.isEmpty()) {
                LNRequest head = queue.peekFirst();
                if (!admits(taskLinconA[t], taskLinconB[t], taskLinconOcc[ts], head.linconCol)) {
                    return;
                }
                queue.pollFirst();
                taskLinconOcc[ts][head.linconCol]++;
                enterTask(tidx, t, head);
            }
        }

        /**
         * Detect CacheTasks and their ItemEntries from the struct and set up the live
         * cache content and the read-access descriptors.
         *
         * <p>A CacheTask carries {@code lsn.iscache==1} on its task index together with
         * the number of items, per-level capacity vector and replacement strategy. Each
         * ItemEntry on that task carries a discrete popularity distribution
         * ({@code lsn.itemproc}). The read is issued as a synchronous (or asynchronous)
         * call to the ItemEntry, which enters the CacheTask at the entry's bound
         * activity -- the cache-access driver. That driver's POST_CACHE precedence names
         * two continuation activities: the first (lower activity index) is the hit
         * branch, the second the miss branch. Both reply to the ItemEntry.</p>
         */
        private void buildCacheState() {
            if (lsn.iscache == null) return;

            // One cache content per replica: replicas of a CacheTask do not share
            // their lists, so each fills and evicts from the requests it serves.
            cacheStateByTask = new LNCacheState[ntaskSlots];
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                if (tidx >= lsn.iscache.getNumCols() || lsn.iscache.get(0, tidx) != 1) continue;
                int numItems = (int) lsn.nitems.get(0, tidx);
                if (numItems <= 0) continue;
                int[] cap = (lsn.itemcap != null) ? lsn.itemcap.get(tidx) : null;
                if (cap == null || cap.length == 0) cap = new int[]{1};
                ReplacementStrategy rs = replacementStrategyOf(tidx);
                boolean retr = (lsn.hasretrieval != null && tidx < lsn.hasretrieval.getNumCols()
                        && lsn.hasretrieval.get(0, tidx) == 1);
                for (int m = 0; m < taskRepl[t]; m++) {
                    cacheStateByTask[tslot(t, m)] = new LNCacheState(numItems, cap, rs, retr);
                }
            }

            if (lsn.itemproc == null) return;
            for (int e = 0; e < nentries; e++) {
                int eidx = eshift + e;
                DiscreteDistribution popularity = lsn.itemproc.get(eidx);
                if (popularity == null) continue;   // not an ItemEntry (or no popularity set)
                int tidx = (int) lsn.parent.get(0, eidx);
                int t = tidx - tshift;
                if (t < 0 || t >= ntasks || cacheStateByTask[tslot(t, 0)] == null) continue;
                LNCacheState[] caches = new LNCacheState[taskRepl[t]];
                for (int m = 0; m < taskRepl[t]; m++) {
                    caches[m] = cacheStateByTask[tslot(t, m)];
                }

                Integer driver = entryBoundActivity.get(eidx);
                if (driver == null) continue;
                List<Integer> succ = activitySuccessors.get(driver);
                if (succ == null || succ.size() < 2) continue;
                List<Integer> ordered = new ArrayList<Integer>(succ);
                Collections.sort(ordered);   // ascending index: [hit, miss]
                int hitAidx = ordered.get(0);
                int missAidx = ordered.get(1);

                int card = (int) lsn.nitems.get(0, eidx);
                if (card <= 0) card = caches[0].numItems;
                double[] cdf = buildPopularityCdf(popularity, card);
                if (cdf == null) continue;

                cacheAccessByDriver.put(driver, new CacheAccess(caches, cdf, hitAidx, missAidx, eidx));
                cacheBranchReply.put(hitAidx, eidx);
                cacheBranchReply.put(missAidx, eidx);
            }
        }

        private ReplacementStrategy replacementStrategyOf(int tidx) {
            ReplacementStrategy[] all = ReplacementStrategy.values();
            int ord = (lsn.replacestrat != null && tidx < lsn.replacestrat.getNumCols())
                    ? (int) lsn.replacestrat.get(0, tidx) : ReplacementStrategy.LRU.ordinal();
            if (ord < 0 || ord >= all.length) ord = ReplacementStrategy.LRU.ordinal();
            return all[ord];
        }

        /**
         * Build the cumulative popularity distribution over items 1..card from a discrete
         * distribution, normalized to sum 1. Mirrors the flat-network access sampler
         * (Solver_ssj.createAccessSamplers): evaluate the PMF over item indices 1..card.
         */
        private double[] buildPopularityCdf(DiscreteDistribution popularity, int card) {
            if (popularity == null || popularity.isDisabled()) return null;
            List<Double> itemIndices = new ArrayList<Double>(card);
            for (int i = 1; i <= card; i++) itemIndices.add((double) i);
            Matrix pmf = popularity.evalPMF(itemIndices);
            if (pmf == null || pmf.length() < card) return null;
            double[] cdf = new double[card];
            double sum = 0.0;
            for (int i = 0; i < card; i++) {
                double v = pmf.get(i);
                if (Double.isNaN(v) || v < 0) return null;
                sum += v;
                cdf[i] = sum;
            }
            if (sum <= 0) return null;
            for (int i = 0; i < card; i++) cdf[i] /= sum;
            return cdf;
        }

        private int sampleItem(double[] cdf) {
            double u = random.nextDouble();
            for (int i = 0; i < cdf.length; i++) {
                if (u <= cdf[i]) return i;
            }
            return cdf.length - 1;
        }

        /**
         * Perform a cache read: draw an item from the popularity distribution, test it
         * against the live cache content, update the content per the replacement policy,
         * and return the continuation activity (hit branch on a hit, miss branch on a
         * miss). Mirrors the flat-network {@code processCacheAccess}/{@code
         * handleCacheHit}/{@code handleCacheMiss}, restricted to the layered cache case
         * (no per-item access-cost matrix, no retrieval/delayed-hit system).
         */
        private int accessCache(CacheAccess ca, LNRequest request) {
            LNCacheState cs = ca.caches[clampIndex(request.taskReplica, ca.caches.length)];
            // A read, its hit or miss and its delayed hit all count, or none does, by its root.
            boolean seen = !request.preWarmup;
            if (seen) cs.totalReads++;
            int item = sampleItem(ca.cdf);

            int hitLevel = -1;
            for (int level = 0; level < cs.levels.length; level++) {
                if (cs.levels[level].contains(Integer.valueOf(item))) {
                    hitLevel = level;
                    break;
                }
            }

            if (hitLevel >= 0) {
                if (seen) cs.totalHits++;
                cacheHit(cs, item, hitLevel);
                return ca.hitAidx;
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            if (cs.hasRetrieval) {
                if (cs.inFlight[item]) {
                    if (cs.heldDelayedHits[item] == null) {
                        cs.heldDelayedHits[item] = new ArrayList<HeldLN>();
                    }
                    cs.heldDelayedHits[item].add(new HeldLN(request, ca));
                    return LN_CACHE_HELD;
                }
                if (seen) cs.totalMisses++;
                cs.inFlight[item] = true;
                fetcherItem.put(request.requestId, new FetchKey(cs, item));
                return ca.missAidx;
            }

            if (seen) cs.totalMisses++;
            cacheMiss(cs, item);
            return ca.missAidx;
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private void releaseDelayedHits(LNCacheState cs, int item) {
            cs.inFlight[item] = false;
            cacheMiss(cs, item);
            List<HeldLN> held = cs.heldDelayedHits[item];
            if (held == null || held.isEmpty()) return;
            for (HeldLN h : held) {
                // Counted only if its read was: a read parked before the warmup reset belongs to
                // a pre-warmup root, so hit + miss + delayed stays one per counted read.
                if (!h.request.preWarmup) cs.totalDelayedHits++;
                startActivityExecution(h.request, h.access.hitAidx);
            }
            held.clear();
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private void cacheHit(LNCacheState cs, int itemIdx, int hitLevel) {
            ReplacementStrategy rs = cs.replacementStrategy;
            int inew = Math.min(hitLevel + 1, cs.levels.length - 1);   // default: promote one list
            if (inew <= hitLevel) {
                if (rs == ReplacementStrategy.LRU || rs == ReplacementStrategy.HLRU
                        || rs == ReplacementStrategy.QLRU) {
                    cs.levels[hitLevel].remove(Integer.valueOf(itemIdx));
                    cs.levels[hitLevel].addFirst(itemIdx);
                }
                return;
            }
            LinkedList<Integer> lo = cs.levels[hitLevel];
            LinkedList<Integer> hi = cs.levels[inew];
            int kpos = lo.indexOf(Integer.valueOf(itemIdx));
            lo.remove(Integer.valueOf(itemIdx));
            if (hi.size() < cs.levelCapacities[inew]) {
                hi.addFirst(itemIdx);
                return;
            }
            int demoted;
            if (rs == ReplacementStrategy.RR) {
                int r = clampIndex((int) (random.nextDouble() * hi.size()), hi.size());
                demoted = hi.remove(r);
                hi.add(r, Integer.valueOf(itemIdx));
            } else {
                demoted = hi.removeLast();
                hi.addFirst(itemIdx);
            }
            if (rs == ReplacementStrategy.LRU || rs == ReplacementStrategy.SFIFO
                    || rs == ReplacementStrategy.HLRU || rs == ReplacementStrategy.QLRU) {
                lo.addFirst(Integer.valueOf(demoted));
            } else {
                int at = (kpos < 0 || kpos > lo.size()) ? lo.size() : kpos;
                lo.add(at, Integer.valueOf(demoted));
            }
        }

        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
        private void cacheMiss(LNCacheState cs, int itemIdx) {
            int target = 0;   // default: insert into the entry list
            ReplacementStrategy rs = cs.replacementStrategy;
            LinkedList<Integer> list = cs.levels[target];
            int cap = cs.levelCapacities[target];
            if (rs == ReplacementStrategy.RR) {
                if (list.size() >= cap && !list.isEmpty()) {
                    int r = clampIndex((int) (random.nextDouble() * list.size()), list.size());
                    list.set(r, Integer.valueOf(itemIdx));
                } else {
                    list.addFirst(itemIdx);
                }
            } else {
                list.addFirst(itemIdx);
                if (list.size() > cap) {
                    list.removeLast();
                }
            }
        }

        private int clampIndex(int r, int size) {
            if (r < 0) return 0;
            if (r > size - 1) return size - 1;
            return r;
        }

        private Comparator<HostRequest> getHostComparator(SchedStrategy strategy) {
            if (strategy == SchedStrategy.LCFS) return hostLcfsComparator;
            if (strategy == SchedStrategy.SIRO) return hostSiroComparator;
            if (isFcfsPriority(strategy)) return hostHolComparator;
            if (isLcfsPriority(strategy)) return hostPrioLcfsComparator;
            return hostFcfsComparator;
        }

        private Comparator<LNRequest> getTaskComparator(SchedStrategy strategy) {
            if (strategy == SchedStrategy.LCFS) return lcfsComparator;
            if (strategy == SchedStrategy.SIRO) return siroComparator;
            if (isFcfsPriority(strategy)) return holComparator;
            if (isLcfsPriority(strategy)) return prioLcfsComparator;
            return fcfsComparator;
        }

        /** Priority disciplines FIFO within a level, as Solver_ssj's priorityComparator orders them. */
        private static boolean isFcfsPriority(SchedStrategy s) {
            return s == SchedStrategy.HOL || s == SchedStrategy.FCFSPRIO
                    || s == SchedStrategy.FCFSPRPRIO || s == SchedStrategy.FCFSPIPRIO;
        }

        /** Priority disciplines LIFO within a level, Solver_ssj's priorityLcfsComparator. */
        private static boolean isLcfsPriority(SchedStrategy s) {
            return s == SchedStrategy.LCFSPRIO || s == SchedStrategy.LCFSPRPRIO
                    || s == SchedStrategy.LCFSPIPRIO;
        }

        /** Host disciplines under which an arrival may preempt a request in service. */
        private static boolean isPreemptivePriority(SchedStrategy s) {
            return s == SchedStrategy.FCFSPRPRIO || s == SchedStrategy.FCFSPIPRIO
                    || s == SchedStrategy.LCFSPRPRIO || s == SchedStrategy.LCFSPIPRIO;
        }

        /**
         * Priority governing a request queued at a host: that of the task whose
         * activity holds the processor. Larger is served first.
         */
        private int hostRequestPriority(HostRequest hostRequest) {
            int tidx = (int) lsn.parent.get(0, hostRequest.activityIdx);
            return taskPriorityOf(tidx);
        }

        /**
         * Priority governing a request queued at a task: that of the CALLING task,
         * since every request waiting at a task belongs to that same task and its
         * own priority could not order them. A request with no caller (an open
         * arrival or a reference task) takes the default priority 0.
         */
        private int taskRequestPriority(LNRequest request) {
            // The default 0 of a request with no caller is the lowest level under the lqns convention.
            return (request.callerTaskIdx >= 0) ? taskPriorityOf(request.callerTaskIdx) : 0;
        }

        private int taskPriorityOf(int tidx) {
            int t = tidx - tshift;
            return (t >= 0 && t < ntasks) ? taskPriority[t] : 0;
        }

        /**
         * Rejects a scheduling discipline the engine does not implement, instead of
         * silently serving it FCFS: a discipline that quietly changes into another
         * returns a plausible number for a model the user did not describe.
         */
        private void assertSchedulingIsSupported(SchedStrategy sched, boolean isHost, String name) {
            boolean ok = sched == SchedStrategy.FCFS || sched == SchedStrategy.INF
                    || sched == SchedStrategy.LCFS || sched == SchedStrategy.SIRO
                    || sched == SchedStrategy.HOL || sched == SchedStrategy.REF
                    || sched == SchedStrategy.FCFSPRIO || sched == SchedStrategy.LCFSPRIO
                    || (isHost && (sched == SchedStrategy.PS || sched == SchedStrategy.PSPRIO
                                   || isPreemptivePriority(sched)));
            if (ok) {
                return;
            }
            String what = isHost ? "processor" : "task";
            String served = isHost
                    ? "FCFS, LCFS, SIRO, HOL, FCFSPRIO, LCFSPRIO, FCFSPRPRIO, FCFSPIPRIO, "
                      + "LCFSPRPRIO, LCFSPIPRIO, PS, PSPRIO and INF"
                    : "FCFS, LCFS, SIRO, HOL, FCFSPRIO, LCFSPRIO and INF (a task holds threads, it "
                      + "does not divide or preempt them)";
            throw new RuntimeException("LDES does not simulate " + sched + " scheduling at "
                    + what + " '" + name + "'. The layered engine implements " + served
                    + "; a weighted discipline would additionally need the per-task shares the "
                    + "layered struct does not carry.");
        }

        private boolean isPSScheduling(SchedStrategy strategy) {
            return strategy == SchedStrategy.PS || strategy == SchedStrategy.DPS || strategy == SchedStrategy.GPS
                    || strategy == SchedStrategy.PSPRIO;
        }

        private boolean isINFScheduling(SchedStrategy strategy) {
            return strategy == SchedStrategy.INF;
        }

        private void buildEntryActivityMappings() {
            for (int e = 0; e < nentries; e++) {
                int eidx = eshift + e;
                int tidx = (int) lsn.parent.get(0, eidx);
                List<Integer> activities = lsn.actsof.get(tidx);
                if (activities == null) continue;

                for (Integer aidxObj : activities) {
                    int aidx = aidxObj;
                    int rawAidx = aidx - ashift;
                    if (lsn.replygraph != null && rawAidx >= 0 && rawAidx < lsn.replygraph.getNumRows()
                            && e >= 0 && e < lsn.replygraph.getNumCols()) {
                        if (lsn.replygraph.get(rawAidx, e) > 0) {
                            entryReplyActivity.put(eidx, aidx);
                        }
                    }
                }

                if (!activities.isEmpty()) {
                    int firstActivity = findBoundActivityForEntry(eidx, activities);
                    if (firstActivity > 0) {
                        entryBoundActivity.put(eidx, firstActivity);
                    }
                }
            }
            buildForwardingMap();
            buildCallGroups();
        }

        /**
         * Collect forwarding calls (CallType.FWD) from the struct into
         * entryForwards: source entry (callpair col 1) -> (target entry (col 2),
         * probability (callproc_mean)). Forwarding is entry-sourced, so it is not
         * carried in callsof and must be gathered separately.
         */
        private void buildCallGroups() {
            if (lsn.callgroups == null) return;
            for (LayeredNetworkStruct.CallGroupStruct grp : lsn.callgroups) {
                if (grp.strategy != RoutingStrategy.RROBIN && grp.strategy != RoutingStrategy.JSQ) {
                    throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("CallGroup"),
                            "SolverLDES dispatches call groups round robin or JSQ, not " + grp.strategy
                                    + " (activity '" + lsn.names.get(grp.caller) + "').");
                }
                List<Integer> calls = lsn.callsof.get(grp.caller);
                if (calls == null) continue;
                List<Integer> members = new ArrayList<Integer>();
                double mean = 0.0;
                for (int target : grp.targets) {
                    for (int cidx : calls) {
                        if (lsn.calltype.get(cidx) == CallType.SYNC && (int) lsn.callpair.get(cidx, 1) == target
                                && !members.contains(cidx) && !callGroupOf.containsKey(cidx)) {
                            members.add(cidx);
                            Double m = lsn.callproc_mean.get(cidx);
                            mean += (m != null) ? m : 1.0;
                            break;
                        }
                    }
                }
                // As SolverLN: a group that resolves to fewer than two calls is dropped
                if (members.size() < 2) continue;
                int g = callGroupMembers.size();
                callGroupMembers.add(members);
                callGroupStrategy.add(grp.strategy);
                callGroupMean.add(mean);
                callGroupPointer.add(new int[Math.max(1, taskRepl[(int) lsn.parent.get(0, grp.caller) - tshift])]);
                for (int cidx : members) callGroupOf.put(cidx, g);
            }
        }

        /** The member call that the next call of group g, made by request, goes to; its callee replica in replica[0]. */
        private int dispatchCallGroup(LNRequest request, int g, int[] replica) {
            List<Integer> members = callGroupMembers.get(g);
            if (callGroupStrategy.get(g) == RoutingStrategy.RROBIN) {
                int[] next = callGroupPointer.get(g);
                int rep = clampIndex(request.taskReplica, next.length);
                int cidx = members.get(next[rep]);
                next[rep] = (next[rep] + 1) % members.size();
                replica[0] = calleeReplicaOf(request, (int) lsn.callpair.get(cidx, 1));
                return cidx;
            }
            int best = -1, bestRep = 0, ties = 0, bestLen = Integer.MAX_VALUE;
            for (int cidx : members) {
                int e = (int) lsn.callpair.get(cidx, 1);
                int t = (int) lsn.parent.get(0, e) - tshift;
                int r = clampIndex(calleeReplicaOf(request, e), taskRepl[t]);
                int len = taskQueueLength[tslot(t, r)];
                if (len < bestLen) {
                    best = cidx; bestRep = r; bestLen = len; ties = 1;
                } else if (len == bestLen && random.nextInt(++ties) == 0) {
                    best = cidx; bestRep = r;
                }
            }
            replica[0] = bestRep;
            return best;
        }

        private void buildForwardingMap() {
            if (lsn.calltype == null) return;
            for (Map.Entry<Integer, CallType> en : lsn.calltype.entrySet()) {
                if (en.getValue() != CallType.FWD) continue;
                int cidx = en.getKey();
                int srcEntry = (int) lsn.callpair.get(cidx, 0);
                int dstEntry = (int) lsn.callpair.get(cidx, 1);
                if (srcEntry <= 0 || dstEntry <= 0) continue;
                Double probObj = lsn.callproc_mean.get(cidx);
                double prob = (probObj != null) ? probObj : 1.0;
                List<Pair<Integer, Double>> lst = entryForwards.get(srcEntry);
                if (lst == null) {
                    lst = new ArrayList<Pair<Integer, Double>>();
                    entryForwards.put(srcEntry, lst);
                }
                lst.add(new Pair<Integer, Double>(dstEntry, prob));
            }
        }

        private int findBoundActivityForEntry(int eidx, List<Integer> activities) {
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            for (Integer aidxObj : activities) {
                int aidx = aidxObj;
                if (lsn.graph.get(eidx, aidx) > 0) {
                    return aidx;
                }
            }
            // Fallback (single-entry / legacy structs without the entry->activity edge):
            // first predecessor-free sequential activity in the task.
            for (Integer aidxObj : activities) {
                int aidx = aidxObj;
                int preType = (int) lsn.actpretype.get(0, aidx);
                if (preType == ActivityPrecedenceType.ID_PRE_SEQ || preType == 0) {
                    boolean hasPredecessor = false;
                    for (Integer otherAidxObj : activities) {
                        int otherAidx = otherAidxObj;
                        if (otherAidx != aidx && lsn.graph.get(otherAidx, aidx) > 0) {
                            hasPredecessor = true;
                            break;
                        }
                    }
                    if (!hasPredecessor) {
                        return aidx;
                    }
                }
            }
            return activities.isEmpty() ? -1 : activities.get(0);
        }

        private int findParentEntry(int aidx, int tidx, List<Integer> taskEntries) {
            if (taskEntries.size() == 1) return taskEntries.get(0);

            for (Integer eidxObj : taskEntries) {
                int eidx = eidxObj;
                Integer boundAct = entryBoundActivity.get(eidx);
                if (boundAct != null && boundAct == aidx) return eidx;
            }

            for (Integer eidxObj : taskEntries) {
                int eidx = eidxObj;
                Integer boundAct = entryBoundActivity.get(eidx);
                if (boundAct == null) continue;
                if (isActivityReachableFrom(boundAct, aidx, tidx)) return eidx;
            }

            return taskEntries.isEmpty() ? -1 : taskEntries.get(0);
        }

        private boolean isActivityReachableFrom(int startAidx, int targetAidx, int tidx) {
            if (startAidx == targetAidx) return true;
            Set<Integer> visited = new HashSet<Integer>();
            LinkedList<Integer> queue = new LinkedList<Integer>();
            queue.add(startAidx);
            while (!queue.isEmpty()) {
                int current = queue.poll();
                if (current == targetAidx) return true;
                if (visited.contains(current)) continue;
                visited.add(current);
                List<Integer> successors = activitySuccessors.get(current);
                if (successors == null) continue;
                for (Integer succ : successors) {
                    int succParent = (int) lsn.parent.get(0, succ);
                    if (succParent == tidx && !visited.contains(succ)) {
                        queue.add(succ);
                    }
                }
            }
            return false;
        }

        private void buildActivityGraph() {
            if (lsn.graph == null) return;

            for (int a = 0; a < nacts; a++) {
                int aidx = ashift + a;
                List<Integer> successors = new ArrayList<Integer>();

                for (int a2 = 0; a2 < nacts; a2++) {
                    int aidx2 = ashift + a2;
                    if (lsn.graph.get(aidx, aidx2) > 0) {
                        successors.add(aidx2);
                    }
                }

                if (!successors.isEmpty()) {
                    activitySuccessors.put(aidx, successors);
                }

                int postType = (int) lsn.actposttype.get(0, aidx);
                // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
                if ((postType == ActivityPrecedenceType.ID_POST_OR
                        || postType == ActivityPrecedenceType.ID_POST_LOOP) && successors.size() > 1) {
                    List<Pair<Integer, Double>> probs = new ArrayList<Pair<Integer, Double>>();
                    double totalProb = 0.0;
                    for (Integer succIdx : successors) {
                        double prob = lsn.graph.get(aidx, succIdx);
                        probs.add(new Pair<Integer, Double>(succIdx, prob));
                        totalProb += prob;
                    }
                    if (totalProb > 0 && totalProb != 1.0) {
                        for (int i = 0; i < probs.size(); i++) {
                            probs.set(i, new Pair<Integer, Double>(probs.get(i).getLeft(), probs.get(i).getRight() / totalProb));
                        }
                    }
                    orForkProbs.put(aidx, probs);
                }
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            for (int a = 0; a < nacts; a++) {
                int aidx = ashift + a;
                if ((int) lsn.actpretype.get(0, aidx) == ActivityPrecedenceType.ID_PRE_AND) {
                    List<Integer> succ = activitySuccessors.get(aidx);
                    if (succ != null && !succ.isEmpty()) {
                        int joinIdx = succ.get(0);
                        Integer c = joinRequiredCount.get(joinIdx);
                        joinRequiredCount.put(joinIdx, (c == null ? 0 : c) + 1);
                        List<Integer> ins = joinInputs.get(joinIdx);
                        if (ins == null) {
                            ins = new ArrayList<Integer>();
                            joinInputs.put(joinIdx, ins);
                        }
                        ins.add(aidx);
                    }
                }
            }
            assertQuorumJoinsAreForked();
        }

        /**
         * The number of inputs that fire the AND join into JOINIDX: its quorum k when one below the
         * fan-in is declared (lsn.actquorum), else every input. A quorum join fires on the k-th
         * input, the k-th order statistic SolverLN's fj_quorum_moments takes; the n-k late inputs
         * still run to completion, holding the thread, and are discarded at the join.
         */
        private int joinQuorumCount(int joinIdx, int required) {
            if (lsn.actquorum == null || joinIdx < 0 || joinIdx >= lsn.actquorum.getNumCols()) {
                return required;
            }
            int q = (int) Math.round(lsn.actquorum.get(0, joinIdx));
            return (q >= 1 && q < required) ? q : required;
        }

        /**
         * Refuse a partial-quorum join that the MAIN LINE of an invocation can reach as an input,
         * i.e. an input reachable from an earlier join's output without passing an AND fork. A
         * join resumes the main line, and a main line still running as a late input could not
         * also continue past the join. The C++ engine applies the same rule.
         */
        private void assertQuorumJoinsAreForked() {
            Set<Integer> seen = new HashSet<Integer>();
            Set<Integer> rootInputs = new HashSet<Integer>();
            Deque<Integer> todo = new ArrayDeque<Integer>(joinRequiredCount.keySet());
            while (!todo.isEmpty()) {
                int a = todo.poll();
                if (!seen.add(a)) continue;
                List<Integer> succ = activitySuccessors.get(a);
                if ((int) lsn.actpretype.get(0, a) == ActivityPrecedenceType.ID_PRE_AND
                        && succ != null && !succ.isEmpty()) {
                    rootInputs.add(a);
                    continue;
                }
                if (succ == null || succ.isEmpty()) continue;
                boolean choose = succ.size() == 1 || orForkProbs.containsKey(a)
                        || (int) lsn.actposttype.get(0, succ.get(0)) == ActivityPrecedenceType.ID_POST_CACHE;
                if (!choose) {
                    for (Integer s : succ) {
                        double w = lsn.graph.get(a, s);
                        if (w != 1.0 && w > 0.0) {
                            choose = true;
                            break;
                        }
                    }
                }
                if (choose) todo.addAll(succ);
            }
            for (Map.Entry<Integer, Integer> jr : joinRequiredCount.entrySet()) {
                int joinIdx = jr.getKey();
                int q = joinQuorumCount(joinIdx, jr.getValue());
                if (q >= jr.getValue()) continue;
                for (Integer in : joinInputs.get(joinIdx)) {
                    if (rootInputs.contains(in)) {
                        throw new RuntimeException("LDES (layered) does not simulate the AND join into '"
                                + lsn.names.get(joinIdx) + "': it declares a quorum of " + q + " of "
                                + jr.getValue() + " inputs, but its input '" + lsn.names.get(in)
                                + "' follows an earlier join without an AND fork in between, so the main"
                                + " line of the invocation could arrive late; a quorum join must be fed by"
                                + " forked branches only.");
                    }
                }
            }
        }

        // Per-invocation key for a join activity: rootRequestId x C + joinIdx. joinIdx
        // (an absolute activity index) is far below C, so the encoding is collision-free.
        private static long joinKey(long rootRequestId, int joinIdx) {
            return rootRequestId * 1000003L + joinIdx;
        }

        /**
         * The transient run over [0, horizon]: see {@link #tranHorizon}. Measures from
         * time 0 (the zero-warmup reset), keeps no CI series, and is stopped by the last
         * sample at the horizon rather than by the event budget; a wall-clock budget still
         * applies and leaves the buckets it did not reach NaN.
         */
        public void simulateTransient(double horizon, int nobs) {
            tranHorizon = horizon;
            tranObs = Math.max(1, nobs);
            warmFrac = 0.0;
            wantCi = false;
            simulate((double) Long.MAX_VALUE);
        }

        /**
         * Write the transient series of this path onto RESULT: result.t, the uniform grid
         * k*T/tranObs (k = 0..tranObs), and QLNt, ULNt, TLNt, [tranObs+1 x nidx] in the
         * element index space of QLN. Row 0 is the empty start state (all zero). Row k is
         * bucket ((k-1)T/n, kT/n]: QLNt the time-average occupancy (thread occupancy at a
         * task, requests in service at an entry, executions at an activity, 0 at a
         * processor, as QLN), TLNt the completion rate, ULNt the busy servers at a
         * processor and the derived sum of X(a)*D(a) at a task, an entry and an activity
         * (raw, as ULN: undivided by the host multiplicity). Replicas are totalled, as in
         * the means. A bucket the run did not reach is NaN.
         */
        public void attachTransient(LNLDESResult result) {
            int n = lsn.nidx;
            int rows = tranObs + 1;
            result.t = new Matrix(rows, 1);
            result.QLNt = new Matrix(rows, n);
            result.ULNt = new Matrix(rows, n);
            result.TLNt = new Matrix(rows, n);
            for (int k = 0; k < rows; k++) {
                result.t.set(k, 0, tranHorizon * k / tranObs);
            }
            double[] dem = new double[n];
            int[] actTask = new int[nacts];
            int[] actEntry = new int[nacts];
            for (int a = 0; a < nacts; a++) {
                int aidx = ashift + a;
                Double d = lsn.hostdem_mean.get(aidx);
                dem[aidx] = (d != null) ? d : 0.0;
                int tidx = (int) lsn.parent.get(0, aidx);
                actTask[a] = (tidx >= 0 && tidx < n) ? tidx : -1;
                actEntry[a] = -1;
                if (actTask[a] >= 0) {
                    List<Integer> taskEntries = lsn.entriesof.get(tidx);
                    if (taskEntries != null && !taskEntries.isEmpty()) {
                        actEntry[a] = findParentEntry(aidx, tidx, taskEntries);
                    }
                }
            }
            double[] rate = new double[n];
            for (int k = 1; k < rows; k++) {
                if (k >= tranT.size()) {
                    for (int i = 0; i < n; i++) {
                        result.QLNt.set(k, i, Double.NaN);
                        result.ULNt.set(k, i, Double.NaN);
                        result.TLNt.set(k, i, Double.NaN);
                    }
                    continue;
                }
                double dt = tranT.get(k) - tranT.get(k - 1);
                if (!(dt > 0)) {
                    continue;
                }
                double[][] s1 = tranSnap.get(k), s0 = tranSnap.get(k - 1);
                for (int i = 0; i < n; i++) {
                    rate[i] = (s1[2][i] - s0[2][i]) / dt;
                }
                double[] derived = new double[n];
                for (int a = 0; a < nacts; a++) {
                    int aidx = ashift + a;
                    double pu = rate[aidx] * dem[aidx];
                    derived[aidx] += pu;
                    if (actTask[a] >= 0) derived[actTask[a]] += pu;
                    if (actEntry[a] >= 0 && actEntry[a] < n) derived[actEntry[a]] += pu;
                }
                for (int i = 0; i < n; i++) {
                    boolean isHost = i >= hshift && i < hshift + nhosts;
                    result.TLNt.set(k, i, rate[i]);
                    result.QLNt.set(k, i, isHost ? 0.0 : (s1[0][i] - s0[0][i]) / dt);
                    result.ULNt.set(k, i, isHost ? (s1[1][i] - s0[1][i]) / dt : derived[i]);
                }
            }
            result.tranReplications = 1;
        }

        /** One read of the transient grid, at k*T/tranObs; the last stops the run. */
        private class TransientSample extends SimEvent {
            private final int k;

            TransientSample(int k) {
                this.k = k;
            }

            @Override
            protected double slotPhase() {
                return 6.0;  // after every other kind due at the same slot boundary
            }

            @Override
            public void actions() {
                tranT.add(ssjSim.time());
                tranSnap.add(cumulativeSnapshot());
                if (k >= tranObs) {
                    ssjSim.stop();
                    return;
                }
                double next = tranHorizon * (k + 1) / tranObs;
                new TransientSample(k + 1).schedule(Math.max(0.0, next - ssjSim.time()));
            }
        }

        public void simulate(double maxEventsParam) {
            maxEvents = (long) maxEventsParam;
            warmupEventThreshold = (long) (maxEvents * warmFrac);
            obsEvery = Math.max(1L, (maxEvents > warmupEventThreshold ? maxEvents - warmupEventThreshold : 0L) / 1000L);
            if (options instanceof jline.solvers.ldes.LDESOptions) {
                maxTimeLimit = ((jline.solvers.ldes.LDESOptions) options).maxTime;
            }
            simStartNanos = System.nanoTime();
            double clockBudget = jline.util.LineTimeout.remaining();
            if (!Double.isInfinite(maxTimeLimit) && maxTimeLimit > 0) {
                clockBudget = Math.min(clockBudget, maxTimeLimit);
            }
            if (!Double.isInfinite(clockBudget) && !Double.isNaN(clockBudget)) {
                hasWarmupDeadline = true;
                warmupDeadlineNanos = simStartNanos + (long) (warmFrac * Math.max(clockBudget, 0.0) * 1e9);
            }
            ssjSim.init();
            // A ZERO WARMUP FRACTION (--tranfilter none, or fixed with --warmupfrac 0)
            // resets before any root starts, so every request from time 0 is measured.
            // A positive fraction whose W rounds to 0 keeps the reset at the first
            // completion, as the 20% rule always did.
            if (warmFrac == 0.0) {
                warmupDone = true;
                warmupEventCount = 0L;
                warmupEndTime = ssjSim.time();
                resetStatistics();
            }
            if (tranHorizon > 0) {
                // Read 0 at the reset (all zero); the first sample is due one bucket on.
                tranT.add(ssjSim.time());
                tranSnap.add(cumulativeSnapshot());
                new TransientSample(1).schedule(tranHorizon / tranObs);
            }
            startRefTasks();
            startOpenArrivals();
            ssjSim.start();
            assertNoAdmissionDeadlock();
            assertMeasuredSpan();
        }

        /**
         * A run its wall-clock budget stopped before any activity completed after the
         * warmup reset has nothing to report: its statistics are all zero, which reads
         * as a converged answer. Raise LINE:numerical:Timeout instead, the error a
         * budget that leaves no valid partial result raises (_kb/17).
         */
        private void assertMeasuredSpan() {
            if (!stoppedByWallClock) {
                return;
            }
            if (!warmupDone || totalEventCount <= warmupEventCount || ssjSim.time() - warmupEndTime <= 0) {
                throw jline.util.LineTimeout.timeoutError("SolverLDES (layered engine): the wall-clock budget "
                        + "ran out after " + totalEventCount + " activity completions, before any were measured "
                        + "past the warmup; no valid partial result exists. Raise the budget (--maxtime / "
                        + "options.timeout).");
            }
        }

        /**
         * A request blocked on an admission constraint holds its task thread, so a
         * constraint can lock the model: the simulation then stops early with requests
         * parked and nothing left to release them. Report it rather than return the
         * statistics of a truncated run, which read as a converged answer.
         */
        private void assertNoAdmissionDeadlock() {
            // A run cut short by its wall-clock budget leaves requests parked
            // legitimately, so it is not evidence of a deadlock.
            // A transient run stops at its horizon with requests parked legitimately too.
            if (!hasAdmissionConstraint || totalEventCount >= maxEvents || stoppedByWallClock
                    || tranHorizon > 0) {
                return;
            }
            for (int h = 0; h < nhosts; h++) {
                for (int m = 0; m < hostRepl[h]; m++) {
                    Deque<HostRequest> blocked = hostAdmission[hslot(h, m)];
                    if (blocked != null && !blocked.isEmpty()) {
                        throw new RuntimeException("the admission constraint on host "
                                + lsn.names.get(hshift + h) + " deadlocked the model: "
                                + blocked.size() + " request(s) are blocked with no event left");
                    }
                }
            }
            for (int t = 0; t < ntasks; t++) {
                for (int m = 0; m < taskRepl[t]; m++) {
                    Deque<LNRequest> blocked = taskAdmission[tslot(t, m)];
                    if (blocked != null && !blocked.isEmpty()) {
                        throw new RuntimeException("the admission constraint on task "
                                + lsn.names.get(tshift + t) + " deadlocked the model: "
                                + blocked.size() + " request(s) are blocked with no event left");
                    }
                }
            }
        }

        /**
         * Seed the first open (Poisson) arrival for every entry that carries an
         * open-arrival-rate (stored as an exponential inter-arrival in lsn.arrival).
         * Open arrivals drive entries with no closed reference-task caller.
         */
        private void startOpenArrivals() {
            if (lsn.arrival == null) return;
            for (int e = 0; e < nentries; e++) {
                int eidx = eshift + e;
                @SuppressWarnings("deprecation")
                Distribution arr = lsn.arrival.get(eidx);
                if (arr != null) {
                    // Each replica of the entry's task receives its own arrival stream:
                    // the declared rate is what one replica sees, exactly as the
                    // declared multiplicity is what one replica holds.
                    int t = (int) lsn.parent.get(0, eidx) - tshift;
                    int nrep = (t >= 0 && t < ntasks) ? taskRepl[t] : 1;
                    for (int m = 0; m < nrep; m++) {
                        new OpenArrival(eidx, m).schedule(sampleArrival(eidx, m));
                    }
                }
            }
        }

        private void startRefTasks() {
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                SchedStrategy sched = lsn.sched.get(tidx);
                if (sched == SchedStrategy.REF) {
                    List<Integer> entries = lsn.entriesof.get(tidx);
                    if (entries != null && !entries.isEmpty()) {
                        int entryIdx = entries.get(0);
                        int mult = taskMultiplicity[t];
                        // A replicated reference task is r separate populations of
                        // mult customers, not one population of r*mult.
                        for (int m = 0; m < taskRepl[t]; m++) {
                            for (int i = 0; i < mult; i++) {
                                double thinkTime = sampleThinkTime(tidx, m);
                                new RefTaskThinkComplete(tidx, entryIdx, m).schedule(thinkTime);
                            }
                        }
                    }
                }
            }
        }

        /**
         * Sampler key: the index spaces of the four process kinds overlap, and a
         * replica draws from a stream of its own -- two replicas of a task driven by
         * a MAP or a Replayer must not share one modulating phase or one trace
         * cursor, which would correlate what the model declares as independent
         * copies. Replica 0 keeps the key it had before replication existed.
         */
        private long processKey(int kind, int idx, int rep) {
            return ((((long) rep * lsn.nidx) + idx) << 3) | kind;
        }

        private double sampleHostDemand(int aidx, int rep) {
            return sampleProcess(processKey(PROC_HOSTDEM, aidx, rep), lsn.hostdem.get(aidx),
                    lsn.hostdem_type.get(aidx), lsn.hostdem_proc.get(aidx));
        }

        private double sampleThinkTime(int tidx, int rep) {
            return lnSnap(sampleProcess(processKey(PROC_THINK, tidx, rep), lsn.think.get(tidx),
                    lsn.think_type.get(tidx), lsn.think_proc.get(tidx)), "think time");
        }

        private double sampleActivityThink(int aidx, int rep) {
            if (lsn.actthink == null) return 0.0;
            return lnSnap(sampleProcess(processKey(PROC_ACTTHINK, aidx, rep), lsn.actthink.get(aidx),
                    (lsn.actthink_type != null) ? lsn.actthink_type.get(aidx) : null,
                    (lsn.actthink_proc != null) ? lsn.actthink_proc.get(aidx) : null),
                    "activity think time");
        }

        private double sampleArrival(int eidx, int rep) {
            return lnSnap(sampleProcess(processKey(PROC_ARRIVAL, eidx, rep), lsn.arrival.get(eidx),
                    (lsn.arrival_type != null) ? lsn.arrival_type.get(eidx) : null,
                    (lsn.arrival_proc != null) ? lsn.arrival_proc.get(eidx) : null),
                    "interarrival time");
        }

        /** Cold-start time a powered-down thread of task TIDX pays before it serves. */
        private double sampleSetup(int tidx, int rep) {
            if (lsn.setuptime == null) return 0.0;
            return lnSnap(sampleProcess(processKey(PROC_SETUP, tidx, rep), lsn.setuptime.get(tidx),
                    (lsn.setuptime_type != null) ? lsn.setuptime_type.get(tidx) : null,
                    (lsn.setuptime_proc != null) ? lsn.setuptime_proc.get(tidx) : null),
                    "setup time");
        }

        /** Idle time a thread of task TIDX waits before powering down. */
        private double sampleDelayoff(int tidx, int rep) {
            if (lsn.delayofftime == null) return 0.0;
            return lnSnap(sampleProcess(processKey(PROC_DELAYOFF, tidx, rep), lsn.delayofftime.get(tidx),
                    (lsn.delayofftime_type != null) ? lsn.delayofftime_type.get(tidx) : null,
                    (lsn.delayofftime_proc != null) ? lsn.delayofftime_proc.get(tidx) : null),
                    "delay-off time");
        }

        /**
         * Draws one sample of a layered process, carrying whatever state the
         * process needs between samples.
         *
         * <p>MAP, MMPP2 and RAP are not renewal processes: their successive
         * intervals are correlated through a modulating phase (a CTMC state for a
         * MAP, a conditional vector for a RAP), so each of them keeps a sampler
         * that survives the call. ME is renewal but its inversion table is built
         * once. A Replayer has no sampling rule at all, only a trace, so it is
         * replayed in order and wraps around. Everything else is a renewal
         * distribution whose marginal sampler is exact.</p>
         */
        private double sampleProcess(long key, Distribution dist, ProcessType type, MatrixCell proc) {
            if (dist == null || dist.isImmediate()) {
                return 0.0;
            }
            boolean hasProc = (proc != null && proc.size() >= 2);
            if (hasProc && (type == ProcessType.MAP || type == ProcessType.MMPP2)) {
                Map_sample.MapSampler s = mapSamplers.get(key);
                if (s == null) {
                    s = new Map_sample.MapSampler(proc.get(0), proc.get(1));
                    mapSamplers.put(key, s);
                }
                return Math.max(0.0, s.next(random));
            }
            if (hasProc && type == ProcessType.RAP) {
                Rap_sample.RapSampler s = rapSamplers.get(key);
                if (s == null) {
                    s = new Rap_sample.RapSampler(proc.get(0), proc.get(1));
                    rapSamplers.put(key, s);
                }
                return Math.max(0.0, s.next(random));
            }
            if (hasProc && type == ProcessType.ME) {
                Me_sample.MeSampler s = meSamplers.get(key);
                if (s == null) {
                    Matrix alpha = Me_sample.me_alpha(proc);
                    if (alpha == null) {
                        throw new RuntimeException("LDES: an ME layered process has a D1 that is not "
                                + "the rank-one matrix (-A*e)*alpha implied by an ME representation, "
                                + "so its initial vector cannot be recovered. Declare it as a RAP if "
                                + "it is a general rational process.");
                    }
                    s = new Me_sample.MeSampler(alpha, proc.get(0));
                    meSamplers.put(key, s);
                }
                return Math.max(0.0, s.next(random));
            }
            if (dist instanceof Replayer) {
                double[] data = ((Replayer) dist).getData();
                if (data == null || data.length == 0) {
                    return 0.0;
                }
                Integer cursor = traceCursors.get(key);
                int at = (cursor == null) ? 0 : cursor.intValue();
                traceCursors.put(key, Integer.valueOf((at + 1) % data.length));
                return Math.max(0.0, data[at]);
            }
            double[] samples = dist.sample(1, random);
            return (samples != null && samples.length > 0) ? Math.max(0.0, samples[0]) : 0.0;
        }

        private void updateHostStats(int hostIdx, int hrep) {
            int h = hostIdx - hshift;
            if (h < 0 || h >= nhosts) return;
            int hs = hslot(h, clampIndex(hrep, hostRepl[h]));
            double now = ssjSim.time();
            double elapsed = now - lastHostUpdateTime[hs];
            if (elapsed > 0 && warmupDone) {
                SchedStrategy strategy = hostSchedStrategy[h];
                // A pooled PS host has already been charged in advancePSService,
                // at the exact per-job rates and over the interval they held.
                // Counting jobs here would both double-charge it and overstate
                // it: four jobs that between them reach only two servers keep
                // two busy, not three.
                if (!hasHostPools(h)) {
                    int busyServers = isINFScheduling(strategy)
                            ? hostBusy[hs] : Math.min(hostBusy[hs], hostServers[h]);
                    hostBusyTime[hs] += (double) busyServers * elapsed;
                }
            }
            lastHostUpdateTime[hs] = now;
        }

        private void updateTaskStats(int taskIdx, int trep) {
            int t = taskIdx - tshift;
            if (t < 0 || t >= ntasks) return;
            int ts = tslot(t, clampIndex(trep, taskRepl[t]));
            double now = ssjSim.time();
            double elapsed = now - lastTaskUpdateTime[ts];
            if (elapsed > 0 && warmupDone) {
                taskUtilTime[ts] += (double) taskBusy[ts] * elapsed;
            }
            lastTaskUpdateTime[ts] = now;
        }

        /**
         * Charge the time REQUEST held a thread of its task to the class it belongs
         * to, and mark it as holding none.
         *
         * <p>Only the part of the hold that falls inside the measurement window
         * counts, which is what the busy-thread integrator behind taskUtilTime does
         * too: a request straddling the end of warmup contributes from that instant
         * on, not from when it arrived. Summed over the classes of a task, these
         * are the B(t,k) of the thread-pool Little's law
         * X(t)*(Z(t)+z(t)) + sum_k B(t,k) = N(t).</p>
         */
        private void releaseThreadHold(LNRequest request) {
            double start = request.threadHoldStart;
            request.threadHoldStart = -1.0;
            if (!warmupDone || start < 0) return;
            double from = Math.max(start, warmupEndTime);
            double held = ssjSim.time() - from;
            if (held <= 0) return;
            if (request.callIdx >= 0 && request.callIdx < ncalls) {
                callBusyTime[request.callIdx] += held;
                return;
            }
            int e = request.entryIdx - eshift;
            if (e >= 0 && e < nentries) {
                entryClassBusyTime[e] += held;
            }
        }

        /**
         * Charge the part of an unfinished hold that has already elapsed, without
         * ending it. Called once when the run stops, so that the requests still in
         * service are counted exactly as the busy-thread integrator counts them and
         * the per-class occupancies of a task still add up to its own.
         */
        private void flushThreadHold(LNRequest request) {
            double start = request.threadHoldStart;
            if (!warmupDone || start < 0) return;
            double from = Math.max(start, warmupEndTime);
            double held = ssjSim.time() - from;
            if (held <= 0) return;
            request.threadHoldStart = ssjSim.time();
            if (request.callIdx >= 0 && request.callIdx < ncalls) {
                callBusyTime[request.callIdx] += held;
                return;
            }
            int e = request.entryIdx - eshift;
            if (e >= 0 && e < nentries) {
                entryClassBusyTime[e] += held;
            }
        }

        /** Register one dispatch of call CIDX at the caller. */
        private void countCallDispatch(LNRequest callerRequest, int cidx) {
            if (!callerRequest.preWarmup && cidx >= 0 && cidx < ncalls) {
                callDispatches[cidx] += 1.0;
            }
        }

        private void updateActivityStats(int activityIdx) {
            int a = activityIdx - ashift;
            if (a < 0 || a >= nacts) return;
            double now = ssjSim.time();
            double elapsed = now - lastActivityUpdateTime[a];
            if (elapsed > 0 && warmupDone) {
                activityBusyTime[a] += (double) activityBusy[a] * elapsed;
            }
            lastActivityUpdateTime[a] = now;
        }

        /** Queue-length integrator of one host replica, addressed by its slot. */
        private void updateHostQueueLengthStats(int hs) {
            if (hs < 0 || hs >= nhostSlots) return;
            double now = ssjSim.time();
            double elapsed = now - lastHostQueueUpdateTime[hs];
            if (elapsed > 0 && warmupDone) {
                hostQueueLengthTime[hs] += (double) hostQueueLength[hs] * elapsed;
            }
            lastHostQueueUpdateTime[hs] = now;
        }

        private void checkEventCountStop() {
            if (!warmupDone && (totalEventCount >= warmupEventThreshold
                    || (hasWarmupDeadline && System.nanoTime() - warmupDeadlineNanos >= 0))) {
                warmupDone = true;
                warmupEventCount = totalEventCount;
                warmupEndTime = ssjSim.time();
                resetStatistics();
            } else if (wantCi && warmupDone && totalEventCount > warmupEventCount
                    && (totalEventCount - warmupEventCount) % obsEvery == 0) {
                observe();
            }
            if (totalEventCount >= maxEvents) {
                ssjSim.stop();
                return;
            }
            // Wall-clock budgets, stopping with the statistics gathered so far: the
            // caller's LDESOptions.maxTime (CLI --maxtime), read every event, and
            // the solve-wide options.timeout armed by SolverLDES.runAnalyzer, read
            // every 256 events. --maxtime reached this engine only from 2026-11-14.
            if (totalEventCount > 1) {
                boolean overMaxTime = !Double.isInfinite(maxTimeLimit) && maxTimeLimit > 0
                        && (System.nanoTime() - simStartNanos) / 1e9 > maxTimeLimit;
                if (overMaxTime || jline.util.LineTimeout.exceeded(256)) {
                    stoppedByWallClock = true;
                    ssjSim.stop();
                }
            }
        }

        private void resetStatistics() {
            for (int hs = 0; hs < nhostSlots; hs++) {
                hostBusyTime[hs] = 0.0;
                hostCompletions[hs] = 0;
                lastHostUpdateTime[hs] = ssjSim.time();
                hostQueueLengthTime[hs] = 0.0;
                lastHostQueueUpdateTime[hs] = ssjSim.time();
            }
            for (int ts = 0; ts < ntaskSlots; ts++) {
                taskUtilTime[ts] = 0.0;
                taskCompletions[ts] = 0.0;
                lastTaskUpdateTime[ts] = ssjSim.time();
            }
            for (int e = 0; e < nentries; e++) {
                entryThroughput[e] = 0.0;
                entryResidenceTime[e] = 0.0;
                entryResponseTimeTally[e].init();
                entryRespTimeSamples[e].clear();
                entryClassBusyTime[e] = 0.0;
            }
            for (int c = 0; c < ncalls; c++) {
                callBusyTime[c] = 0.0;
                callDispatches[c] = 0.0;
            }
            for (int a = 0; a < nacts; a++) {
                activityThroughput[a] = 0.0;
                activityServiceTimeTally[a].init();
                activityBusyTime[a] = 0.0;
                lastActivityUpdateTime[a] = ssjSim.time();
                activityHostResidenceTime[a] = 0.0;
            }
            activityStartTimes.clear();
            // Cache read/hit/miss/delayed-hit counters (in-flight state is left intact).
            if (cacheStateByTask != null) {
                for (LNCacheState cs : cacheStateByTask) {
                    if (cs == null) continue;
                    cs.totalReads = 0;
                    cs.totalHits = 0;
                    cs.totalMisses = 0;
                    cs.totalDelayedHits = 0;
                }
            }
            // The observation series restarts with the statistics: the reset is
            // observation 0, so the intervals read the measured window only.
            if (wantCi) {
                obsT.clear();
                obsQ.clear();
                obsU.clear();
                obsC.clear();
                observe();
            }
        }

        /**
         * Record one observation of the series behind the confidence intervals: the
         * instant, and per element (lsn index space) the CUMULATIVE occupancy integral,
         * busy integral and completion count since the reset. An integral still open is
         * read with its running piece added (cur * (now - last)) WITHOUT closing it, and
         * an entry's in-flight requests are read as getLNLDESResult reads them, so the
         * means are accumulated exactly as without the series.
         */
        private void observe() {
            double[][] snap = cumulativeSnapshot();
            obsT.add(ssjSim.time());
            obsQ.add(snap[0]);
            obsU.add(snap[1]);
            obsC.add(snap[2]);
        }

        /**
         * The cumulative measures behind {@link #observe} and the transient series, read
         * NOW without closing any integral: per element (lsn index space) the occupancy
         * integral, the busy integral and the completion count since the reset, as
         * {q, u, c}. Hosts carry u (busy servers, the open piece priced as its integrator
         * will price it) and c; tasks q (= u, the thread occupancy) and c; entries q
         * (in-flight requests included, as getLNLDESResult reads them) and c; activities
         * q and c.
         */
        private double[][] cumulativeSnapshot() {
            int n = lsn.nidx;
            double now = ssjSim.time();
            double[] q = new double[n];
            double[] u = new double[n];
            double[] c = new double[n];
            for (int h = 0; h < nhosts; h++) {
                int hidx = hshift + h;
                for (int m = 0; m < hostRepl[h]; m++) {
                    int hs = hslot(h, m);
                    u[hidx] += hostBusyTime[hs] + hostOpenBusy(h, hs, now);
                    c[hidx] += hostCompletions[hs];
                }
            }
            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                for (int m = 0; m < taskRepl[t]; m++) {
                    int ts = tslot(t, m);
                    double dt = now - lastTaskUpdateTime[ts];
                    double occ = taskUtilTime[ts] + ((dt > 0) ? (double) taskBusy[ts] * dt : 0.0);
                    q[tidx] += occ;
                    u[tidx] += occ;
                    c[tidx] += taskCompletions[ts];
                }
            }
            for (int e = 0; e < nentries; e++) {
                q[eshift + e] = entryResidenceTime[e];
                c[eshift + e] = entryThroughput[e];
            }
            for (LNRequest inFlight : activeRequests.values()) {
                if (inFlight.rootRequest != null || inFlight.threadHoldStart < 0) continue;
                int e = inFlight.entryIdx - eshift;
                if (e >= 0 && e < nentries) {
                    q[eshift + e] += now - Math.max(inFlight.serviceStartTime, warmupEndTime);
                }
            }
            for (int a = 0; a < nacts; a++) {
                double dt = now - lastActivityUpdateTime[a];
                q[ashift + a] = activityBusyTime[a] + ((dt > 0) ? (double) activityBusy[a] * dt : 0.0);
                c[ashift + a] = activityThroughput[a];
            }
            return new double[][]{q, u, c};
        }

        /**
         * Busy-server time of host slot HS accrued since its integrator last moved,
         * priced as the integrator will price it: the pooled rates since the jobs were
         * last advanced (advancePSService), else the busy servers since the last update
         * (updateHostStats).
         */
        private double hostOpenBusy(int h, int hs, double now) {
            if (hasHostPools(h)) {
                List<PSJob> jobs = hostPSJobs[hs];
                if (jobs.isEmpty()) {
                    return 0.0;
                }
                double[] rates = oiHostJobRates(h, hs);
                double delivered = 0.0;
                double from = now;
                for (int i = 0; i < jobs.size(); i++) {
                    delivered += rates[i];
                    if (jobs.get(i).lastUpdateTime < from) {
                        from = jobs.get(i).lastUpdateTime;
                    }
                }
                return delivered * (now - from);
            }
            double dt = now - lastHostUpdateTime[hs];
            if (!(dt > 0)) {
                return 0.0;
            }
            int busyServers = isINFScheduling(hostSchedStrategy[h])
                    ? hostBusy[hs] : Math.min(hostBusy[hs], hostServers[h]);
            return (double) busyServers * dt;
        }

        /**
         * The confidence half-widths of one path, the native layered engine's rules over
         * the observation series. Interval j gives QLN_j = dq/dt (the thread occupancy at a
         * task), TLN_j = dc/dt and ULN_j = du/dt at a processor (busy servers, the raw
         * convention of this engine's ULN); at a task, an entry and an activity ULN_j is the
         * derived law sum_a TLN_j(a) * D(a), as the mean is derived. A series of at least
         * max(ciminobs, 2) intervals is batched by cimethod with batch size
         * max(ciminbatch, floor(sqrt(n))): half-width t_df * stderr. RLN is the iid interval
         * t_{n-1} * sd / sqrt(n) over its tally above 30 observations. QLNCI is 0 at a
         * processor and RLNCI 0 at a task, where the means are 0. Null when no interval
         * was observed.
         */
        private void fillConfidenceIntervals(LNLDESResult result) {
            if (!wantCi || obsT.size() < 2) {
                return;
            }
            int n = lsn.nidx;
            double[] dem = new double[n];
            int[] actTask = new int[nacts];
            int[] actEntry = new int[nacts];
            for (int a = 0; a < nacts; a++) {
                int aidx = ashift + a;
                Double d = lsn.hostdem_mean.get(aidx);
                dem[aidx] = (d != null) ? d : 0.0;
                int tidx = (int) lsn.parent.get(0, aidx);
                actTask[a] = (tidx >= 0 && tidx < n) ? tidx : -1;
                actEntry[a] = -1;
                if (actTask[a] >= 0) {
                    List<Integer> taskEntries = lsn.entriesof.get(tidx);
                    if (taskEntries != null && !taskEntries.isEmpty()) {
                        actEntry[a] = findParentEntry(aidx, tidx, taskEntries);
                    }
                }
            }
            List<List<Double>> sq = new ArrayList<List<Double>>();
            List<List<Double>> su = new ArrayList<List<Double>>();
            List<List<Double>> st = new ArrayList<List<Double>>();
            for (int k = 0; k < n; k++) {
                sq.add(new ArrayList<Double>());
                su.add(new ArrayList<Double>());
                st.add(new ArrayList<Double>());
            }
            double[] rate = new double[n];
            for (int j = 1; j < obsT.size(); j++) {
                double dt = obsT.get(j) - obsT.get(j - 1);
                if (!(dt > 0)) continue;
                double[] c1 = obsC.get(j), c0 = obsC.get(j - 1);
                double[] q1 = obsQ.get(j), q0 = obsQ.get(j - 1);
                double[] u1 = obsU.get(j), u0 = obsU.get(j - 1);
                for (int k = 0; k < n; k++) {
                    rate[k] = (c1[k] - c0[k]) / dt;
                }
                double[] derived = new double[n];
                for (int a = 0; a < nacts; a++) {
                    int aidx = ashift + a;
                    double pu = rate[aidx] * dem[aidx];
                    derived[aidx] += pu;
                    if (actTask[a] >= 0) derived[actTask[a]] += pu;
                    if (actEntry[a] >= 0 && actEntry[a] < n) derived[actEntry[a]] += pu;
                }
                for (int k = 0; k < n; k++) {
                    st.get(k).add(rate[k]);
                    sq.get(k).add((q1[k] - q0[k]) / dt);
                    boolean isHost = k >= hshift && k < hshift + nhosts;
                    su.get(k).add(isHost ? (u1[k] - u0[k]) / dt : derived[k]);
                }
            }
            result.QLNCI = new Matrix(1, n);
            result.ULNCI = new Matrix(1, n);
            result.RLNCI = new Matrix(1, n);
            result.TLNCI = new Matrix(1, n);
            for (int k = 0; k < n; k++) {
                boolean isHost = k >= hshift && k < hshift + nhosts;
                result.QLNCI.set(0, k, isHost ? 0.0 : halfWidth(sq.get(k)));
                result.ULNCI.set(0, k, halfWidth(su.get(k)));
                result.TLNCI.set(0, k, halfWidth(st.get(k)));
            }
            for (int e = 0; e < nentries; e++) {
                result.RLNCI.set(0, eshift + e, tallyHalfWidth(entryResponseTimeTally[e]));
            }
            for (int a = 0; a < nacts; a++) {
                result.RLNCI.set(0, ashift + a, tallyHalfWidth(activityServiceTimeTally[a]));
            }
        }

        /** Batch-means half-width of one interval series, 0 below the minimum length. */
        private double halfWidth(List<Double> x) {
            if (x.size() < Math.max(ciMinObs, 2)) {
                return 0.0;
            }
            int b = Math.max(ciMinBatch, (int) Math.sqrt((double) x.size()));
            double[] s;
            if ("bm".equals(ciMethod)) {
                s = bmStatistics(x, b);
            } else if ("spectral".equals(ciMethod)) {
                s = spectralStatistics(x, b, ciSpectralFrac);
            } else {
                s = obmStatistics(x, b, ciObmOverlap);
            }
            return (s != null) ? Solver_ssj.getTCriticalValue(ciLevel, (int) s[2]) * s[1] : 0.0;
        }

        /** The iid t interval of a tally's mean, above 30 observations; else 0. */
        private double tallyHalfWidth(Tally tally) {
            int nobs = tally.numberObs();
            if (nobs <= 30) {
                return 0.0;
            }
            double var = tally.variance();
            if (!(var > 0)) {
                return 0.0;
            }
            return Solver_ssj.getTCriticalValue(ciLevel, nobs - 1) * Math.sqrt(var / nobs);
        }

        /** Non-overlapping batch means: {grand mean, standard error, df}, or null. */
        private static double[] bmStatistics(List<Double> obs, int batchSize) {
            int n = obs.size();
            int nb = (batchSize > 0) ? n / batchSize : 0;
            if (nb < 2) return null;
            double[] means = new double[nb];
            for (int i = 0; i < nb; i++) {
                double sum = 0.0;
                for (int j = 0; j < batchSize; j++) sum += obs.get(i * batchSize + j);
                means[i] = sum / batchSize;
            }
            double grand = 0.0;
            for (int i = 0; i < nb; i++) grand += means[i];
            grand /= nb;
            double ss = 0.0;
            for (int i = 0; i < nb; i++) {
                double d = means[i] - grand;
                ss += d * d;
            }
            return new double[]{grand, Math.sqrt((ss / (nb - 1)) / nb), nb - 1};
        }

        /** Overlapping batch means at the given overlap: {grand mean, standard error, df}, or null. */
        private static double[] obmStatistics(List<Double> obs, int batchSize, double overlap) {
            int n = obs.size();
            if (batchSize <= 0 || n < batchSize * 2) return null;
            int step = (int) (batchSize * (1.0 - overlap));
            if (step < 1) step = 1;
            int nb = (n - batchSize) / step + 1;
            if (nb < 2) return null;
            double[] means = new double[nb];
            for (int i = 0; i < nb; i++) {
                int start = i * step;
                double sum = 0.0;
                for (int j = 0; j < batchSize; j++) {
                    if (start + j < n) sum += obs.get(start + j);
                }
                means[i] = sum / batchSize;
            }
            double grand = 0.0;
            for (int i = 0; i < nb; i++) grand += means[i];
            grand /= nb;
            double ss = 0.0;
            for (int i = 0; i < nb; i++) {
                double d = means[i] - grand;
                ss += d * d;
            }
            double adj = (overlap <= 0.0) ? 1.0
                    : (overlap >= 0.5) ? 4.0 / 3.0 : 1.0 + (overlap / 0.5) * (4.0 / 3.0 - 1.0);
            int df = (int) ((nb - 1) / adj);
            if (df < 1) df = 1;
            return new double[]{grand, Math.sqrt((adj * ss / (nb - 1)) / nb), df};
        }

        /**
         * Heidelberger-Welch spectral estimate, {grand mean, standard error, df}: the
         * log-periodogram of the batch means over the lowest frequencies fitted by a
         * quadratic and extrapolated to zero; plain batch means whenever the fit cannot
         * be trusted. Transcribes ldes_stats.h spectral_statistics.
         */
        private static double[] spectralStatistics(List<Double> obs, int batchSize, double lowFreqFrac) {
            int n = obs.size();
            int m = (batchSize > 0) ? n / batchSize : 0;
            if (m < 4) return bmStatistics(obs, batchSize);
            double[] means = new double[m];
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
                for (int j = 0; j < batchSize; j++) sum += obs.get(i * batchSize + j);
                means[i] = sum / batchSize;
            }
            double grand = 0.0;
            for (int i = 0; i < m; i++) grand += means[i];
            grand /= m;
            int nf = m / 2;
            if (nf < 2) return bmStatistics(obs, batchSize);
            double[] per = new double[nf];
            for (int k = 1; k <= nf; k++) {
                double re = 0.0, im = 0.0;
                double f = 2.0 * Math.PI * k / m;
                for (int t = 0; t < m; t++) {
                    double cen = means[t] - grand;
                    re += cen * Math.cos(f * t);
                    im += cen * Math.sin(f * t);
                }
                per[k - 1] = (re * re + im * im) / m;
            }
            int npts = (int) (nf * lowFreqFrac);
            if (npts < 3) npts = 3;
            if (npts > nf) return bmStatistics(obs, batchSize);
            for (int k = 0; k < npts; k++) {
                if (!(per[k] > 0.0)) return bmStatistics(obs, batchSize);
            }
            double[][] A = new double[3][4];
            for (int k = 0; k < npts; k++) {
                double f = 2.0 * Math.PI * (k + 1) / m;
                double[] x = {1.0, f, f * f};
                double y = Math.log(per[k]);
                for (int r = 0; r < 3; r++) {
                    for (int cc = 0; cc < 3; cc++) A[r][cc] += x[r] * x[cc];
                    A[r][3] += x[r] * y;
                }
            }
            for (int i = 0; i < 3; i++) {
                int piv = i;
                for (int r = i + 1; r < 3; r++) {
                    if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r;
                }
                if (!(Math.abs(A[piv][i]) > 1e-300)) return bmStatistics(obs, batchSize);
                if (piv != i) {
                    double[] tmp = A[i];
                    A[i] = A[piv];
                    A[piv] = tmp;
                }
                for (int r = 0; r < 3; r++) {
                    if (r == i) continue;
                    double fct = A[r][i] / A[i][i];
                    for (int cc = i; cc < 4; cc++) A[r][cc] -= fct * A[i][cc];
                }
            }
            double s0 = Math.exp(A[0][3] / A[0][0]);
            if (!(s0 > 0.0) || Double.isInfinite(s0) || Double.isNaN(s0)) return bmStatistics(obs, batchSize);
            int df = npts - 3;
            if (df < 1) df = 1;
            return new double[]{grand, Math.sqrt(2.0 * Math.PI * s0 / m), df};
        }

        private LNRequest createRequest(int entryIdx, CallType callType, long callerRequestId,
                                        int callerTaskIdx, double callMean) {
            long requestId = nextRequestId++;
            LNRequest request = new LNRequest(
                    requestId, entryIdx, callType, ssjSim.time(), ssjSim.time(),
                    callerRequestId, callerTaskIdx, -1, -1
            );
            // A new root counts once warmup is over; a call, forward or asynchronous request
            // then inherits its sender's cohort at the call site.
            request.preWarmup = !warmupDone;
            activeRequests.put(requestId, request);
            return request;
        }

        private LNRequest createRequest(int entryIdx, CallType callType, long callerRequestId, int callerTaskIdx) {
            return createRequest(entryIdx, callType, callerRequestId, callerTaskIdx, 1.0);
        }

        private void arriveAtTask(int tidx, LNRequest request) {
            int t = tidx - tshift;
            if (t < 0 || t >= ntasks) return;
            // The replica was picked when the call was issued; hold it to the range
            // the task actually declares.
            request.taskReplica = clampIndex(request.taskReplica, taskRepl[t]);
            int ts = tslot(t, request.taskReplica);

            if (taskLinconA[t] != null) {
                int col = taskColumnOf(t, request.entryIdx);
                if (col >= 0) {
                    request.linconCol = col;
                    if (!admits(taskLinconA[t], taskLinconB[t], taskLinconOcc[ts], col)) {
                        // Blocked before the task: it holds neither a thread nor a queue
                        // slot, so it is counted at no station while it waits.
                        request.taskArrivalTime = ssjSim.time();
                        taskAdmission[ts].addLast(request);
                        return;
                    }
                    taskLinconOcc[ts][col]++;
                }
            }
            enterTask(tidx, t, request);
        }

        private void enterTask(int tidx, int t, LNRequest request) {
            int ts = tslot(t, request.taskReplica);
            updateTaskStats(tidx, request.taskReplica);
            taskQueueLength[ts]++;
            request.taskArrivalTime = ssjSim.time();

            SchedStrategy strategy = taskSchedStrategy[t];
            int mult = taskMultiplicity[t];

            if (isINFScheduling(strategy)) {
                taskBusy[ts]++;
                startRequestProcessing(tidx, request);
                return;
            }

            if (taskHasSetup[t]) {
                admitWithSetup(tidx, t, ts, mult, request);
                return;
            }

            if (tpooled[t]) {
                // Dedicated seize: the lowest-numbered idle thread of a compatible pool,
                // else wait FCFS for one (no SIRO key: the thread queue is FCFS).
                boolean[] busy = tpoolThreadBusy[ts];
                for (int j = 0; j < mult; j++) {
                    if (!busy[j] && threadCompatible(t, j, request.entryIdx)) {
                        busy[j] = true;
                        request.taskThreadId = j;
                        taskBusy[ts]++;
                        startRequestProcessing(tidx, request);
                        return;
                    }
                }
                tpoolWait[ts].addLast(request);
                return;
            }

            if (taskBusy[ts] < mult) {
                taskBusy[ts]++;
                startRequestProcessing(tidx, request);
            } else {
                request.siroKey = random.nextDouble();
                taskQueues[ts].add(request);
            }
        }

        /**
         * Admit a request to a task whose threads power down when idle.
         *
         * <p>An ACTIVE idle thread serves at once. A thread still counting down its
         * delay-off is caught before it powers off: the timer is cancelled and it
         * serves at once too, paying nothing, because it never actually went down.
         * Only a thread already OFF costs a setup, and then the request waits in the
         * task queue until {@link TaskSetupComplete} hands the thread back.</p>
         */
        private void admitWithSetup(int tidx, int t, int ts, int mult, LNRequest request) {
            int[] state = taskThreadState[ts];
            boolean[] busy = taskThreadBusy[ts];

            for (int j = 0; j < mult; j++) {
                if (!busy[j] && state[j] == THREAD_ACTIVE) {
                    holdThread(tidx, ts, j, request);
                    return;
                }
            }
            for (int j = 0; j < mult; j++) {
                if (!busy[j] && state[j] == THREAD_DELAYOFF) {
                    cancelDelayoff(ts, j);
                    holdThread(tidx, ts, j, request);
                    return;
                }
            }
            request.siroKey = random.nextDouble();
            // a thread is free but down or powering up: this wait is a cold start, not contention
            request.coldWait = taskBusy[ts] < mult;
            taskQueues[ts].add(request);
            for (int j = 0; j < mult; j++) {
                if (!busy[j] && state[j] == THREAD_OFF) {
                    startSetup(t, ts, j);
                    return;
                }
            }
        }

        /** Bind THREAD of task slot TS to REQUEST and begin its entry. */
        private void holdThread(int tidx, int ts, int thread, LNRequest request) {
            holdThread(tidx, ts, thread, request, ssjSim.time());
        }

        /** As above, dating the request's service from SERVICESTARTAT. */
        private void holdThread(int tidx, int ts, int thread, LNRequest request, double serviceStartAt) {
            taskThreadBusy[ts][thread] = true;
            request.taskThreadId = thread;
            taskBusy[ts]++;
            startRequestProcessing(tidx, request, serviceStartAt);
        }

        /** Power THREAD up: it is OFF, so it pays one setup before it can serve. */
        private void startSetup(int t, int ts, int thread) {
            int tidx = tshift + t;
            taskThreadState[ts][thread] = THREAD_SETUP;
            taskSetupStart[ts][thread] = ssjSim.time();
            double su = sampleSetup(tidx, tslotReplica(t, ts));
            new TaskSetupComplete(t, ts, thread).schedule(Math.max(0.0, su));
        }

        /** Start THREAD's idle countdown; when it expires the thread is OFF. */
        private void startDelayoff(int t, int ts, int thread) {
            int tidx = tshift + t;
            taskThreadState[ts][thread] = THREAD_DELAYOFF;
            double doff = sampleDelayoff(tidx, tslotReplica(t, ts));
            TaskDelayoffComplete ev = new TaskDelayoffComplete(ts, thread);
            taskPendingDelayoff[ts][thread] = ev;
            ev.schedule(Math.max(0.0, doff));
        }

        /** Catch THREAD before it powers off: it returns to ACTIVE having paid nothing. */
        private void cancelDelayoff(int ts, int thread) {
            Event ev = taskPendingDelayoff[ts][thread];
            if (ev != null) {
                ev.cancel();
                taskPendingDelayoff[ts][thread] = null;
            }
            taskThreadState[ts][thread] = THREAD_ACTIVE;
        }

        /** Replica index of task T from its slot, the inverse of tslot. */
        private int tslotReplica(int t, int ts) {
            return ts - taskSlot0[t];
        }

        private void startRequestProcessing(int tidx, LNRequest request) {
            startRequestProcessing(tidx, request, ssjSim.time());
        }

        /**
         * Begin REQUEST's entry on a thread it now holds, dating its service from
         * SERVICESTARTAT.
         *
         * <p>That is the current time in every ordinary case: entry response time is
         * measured from the moment a thread is held, and time queued behind other
         * requests is the caller's waiting time, not the entry's service. A cold
         * start is the exception. The setup is not contention -- the request itself
         * caused it and no one else is being served meanwhile -- so it is charged to
         * the request that waited through it, by dating service from when the setup
         * began.</p>
         */
        private void startRequestProcessing(int tidx, LNRequest request, double serviceStartAt) {
            request.threadHoldStart = ssjSim.time();
            request.serviceStartTime = serviceStartAt;
            int entryIdx = request.entryIdx;
            Integer boundActivityIdx = entryBoundActivity.get(entryIdx);
            if (boundActivityIdx != null && boundActivityIdx >= 0) {
                request.currentActivityIdx = boundActivityIdx;
                startActivityExecution(request, boundActivityIdx);
            } else {
                completeRequest(request);
            }
        }

        private void startActivityExecution(LNRequest request, int aidx) {
            request.currentActivityIdx = aidx;

            int a = aidx - ashift;
            if (a >= 0 && a < nacts) {
                updateActivityStats(aidx);
                activityBusy[a]++;
                activityStartTimes.put(new Pair<Long, Integer>(request.requestId, aidx), ssjSim.time());
            }

            int tidx = (int) lsn.parent.get(0, aidx);
            int hidx = (int) lsn.parent.get(0, tidx);

            // A thread of a pooled task runs at its pool's rate; in slotted mode the
            // divided demand is what must land on the lattice.
            double hostDemand = lnSnap(tpoolDiv(request, sampleHostDemand(aidx, request.taskReplica)),
                    "host demand");

            if (hostDemand > 0) {
                queueForHost(hidx, request, aidx, hostDemand);
            } else {
                // An execution that asks the processor for nothing adds no host
                // time, so there is nothing to charge: the accumulator is a TIME
                // total, not a per-visit average, and a zero-length visit moves
                // neither term of it.
                proceedAfterHost(request, aidx);
            }
        }

        /**
         * Charge one execution's time at the host processor to its activity.
         *
         * @param aidx      absolute activity index
         * @param residence seconds from asking the processor to leaving it
         */
        private void recordHostResidence(LNRequest request, int aidx, double residence) {
            if (request.preWarmup) return;
            int a = aidx - ashift;
            if (a < 0 || a >= nacts) return;
            activityHostResidenceTime[a] += residence;
        }

        /**
         * Apply the activity think-time (a pure off-processor delay, distinct from
         * the host demand) before the activity's calls/completion, then proceed.
         * LQN activity think-time contributes to residence but not processor busy time.
         */
        private void proceedAfterHost(LNRequest request, int aidx) {
            double think = sampleActivityThink(aidx, request.taskReplica);
            if (think > 0) {
                new ActivityThinkComplete(request, aidx).schedule(think);
            } else {
                executeActivityCalls(request, aidx);
            }
        }

        private void queueForHost(int hidx, LNRequest request, int aidx, double serviceTime) {
            int h = hidx - hshift;
            if (h < 0 || h >= nhosts) {
                proceedAfterHost(request, aidx);
                return;
            }

            // The activity runs on the processor replica paired with the task
            // replica that holds the thread.
            int hrep = hostReplicaOf(h, request.taskReplica);
            int hs = hslot(h, hrep);
            updateHostStats(hidx, hrep);

            HostRequest hostRequest = new HostRequest(request, aidx, serviceTime, ssjSim.time());
            hostRequest.hostReplica = hrep;
            if (hostLinconA[h] != null) {
                int col = hostColumnOf(h, aidx);
                if (col >= 0) {
                    hostRequest.linconCol = col;
                    if (!admits(hostLinconA[h], hostLinconB[h], hostLinconOcc[hs], col)) {
                        // Blocked outside the processor: the request keeps its task
                        // thread, as it is still inside the activity, but holds no server.
                        hostAdmission[hs].addLast(hostRequest);
                        return;
                    }
                    hostLinconOcc[hs][col]++;
                }
            }
            startHostService(hidx, hostRequest);
        }

        /**
         * Resolve one host's pool declaration into the arrays the service path
         * reads, leaving them null when the host declares none.
         *
         * <p>The operand columns are the TASKS on this host, in the order
         * {@code LayeredNetwork.getStruct} fixed when it built the matrix
         * ({@code lsn.tasksof}), so the column of a request is the column of the
         * task that owns its activity.
         */
        private void initHostPools(int h, int hidx) {
            LayeredNetworkStruct.ServerPools pools =
                    (lsn.pools == null) ? null : lsn.pools.get(hidx);
            if (pools == null) {
                return;
            }
            int npools = pools.compat.getNumRows();
            int ncols = pools.compat.getNumCols();
            hostPoolCount[h] = new int[npools];
            hostPoolRate[h] = new double[npools];
            hostPoolServes[h] = new boolean[npools][ncols];
            int declared = 0;
            for (int t = 0; t < npools; t++) {
                hostPoolCount[h][t] = Math.max(0, (int) pools.counts.get(0, t));
                double r = pools.rates.get(0, t);
                hostPoolRate[h][t] = (r > 0) ? r : 1.0;
                declared += hostPoolCount[h][t];
                for (int j = 0; j < ncols; j++) {
                    hostPoolServes[h][t][j] = pools.compat.get(t, j) != 0;
                }
            }
            // The pools ARE the servers of this host: a declaration that does not
            // add up to the multiplicity would leave the two readings of the same
            // station disagreeing about how many servers it has.
            if (declared != hostServers[h]) {
                throw new RuntimeException(
                        "LDES: processor '" + lsn.names.get(hidx) + "' declares server pools"
                        + " holding " + declared + " servers but has multiplicity "
                        + hostServers[h] + "; the pools must partition the servers.");
            }
            Map<Integer, Integer> col = new HashMap<Integer, Integer>();
            List<Integer> ops = (lsn.tasksof == null) ? null : lsn.tasksof.get(hidx);
            if (ops != null) {
                for (int j = 0; j < ops.size() && j < ncols; j++) {
                    col.put(ops.get(j), j);
                }
            }
            hostOperandCol[h] = col;
        }

        /** Does host h hold a pool declaration? */
        private boolean hasHostPools(int h) {
            return hostPoolCount[h] != null;
        }

        /** Operand column of a request at its host, -1 when the host has no pools. */
        private int hostOperandColumnOf(int h, HostRequest hostRequest) {
            if (!hasHostPools(h)) {
                return -1;
            }
            int tidx = (int) lsn.parent.get(0, hostRequest.activityIdx);
            Integer c = hostOperandCol[h].get(tidx);
            if (c == null) {
                throw new RuntimeException(
                        "LDES: activity " + lsn.names.get(hostRequest.activityIdx) + " runs on a"
                        + " host whose pool declaration does not name its task, so no server can"
                        + " be assigned.");
            }
            return c.intValue();
        }

        /**
         * Per-JOB service rates of the OI (activated-server) discipline, in the
         * order the jobs are held.
         *
         * <p>Pool t applies its WHOLE capacity {@code counts*rates} to the first
         * job it is compatible with, so a pool of two servers facing one
         * compatible job puts both on it. That is the redundancy /
         * cancel-on-complete reading, and summing over the pools reproduces
         *
         * <pre>   mu(n) = sum_t counts[t]*rates[t]*1{some compatible job present}</pre>
         *
         * which is exactly {@link SnCompatRate}, the law SolverLN lowers a
         * declaration to. The simulator therefore answers the SAME system as the
         * analytical path and is its exact sample-path reference, rather than a
         * second opinion computed under a different discipline.
         */
        private double[] oiHostJobRates(int h, int hs) {
            List<PSJob> jobs = hostPSJobs[hs];
            double[] rate = new double[jobs.size()];
            boolean[][] serves = hostPoolServes[h];
            for (int t = 0; t < serves.length; t++) {
                double capacity = hostPoolCount[h][t] * hostPoolRate[h][t];
                for (int i = 0; i < jobs.size(); i++) {
                    int j = jobs.get(i).operandCol;
                    if (j >= 0 && serves[t][j]) {
                        rate[i] += capacity;
                        break;
                    }
                }
            }
            return rate;
        }

        /** Rate the pools clear in the current state: mu(n) of SnCompatRate. */
        private double oiHostTotalRate(int h, int hs) {
            double total = 0.0;
            double[] rates = oiHostJobRates(h, hs);
            for (int i = 0; i < rates.length; i++) {
                total += rates[i];
            }
            return total;
        }

        private void startHostService(int hidx, HostRequest hostRequest) {
            int h = hidx - hshift;
            int hs = hslot(h, hostRequest.hostReplica);
            double serviceTime = hostRequest.serviceTime;
            SchedStrategy strategy = hostSchedStrategy[h];

            if (isINFScheduling(strategy)) {
                hostBusy[hs]++;
                new ActivityHostComplete(hostRequest, hidx).schedule(serviceTime);
            } else if (isPSScheduling(strategy)) {
                startPSJob(h, hs, hidx, hostRequest);
            } else if (hasHostPools(h)) {
                // An OI station has no seize step: every pool scans the held jobs
                // in order and piles onto the first it can serve, so a pooled host
                // is a rate-sharing station under EVERY discipline and the
                // discipline only fixes the order of that scan.
                startPSJob(h, hs, hidx, hostRequest);
            } else {
                if (hostBusy[hs] < hostServers[h]) {
                    hostBusy[hs]++;
                    beginHostService(hidx, hs, hostRequest);
                } else if (!(isPreemptivePriority(strategy) && preemptFor(h, hs, hidx, hostRequest))) {
                    hostRequest.siroKey = random.nextDouble();
                    hostQueues[hs].add(hostRequest);
                }
            }
        }

        /** Put a request on a server of a queueing host replica for its remaining work. */
        private void beginHostService(int hidx, int hs, HostRequest hostRequest) {
            if (hostRequest.resampleOnResume) {
                hostRequest.remainingWork = lnSnap(tpoolDiv(hostRequest.request,
                        sampleHostDemand(hostRequest.activityIdx, hostRequest.request.taskReplica)),
                        "host demand");
                hostRequest.resampleOnResume = false;
            }
            hostRequest.serviceStartTime = ssjSim.time();
            ActivityHostComplete done = new ActivityHostComplete(hostRequest, hidx);
            hostRequest.completionEvent = done;
            hostInService[hs].add(hostRequest);
            done.schedule(hostRequest.remainingWork);
        }

        /**
         * Preempt a request in service for ARRIVING at a full host, as Solver_ssj's
         * findJobToPreemptFCFS / findJobToPreempt choose one, on the lqns priority scale.
         *
         * <p>FCFSPR/PIPRIO preempt only a STRICTLY lower priority: the lowest one in service,
         * latest service start among ties. LCFSPR/PIPRIO also preempt an EQUAL priority,
         * which is what LIFO within a level means: the lowest strictly lower one first,
         * earliest arrival among ties, else the equal one that started service earliest.
         * The victim rejoins the queue under its original arrival instant; a PR discipline
         * keeps its residual work, a PI one draws a fresh demand when it resumes.</p>
         *
         * @return whether ARRIVING took a server
         */
        private boolean preemptFor(int h, int hs, int hidx, HostRequest arriving) {
            SchedStrategy strategy = hostSchedStrategy[h];
            boolean lcfs = strategy == SchedStrategy.LCFSPRPRIO || strategy == SchedStrategy.LCFSPIPRIO;
            int pa = hostRequestPriority(arriving);
            HostRequest victim = null;
            int pv = 0;
            for (HostRequest r : hostInService[hs]) {
                int pr = hostRequestPriority(r);
                if (pr >= pa) continue;
                boolean better = victim == null || pr < pv
                        || (pr == pv && (lcfs ? r.queueArrivalTime < victim.queueArrivalTime
                                              : r.serviceStartTime > victim.serviceStartTime));
                if (better) {
                    victim = r;
                    pv = pr;
                }
            }
            if (victim == null && lcfs) {
                for (HostRequest r : hostInService[hs]) {
                    if (hostRequestPriority(r) == pa
                            && (victim == null || r.serviceStartTime < victim.serviceStartTime)) {
                        victim = r;
                    }
                }
            }
            if (victim == null) {
                return false;
            }
            // The busy count is unchanged (one out, one in), but close the interval anyway.
            updateHostStats(hidx, arriving.hostReplica);
            victim.completionEvent.cancel();
            victim.completionEvent = null;
            hostInService[hs].remove(victim);
            if (strategy == SchedStrategy.FCFSPRPRIO || strategy == SchedStrategy.LCFSPRPRIO) {
                double ran = ssjSim.time() - victim.serviceStartTime;
                victim.remainingWork = Math.max(0.0, victim.remainingWork - ran);
            } else {
                victim.resampleOnResume = true;
            }
            victim.serviceStartTime = -1.0;
            victim.siroKey = random.nextDouble();
            hostQueues[hs].add(victim);
            beginHostService(hidx, hs, arriving);
            return true;
        }

        private void startPSJob(int h, int hs, int hidx, HostRequest hostRequest) {
            // Charge the interval that just ended at the share in force DURING it,
            // before this arrival changes the divisor. Deferring the charge to
            // schedulePSUpdate would serve the jobs already present at the smaller
            // post-arrival share, which lengthens every demand and loses throughput
            // while the server still reads as busy.
            advancePSService(h, hs);
            PSJob psJob = new PSJob(hostRequest, hostRequest.serviceTime, ssjSim.time());
            if (hasHostPools(h)) {
                psJob.operandCol = hostOperandColumnOf(h, hostRequest);
            }
            hostPSJobs[hs].add(psJob);
            hostBusy[hs]++;
            schedulePSUpdate(h, hs, hidx);
        }

        /**
         * PSPRIO shares of one replica of host h, Solver_ssj.calculatePSPRIORates on the lqns
         * scale: the levels are served from the LARGEST task priority down, each taking
         * min(servers left, jobs in it) servers split evenly, so a lower level runs only on
         * what the higher ones leave. The shares still sum to min(n, c), the busy count
         * updateHostStats charges.
         */
        private double[] psprioJobRates(int h, int hs) {
            List<PSJob> jobs = hostPSJobs[hs];
            int n = jobs.size();
            double[] rates = new double[n];
            double c = hostServers[h];
            if (n <= c) {
                java.util.Arrays.fill(rates, 1.0);
                return rates;
            }
            int[] prio = new int[n];
            java.util.TreeSet<Integer> levels = new java.util.TreeSet<Integer>();
            for (int i = 0; i < n; i++) {
                prio[i] = hostRequestPriority(jobs.get(i).hostRequest);
                levels.add(Integer.valueOf(prio[i]));
            }
            double left = c;
            for (Integer level : levels.descendingSet()) {
                if (left <= 0) break;
                int count = 0;
                for (int i = 0; i < n; i++) {
                    if (prio[i] == level.intValue()) count++;
                }
                double allocated = Math.min(left, (double) count);
                for (int i = 0; i < n; i++) {
                    if (prio[i] == level.intValue()) rates[i] = allocated / count;
                }
                left -= allocated;
            }
            return rates;
        }

        /** Serve every PS job of one replica of host h up to now at the current share. */
        private void advancePSService(int h, int hs) {
            List<PSJob> jobs = hostPSJobs[hs];
            if (jobs.isEmpty()) {
                return;
            }
            double[] oiRates = hasHostPools(h) ? oiHostJobRates(h, hs) : null;
            if (oiRates == null && hostSchedStrategy[h] == SchedStrategy.PSPRIO) {
                oiRates = psprioJobRates(h, hs);
            }
            double sharePerJob = (oiRates != null) ? 0.0
                    : Math.min(1.0, (double) hostServers[h] / (double) jobs.size());
            double now = ssjSim.time();
            // A POOLED PS host is charged HERE rather than in updateHostStats,
            // which prices an interval from the job set it finds: that set has
            // already lost a completing job by the time it is called, and the
            // interval belongs to the set that was in force during it. This is
            // the point where the work is actually delivered, and the events
            // that call it are exactly the ones that change the job set, so the
            // intervals tile the run exactly once.
            if (hasHostPools(h) && warmupDone) {
                double delivered = 0.0;
                double from = now;
                for (int i = 0; i < jobs.size(); i++) {
                    delivered += oiRates[i];
                    if (jobs.get(i).lastUpdateTime < from) {
                        from = jobs.get(i).lastUpdateTime;
                    }
                }
                hostBusyTime[hs] += delivered * (now - from);
            }
            for (int i = 0; i < jobs.size(); i++) {
                PSJob job = jobs.get(i);
                double rate = (oiRates != null) ? oiRates[i] : sharePerJob;
                double served = (now - job.lastUpdateTime) * rate;
                job.remainingService = Math.max(0.0, job.remainingService - served);
                job.lastUpdateTime = now;
            }
        }

        private void schedulePSUpdate(int h, int hs, int hidx) {
            if (hostPSEvent[hs] != null) {
                hostPSEvent[hs].cancel();
            }

            List<PSJob> jobs = hostPSJobs[hs];
            if (jobs.isEmpty()) {
                hostPSEvent[hs] = null;
                return;
            }

            int numJobs = jobs.size();
            int numServers = hostServers[h];
            double[] oiRates = hasHostPools(h) ? oiHostJobRates(h, hs) : null;
            if (oiRates == null && hostSchedStrategy[h] == SchedStrategy.PSPRIO) {
                oiRates = psprioJobRates(h, hs);
            }
            double sharePerJob = (oiRates != null) ? 0.0
                    : Math.min(1.0, (double) numServers / (double) numJobs);

            // Every caller has already served the jobs up to now (advancePSService on
            // arrival, processPSCompletions on departure), so this only reads off the
            // next completion under the share that holds from now on.
            double minCompletionTime = Double.MAX_VALUE;
            for (int i = 0; i < jobs.size(); i++) {
                double rate = (oiRates != null) ? oiRates[i] : sharePerJob;
                double timeToComplete = (rate > 0)
                        ? jobs.get(i).remainingService / rate : Double.MAX_VALUE;
                if (timeToComplete < minCompletionTime) {
                    minCompletionTime = timeToComplete;
                }
            }

            if (minCompletionTime < Double.MAX_VALUE && minCompletionTime > 0) {
                PSUpdateEvent event = new PSUpdateEvent(h, hs, hidx);
                event.schedule(minCompletionTime);
                hostPSEvent[hs] = event;
            } else if (minCompletionTime == 0.0) {
                processPSCompletions(h, hs, hidx);
            }
        }

        private void processPSCompletions(int h, int hs, int hidx) {
            List<PSJob> jobs = hostPSJobs[hs];
            // The job set is unchanged since the last update, so the share that ran
            // over the interval is the current one.
            advancePSService(h, hs);

            List<PSJob> completedJobs = new ArrayList<PSJob>();
            for (PSJob job : jobs) {
                if (job.remainingService <= 1e-9) {
                    completedJobs.add(job);
                }
            }

            if (completedJobs.isEmpty()) {
                schedulePSUpdate(h, hs, hidx);
                return;
            }
            // EVERY FINISHED JOB LEAVES BEFORE ANY OF THEM MOVES ON, as the C++ engine's PS
            // completion does. An exit can start new work on this very replica (a reply frees
            // a thread that takes a queued request onto the same processor), and that
            // startPSJob reschedules the replica; were the jobs that finished alongside still
            // in the set, it would see their zero remaining work and complete them in a nested
            // call, and this loop would then complete them again. With deterministic demands
            // jobs finish together all the time: a 2-core host with 4 callers and 2 threads
            // lost a busy server per double count (Util 0.5 for 2 busy cores), and the
            // duplicated exits halved its task's queue length.
            jobs.removeAll(completedJobs);
            updateHostStats(hidx, completedJobs.get(0).hostRequest.hostReplica);
            hostBusy[hs] -= completedJobs.size();
            schedulePSUpdate(h, hs, hidx);

            for (PSJob job : completedJobs) {
                if (!job.hostRequest.request.preWarmup) {
                    hostCompletions[hs]++;
                }
                releaseHostAdmission(h, hs, hidx, job.hostRequest);
                recordHostResidence(job.hostRequest.request, job.hostRequest.activityIdx,
                        ssjSim.time() - job.hostRequest.queueArrivalTime);
                // The same exit as a queueing host's completeActivityHostDemand: the activity's
                // think time, if any, runs before its calls.
                proceedAfterHost(job.hostRequest.request, job.hostRequest.activityIdx);
            }
        }

        private void completeActivityHostDemand(HostRequest hostRequest, int hidx) {
            int h = hidx - hshift;
            if (h < 0 || h >= nhosts) return;
            int hs = hslot(h, hostRequest.hostReplica);

            updateHostStats(hidx, hostRequest.hostReplica);
            hostBusy[hs]--;
            if (!hostRequest.request.preWarmup) {
                hostCompletions[hs]++;
            }

            hostInService[hs].remove(hostRequest);
            hostRequest.completionEvent = null;
            if (!hostQueues[hs].isEmpty()) {
                HostRequest nextHostRequest = hostQueues[hs].poll();
                hostBusy[hs]++;
                beginHostService(hidx, hs, nextHostRequest);
            }
            releaseHostAdmission(h, hs, hidx, hostRequest);

            recordHostResidence(hostRequest.request, hostRequest.activityIdx,
                    ssjSim.time() - hostRequest.queueArrivalTime);
            proceedAfterHost(hostRequest.request, hostRequest.activityIdx);
        }

        /**
         * Give back the admission token of a request leaving the processor and let the
         * blocked head in, if it now fits. The server's own queue is served first: a
         * request waiting there was admitted already and holds its token throughout.
         */
        private void releaseHostAdmission(int h, int hs, int hidx, HostRequest hostRequest) {
            if (hostLinconA[h] == null || hostRequest.linconCol < 0) {
                return;
            }
            hostLinconOcc[hs][hostRequest.linconCol]--;
            drainHostAdmission(h, hs, hidx);
        }

        private void executeActivityCalls(LNRequest request, int aidx) {
            List<Integer> calls = lsn.callsof.get(aidx);
            if (calls == null || calls.isEmpty()) {
                completeActivity(request, aidx);
                return;
            }

            LinkedList<Integer> syncCallQueue = new LinkedList<Integer>();
            Set<Integer> groupsIssued = null;

            for (Integer cidx : calls) {
                CallType callType = lsn.calltype.get(cidx);
                if (callType == null) continue;
                Integer g = callGroupOf.get(cidx);
                if (g != null) {
                    // A group's calls are drawn once, at its first member
                    if (groupsIssued == null) groupsIssued = new HashSet<Integer>();
                    if (groupsIssued.add(g)) {
                        int numCalls = sampleCallCount(callGroupMean.get(g));
                        for (int c = 0; c < numCalls; c++) syncCallQueue.add(-(g + 1));
                    }
                    continue;
                }
                int targetEntryIdx = (int) lsn.callpair.get(cidx, 1);
                if (targetEntryIdx < 0) continue;

                Double meanCallsObj = lsn.callproc_mean.get(cidx);
                double meanCalls = (meanCallsObj != null) ? meanCallsObj : 1.0;
                int numCalls = sampleCallCount(meanCalls);

                for (int c = 0; c < numCalls; c++) {
                    if (callType == CallType.SYNC) {
                        syncCallQueue.add(cidx);
                    } else if (callType == CallType.ASYNC) {
                        executeAsyncCall(request, cidx, targetEntryIdx, meanCalls);
                    }
                }
            }

            if (!syncCallQueue.isEmpty()) {
                pendingSyncCallQueue.put(request.requestId, syncCallQueue);
                syncCallActivity.put(request.requestId, aidx);
                syncCallInFlight.put(request.requestId, false);
                executeNextSyncCall(request, aidx);
            } else {
                completeActivity(request, aidx);
            }
        }

        private void executeNextSyncCall(LNRequest request, int aidx) {
            LinkedList<Integer> queue = pendingSyncCallQueue.get(request.requestId);
            if (queue == null) return;

            if (queue.isEmpty()) {
                pendingSyncCallQueue.remove(request.requestId);
                syncCallActivity.remove(request.requestId);
                syncCallInFlight.remove(request.requestId);
                completeActivity(request, aidx);
                return;
            }

            int cidx = queue.poll();
            syncCallInFlight.put(request.requestId, true);

            if (cidx < 0) {
                int[] replica = new int[1];
                cidx = dispatchCallGroup(request, -cidx - 1, replica);
                executeSyncCall(request, aidx, cidx, (int) lsn.callpair.get(cidx, 1), 1.0, replica[0]);
                return;
            }
            executeSyncCall(request, aidx, cidx, (int) lsn.callpair.get(cidx, 1), 1.0);
        }

        private int sampleCallCount(double meanCalls) {
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            if (meanCalls <= 0) return 0;
            int n = (int) Math.floor(meanCalls);
            double frac = meanCalls - n;
            if (frac > 0 && random.nextDouble() < frac) {
                n++;
            }
            return n;
        }

        private void executeSyncCall(LNRequest callerRequest, int callerActivityIdx, int cidx,
                                     int targetEntryIdx, double callMean) {
            executeSyncCall(callerRequest, callerActivityIdx, cidx, targetEntryIdx, callMean,
                    calleeReplicaOf(callerRequest, targetEntryIdx));
        }

        private void executeSyncCall(LNRequest callerRequest, int callerActivityIdx, int cidx,
                                     int targetEntryIdx, double callMean, int calleeReplica) {
            int targetTidx = (int) lsn.parent.get(0, targetEntryIdx);
            LNRequest callRequest = createRequest(targetEntryIdx, CallType.SYNC,
                    callerRequest.requestId, (int) lsn.parent.get(0, callerRequest.entryIdx), callMean);
            callRequest.taskReplica = calleeReplica;
            callRequest.callIdx = cidx;
            callRequest.preWarmup |= callerRequest.preWarmup;
            countCallDispatch(callerRequest, cidx);
            arriveAtTask(targetTidx, callRequest);
        }

        private void executeAsyncCall(LNRequest callerRequest, int cidx, int targetEntryIdx, double callMean) {
            int targetTidx = (int) lsn.parent.get(0, targetEntryIdx);
            LNRequest callRequest = createRequest(targetEntryIdx, CallType.ASYNC, -1L, -1, callMean);
            callRequest.taskReplica = calleeReplicaOf(callerRequest, targetEntryIdx);
            callRequest.callIdx = cidx;
            callRequest.preWarmup |= callerRequest.preWarmup;
            countCallDispatch(callerRequest, cidx);
            arriveAtTask(targetTidx, callRequest);
        }

        private void handleSyncReply(LNRequest completedRequest) {
            long callerRequestId = completedRequest.callerRequestId;
            if (callerRequestId < 0) return;

            LNRequest callerRequest = activeRequests.get(callerRequestId);
            if (callerRequest == null) return;

            syncCallInFlight.put(callerRequestId, false);

            Integer callerActivityIdx = syncCallActivity.get(callerRequestId);
            if (callerActivityIdx == null) return;

            executeNextSyncCall(callerRequest, callerActivityIdx);
        }

        private void completeActivity(LNRequest request, int aidx) {
            int a = aidx - ashift;
            if (a >= 0 && a < nacts) {
                updateActivityStats(aidx);
                activityBusy[a]--;

                if (!request.preWarmup) {
                    activityThroughput[a] += 1.0;
                    Pair<Long, Integer> startTimeKey = new Pair<Long, Integer>(request.requestId, aidx);
                    Double startTime = activityStartTimes.remove(startTimeKey);
                    if (startTime != null) {
                        double responseTime = ssjSim.time() - startTime;
                        activityServiceTimeTally[a].add(responseTime);
                    }
                } else {
                    activityStartTimes.remove(new Pair<Long, Integer>(request.requestId, aidx));
                }
            }

            totalEventCount++;
            checkEventCountStop();

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            CacheAccess cacheAccess = cacheAccessByDriver.get(aidx);
            if (cacheAccess != null) {
                int nextAidx = accessCache(cacheAccess, request);
                // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
                if (nextAidx != LN_CACHE_HELD) {
                    startActivityExecution(request, nextAidx);
                }
                return;
            }

            List<Integer> successors = activitySuccessors.get(aidx);

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            LNRequest root = request.getRoot();
            if ((request.parentForkId >= 0 || pendingWork.containsKey(root.requestId))
                    && (int) lsn.actpretype.get(0, aidx) == ActivityPrecedenceType.ID_PRE_AND
                    && successors != null && !successors.isEmpty()) {
                int joinIdx = successors.get(0);
                long key = joinKey(root.requestId, joinIdx);
                JoinProgress jp = joinProgress.get(key);
                if (jp == null) {
                    jp = new JoinProgress();
                    joinProgress.put(key, jp);
                }
                // A late input of a round that already fired on its quorum: discarded here, and
                // its line ends, which is what lets the invocation drain and free its thread.
                if (jp.takeDiscard(aidx, request.parentForkId)) {
                    if (jp.isIdle()) {
                        joinProgress.remove(key);
                    }
                    finishLine(request);
                    return;
                }
                jp.arrivedInputs.add(aidx);
                jp.arrivedFork.put(aidx, request.parentForkId);
                jp.completionTimes.add(ssjSim.time());
                // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
                if (request.rootRequest != null) {
                    activeRequests.remove(request.requestId);
                }
                Integer req = joinRequiredCount.get(joinIdx);
                int required = joinQuorumCount(joinIdx, (req == null) ? 1 : req);
                if (jp.arrivedInputs.size() >= required) {
                    jp.closeRound(joinInputs.get(joinIdx));
                    if (jp.isIdle()) {
                        joinProgress.remove(key);
                    }
                    // The arrived inputs collapse into one continuing line; the late ones of a
                    // quorum join keep their lines until they are discarded on arrival.
                    Integer cur = pendingWork.get(root.requestId);
                    if (cur != null) {
                        pendingWork.put(root.requestId, cur - (required - 1));
                    }
                    startActivityExecution(root, joinIdx);
                }
                return;
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            if (!request.replied && request.parentForkId < 0) {
                boolean atReplyActivity = (entryReplyActivity.containsKey(request.entryIdx)
                        && entryReplyActivity.get(request.entryIdx) == aidx)
                        // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
                        || (cacheBranchReply.containsKey(aidx)
                            && cacheBranchReply.get(aidx) == request.entryIdx);
                boolean phaseBoundary = false;
                int aPhase = (aidx - ashift >= 0 && aidx - ashift < nacts)
                        ? (int) lsn.actphase.get(0, aidx - ashift) : 1;
                if (aPhase == 1 && successors != null) {
                    for (Integer s : successors) {
                        int sk = s - ashift;
                        if (sk >= 0 && sk < nacts && (int) lsn.actphase.get(0, sk) == 2) {
                            phaseBoundary = true;
                            break;
                        }
                    }
                }
                if (atReplyActivity || phaseBoundary) {
                    sendEntryReply(request);
                }
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            if (request.replied && !fetcherItem.isEmpty()) {
                FetchKey fk = fetcherItem.remove(request.requestId);
                if (fk != null) {
                    releaseDelayedHits(fk.cache, fk.item);
                }
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            int nsucc = (successors == null) ? 0 : successors.size();
            if (nsucc == 0) {
                checkAndCompleteRequest(request, aidx);
            } else if (nsucc == 1) {
                moveToSuccessorOrJoin(request, successors.get(0));
            } else {
                List<Pair<Integer, Double>> probs = orForkProbs.get(aidx);
                boolean isProbabilistic = (probs != null && !probs.isEmpty());
                if (!isProbabilistic) {
                    // OR-fork / loop edges carry branch probabilities (< 1, sum ~1);
                    // AND-fork edges are all unit weight.
                    for (Integer succ : successors) {
                        double w = lsn.graph.get(aidx, succ);
                        if (w != 1.0 && w > 0.0) {
                            isProbabilistic = true;
                            break;
                        }
                    }
                    if (isProbabilistic) {
                        List<Pair<Integer, Double>> newProbs = new ArrayList<Pair<Integer, Double>>();
                        double totalProb = 0.0;
                        for (Integer succIdx : successors) {
                            double prob = lsn.graph.get(aidx, succIdx);
                            newProbs.add(new Pair<Integer, Double>(succIdx, prob));
                            totalProb += prob;
                        }
                        if (totalProb > 0 && totalProb != 1.0) {
                            for (int i = 0; i < newProbs.size(); i++) {
                                newProbs.set(i, new Pair<Integer, Double>(newProbs.get(i).getLeft(), newProbs.get(i).getRight() / totalProb));
                            }
                        }
                        orForkProbs.put(aidx, newProbs);
                    }
                }
                if (isProbabilistic) {
                    int chosenSuccessor = chooseOrForkBranch(aidx, successors);
                    startActivityExecution(request, chosenSuccessor);
                } else {
                    handleAndFork(request, aidx, successors);
                }
            }
        }

        private void moveToSuccessorOrJoin(LNRequest request, int successorIdx) {
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            startActivityExecution(request, successorIdx);
        }

        private void handleAndFork(LNRequest request, int forkActivityIdx, List<Integer> successors) {
            long parentForkId = nextRequestId++;

            if (DEBUG_FORK_JOIN) {
                String forkName = lsn.hashnames.get(forkActivityIdx);
                StringBuilder succNames = new StringBuilder();
                for (Integer s : successors) {
                    if (succNames.length() > 0) succNames.append(", ");
                    succNames.append(lsn.hashnames.get(s));
                }
                System.out.println("[FORK] time=" + ssjSim.time() + " " + forkName + " -> [" + succNames + "]");
            }

            // One line becomes successors.size() parallel lines.
            long rootId = request.getRoot().requestId;
            Integer cur = pendingWork.get(rootId);
            pendingWork.put(rootId, (cur == null ? 1 : cur) + successors.size() - 1);

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            for (Integer succIdxObj : successors) {
                int succIdx = succIdxObj;
                LNRequest branchRequest = request.copyWith(nextRequestId++, succIdx, parentForkId);
                activeRequests.put(branchRequest.requestId, branchRequest);
                startActivityExecution(branchRequest, succIdx);
            }
        }

        private int chooseOrForkBranch(int aidx, List<Integer> successors) {
            List<Pair<Integer, Double>> probs = orForkProbs.get(aidx);
            if (probs != null && !probs.isEmpty()) {
                double u = random.nextDouble();
                double cumProb = 0.0;
                for (Pair<Integer, Double> pr : probs) {
                    cumProb += pr.getRight();
                    if (u <= cumProb) {
                        return pr.getLeft();
                    }
                }
                return probs.get(probs.size() - 1).getLeft();
            }
            return successors.get(random.nextInt(successors.size()));
        }

        private void checkAndCompleteRequest(LNRequest request, int aidx) {
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            finishLine(request);
        }

        private void finishLine(LNRequest request) {
            LNRequest root = request.getRoot();
            Integer w = pendingWork.get(root.requestId);
            if (w == null) {
                // No fork occurred: a plain sequential invocation, one line only.
                completeRequest(request);
                return;
            }
            int remaining = w - 1;
            if (remaining <= 0) {
                pendingWork.remove(root.requestId);
                completeRequest(root);
            } else {
                pendingWork.put(root.requestId, remaining);
                // Retire this finished branch; the dormant main line stays until the
                // last branch drains and triggers completion on the root.
                if (request.rootRequest != null) {
                    activeRequests.remove(request.requestId);
                }
            }
        }

        /**
         * Unblock the synchronous caller and record entry throughput and service
         * time. Sent at the end of phase 1 (reply activity / phase-1->phase-2
         * boundary); idempotent so a two-phase entry can call it again at full
         * completion without double counting. Entry service time is measured from
         * service start (thread acquisition) to the reply, matching lqsim's entry
         * service-time / phase-utilization convention.
         */
        private void sendEntryReply(LNRequest request) {
            if (request.replied) return;
            request.replied = true;
            int e = request.entryIdx - eshift;
            double responseTime = ssjSim.time() - request.serviceStartTime;
            if (e >= 0 && e < nentries && !request.preWarmup) {
                entryThroughput[e] += 1.0;
                entryResponseTimeTally[e].add(responseTime);
                entryRespTimeSamples[e].add(responseTime);
            }
            if (request.callType != CallType.SYNC || request.callerRequestId < 0) {
                return;
            }
            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            List<Pair<Integer, Double>> fwds = entryForwards.get(request.entryIdx);
            if (fwds != null && !fwds.isEmpty()) {
                double u = random.nextDouble();
                double cum = 0.0;
                for (Pair<Integer, Double> fw : fwds) {
                    cum += fw.getRight();
                    if (u < cum) {
                        int targetEidx = fw.getLeft();
                        int targetTidx = (int) lsn.parent.get(0, targetEidx);
                        LNRequest fwdReq = createRequest(targetEidx, CallType.SYNC,
                                request.callerRequestId, request.callerTaskIdx);
                        // The forwarding entry is the caller of the entry it forwards to.
                        fwdReq.taskReplica = calleeReplicaOf(request, targetEidx);
                        fwdReq.preWarmup |= request.preWarmup;
                        arriveAtTask(targetTidx, fwdReq);
                        return;   // forwarded; do not reply from this entry
                    }
                }
                // u >= sum of forwarding probabilities: reply normally
            }
            handleSyncReply(request);
        }

        private void completeRequest(LNRequest request) {
            int entryIdx = request.entryIdx;
            int eRes = entryIdx - eshift;

            // Full residence (both phases) drives entry queue length / utilization.
            // A TIME INTEGRAL, like the task queue length: a request straddling the warmup reset
            // contributes only its part after it, whatever its cohort.
            if (eRes >= 0 && eRes < nentries && warmupDone) {
                entryResidenceTime[eRes] += ssjSim.time() - Math.max(request.serviceStartTime, warmupEndTime);
            }

            // Reply now if it was not already sent at a phase-1 boundary (single-phase
            // entries, or a fallback). The task thread is freed below, after phase 2.
            sendEntryReply(request);

            int tidx = (int) lsn.parent.get(0, entryIdx);
            int t = tidx - tshift;
            if (t >= 0 && t < ntasks) {
                int ts = tslot(t, request.taskReplica);
                updateTaskStats(tidx, request.taskReplica);
                taskQueueLength[ts]--;
                taskBusy[ts]--;
                releaseThreadHold(request);
                if (!request.preWarmup) {
                    taskCompletions[ts] += 1.0;
                }

                if (taskHasSetup[t]) {
                    int thread = request.taskThreadId;
                    if (thread >= 0) {
                        taskThreadBusy[ts][thread] = false;
                        if (!taskQueues[ts].isEmpty()) {
                            LNRequest nextRequest = taskQueues[ts].poll();
                            // a freed thread can end a cold wait before its setup does
                            holdThread(tidx, ts, thread, nextRequest,
                                    nextRequest.coldWait ? nextRequest.taskArrivalTime : ssjSim.time());
                        } else {
                            // Nothing left to serve: the thread starts counting down.
                            startDelayoff(t, ts, thread);
                        }
                    }
                } else if (tpooled[t]) {
                    // The freed thread goes to the FIRST waiting request its pool may
                    // serve; with none it stays idle while the others keep waiting.
                    int thread = request.taskThreadId;
                    if (thread >= 0) {
                        tpoolThreadBusy[ts][thread] = false;
                        java.util.Iterator<LNRequest> it = tpoolWait[ts].iterator();
                        while (it.hasNext()) {
                            LNRequest nextRequest = it.next();
                            if (threadCompatible(t, thread, nextRequest.entryIdx)) {
                                it.remove();
                                tpoolThreadBusy[ts][thread] = true;
                                nextRequest.taskThreadId = thread;
                                taskBusy[ts]++;
                                startRequestProcessing(tidx, nextRequest);
                                break;
                            }
                        }
                    }
                } else if (!taskQueues[ts].isEmpty()) {
                    LNRequest nextRequest = taskQueues[ts].poll();
                    taskBusy[ts]++;
                    startRequestProcessing(tidx, nextRequest);
                }
                if (taskLinconA[t] != null && request.linconCol >= 0) {
                    taskLinconOcc[ts][request.linconCol]--;
                    drainTaskAdmission(t, ts, tidx);
                }
            }

            if (request.callerRequestId < 0 && request.callerTaskIdx < 0) {
                SchedStrategy sched = lsn.sched.get(tidx);
                if (sched == SchedStrategy.REF) {
                    // The customer returns to the think delay of its own replica.
                    scheduleNextRefTaskRequest(tidx, entryIdx, request.taskReplica);
                }
            }

            activeRequests.remove(request.requestId);
        }

        public LNLDESResult getLNLDESResult() {
            LNLDESResult result = new LNLDESResult();
            result.lsn = lsn;

            double simTime = ssjSim.time() - warmupEndTime;
            if (simTime <= 0) {
                return result;
            }

            // ENTRY QLEN IS A TIME INTEGRAL over the measured span, the number of
            // requests in service at the entry: the completed ones were charged their
            // post-reset part in completeRequest, and the ones still in service (an
            // original request holding its thread, not a fork branch) are charged what
            // they have held so far, as the busy-thread integrator counts them.
            // Read before flushThreadHold, which moves threadHoldStart, and into a copy
            // so a second call does not charge them twice.
            double[] entryResid = entryResidenceTime.clone();
            for (LNRequest inFlight : activeRequests.values()) {
                if (inFlight.rootRequest != null || inFlight.threadHoldStart < 0) continue;
                int e = inFlight.entryIdx - eshift;
                if (e >= 0 && e < nentries) {
                    entryResid[e] += ssjSim.time() - Math.max(inFlight.serviceStartTime, warmupEndTime);
                }
            }

            // The requests still in service hold a thread that the busy-thread
            // integrator has been counting all along; charge what they have already
            // held so the per-class occupancies below still sum to the task's own.
            for (LNRequest inFlight : activeRequests.values()) {
                flushThreadHold(inFlight);
            }

            result.QLN = new Matrix(1, lsn.nidx);
            result.ULN = new Matrix(1, lsn.nidx);
            result.RLN = new Matrix(1, lsn.nidx);
            result.WLN = new Matrix(1, lsn.nidx);
            result.TLN = new Matrix(1, lsn.nidx);
            result.ALN = new Matrix(1, lsn.nidx);
            result.ZLN = new Matrix(1, lsn.nidx);
            result.UCallLN = new Matrix(1, Math.max(1, ncalls));
            result.TCallLN = new Matrix(1, Math.max(1, ncalls));
            result.UEntryClassLN = new Matrix(1, Math.max(1, nentries));

            // Replicas are summed into the element that declares them: the busy
            // time of all copies of a processor, the completions and the queue
            // length of all copies of a task. Entry and activity counters are
            // already totals, since a replica does not have entries of its own.
            for (int h = 0; h < nhosts; h++) {
                int hidx = hshift + h;
                double busy = 0.0;
                double completions = 0.0;
                for (int m = 0; m < hostRepl[h]; m++) {
                    busy += hostBusyTime[hslot(h, m)];
                    completions += hostCompletions[hslot(h, m)];
                }
                result.ULN.set(0, hidx, busy / simTime);
                result.TLN.set(0, hidx, completions / simTime);
            }

            for (int t = 0; t < ntasks; t++) {
                int tidx = tshift + t;
                result.ULN.set(0, tidx, 0.0);
                double completions = 0.0;
                for (int m = 0; m < taskRepl[t]; m++) {
                    completions += taskCompletions[tslot(t, m)];
                    updateTaskStats(tidx, m);
                }
                result.TLN.set(0, tidx, completions / simTime);

                // TASK QLEN IS THE THREAD-HOLDING OCCUPANCY (BUG-109): the mean number
                // of requests holding a thread of the task, phase 2 and blocked calls
                // included, totalled over the replicas. A request still waiting for a
                // thread is NOT counted here; that wait is charged to the caller, as
                // SolverLN, lqns and lqsim do, and as this engine's own entry QLen
                // already did, so task QLen is the sum of its entries' QLen.
                // taskQueueLength (waiting plus in service) still drives JSQ.

                // Little's law on the thread pool, read backwards: the threads not
                // holding a request are thinking, so the mean think time follows from
                // the pool size, its measured occupancy and the completion rate,
                //     Z(t) = (N(t) - sum_k B(t,k)) / X(t),
                // with N and X totalled over the replicas exactly as B is. This is
                // the quantity SolverLN imputes by iteration and that the simulation
                // observes outright. A task whose threads are unbounded has no pool
                // to close the law on, and reports zero.
                double busyThreads = 0.0;
                for (int m = 0; m < taskRepl[t]; m++) {
                    busyThreads += taskUtilTime[tslot(t, m)];
                }
                busyThreads /= simTime;
                result.QLN.set(0, tidx, busyThreads);
                double xTask = completions / simTime;
                boolean boundedPool = !isINFScheduling(taskSchedStrategy[t])
                        && !Double.isInfinite(lsn.mult.get(0, tidx));
                if (boundedPool && xTask > 0) {
                    double pool = (double) taskMultiplicity[t] * taskRepl[t];
                    result.ZLN.set(0, tidx, Math.max(0.0, (pool - busyThreads) / xTask));
                }
            }

            // Per-class occupancy of the thread pools, in job units: one term per
            // call into a task and one per entry stream of its own. These are the
            // B(t,k) whose sum over the classes of t is its utilization.
            for (int c = 0; c < ncalls; c++) {
                result.UCallLN.set(0, c, callBusyTime[c] / simTime);
                result.TCallLN.set(0, c, callDispatches[c] / simTime);
            }
            for (int e = 0; e < nentries; e++) {
                result.UEntryClassLN.set(0, e, entryClassBusyTime[e] / simTime);
            }

            // The observed response times themselves, for getCdfRespT. Copied, not
            // aliased: the engine's lists are cleared on a warmup reset.
            @SuppressWarnings("unchecked")
            List<Double>[] respOut = (List<Double>[]) new List<?>[nentries];
            for (int e = 0; e < nentries; e++) {
                respOut[e] = new ArrayList<Double>(entryRespTimeSamples[e]);
            }
            result.entryRespTimeSamples = respOut;

            for (int e = 0; e < nentries; e++) {
                int eidx = eshift + e;
                double tput = entryThroughput[e] / simTime;
                double respT = (entryResponseTimeTally[e].numberObs() > 0) ? entryResponseTimeTally[e].average() : 0.0;
                result.TLN.set(0, eidx, tput);
                result.RLN.set(0, eidx, respT);
                result.ALN.set(0, eidx, tput);
                // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
                double qLen = entryResid[e] / simTime;
                result.QLN.set(0, eidx, qLen);
                result.ULN.set(0, eidx, 0.0);
            }

            // ResidT IS NOT REPORTED FOR EVERY ELEMENT KIND, and the ones that
            // have none say NaN rather than zero -- a zero residence is a claim
            // (nothing is held there), NaN is the absence of one. Processors and
            // entries carry no residence in SolverLN or in LQNS either, so the
            // whole vector starts at NaN and only activities and their tasks are
            // written below. Reporting 0.0 here would make the LDES ResidT
            // column read as an answer when nothing has been measured.
            for (int i = 0; i < lsn.nidx; i++) {
                result.WLN.set(0, i, Double.NaN);
            }

            double[] activityProcUtil = new double[nacts];
            double[] taskResid = new double[ntasks];
            boolean[] taskHasActivity = new boolean[ntasks];

            for (int a = 0; a < nacts; a++) {
                int aidx = ashift + a;
                double tput = activityThroughput[a] / simTime;
                result.TLN.set(0, aidx, tput);

                Double meanHostDemObj = lsn.hostdem_mean.get(aidx);
                double meanHostDem = (meanHostDemObj != null) ? meanHostDemObj : 0.0;
                double procUtil = tput * meanHostDem;
                activityProcUtil[a] = procUtil;

                int tidx = (int) lsn.parent.get(0, aidx);
                if (tidx >= 0 && tidx < lsn.nidx) {
                    double currentTaskUtil = result.ULN.get(0, tidx);
                    result.ULN.set(0, tidx, currentTaskUtil + procUtil);

                    List<Integer> taskEntries = lsn.entriesof.get(tidx);
                    if (taskEntries != null && !taskEntries.isEmpty()) {
                        int parentEntryIdx = findParentEntry(aidx, tidx, taskEntries);
                        if (parentEntryIdx >= 0) {
                            double currentEntryUtil = result.ULN.get(0, parentEntryIdx);
                            result.ULN.set(0, parentEntryIdx, currentEntryUtil + procUtil);
                        }
                    }
                }

                double respT = (activityServiceTimeTally[a].numberObs() > 0) ? activityServiceTimeTally[a].average() : 0.0;
                result.RLN.set(0, aidx, respT);
                // QLEN IS THE TIME INTEGRAL of the executions in progress, as for every other
                // element: the activity's busy integrator, closed at the end of the run. X*R
                // would miss the executions of the cycles straddling the reset and the end,
                // which the per-observation measures leave out by design.
                updateActivityStats(aidx);
                double qLen = activityBusyTime[a] / simTime;
                result.QLN.set(0, aidx, qLen);

                // RESIDENCE TIME, the ResidT column. It is the time this activity
                // holds ITS HOST PROCESSOR per visit of the request stream driving
                // its task -- NOT its response time, which also carries the nested
                // synchronous calls it makes and is reported as RespT above. On
                // lqn_multi_solvers that is the difference between 1.0 and 4.0 for
                // A1, and it is the reference's own quantity: SolverLN builds
                // residt(aidx) as QN(host)/TN_ref, and TN_ref is the completion
                // rate of the activity's task -- the cycle rate of a reference
                // task, the request rate into a called one, which is TLN(tidx)
                // either way. QN(host) is the mean occupancy there, the total
                // host time over the elapsed time, so
                //
                //   ResidT = QN(host)/X_task = (total host time)/(simTime*X_task)
                //
                // i.e. host time accumulated per driving visit. An activity
                // executing once per request reports its host residence, one
                // inside a loop reports the loop's total, and neither reading
                // needs a visit count of its own -- which is also why this is a
                // TIME AVERAGE and not a ratio of two separately-counted means:
                // an execution in flight at the end of the run has charged its
                // host time without yet counting a completion.
                int aTidx = (int) lsn.parent.get(0, aidx);
                double xTask = (aTidx >= 0 && aTidx < lsn.nidx) ? result.TLN.get(0, aTidx) : 0.0;
                double residT = (xTask > 0.0)
                        ? activityHostResidenceTime[a] / (simTime * xTask)
                        : 0.0;
                result.WLN.set(0, aidx, residT);
                int aT = aTidx - tshift;
                if (aT >= 0 && aT < ntasks) {
                    // A TASK'S RESIDENCE IS THE SUM OVER ITS ACTIVITIES, as
                    // SolverLN accumulates WN(tidx) over the activities parented
                    // to it -- it is time held, not a rate, so it adds. Summed
                    // aside and written after the loop so that a task with no
                    // activity at all keeps its NaN instead of reading 0.
                    taskResid[aT] += residT;
                    taskHasActivity[aT] = true;
                }
            }

            for (int t = 0; t < ntasks; t++) {
                if (taskHasActivity[t]) {
                    result.WLN.set(0, tshift + t, taskResid[t]);
                }
            }

            // AN ACTIVITY'S UTILIZATION IS ITS OWN SHARE OF ITS HOST, X(a)*D(a), on the same
            // footing as its task and entry: SolverLN reports UN(hs,c) of the activity's class
            // at the host, and LQNS the activity's proc-utilization. The ratio
            // procUtil/taskUtil this loop used to write is a fraction of the TASK's load, not a
            // utilization: it read 1 for every activity alone on its task (0.25 after the
            // per-server division on a 4-server host, against 0.0417 in LN).
            for (int a = 0; a < nacts; a++) {
                result.ULN.set(0, ashift + a, activityProcUtil[a]);
            }

            // see _kb/09-ldes-and-cache.md (Layered (LN) engine: Solver_ssj_ln.java notes)
            if (cacheStateByTask != null) {
                for (CacheAccess ca : cacheAccessByDriver.values()) {
                    // Pooled over the replicas of the CacheTask: each holds its own
                    // content, so the reported hit probability is the one a read sees
                    // on average over the replica it is routed to.
                    long reads = 0, hits = 0, misses = 0, delayed = 0;
                    for (LNCacheState cs : ca.caches) {
                        reads += cs.totalReads;
                        hits += cs.totalHits;
                        misses += cs.totalMisses;
                        delayed += cs.totalDelayedHits;
                    }
                    if (reads <= 0) continue;
                    int tidx = (int) lsn.parent.get(0, ca.itemEntryIdx);
                    result.cacheTaskIdx.add(tidx);
                    result.cacheItemEntryIdx.add(ca.itemEntryIdx);
                    result.cacheHitProb.add((double) hits / reads);
                    result.cacheMissProb.add((double) misses / reads);
                    result.cacheDelayedProb.add((double) delayed / reads);
                    result.cacheReadRate.add(reads / simTime);
                }
            }

            fillConfidenceIntervals(result);
            return result;
        }

        // ==================== Event Classes ====================

        /**
         * A powered-down task thread finishes its cold start and becomes ACTIVE.
         *
         * <p>The request that woke it is waiting in the task queue, so the thread
         * takes the head of that queue under whatever discipline the task declares.
         * If the queue has drained meanwhile the thread simply stays ACTIVE and idle;
         * it does NOT re-enter the delay-off cycle here, because it has not yet served
         * anything and the countdown starts from a completion.</p>
         */
        private class TaskSetupComplete extends SimEvent {
            @Override
            protected double slotPhase() {
                return 2.0;
            }

            final int t;
            final int ts;
            final int thread;

            TaskSetupComplete(int t, int ts, int thread) {
                this.t = t;
                this.ts = ts;
                this.thread = thread;
            }

            @Override
            public void actions() {
                if (taskThreadState[ts][thread] != THREAD_SETUP) {
                    return;
                }
                taskThreadState[ts][thread] = THREAD_ACTIVE;
                int tidx = tshift + t;
                if (!taskThreadBusy[ts][thread] && !taskQueues[ts].isEmpty()) {
                    LNRequest next = taskQueues[ts].poll();
                    // A cold wait is charged from the request's arrival; a request that queued
                    // behind busy threads only from the instant this thread powered up.
                    double from = next.coldWait ? next.taskArrivalTime
                            : Math.max(next.taskArrivalTime, taskSetupStart[ts][thread]);
                    holdThread(tidx, ts, thread, next, from);
                }
            }
        }

        /** An idle task thread's countdown expires and the thread powers off. */
        private class TaskDelayoffComplete extends SimEvent {
            @Override
            protected double slotPhase() {
                return 3.0;
            }

            final int ts;
            final int thread;

            TaskDelayoffComplete(int ts, int thread) {
                this.ts = ts;
                this.thread = thread;
            }

            @Override
            public void actions() {
                if (taskThreadState[ts][thread] != THREAD_DELAYOFF) {
                    return;
                }
                taskThreadState[ts][thread] = THREAD_OFF;
                taskPendingDelayoff[ts][thread] = null;
            }
        }

        private class RefTaskThinkComplete extends SimEvent {
            @Override
            protected double slotPhase() {
                return 1.0;
            }

            private final int tidx;
            private final int entryIdx;
            private final int rep;

            public RefTaskThinkComplete(int tidx, int entryIdx, int rep) {
                this.tidx = tidx;
                this.entryIdx = entryIdx;
                this.rep = rep;
            }

            @Override
            public void actions() {
                LNRequest request = createRequest(entryIdx, CallType.ASYNC, -1L, -1);
                request.taskReplica = rep;
                arriveAtTask(tidx, request);
            }
        }

        /**
         * An open (Poisson) arrival to an entry: dispatches one open-class request
         * (no caller) to the entry's task, then schedules the next arrival from the
         * entry's exponential inter-arrival distribution.
         */
        private class OpenArrival extends SimEvent {
            @Override
            protected double slotPhase() {
                return 5.0;
            }

            private final int entryIdx;
            private final int rep;

            public OpenArrival(int entryIdx, int rep) {
                this.entryIdx = entryIdx;
                this.rep = rep;
            }

            @Override
            public void actions() {
                int tidx = (int) lsn.parent.get(0, entryIdx);
                LNRequest request = createRequest(entryIdx, CallType.ASYNC, -1L, -1);
                request.taskReplica = rep;
                arriveAtTask(tidx, request);
                @SuppressWarnings("deprecation")
                Distribution arr = lsn.arrival.get(entryIdx);
                if (arr != null) {
                    new OpenArrival(entryIdx, rep).schedule(sampleArrival(entryIdx, rep));
                }
            }
        }

        private void scheduleNextRefTaskRequest(int tidx, int entryIdx, int rep) {
            double thinkTime = sampleThinkTime(tidx, rep);
            new RefTaskThinkComplete(tidx, entryIdx, rep).schedule(thinkTime);
        }

        private class ActivityHostComplete extends SimEvent {
            @Override
            protected double slotPhase() {
                return 0.0;
            }

            private final HostRequest hostRequest;
            private final int hidx;

            public ActivityHostComplete(HostRequest hostRequest, int hidx) {
                this.hostRequest = hostRequest;
                this.hidx = hidx;
            }

            @Override
            public void actions() {
                completeActivityHostDemand(hostRequest, hidx);
            }
        }

        private class ActivityThinkComplete extends SimEvent {
            @Override
            protected double slotPhase() {
                return 4.0;
            }

            private final LNRequest request;
            private final int aidx;

            public ActivityThinkComplete(LNRequest request, int aidx) {
                this.request = request;
                this.aidx = aidx;
            }

            @Override
            public void actions() {
                executeActivityCalls(request, aidx);
            }
        }

        private class PSUpdateEvent extends SimEvent {
            private final int h;
            private final int hs;
            private final int hidx;

            public PSUpdateEvent(int h, int hs, int hidx) {
                this.h = h;
                this.hs = hs;
                this.hidx = hidx;
            }

            @Override
            public void actions() {
                processPSCompletions(h, hs, hidx);
            }
        }
    }
}

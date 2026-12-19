/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes;

import jline.lang.layered.LayeredNetworkStruct;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

/**
 * Result container for LayeredNetwork LDES simulation.
 *
 * Metrics are indexed by LQN element type, in the 0-based index space of
 * {@link LayeredNetworkStruct}:
 * - Hosts: indices hshift to hshift+nhosts-1 (hshift = 0)
 * - Tasks: indices tshift to tshift+ntasks-1
 * - Entries: indices eshift to eshift+nentries-1
 * - Activities: indices ashift to ashift+nacts-1
 *
 * <p>Calls have no room in that space -- cshift is nidx -- so the per-call
 * metrics are separate vectors, indexed by the call's own 0-based index in
 * {@code 0..ncalls-1}, the same one that keys {@code lsn.calltype} and that
 * {@code lsn.callsof} lists.</p>
 */
public class LNLDESResult extends SolverResult {

    /** LQN structure reference */
    public LayeredNetworkStruct lsn;

    /**
     * Why the layered run stopped: "max_events" (the activity-completion budget,
     * options.samples or LDESOptions.maxSimEvents, was spent) or "max_time" (a
     * wall-clock budget, --maxtime or options.timeout, cut it short, in which case
     * the metrics are the interim estimates). JSON key "stoppingReason", as in the
     * Network document.
     */
    public String stoppingReason = "max_events";

    /** Queue length per LQN element [1 x nidx] */
    public Matrix QLN;

    /** Utilization per LQN element [1 x nidx] */
    public Matrix ULN;

    /** Response time per LQN element [1 x nidx] */
    public Matrix RLN;

    /** Residence/waiting time per LQN element [1 x nidx] */
    public Matrix WLN;

    /** Throughput per LQN element [1 x nidx] */
    public Matrix TLN;

    /** Arrival rate per LQN element [1 x nidx] */
    public Matrix ALN;

    /**
     * Mean think time of a task, at task indices and zero elsewhere [1 x nidx].
     *
     * <p>The time a thread of the task spends holding no request, per completion:
     * {@code Z(t) = (N(t) - sum_k B(t,k)) / X(t)}, with the pool size, the
     * occupancy and the throughput all totalled over the replicas. It is the
     * think time SolverLN reaches by iterating updateThinkTimes, here observed
     * from the sample path instead. A task with an unbounded thread pool has no
     * pool for the law to close on and reports zero.</p>
     */
    public Matrix ZLN;

    /**
     * Per-call occupancy of the callee's thread pool, in job units [1 x ncalls].
     *
     * <p>{@code U(c)} is the mean number of threads of the called task that are
     * held on behalf of call {@code c} -- the {@code B(t,k)} of the thread-pool
     * Little's law {@code X(t)*(Z(t)+z(t)) + sum_k B(t,k) = N(t)}, with the
     * caller classes {@code k} being the calls that reach {@code t}. Summing
     * this over the calls into a task and adding {@link #UEntryClassLN} over its
     * entries gives the task's own occupancy.</p>
     */
    public Matrix UCallLN;

    /**
     * Rate at which each call is dispatched [1 x ncalls].
     *
     * <p>Counted where the CALLER issues it, so that an asynchronous call -- which
     * nobody waits for and which therefore never returns -- still registers. This
     * is the {@code X(c)} of the call-flow law {@code X(c) = X(src(c))*y(c)}.</p>
     */
    public Matrix TCallLN;

    /**
     * Occupancy contributed by an entry's OWN request stream, in job units
     * [1 x nentries], indexed by local entry index.
     *
     * <p>A reference task cycles on its own entries and an open arrival drives an
     * entry from outside; either way the resulting request holds a thread exactly
     * as a call does, and so enters the thread-pool law as its own caller class.
     * Zero for an entry reached only by calls.</p>
     */
    public Matrix UEntryClassLN;

    /**
     * Every per-request entry response time observed after warmup [1 x nentries],
     * indexed by the entry's LOCAL index (0..nentries-1), null when the run kept
     * none.
     *
     * <p>{@link #RLN} is the mean of these; this is the sample itself, which is
     * what an empirical CDF has to be built from. A simulator must report what it
     * OBSERVED: fitting a law to the mean says nothing about the tail, which is
     * the whole reason to ask a simulator for a distribution.</p>
     */
    public java.util.List<Double>[] entryRespTimeSamples;

    /** Queue length confidence interval half-widths [1 x nidx] */
    public Matrix QLNCI;

    /** Utilization confidence interval half-widths [1 x nidx] */
    public Matrix ULNCI;

    /** Response time confidence interval half-widths [1 x nidx] */
    public Matrix RLNCI;

    /** Throughput confidence interval half-widths [1 x nidx] */
    public Matrix TLNCI;

    // --- TRANSIENT SERIES (options.timespan finite, CLI --timespan; 2026-12-14) ---
    // The time vector is SolverResult.t, (tranobs+1) x 1: the uniform grid
    // k*T/tranobs, k = 0..tranobs, T = timespan[1], from the engine's initial state
    // (empty system, every reference user thinking). Each series below is
    // [tranobs+1 x nidx]: ROW k is the time instant t(k), COLUMN i the LQN element of
    // the same 0-based index QLN uses (hosts, tasks, entries, activities). Row 0 is the
    // start state (all zero); row k >= 1 is the bucket ((k-1)T/n, kT/n] with the
    // definitions of the steady-state means, totals over replicas included: QLNt the
    // occupancy (0 at a processor), TLNt the completion rate, ULNt RAW like ULN (busy
    // servers at a processor, sum X(a)*D(a) at a task, entry and activity, undivided
    // by the host multiplicity). With replications R >= 2 they are the ensemble means
    // over R independent paths. A bucket a wall-clock budget cut off is NaN. Null on a
    // steady-state run.

    /** Transient queue length per bucket and element [ntimes x nidx], null in steady state. */
    public Matrix QLNt;

    /** Transient utilization per bucket and element, raw like ULN [ntimes x nidx]. */
    public Matrix ULNt;

    /** Transient throughput per bucket and element [ntimes x nidx]. */
    public Matrix TLNt;

    /**
     * Half-widths of QLNt/ULNt/TLNt across the replications, t_{R-1} * sd / sqrt(R) at
     * level options.confint (0.95 when unset) [ntimes x nidx]; null for a single path.
     */
    public Matrix QLNtCI, ULNtCI, TLNtCI;

    /** Number of independent paths the transient series average (0 in steady state). */
    public int tranReplications = 0;

    // --- Per-CacheTask metrics for LCQ models (getAvgCacheTable). Parallel lists,
    // one entry per (CacheTask, ItemEntry) read. Empty when the LQN has no cache. ---
    /** CacheTask absolute LQN index for each cache read. */
    public java.util.List<Integer> cacheTaskIdx = new java.util.ArrayList<Integer>();
    /** ItemEntry absolute LQN index for each cache read. */
    public java.util.List<Integer> cacheItemEntryIdx = new java.util.ArrayList<Integer>();
    /** True-hit probability (excludes delayed hits). */
    public java.util.List<Double> cacheHitProb = new java.util.ArrayList<Double>();
    /** Miss probability. */
    public java.util.List<Double> cacheMissProb = new java.util.ArrayList<Double>();
    /** Delayed-hit probability (0 when no retrieval system). */
    public java.util.List<Double> cacheDelayedProb = new java.util.ArrayList<Double>();
    /** Read throughput (reads per unit time) into this cache. */
    public java.util.List<Double> cacheReadRate = new java.util.ArrayList<Double>();

    public LNLDESResult() {
        super();
    }
}

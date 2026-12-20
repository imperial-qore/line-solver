/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ldes;

/**
 * Response time percentiles of one (station, class) pair measured by LDES, with
 * confidence intervals.
 *
 * <p>Returned by {@link SolverLDES#getPerctRespT(double[])}. The point estimates
 * and intervals come from FQUEST (one run) or FIRQUEST (independent
 * replications), applied to the departure-ordered per-job response times; see
 * {@link jline.api.sim.Sim_fquest} and {@link jline.api.sim.Sim_firquest}.
 *
 * <p>When the pair has too few observations for the procedure, {@link #values}
 * holds the empirical quantile of all its samples and the interval fields are
 * NaN, since no interval can be justified.
 */
public class LDESPercentileResult {
    /** Node name of the station. */
    public final String station;
    /** Name of the job class. */
    public final String jobClass;
    /** Zero-based station index. */
    public final int stationIndex;
    /** Zero-based class index. */
    public final int classIndex;
    /** Percentile levels, as fractions in (0,1). */
    public final double[] percentiles;
    /** Point estimates of the response time percentiles. */
    public final double[] values;
    /** Lower confidence limits, NaN when no interval could be formed. */
    public final double[] lower;
    /** Upper confidence limits, NaN when no interval could be formed. */
    public final double[] upper;
    /** Half widths, NaN when no interval could be formed. */
    public final double[] halfwidth;
    /** Per percentile, true when the procedure fell back to its heuristic interval. */
    public final boolean[] heuristic;
    /** Confidence level of the intervals. */
    public final double level;
    /** Procedure used: "fquest" or "firquest". */
    public final String method;
    /** Observations used: the sample size, or R times the trimmed replication length. */
    public final int samples;

    public LDESPercentileResult(String station, String jobClass, int stationIndex, int classIndex,
                                double[] percentiles, double[] values, double[] lower,
                                double[] upper, double[] halfwidth, boolean[] heuristic,
                                double level, String method, int samples) {
        this.station = station;
        this.jobClass = jobClass;
        this.stationIndex = stationIndex;
        this.classIndex = classIndex;
        this.percentiles = percentiles;
        this.values = values;
        this.lower = lower;
        this.upper = upper;
        this.halfwidth = halfwidth;
        this.heuristic = heuristic;
        this.level = level;
        this.method = method;
        this.samples = samples;
    }
}

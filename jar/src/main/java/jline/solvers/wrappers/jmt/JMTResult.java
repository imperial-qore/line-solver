/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.wrappers.jmt;

import jline.lang.Metric;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

public class JMTResult extends SolverResult {

    // The following field is used only by the JMT solver.
    public List<Metric> metrics = new ArrayList<>();
    public double logNormConstAggr;

    /**
     * Cache node throughputs [nnodes x nclasses].
     * Stores the throughput values for cache nodes directly from simulation results.
     * Non-cache nodes will have 0 values. This is used to override the computed
     * values in getAvgNode() since cache throughputs from simulation are more accurate.
     */
    public Matrix cacheTN;

    /**
     * Cache node arrival rates [nnodes x nclasses].
     * Stores the arrival rate values for cache nodes directly from simulation results.
     */
    public Matrix cacheAN;

    /**
     * List of cache node indices in the network.
     */
    public List<Integer> cacheNodeIndices = new ArrayList<>();
    
    /**
     * Result class for transient probability analysis of aggregated states.
     */
    public static class TransientProbabilityResult extends jline.solvers.TransientProbabilityResult {

        public TransientProbabilityResult() {
            super();
        }

        public TransientProbabilityResult(Matrix Pi_t, Matrix SSnode_a) {
            super(Pi_t, SSnode_a);
        }
    }
}

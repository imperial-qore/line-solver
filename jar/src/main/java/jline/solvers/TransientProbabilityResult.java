/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers;

import jline.util.matrix.Matrix;

/**
 * Transient probabilities of the per-class aggregate states at a station, the two
 * outputs {@code [Pi_t, SSnode_a]} of MATLAB's {@code getTranProbAggr}.
 *
 * <p>{@code Pi_t} is {@code [t, pi_t]}: column 0 holds the time points and
 * {@code Pi_t(k, 1+j)} is the probability of state j at the k-th time point.
 * {@code SSnode_a(j, r)} is the number of class-r jobs at the station in state j.</p>
 */
public class TransientProbabilityResult {
    public Matrix Pi_t;      // Time-probability matrix [time, probability]
    public Matrix SSnode_a;  // Aggregated state space for the node

    public TransientProbabilityResult() {
        this.Pi_t = new Matrix(0, 0);
        this.SSnode_a = new Matrix(0, 0);
    }

    public TransientProbabilityResult(Matrix Pi_t, Matrix SSnode_a) {
        this.Pi_t = Pi_t;
        this.SSnode_a = SSnode_a;
    }
}

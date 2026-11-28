/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

/**
 * Mean-value metrics of a single-server queue: the four outputs [W, Wq, U, Q]
 * of the MATLAB qsys_mxg1, qsys_mg1_vacation and qsys_mg1_breakdown.
 */
public class QsysMeanValueResult {
    /** Mean response (sojourn) time of an arbitrary job. */
    public final double W;
    /** Mean time of an arbitrary job in the system and not in service. */
    public final double Wq;
    /** Server utilization (fraction of time doing work). */
    public final double U;
    /** Mean number of jobs in the system. */
    public final double Q;

    public QsysMeanValueResult(double W, double Wq, double U, double Q) {
        this.W = W;
        this.Wq = Wq;
        this.U = U;
        this.Q = Q;
    }
}

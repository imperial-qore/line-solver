/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.io.Serializable;

/**
 * Return value of {@link Qsys_mgck_sync}, mirroring the MATLAB result struct of
 * {@code qsys_mgck_sync.m} field for field.
 */
public final class QsysMgckSyncResult implements Serializable {

    private static final long serialVersionUID = 1L;

    /** 1 x (K+1), P(n jobs in system), n = 0..K. */
    public double[] queueLengthDist;
    /** P(idle). */
    public double p0;
    /** P(full). */
    public double pK;
    /** Mean number in system. */
    public double meanQueueLength;
    /** Mean number waiting. */
    public double meanQueueLengthQ;
    /** lambda*(1-pK). */
    public double throughput;
    /** pK, by PASTA. */
    public double lossProbability;
    /** meanQueueLength/throughput (Little). */
    public double meanSojournTime;
    /** meanQueueLengthQ/throughput. */
    public double meanWaitingTime;
    /** Mean busy servers / c in the synchronized model. */
    public double utilization;
    /** "faster" or "slower". */
    public String variant;
    /** Number of phases of the synchronous phase expansion, 0 without expansion. */
    public int nphases;
    /** Number of states of the synchronized process. */
    public int stateSpaceSize;
    /** Name of the analyzer that produced this result. */
    public String analyzer;
}

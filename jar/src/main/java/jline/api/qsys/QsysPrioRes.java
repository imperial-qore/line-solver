/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.Map;

import jline.util.matrix.Matrix;

/**
 * The outputs [W, rho, res] of a multiclass closed form whose MATLAB twin
 * returns the per-class sojourn times W, the M/M/1-equivalent load
 * rho = Q/(1+Q) and a struct of extra measures (qsys_mg1_prio_pr,
 * qsys_mmc_prio, qsys_mg1_sjf).
 */
public class QsysPrioRes {
    /** Per-class mean sojourn times (column). */
    public final Matrix W;
    /** M/M/1-equivalent load Q/(1+Q). */
    public final double rho;
    /** The extra measures (MATLAB res struct). */
    public final Map<String, Object> res;

    public QsysPrioRes(Matrix W, double rho, Map<String, Object> res) {
        this.W = W;
        this.rho = rho;
        this.res = res;
    }
}

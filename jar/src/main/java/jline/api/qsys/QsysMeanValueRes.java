/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

import java.util.Map;

/**
 * The outputs [W, Wq, U, Q, res] of a single-server closed form whose MATLAB
 * twin also returns a struct of extra measures (qsys_mg1_setup,
 * qsys_mg1_exceptional): the four mean values plus that struct, with the
 * MATLAB field names as keys.
 */
public class QsysMeanValueRes extends QsysMeanValueResult {
    /** The extra measures (MATLAB res struct). */
    public final Map<String, Object> res;

    public QsysMeanValueRes(double W, double Wq, double U, double Q, Map<String, Object> res) {
        super(W, Wq, U, Q);
        this.res = res;
    }
}

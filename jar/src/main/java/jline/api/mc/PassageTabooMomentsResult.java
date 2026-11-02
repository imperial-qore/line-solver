/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

/**
 * Conditional passage-time moments under a taboo set, E[T^k | B before C].
 *
 * <p>{@link #mall} is zero on B and NaN where B cannot be entered before C, since
 * the conditional moment is then undefined; {@link #m} is NaN when B is never
 * entered first under pi0.
 */
public class PassageTabooMomentsResult extends PassageMomentsResult {
    /** (nstates x 1) probability of entering B before C from each state. */
    public final Matrix pB;

    public PassageTabooMomentsResult(Matrix mall, double[] m, Matrix pB) {
        super(mall, m);
        this.pB = pB;
    }
}

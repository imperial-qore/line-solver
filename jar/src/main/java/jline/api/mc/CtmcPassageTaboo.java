/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

/**
 * First passage into a target set B under a taboo set C, the {@code out} struct
 * of the reference together with the defective law on the requested grid.
 *
 * <p>F(t) = Pr{B is entered by time t, and C is not entered before B} tends to
 * {@link #reachProb} rather than to one. With K the transient states,
 * F(t) = atom + alpha (-S)^-1 (I - exp(St)) sB and f(t) = alpha exp(St) sB.
 *
 * <p>ALPHA IS DELIBERATELY NOT NORMALIZED, as in {@link CtmcPassagePh}: the mass
 * of pi0 on B is the atom at zero, and the mass on C and on the states reaching
 * neither set is the passage already lost.
 */
public class CtmcPassageTaboo {
    /** The time grid, as passed (may be empty). */
    public final double[] t;
    /** The defective cumulative distribution on that grid. */
    public final double[] F;
    /** Its density on that grid. */
    public final double[] f;
    /** Mass of pi0 already inside the target: F(0). */
    public final double atom;
    /** Probability of entering B before C under pi0. */
    public final double reachProb;
    /** Probability of entering C before B under pi0. */
    public final double tabooProb;
    /** (n x 1) probability of entering B before C from each state. */
    public final Matrix pB;
    /** (n x 1) probability of entering C before B from each state. */
    public final Matrix pC;
    /** pi0 restricted to the transient block, UNNORMALIZED. */
    public final Matrix alpha;
    /** Sub-generator Q(K,K) on the transient block. */
    public final Matrix S;
    /** Exit-rate column into B from the transient block. */
    public final Matrix sB;
    /** Exit-rate column into C from the transient block. */
    public final Matrix sC;
    /** Row of S to state index of Q (0-based). */
    public final int[] keep;
    /** Sorted target indices (0-based). */
    public final int[] target;
    /** Sorted taboo indices with the target removed (0-based). */
    public final int[] taboo;
    /** The method that produced F and f: "expm" or "lt". */
    public final String method;

    public CtmcPassageTaboo(double[] t, double[] F, double[] f, double atom, double reachProb,
                            double tabooProb, Matrix pB, Matrix pC, Matrix alpha, Matrix S,
                            Matrix sB, Matrix sC, int[] keep, int[] target, int[] taboo,
                            String method) {
        this.t = t;
        this.F = F;
        this.f = f;
        this.atom = atom;
        this.reachProb = reachProb;
        this.tabooProb = tabooProb;
        this.pB = pB;
        this.pC = pC;
        this.alpha = alpha;
        this.S = S;
        this.sB = sB;
        this.sC = sC;
        this.keep = keep;
        this.target = target;
        this.taboo = taboo;
        this.method = method;
    }
}

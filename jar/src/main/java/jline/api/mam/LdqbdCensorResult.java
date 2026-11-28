/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mam;

import java.util.List;

import jline.util.matrix.Matrix;

/**
 * Result of {@link LdqbdCensor#ldqbdCensor}: the stationary distribution of a
 * chain of connected LDQBDs and its per-level split.
 */
public final class LdqbdCensorResult {
    private final Matrix pi;
    private final List<List<Matrix>> piCells;

    public LdqbdCensorResult(Matrix pi, List<List<Matrix>> piCells) {
        this.pi = pi;
        this.piCells = piCells;
    }

    /** Stationary distribution, a 1 x n row vector in the ordering of Q. */
    public Matrix getPi() { return pi; }

    /** getPiCells().get(s).get(l) is the stationary row vector of level l of set s. */
    public List<List<Matrix>> getPiCells() { return piCells; }
}

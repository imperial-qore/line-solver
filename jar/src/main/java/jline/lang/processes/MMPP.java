/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import jline.util.matrix.Matrix;

import java.io.Serializable;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Markov-Modulated Poisson Process MMPP(Q, lambda).
 *
 * <p>A modulating CTMC with generator Q emits arrivals at rate lambda(i) while
 * in phase i, so the process IS the {@link MAP} with D0 = Q - diag(lambda) and
 * D1 = diag(lambda). It keeps the MAP name, process type, JSON wire type and
 * feature name, so every consumer of a MAP serves it; {@link MMPP2} is its
 * two-phase case. Mirrors MATLAB MMPP and Python MMPP.
 */
public class MMPP extends MAP implements Serializable {

    /**
     * @param Q      the modulating generator (n x n)
     * @param lambda the per-phase Poisson rates (n entries, row or column)
     */
    public MMPP(Matrix Q, Matrix lambda) {
        super(d0(Q, lambda), d1(lambda));
    }

    private static int order(Matrix Q, Matrix lambda) {
        int n = Q.getNumRows();
        if (Q.getNumCols() != n) {
            line_error(mfilename(new Object() {
            }), "Q must be a square matrix.");
        }
        if (lambda.getNumElements() != n) {
            line_error(mfilename(new Object() {
            }), "lambda must have length " + n + ".");
        }
        for (int i = 0; i < n; i++) {
            if (lambda.get(i) < 0) {
                line_error(mfilename(new Object() {
                }), "lambda must be non-negative.");
            }
        }
        return n;
    }

    private static Matrix d0(Matrix Q, Matrix lambda) {
        int n = order(Q, lambda);
        Matrix D0 = Q.copy();
        for (int i = 0; i < n; i++) {
            D0.set(i, i, Q.get(i, i) - lambda.get(i));
        }
        return D0;
    }

    private static Matrix d1(Matrix lambda) {
        int n = lambda.getNumElements();
        Matrix D1 = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            D1.set(i, i, lambda.get(i));
        }
        return D1;
    }

    /** @return the modulating generator Q = D0 + D1 */
    public Matrix getQ() {
        return D(0).add(1.0, D(1));
    }

    /** @return the per-phase Poisson rates, as a column */
    public Matrix getLambda() {
        int n = D(1).getNumRows();
        Matrix lambda = new Matrix(n, 1);
        for (int i = 0; i < n; i++) {
            lambda.set(i, 0, D(1).get(i, i));
        }
        return lambda;
    }
}

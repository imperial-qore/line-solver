/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.io.Serializable;

import static jline.api.mam.Mmap_timereverse.mmap_timereverse;
import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * A Marked Markov-Modulated Poisson Process (M3PP).
 *
 * <p>It IS a {@link MarkedMAP}, the one whose marked blocks D1k are all diagonal
 * (an arrival never changes the phase), and it takes MarkedMAP's two input
 * layouts under the same rule. Deriving from MarkedMAP gives it the M3A process
 * cell and every consumer that tests {@code instanceof MarkedMAP}:
 * {@code Network.getProcessType} (MMAP), the source and service process
 * readers and {@code Source.setMarkedArrival}. It used to derive from
 * {@link Marked} directly, with private copies of the moment, CDF and sampling
 * code that summed the aggregate D1 together with the per-mark blocks.
 */
public class MarkedMMPP extends MarkedMAP implements Serializable {

    public MarkedMMPP() {
        super();
    }

    /**
     * Constructs a MarkedMMPP from {D0, D1_agg, D11, ..., D1K} (M3A) or
     * {D0, D11, ..., D1K}, told apart as in {@link MarkedMAP#MarkedMAP(MatrixCell)}.
     *
     * @param mmap the process matrices
     */
    public MarkedMMPP(MatrixCell mmap) {
        super(mmap);
        checkDiagonal();
    }

    /**
     * Constructs a MarkedMMPP with an explicit number of marking types, mirroring
     * MATLAB MarkedMMPP(D,K): K == size-2 means M3A layout, K == size-1 the bare one.
     *
     * @param mmap the process matrices
     * @param K    the number of marking types
     */
    public MarkedMMPP(MatrixCell mmap, int K) {
        super(mmap, K);
        checkDiagonal();
    }

    private void checkDiagonal() {
        MatrixCell proc = getProcess();
        for (int k = 1; k < proc.size(); k++) {
            Matrix Dk = proc.get(k);
            for (int i = 0; i < Dk.getNumRows(); i++) {
                for (int j = 0; j < Dk.getNumCols(); j++) {
                    if (i != j && Dk.get(i, j) != 0.0) {
                        line_error(mfilename(new Object() {
                        }), "Non-diagonal elements in the D1k matrices, not a Marked MMPP.");
                    }
                }
            }
        }
    }

    /**
     * The reversal diag(pi)^-1 D1k' diag(pi) of a diagonal block is diagonal, so
     * the reversed process is again a MarkedMMPP.
     */
    @Override
    public MarkedMMPP toTimeReversed() {
        return new MarkedMMPP(mmap_timereverse(this.process));
    }
}

/**
 * @file Quasi-Birth-Death process BMAP/BMAP/1 queue analysis
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import java.util.ArrayList;
import java.util.List;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Qbd_bmapbmap1 {
    private Qbd_bmapbmap1() {}

    /**
     * Result containing QBD matrices for BMAP/BMAP/1 queue.
     */
    public static final class QbdBmapResult {
        public final Matrix A0;
        public final Matrix A_1;
        public final List<Matrix> A1;
        public final Matrix B0;
        public final List<Matrix> B1;

        public QbdBmapResult(Matrix A0, Matrix A_1, List<Matrix> A1, Matrix B0, List<Matrix> B1) {
            this.A0 = A0;
            this.A_1 = A_1;
            this.A1 = A1;
            this.B0 = B0;
            this.B1 = B1;
        }
    }

    /**
     * Set up the level blocks of a BMAP/MAP/1 queue, as MATLAB qbd_bmapbmap1.m:
     * batch arrivals against a MAP service process with single departures
     * (A_1 = I (x) D1s, no batch-size law on the service side despite the
     * name). A batch of size b raises the level by b, so the chain is of M/G/1
     * type with one up-block A1[b] per batch size. B0 = D0a (x) I, the
     * Kronecker PRODUCT, so every level-zero row of [B0, B1] sums to zero.
     * MATLAB also returns A0bar = D0a (x) I as a sixth output; it equals B0 and
     * is not carried here.
     */
    public static QbdBmapResult qbd_bmapbmap1(MatrixCell MAPa, Matrix pbatcha, MatrixCell MAPs) {
        int na = MAPa.get(0).getNumRows();
        int ns = MAPs.get(0).getNumRows();
        int maxbatch = pbatcha.length();

        Matrix IA = Matrix.eye(na);
        Matrix IS = Matrix.eye(ns);

        // Upward transition blocks for each batch size
        List<Matrix> A1 = new ArrayList<Matrix>();
        for (int b = 0; b < maxbatch; b++) {
            Matrix A1_b = MAPa.get(1).scale(pbatcha.get(b)).kron(IS);
            A1.add(A1_b);
        }

        Matrix A0 = MAPa.get(0).kron(IS).add(IA.kron(MAPs.get(0)));
        Matrix A_1 = IA.kron(MAPs.get(1));
        // Kronecker PRODUCT, as qbd_mapmap1's boundary block (ruled 2026-12-05):
        // every level-zero row of [B0, B1] sums to 0. It was the Kronecker SUM
        // krons(D0a, I), which added +1 to every diagonal entry.
        Matrix B0 = MAPa.get(0).kron(IS);

        List<Matrix> B1 = new ArrayList<Matrix>();
        for (int b = 0; b < maxbatch; b++) {
            Matrix B1_b = MAPa.get(1).scale(pbatcha.get(b)).kron(IS);
            B1.add(B1_b);
        }

        return new QbdBmapResult(A0, A_1, A1, B0, B1);
    }
}

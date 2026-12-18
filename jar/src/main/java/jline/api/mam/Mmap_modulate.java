package jline.api.mam;

import java.util.ArrayList;
import java.util.List;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Modulate a family of marked MAPs by an environment chain.
 *
 * <p>Port of {@code matlab/lib/m3a/m3a/mmap/mmap_modulate.m}; the C++ twin is
 * {@code cpp/include/line/api/mam/mmap_modulate.h} and the Python one
 * {@code line_solver.api.mam.mmap_ops.mmap_modulate}.
 *
 * <p>The system sits in environment j for a phase-type holding time HT{j},
 * arriving according to MMAP{j} while it does, and then jumps to environment i
 * with probability P(j,i). Environment j contributes a block of order
 * nh(j) nm(j), with state (holding-time phase, arrival phase):
 * <ul>
 *   <li>diagonal block j of D0: krons(HT0{j}, A0{j}), the two clocks running
 *       together (Kronecker sum);</li>
 *   <li>class block k: I (x) Ak{j}, an arrival leaving the holding-time phase
 *       untouched;</li>
 *   <li>off-diagonal block (j,i) of D0: P(j,i) (HT1{j} (x) I) 1 entry_i with
 *       entry_i = pie(HT{i}) (x) pie(MMAP{i}). The environment switch emits NO
 *       arrival, so these blocks are zero in every class matrix.</li>
 * </ul>
 * A plain MAP ({D0, D1}) is promoted to a one-class MMAP, as the reference
 * does. The result is passed through {@link Mmap_normalize#mmap_normalize}.
 *
 * <p>Until 2026-12-13 this class carried an unrelated invented API
 * (base-by-modulating-MMAP products with a uniform stationary vector as a
 * stand-in and generators whose rows did not sum to zero); it had no callers
 * and no counterpart in any other codebase, and was replaced by this port.
 */
public final class Mmap_modulate {
    private Mmap_modulate() {}

    /**
     * @param P    (J x J) environment transition probabilities
     * @param HT   the J phase-type holding times, each {D0, D1}
     * @param MMAP the J marked arrival processes {D0, D1, D11, ..., D1K}, one per
     *             environment (a plain MAP {D0, D1} is accepted)
     * @return the modulated MMAP {D0, D1, D11, ..., D1K}
     */
    public static MatrixCell mmap_modulate(Matrix P, List<MatrixCell> HT, List<MatrixCell> MMAP) {
        int J = HT.size();
        if (MMAP.size() != J) {
            throw new IllegalArgumentException("The HT and MMAP cell arrays must have the same length.");
        }
        if (J == 0) {
            throw new IllegalArgumentException("mmap_modulate: no environments given.");
        }
        if (P.getNumRows() != J || P.getNumCols() != J) {
            throw new IllegalArgumentException("mmap_modulate: P must be square of the environment count.");
        }

        // Promote a plain MAP to a one-class MMAP, without touching the caller's cell.
        List<MatrixCell> M = new ArrayList<MatrixCell>(J);
        for (int j = 0; j < J; j++) {
            MatrixCell mj = MMAP.get(j);
            if (mj.size() == 2) {
                MatrixCell promoted = new MatrixCell(3);
                promoted.set(0, mj.get(0));
                promoted.set(1, mj.get(1));
                promoted.set(2, mj.get(1));
                mj = promoted;
            }
            M.add(mj);
        }
        int K = M.get(0).size() - 2;
        for (int j = 1; j < J; j++) {
            if (M.get(j).size() - 2 != K) {
                throw new IllegalArgumentException("The MMAPs must have the same number of types.");
            }
        }

        int[] nh = new int[J];
        int[] nm = new int[J];
        int[] nq = new int[J];
        int[] off = new int[J + 1];
        for (int j = 0; j < J; j++) {
            nh[j] = HT.get(j).get(0).getNumRows();
            nm[j] = M.get(j).get(0).getNumRows();
            nq[j] = nh[j] * nm[j];
            off[j + 1] = off[j] + nq[j];
        }
        int N = off[J];

        Matrix D0 = new Matrix(N, N);
        Matrix[] Dc = new Matrix[K];
        for (int k = 0; k < K; k++) {
            Dc[k] = new Matrix(N, N);
        }

        // Entry law of each environment: pie(HT{i}) (x) pie(MMAP{i}).
        Matrix[] entry = new Matrix[J];
        for (int i = 0; i < J; i++) {
            Matrix a = Map_pie.map_pie(HT.get(i).get(0), HT.get(i).get(1));
            Matrix b = Map_pie.map_pie(M.get(i).get(0), M.get(i).get(1));
            entry[i] = a.kron(b);
        }

        for (int j = 0; j < J; j++) {
            Matrix diag = HT.get(j).get(0).krons(M.get(j).get(0));
            setBlock(D0, diag, off[j], off[j]);
            Matrix Ih = Matrix.eye(nh[j]);
            for (int k = 0; k < K; k++) {
                setBlock(Dc[k], Ih.kron(M.get(j).get(2 + k)), off[j], off[j]);
            }

            // Exit rate out of each (phase, phase) pair: (HT1{j} (x) I) 1.
            Matrix exit = HT.get(j).get(1).kron(Matrix.eye(nm[j]));
            double[] exitRow = new double[nq[j]];
            for (int r = 0; r < nq[j]; r++) {
                double s = 0.0;
                for (int c = 0; c < nq[j]; c++) {
                    s += exit.get(r, c);
                }
                exitRow[r] = s;
            }
            for (int i = 0; i < J; i++) {
                if (i == j) continue;
                double pji = P.get(j, i);
                for (int r = 0; r < nq[j]; r++) {
                    for (int c = 0; c < nq[i]; c++) {
                        D0.set(off[j] + r, off[i] + c, pji * exitRow[r] * entry[i].get(0, c));
                    }
                }
            }
        }

        MatrixCell out = new MatrixCell(2 + K);
        Matrix D1 = new Matrix(N, N);
        for (int k = 0; k < K; k++) {
            D1 = D1.add(1.0, Dc[k]);
        }
        out.set(0, D0);
        out.set(1, D1);
        for (int k = 0; k < K; k++) {
            out.set(2 + k, Dc[k]);
        }
        return Mmap_normalize.mmap_normalize(out);
    }

    private static void setBlock(Matrix dst, Matrix src, int r0, int c0) {
        for (int i = 0; i < src.getNumRows(); i++) {
            for (int j = 0; j < src.getNumCols(); j++) {
                dst.set(r0 + i, c0 + j, src.get(i, j));
            }
        }
    }
}

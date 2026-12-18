package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Second-order MMAP mixture: the state records the PREVIOUS and the current
 * class, which lets a mixture reproduce a lag-1 class correlation that an
 * order-1 mixture cannot.
 *
 * <p>Port of {@code matlab/lib/m3a/m3a/mmap/mmap_mixture_order2.m}; the C++ twin
 * is {@code mmap_mixture_order2} in {@code cpp/include/line/api/mam/mmap_modulate.h}.
 *
 * <p>Until 2026-12-13 this class carried an unrelated invented API (a weighted
 * mixture of arbitrary MMAPs reduced to order two, and a grid search for the
 * weights); it had no callers and no counterpart in any other codebase, and was
 * replaced by this port.
 */
public final class Mmap_mixture_order2 {
    private Mmap_mixture_order2() {}

    /**
     * @param PHs (m x m) two-phase components {D0, D1}: PHs[i][j] is the
     *            inter-arrival time of class j when the last arrival was of class i
     * @param P2  (m x m) second-order class transition probabilities
     * @return the MMAP {D0, D1, D11, ..., D1m} of order 2 m^2
     */
    public static MatrixCell mmap_mixture_order2(MatrixCell[][] PHs, Matrix P2) {
        int m = PHs.length;
        if (m == 0) {
            throw new IllegalArgumentException("mmap_mixture_order2: no components given.");
        }
        for (int i = 0; i < m; i++) {
            if (PHs[i].length != m) {
                throw new IllegalArgumentException("mmap_mixture_order2: the component table must be square.");
            }
            for (int j = 0; j < m; j++) {
                if (PHs[i][j].get(0).getNumRows() != 2) {
                    throw new IllegalArgumentException("mmap_mixture_order2: every component must be of order two.");
                }
            }
        }
        if (P2.getNumRows() != m || P2.getNumCols() != m) {
            throw new IllegalArgumentException("mmap_mixture_order2: P2 must be square of the component count.");
        }

        int N = 2 * m * m;
        Matrix D0 = new Matrix(N, N);
        Matrix D1 = new Matrix(N, N);
        Matrix[] Dc = new Matrix[m];
        for (int i = 0; i < m; i++) {
            Dc[i] = new Matrix(N, N);
        }

        // Diagonal blocks: the sojourn generator of each (previous, current) pair.
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                int base = 2 * (i * m + j);
                Matrix S = PHs[i][j].get(0);
                for (int r = 0; r < 2; r++) {
                    for (int c = 0; c < 2; c++) {
                        D0.set(base + r, base + c, S.get(r, c));
                    }
                }
            }
        }

        // A completion in pair (i1,j1) marks class j1 and moves to a pair whose
        // PREVIOUS class is j1, with probability P2(i1, i2).
        for (int i1 = 0; i1 < m; i1++) {
            for (int j1 = 0; j1 < m; j1++) {
                int k1 = i1 * m + j1;
                Matrix S1 = PHs[i1][j1].get(0);
                for (int i2 = 0; i2 < m; i2++) {
                    if (j1 != i2) continue;
                    double p = P2.get(i1, i2);
                    for (int j2 = 0; j2 < m; j2++) {
                        int k2 = i2 * m + j2;
                        Matrix pie = Map_pie.map_pie(PHs[i2][j2]);
                        for (int r = 0; r < 2; r++) {
                            double exit = -(S1.get(r, 0) + S1.get(r, 1));
                            for (int c = 0; c < 2; c++) {
                                double v = p * exit * pie.get(0, c);
                                D1.set(2 * k1 + r, 2 * k2 + c, v);
                                Dc[j1].set(2 * k1 + r, 2 * k2 + c, v);
                            }
                        }
                    }
                }
            }
        }

        // Normalize the diagonal of D0 so that D0 + D1 has zero row sums.
        for (int i = 0; i < N; i++) {
            D0.set(i, i, 0.0);
        }
        for (int i = 0; i < N; i++) {
            double s = 0.0;
            for (int j = 0; j < N; j++) {
                s += D0.get(i, j) + D1.get(i, j);
            }
            D0.set(i, i, -s);
        }

        MatrixCell out = new MatrixCell(2 + m);
        out.set(0, D0);
        out.set(1, D1);
        for (int i = 0; i < m; i++) {
            out.set(2 + i, Dc[i]);
        }
        return out;
    }
}

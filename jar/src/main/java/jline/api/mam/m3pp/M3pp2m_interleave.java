/**
 * @file M3PP(2,m) interleaved MMAP construction
 *
 * @since LINE 3.0
 */
package jline.api.mam.m3pp;

import java.util.ArrayList;
import java.util.List;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class M3pp2m_interleave {
    private M3pp2m_interleave() {}

    /**
     * Computes the interleaved MMAP obtained by multiple M3PP(2,m).
     */
    public static MatrixCell m3pp2m_interleave(List<MatrixCell> m3pps) {
        if (m3pps.isEmpty()) {
            throw new IllegalArgumentException("Cannot interleave empty list of M3PPs");
        }

        if (m3pps.size() == 1) {
            return m3pps.get(0);
        }

        int L = m3pps.size();

        // a one-phase component is a marked Poisson flow (what m3pp2m_fitc returns when
        // the flow is not overdispersed): it switches no level and fires at every level
        boolean[] deg = new boolean[L];
        boolean allDeg = true;
        for (int i = 0; i < L; i++) {
            deg[i] = m3pps.get(i).get(0).getNumRows() == 1;
            allDeg = allDeg && deg[i];
        }
        if (allDeg) {
            List<Matrix> marks = new ArrayList<Matrix>();
            for (int i = 0; i < L; i++) {
                for (int j = 2; j < m3pps.get(i).size(); j++) {
                    marks.add(m3pps.get(i).get(j));
                }
            }
            MatrixCell poisson = new MatrixCell(2 + marks.size());
            double total = 0.0;
            for (int c = 0; c < marks.size(); c++) {
                poisson.set(2 + c, marks.get(c).copy());
                total += marks.get(c).get(0, 0);
            }
            Matrix D1p = new Matrix(1, 1);
            D1p.set(0, 0, total);
            Matrix D0p = new Matrix(1, 1);
            D0p.set(0, 0, -total);
            poisson.set(0, D0p);
            poisson.set(1, D1p);
            return poisson;
        }

        double[][] r = new double[2][L];

        // Compute r[0][i] for i = L down to 1
        for (int i = L - 1; i >= 0; i--) {
            if (deg[i]) {
                continue;
            }
            r[0][i] = m3pps.get(i).get(0).get(0, 1);
            for (int j = i + 1; j < L; j++) {
                r[0][i] -= r[0][j];
            }
        }

        // Compute r[1][i] for i = 1 to L
        for (int i = 0; i < L; i++) {
            if (deg[i]) {
                continue;
            }
            r[1][i] = m3pps.get(i).get(0).get(1, 0);
            for (int j = 0; j < i; j++) {
                r[1][i] -= r[1][j];
            }
        }

        // Compute total number of class matrices M
        int M = 0;
        for (int i = 0; i < L; i++) {
            M += m3pps.get(i).size() - 2;
        }

        // Create interleaved MMAP with n = 2 + (L-1) states
        int n = 2 + (L - 1);
        MatrixCell interleavedMmap = new MatrixCell(2 + M);

        // Initialize D0 matrix
        Matrix D0 = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (j > i) {
                    D0.set(i, j, r[0][j - 1]);
                } else if (j < i) {
                    D0.set(i, j, r[1][j]);
                }
            }
        }
        interleavedMmap.set(0, D0);

        // Create class matrices D1c
        int classIndex = 0;
        for (int i = 0; i < L; i++) {
            MatrixCell currentM3pp = m3pps.get(i);
            int numClasses = currentM3pp.size() - 2;

            for (int j = 0; j < numClasses; j++) {
                Matrix Dic = new Matrix(n, n);

                for (int h = 0; h < n; h++) {
                    if (h <= i || deg[i]) {
                        Dic.set(h, h, currentM3pp.get(2 + j).get(0, 0));
                    } else {
                        Dic.set(h, h, currentM3pp.get(2 + j).get(1, 1));
                    }
                }

                interleavedMmap.set(2 + classIndex, Dic);
                classIndex++;
            }
        }

        // Compute total D1 matrix
        Matrix D1 = new Matrix(n, n);
        for (int i = 0; i < M; i++) {
            Matrix classMatrix = interleavedMmap.get(2 + i);
            for (int row = 0; row < n; row++) {
                for (int col = 0; col < n; col++) {
                    D1.set(row, col, D1.get(row, col) + classMatrix.get(row, col));
                }
            }
        }
        interleavedMmap.set(1, D1);

        // Set diagonal elements of D0 to ensure stochastic property
        for (int h = 0; h < n; h++) {
            double rowSum = 0.0;
            for (int j = 0; j < n; j++) {
                if (h != j) {
                    rowSum += D0.get(h, j);
                }
            }
            rowSum += D1.get(h, h);
            D0.set(h, h, -rowSum);
        }

        return interleavedMmap;
    }
}

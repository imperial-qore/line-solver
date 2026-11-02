/**
 * @file Markov-Modulated Deterministic Process feasibility check
 *
 * Port of MATLAB mmdp_isfeasible.m.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.Matrix;

public final class Mmdp_isfeasible {
    private Mmdp_isfeasible() {}

    /**
     * Checks if (Q, R) defines a valid Markov-Modulated Deterministic Process (MMDP):
     * Q must be a square generator (non-positive diagonal, non-negative off-diagonal,
     * zero row sums) and R an n x n diagonal matrix with non-negative entries.
     *
     * @param Q n x n generator matrix
     * @param R n x n diagonal rate matrix
     * @return true if (Q, R) defines a valid MMDP
     */
    public static boolean mmdp_isfeasible(Matrix Q, Matrix R) {
        double tol = 1e-10;

        // Q must be square
        int n = Q.getNumRows();
        int m = Q.getNumCols();
        if (n != m) {
            return false;
        }

        // Q must be a valid generator
        for (int i = 0; i < n; i++) {
            // Diagonal elements must be non-positive
            if (Q.get(i, i) > tol) {
                return false;
            }
            // Off-diagonal elements must be non-negative
            double rowSum = 0.0;
            for (int j = 0; j < n; j++) {
                if (i != j && Q.get(i, j) < -tol) {
                    return false;
                }
                rowSum += Q.get(i, j);
            }
            // Row sums must be zero (or close to zero)
            if (Math.abs(rowSum) > tol) {
                return false;
            }
        }

        // R must be n x n
        if (R.getNumRows() != n || R.getNumCols() != n) {
            return false;
        }

        // R must be diagonal with non-negative entries
        for (int i = 0; i < n; i++) {
            if (R.get(i, i) < -tol) {
                return false;
            }
            for (int j = 0; j < n; j++) {
                if (i != j && Math.abs(R.get(i, j)) > tol) {
                    return false;
                }
            }
        }

        return true;
    }
}

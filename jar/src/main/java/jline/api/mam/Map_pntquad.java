/**
 * @file Markovian Arrival Process point process probability computation using quadrature
 *
 * Computes MAP point process probabilities from the counting-process forward equations,
 * solved exactly as the matrix exponential of their block upper-bidiagonal generator.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.Pair;
import jline.util.matrix.Matrix;

public final class Map_pntquad {
    private Map_pntquad() {}

    /**
     * Compute MAP point process probabilities by solving the counting-process
     * forward equations (the reference integrates them with ode45; here they are
     * solved exactly through the matrix exponential of their generator).
     *
     * @param MAP MAP process as Matrix[] where MAP[0] = D0 and MAP[1] = D1
     * @param na  Maximum number of arrivals to consider
     * @param t   Time interval
     * @return Pair&lt;Matrix, Matrix&gt; containing (Pnt, S) where:
     *         Pnt: Probability matrix for exactly na arrivals
     *         S: Verification sum matrix (should sum to identity)
     */
    public static Pair<Matrix, Matrix> map_pntquad(Matrix[] MAP, int na, double t) {
        if (MAP.length != 2) {
            throw new IllegalArgumentException("MAP must contain exactly 2 matrices [D0, D1]");
        }

        Matrix D0 = MAP[0];
        Matrix D1 = MAP[1];
        int Ki = D0.getNumRows();

        if (D0.getNumCols() != Ki || D1.getNumRows() != Ki || D1.getNumCols() != Ki) {
            throw new IllegalArgumentException("D0 and D1 must be square matrices of the same size");
        }

        // The forward equations dP_0/dt = P_0 D0, dP_n/dt = P_n D0 + P_{n-1} D1
        // with P_0(0) = I, P_n(0) = 0 are LINEAR with the block upper-bidiagonal
        // generator Q = [D0 D1; D0 D1; ...; D0] of the count truncated at na.
        // The truncation is exact for n <= na (Q is block upper-triangular), so
        // [P_0(t) ... P_na(t)] is the first block row of expm(Q t): the solution
        // the reference's ode45 approximates at RelTol/AbsTol 1e-10.
        int dim = Ki * (na + 1);
        Matrix Qt = new Matrix(dim, dim);
        for (int n = 0; n <= na; n++) {
            int r0 = n * Ki;
            for (int i = 0; i < Ki; i++) {
                for (int j = 0; j < Ki; j++) {
                    Qt.set(r0 + i, r0 + j, D0.get(i, j) * t);
                    if (n < na) {
                        Qt.set(r0 + i, r0 + Ki + j, D1.get(i, j) * t);
                    }
                }
            }
        }
        Matrix E = Qt.expm();

        Matrix Pnt = new Matrix(Ki, Ki);
        Matrix S = new Matrix(Ki, Ki);
        for (int n = 0; n <= na; n++) {
            Matrix Pn = new Matrix(Ki, Ki);
            for (int i = 0; i < Ki; i++) {
                for (int j = 0; j < Ki; j++) {
                    Pn.set(i, j, E.get(i, n * Ki + j));
                }
            }
            S.addEq(Pn);
            if (n == na) {
                Pnt = Pn;
            }
        }

        return new Pair<Matrix, Matrix>(Pnt, S);
    }
}

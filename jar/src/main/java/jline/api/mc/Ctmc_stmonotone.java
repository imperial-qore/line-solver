package jline.api.mc;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

/**
 * St-monotone upper bounds of Markov chains (Abu-Amsha and Vincent 1998, as
 * restated in Busic and Fourneau, SAINT-W 2005, Algorithm 1).
 *
 * <p>Twins: MATLAB {@code matlab/src/api/mc/ctmc_stmonotone.m} and
 * {@code dtmc_stmonotone.m}, python {@code line_solver.api.mc.stmonotone},
 * C++ {@code line/api/mc/ctmc_stmonotone.h}.
 */
public final class Ctmc_stmonotone {
    private Ctmc_stmonotone() {}

    /**
     * St-monotone upper bound of a CTMC. The generator Q (states in increasing
     * order) is uniformized at q = max|Q| (q = 1 when Q is all zero), the chain
     * P = I + Q/q is repaired with dtmc_makestochastic, bounded with
     * {@link #dtmc_stmonotone} and mapped back to the generator
     * QUB = q*(Pub - I). The stationary vector of QUB st-dominates that of Q,
     * and QUB equals Q when I + Q/q is already st-monotone.
     *
     * @param Q infinitesimal generator, states in increasing order
     * @return the st-monotone upper-bounding generator, on the time scale of Q
     */
    public static Matrix ctmc_stmonotone(Matrix Q) {
        int n = checkSquare(Q);
        double q = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                q = Math.max(q, Math.abs(Q.get(i, j)));
            }
        }
        if (q == 0) {
            q = 1.0;
        }
        Matrix P = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                P.set(i, j, (i == j ? 1.0 : 0.0) + Q.get(i, j) / q);
            }
        }
        Matrix Pub = dtmc_stmonotone(Dtmc_makestochastic.dtmc_makestochastic(P));
        Matrix qPub = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                qPub.set(i, j, q * Pub.get(i, j));
            }
        }
        return Ctmc_makeinfgen.ctmc_makeinfgen(qPub);
    }

    /**
     * St-monotone upper bound of a DTMC. For a row-stochastic P on a totally
     * ordered state space it returns the row-stochastic Q whose row tails are
     * sum_{k&gt;=l} Q(1,k) = sum_{k&gt;=l} P(1,k) and
     * sum_{k&gt;=l} Q(i,k) = max(sum_{k&gt;=l} Q(i-1,k), sum_{k&gt;=l} P(i,k)), i &gt;= 2.
     * The first row of Q is the first row of P; every other entry is the
     * difference of two consecutive tails, which are nonincreasing in the
     * column index, so the entries are nonnegative in floating point. O(n^2).
     *
     * @param P row-stochastic matrix, states in increasing order
     * @return the least st-monotone matrix st-dominating P row-wise
     */
    public static Matrix dtmc_stmonotone(Matrix P) {
        int n = checkSquare(P);
        // tail sums TQ[l] = sum_{k>=l} of the current bound row, TQ[n] = 0
        double[] TQ = new double[n + 1];
        double[] TP = new double[n + 1];
        Matrix Q = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            TP[n] = 0.0;
            for (int l = n - 1; l >= 0; l--) {
                TP[l] = TP[l + 1] + P.get(i, l);
            }
            if (i == 0) {
                System.arraycopy(TP, 0, TQ, 0, n + 1);
                for (int l = 0; l < n; l++) {
                    Q.set(0, l, P.get(0, l));
                }
            } else {
                for (int l = 0; l <= n; l++) {
                    TQ[l] = Math.max(TQ[l], TP[l]);
                }
                for (int l = 0; l < n; l++) {
                    Q.set(i, l, TQ[l] - TQ[l + 1]);
                }
            }
        }
        return Q;
    }

    private static int checkSquare(Matrix A) {
        if (A == null || A.getNumRows() == 0 || A.getNumCols() == 0) {
            throw new LineInputException(ErrorId.input("Argument"), "The matrix is empty.");
        }
        if (A.getNumRows() != A.getNumCols()) {
            throw new LineInputException(ErrorId.input("Argument"), "The matrix is not square.");
        }
        return A.getNumRows();
    }
}

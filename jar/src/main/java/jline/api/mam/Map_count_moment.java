/**
 * @file Markovian Arrival Process counting process moment analysis
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.Maths;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
public final class Map_count_moment {
    private Map_count_moment() {}

    /**
     * Computes power moments of counts at resolution t for a Markovian Arrival Process (MAP).
     */
    public static double map_count_moment(MatrixCell MAP, double t, int order) {
        int n = MAP.get(0).getNumRows();
        Matrix theta = Map_prob.map_prob(MAP);
        Matrix e = Matrix.ones(n, 1);

        return computeHigherOrderMoment(MAP, t, theta, e, order);
    }

    /**
     * Computes multiple power moments of counts at resolution t for a MAP.
     */
    public static double[] map_count_moment(MatrixCell MAP, double t, int[] orders) {
        double[] results = new double[orders.length];
        for (int i = 0; i < orders.length; i++) {
            results[i] = map_count_moment(MAP, t, orders[i]);
        }
        return results;
    }

    private static double computeHigherOrderMoment(MatrixCell MAP, double t, Matrix theta, Matrix e, int order) {
        // Analytic derivative of M(z) = theta*expm(D0*t + exp(z)*D1*t)*e at z=0, as in MATLAB and C++ (_kb/03-api-layer.md).
        // B(z) = (D0+D1)t + sum_j (D1 t/j!) z^j is carried mod z^(K+1) in a block Toeplitz G; block (0,K) of expm(G) is coeff z^K.
        if (order < 0) {
            throw new LineUnsupportedException(ErrorId.unsupported("MomentOrder"),
                    "map_count_moment needs a non-negative order; got order " + order);
        }
        Matrix D0 = MAP.get(0);
        Matrix D1 = MAP.get(1);
        int n = D0.getNumRows();
        int K = order;
        Matrix G = new Matrix((K + 1) * n, (K + 1) * n);
        double fact = 1.0;
        for (int j = 0; j <= K; j++) {
            if (j > 0) {
                fact *= j;
            }
            Matrix Bj = (j == 0) ? D0.add(1.0, D1).scale(t) : D1.scale(t / fact);
            for (int p = 0; p + j <= K; p++) {
                int q = p + j;
                for (int r = 0; r < n; r++) {
                    for (int c = 0; c < n; c++) {
                        G.set(p * n + r, q * n + c, Bj.get(r, c));
                    }
                }
            }
        }
        Matrix EG = Maths.matrixExp(G);
        Matrix block = new Matrix(n, n);
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < n; c++) {
                block.set(r, c, EG.get(r, K * n + c));
            }
        }
        return fact * theta.mult(block).mult(e).get(0, 0);
    }
}

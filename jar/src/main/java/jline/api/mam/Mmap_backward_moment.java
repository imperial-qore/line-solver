/**
 * @file Marked Markovian Arrival Process backward moment analysis
 *
 * Computes backward moments of MMAP inter-arrival times for each marked class.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.util.CombinatoricsUtils;

public final class Mmap_backward_moment {
    private Mmap_backward_moment() {}

    /**
     * Computes the backward moments of an MMAP for specified orders with normalization.
     *
     * @param MMAP   the MMAP from which to compute the backward moments
     * @param ORDERS a matrix specifying the orders of the moments to be computed
     * @param NORM   normalization flag (default 1)
     * @return a matrix where each row corresponds to a type and each column corresponds to a moment order
     */
    public static Matrix mmap_backward_moment(MatrixCell MMAP, Matrix ORDERS, int NORM) {
        int C = MMAP.size() - 2;
        int K = ORDERS.length();

        Matrix MOMENTS = new Matrix(C, K, C * K);
        Matrix pie = Map_pie.map_pie(MMAP.get(0), MMAP.get(1));

        Matrix neg_D0 = MMAP.get(0).copy();
        neg_D0.scaleEq(-1.0);
        Matrix M = neg_D0.inv();
        // pie*M^j by repeated vector-matrix products, shared by every class, instead of a matrix power per (class, order)
        java.util.List<Matrix> piePow = new java.util.ArrayList<Matrix>();
        piePow.add(pie);

        for (int a = 0; a < C; a++) {
            double pa;
            if (NORM == 1) {
                while (piePow.size() < 2) {
                    piePow.add(piePow.get(piePow.size() - 1).mult(M));
                }
                pa = piePow.get(1).mult(MMAP.get(2 + a)).elementSum();
            } else {
                pa = 1.0;
            }
            for (int h = 0; h < ORDERS.length(); h++) {
                int k = (int) ORDERS.get(h);
                double fk = (double) CombinatoricsUtils.factorial(k);
                while (piePow.size() < k + 2) {
                    piePow.add(piePow.get(piePow.size() - 1).mult(M));
                }
                MOMENTS.set(a, h, fk / pa * piePow.get(k + 1).mult(MMAP.get(2 + a)).elementSum());
            }
        }
        return MOMENTS;
    }

    public static Matrix mmap_backward_moment(MatrixCell MMAP, Matrix ORDERS) {
        return mmap_backward_moment(MMAP, ORDERS, 1);
    }
}

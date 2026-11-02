/**
 * @file Marked Markovian Arrival Process cross-moment analysis
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.util.CombinatoricsUtils;

public final class Mmap_cross_moment {
    private Mmap_cross_moment() {}

    /**
     * Computes the k-th cross-moment matrix for a given MMAP.
     *
     * @param mmap the MMAP for which to compute the cross-moments
     * @param k    the order of the moment to compute
     * @return a matrix representing the k-th cross-moment for each pair of types
     */
    public static Matrix mmap_cross_moment(MatrixCell mmap, int k) {
        // MATLAB mmap_cross_moment.m: MC(i,j) = k! * start_i * inv(-D0)^(k+1) * D_j * e
        // / (start_i * inv(-D0) * D_j * e), with start_i = pie * inv(-D0) * D_i / TG(i)
        int C = mmap.size() - 2;
        Matrix MC = new Matrix(C, C);
        Matrix pie = Map_pie.map_pie(mmap.get(0), mmap.get(1));
        Matrix negD0inv = mmap.get(0).scale(-1.0).inv();
        Matrix Mk1 = Matrix.pow(negD0inv, k + 1);
        double fk = CombinatoricsUtils.factorial(k);
        for (int i = 0; i < C; i++) {
            Matrix start = pie.mult(negD0inv).mult(mmap.get(2 + i));
            double tg = start.elementSum();
            start = start.scale(1.0 / tg);
            Matrix startMk1 = start.mult(Mk1);
            Matrix startM = start.mult(negD0inv);
            for (int j = 0; j < C; j++) {
                double num = fk * startMk1.mult(mmap.get(2 + j)).elementSum();
                double den = startM.mult(mmap.get(2 + j)).elementSum();
                MC.set(i, j, num / den);
            }
        }
        return MC;
    }
}

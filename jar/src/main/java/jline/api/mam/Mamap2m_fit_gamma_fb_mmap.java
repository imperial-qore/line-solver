/**
 * @file Markovian Arrival MAP with Marked arrivals gamma forward-backward MMAP fitting
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Mamap2m_fit_gamma_fb_mmap {
    private Mamap2m_fit_gamma_fb_mmap() {}

    /**
     * Fits a second-order acyclic MMAP[m] to match the characteristics of the input MMAP.
     */
    public static MatrixCell mamap2m_fit_gamma_fb_mmap(MatrixCell mmap) {
        double M1 = Map_moment.map_moment(mmap.get(0), mmap.get(1), 1);
        double M2 = Map_moment.map_moment(mmap.get(0), mmap.get(1), 2);
        double M3 = Map_moment.map_moment(mmap.get(0), mmap.get(1), 3);
        double GAMMA = Map_gamma.map_gamma(mmap.get(0), mmap.get(1));

        Matrix P = Mmap_pc.mmap_pc(mmap);
        Matrix moments = new Matrix(1, 1);
        moments.set(0, 0, 1.0);
        Matrix F = Mmap_forward_moment.mmap_forward_moment(mmap, moments);
        Matrix B = Mmap_backward_moment.mmap_backward_moment(mmap, moments);

        return mamap2m_fit_gamma_fb(M1, M2, M3, GAMMA, P.toArray1D(), F.toArray1D(), B.toArray1D());
    }

    /**
     * Computes the second-order MAMAP[m] fitting the given moments (mamap2m_fit_gamma_fb.m).
     */
    public static MatrixCell mamap2m_fit_gamma_fb(double M1, double M2, double M3, double GAMMA,
                                                  double[] P, double[] F, double[] B) {
        return Mamap2m_fit.mamap2m_fit_gamma_fb(M1, M2, M3, GAMMA, P, F, B);
    }
}

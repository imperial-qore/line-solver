package jline.api.mam;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Port of m3a {@code mamap2m_fit_mmap.m}: fits a MAMAP(2,m) to the descriptors of a
 * marked MAP (moments 1..3, autocorrelation decay rate, class probabilities, forward
 * and backward moments, class transition probabilities) through
 * {@link Mamap2m_fit#mamap2m_fit}.
 */
public final class Mamap2m_fit_mmap {
    private Mamap2m_fit_mmap() {}

    public static MatrixCell mamap2m_fit_mmap(MatrixCell MMAP) {
        return mamap2m_fit_mmap(MMAP, new double[]{1.0, 1.0, 1.0});
    }

    /**
     * @param MMAP       the marked MAP to fit
     * @param fbsWeights weights of the forward moments, backward moments and class transition probabilities
     */
    public static MatrixCell mamap2m_fit_mmap(MatrixCell MMAP, double[] fbsWeights) {
        double M1 = Map_moment.map_moment(MMAP.get(0), MMAP.get(1), 1);
        double M2 = Map_moment.map_moment(MMAP.get(0), MMAP.get(1), 2);
        double M3 = Map_moment.map_moment(MMAP.get(0), MMAP.get(1), 3);
        double GAMMA = Map_gamma.map_gamma(MMAP.get(0), MMAP.get(1));
        Matrix one = new Matrix(1, 1);
        one.set(0, 0, 1.0);
        double[] P = Mmap_pc.mmap_pc(MMAP).toArray1D();
        double[] F = Mmap_forward_moment.mmap_forward_moment(MMAP, one).toArray1D();
        double[] B = Mmap_backward_moment.mmap_backward_moment(MMAP, one).toArray1D();
        Matrix S = Mmap_sigma.mmap_sigma(MMAP);
        return new MatrixCell(Mamap2m_fit.mamap2m_fit(M1, M2, M3, GAMMA, P, F, B, S, fbsWeights));
    }
}

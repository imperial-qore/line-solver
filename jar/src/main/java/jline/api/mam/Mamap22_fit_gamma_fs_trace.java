/**
 * @file Markovian Arrival MAP with Marked arrivals two-class gamma forward-sigma trace fitting
 *
 * Fits a MAMAP(2,2) from a two-class marked trace: the inter-arrival moments and decay rate
 * select the underlying AMAP(2), which is then marked on the class probabilities, the forward
 * moment and the class transition probabilities. Delegates to
 * {@link Mamap22_fit_multiclass#mamap22_fit_gamma_fs_trace(double[], int[])}.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.matrix.MatrixCell;

public final class Mamap22_fit_gamma_fs_trace {
    private Mamap22_fit_gamma_fs_trace() {}

    /**
     * Fits a MAMAP(2,2) with the forward-moment method from trace data.
     *
     * @param interArrivalTimes inter-arrival times
     * @param classLabels       0-based class mark of each job (two distinct classes)
     * @return the fitted MMAP as {D0, D1, D1_class0, D1_class1}
     */
    public static MatrixCell mamap22_fit_gamma_fs_trace(double[] interArrivalTimes, int[] classLabels) {
        return Mamap22_fit_multiclass.mamap22_fit_gamma_fs_trace(interArrivalTimes, classLabels);
    }
}

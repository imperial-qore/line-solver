/**
 * @file Markovian Arrival MAP with Marked arrivals trace-based fitting
 *
 * Fits a MAPH(2,m) or MAMAP(2,m) to a marked trace (mamap2m_fit_trace.m): the class
 * probabilities are matched exactly and, by default, the forward and backward moments
 * unless the underlying AMAP(2) is degenerate.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.api.trace.Mtrace_backward_moment;
import jline.api.trace.Mtrace_forward_moment;
import jline.api.trace.Mtrace_pc;
import jline.api.trace.Mtrace_sigma;
import jline.api.trace.Trace_var;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Mamap2m_fit_trace {
    private Mamap2m_fit_trace() {}

    /**
     * Fits a MAMAP(2,m) to trace data with equal forward, backward and sigma weights.
     *
     * @param interArrivalTimes inter-arrival times
     * @param classLabels       class mark of each arrival
     * @return fitted MMAP as {D0, D1, D1_class0, ...}
     */
    public static MatrixCell mamap2m_fit_trace(double[] interArrivalTimes, int[] classLabels) {
        return mamap2m_fit_trace(interArrivalTimes, classLabels, new double[]{1.0, 1.0, 1.0});
    }

    /**
     * @param fbsWeights weights of the forward moments, backward moments and class transition
     *                   probabilities
     */
    public static MatrixCell mamap2m_fit_trace(double[] interArrivalTimes, int[] classLabels,
                                               double[] fbsWeights) {
        double[] T = interArrivalTimes;
        int[] A = classLabels;
        if (T.length == 0 || T.length != A.length) {
            throw new LineInputException(ErrorId.input("Mamap2m"),
                    "mamap2m_fit_trace: the trace and its labels must agree in length");
        }
        double m1 = 0.0;
        double m2 = 0.0;
        double m3 = 0.0;
        for (double v : T) {
            m1 += v;
            m2 += v * v;
            m3 += v * v * v;
        }
        m1 /= T.length;
        m2 /= T.length;
        m3 /= T.length;
        double gamma = Trace_var.trace_gamma(T)[0];
        double[] P = Mtrace_pc.mtrace_pc(T, A).toArray1D();
        int[] one = new int[]{1};
        double[] F = Mtrace_forward_moment.mtrace_forward_moment(T, A, one, 1).toArray1D();
        double[] B = Mtrace_backward_moment.mtrace_backward_moment(T, A, one, 1).toArray1D();
        Matrix S = Mtrace_sigma.mtrace_sigma(T, A);
        Matrix[] r = Mamap2m_fit.mamap2m_fit(m1, m2, m3, gamma, P, F, B, S, fbsWeights);
        MatrixCell out = new MatrixCell(r.length);
        for (int i = 0; i < r.length; i++) {
            out.set(i, r[i]);
        }
        return out;
    }
}

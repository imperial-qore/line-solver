package jline.api.polling;

import jline.io.LineUnsupportedException;
import jline.lang.constant.PollingType;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Pseudo-conservation law (Takagi 1988, eq. 10) and the PCL-scaled asymmetric
 * decrementing approximation. Reference waits are from an exact CTMC of the
 * exponential system (truncation below 1e-4).
 */
public class PollingPclTest {

    /** Exhaustive and gated closed forms satisfy the law to rounding. */
    @Test
    public void exhaustiveAndGatedSatisfyLaw() {
        double[] lam = {0.2, 0.15, 0.1};
        double[] b = {1.0, 1.5, 0.5};
        double[] b2 = {2.0, 4.5, 0.5};
        double[] r1 = {0.2, 0.3, 0.1};
        double[] d2 = {0.04, 0.09, 0.01};
        double[] wE = Polling_qsys_exhaustive.polling_qsys_exhaustive(lam, b, b2, r1, d2);
        Polling_pcl.Result pE = Polling_pcl.polling_pcl(lam, b, b2, r1, d2, PollingType.EXHAUSTIVE);
        assertEquals(pE.rhs, dot(pE.w, wE), 1e-10);
        double[] wG = Polling_qsys_gated.polling_qsys_gated(lam, b, b2, r1, d2);
        Polling_pcl.Result pG = Polling_pcl.polling_pcl(lam, b, b2, r1, d2, PollingType.GATED);
        assertEquals(pG.rhs, dot(pG.w, wG), 1e-10);
    }

    /** Symmetric decrementing keeps the exact closed form (Takagi eq. 28). */
    @Test
    public void symmetricDecrementingExact() {
        double[] lam = {0.2, 0.2};
        double[] b = {1.0, 1.0};
        double[] b2 = {2.0, 2.0};
        double[] r1 = {0.3, 0.3};
        double[] d2 = {0.09, 0.09};
        double[] w = Polling_qsys_decrementing.polling_qsys_decrementing(lam, b, b2, r1, d2);
        assertEquals(1.4008, w[0], 1e-4);
        assertEquals(w[0], w[1], 1e-12);
    }

    /** Asymmetric decrementing: law holds exactly, waits within 15% of the CTMC. */
    @Test
    public void asymmetricDecrementingApproximation() {
        double[] lam = {0.2, 0.1, 0.05};
        double[] b = {1.0, 1.0, 2.0};
        double[] b2 = {2.0, 2.0, 8.0};
        double[] r1 = {0.2, 0.3, 0.1};
        double[] d2 = {0.04, 0.09, 0.01};
        double[] exact = {1.5802, 1.5729, 1.3748};
        double[] w = Polling_qsys_decrementing.polling_qsys_decrementing(lam, b, b2, r1, d2);
        Polling_pcl.Result p = Polling_pcl.polling_pcl(lam, b, b2, r1, d2, PollingType.DECREMENTING);
        assertEquals(p.rhs, dot(p.w, w), 1e-10);
        for (int i = 0; i < 3; i++) {
            assertEquals(exact[i], w[i], 0.15 * exact[i]);
        }
    }

    @Test
    public void unknownDisciplineRefused() {
        assertThrows(LineUnsupportedException.class,
                () -> Polling_pcl.polling_pcl(new double[]{0.1}, new double[]{1}, new double[]{2},
                        new double[]{0.1}, new double[]{0.01}, new char[]{'X'}));
    }

    private static double dot(double[] a, double[] c) {
        double s = 0.0;
        for (int i = 0; i < a.length; i++) s += a[i] * c[i];
        return s;
    }
}

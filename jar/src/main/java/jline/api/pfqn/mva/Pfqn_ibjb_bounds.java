/**
 * @file Dallery (1987) improved balanced job bounds
 *
 * Y. Dallery, "An Improved Balanced Job Bound Analysis of Closed Queueing
 * Networks", Oper. Res. Lett. 6(2) (1987) 77-82. Ported at parity from MATLAB
 * pfqn_ibjb_bounds.m.
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

public final class Pfqn_ibjb_bounds {
    private Pfqn_ibjb_bounds() {}

    /**
     * Improved balanced job bounds. With R0 = sum L, Lb = max L,
     * Lc = sum L.^2/R0 and Ld = sum L.^2/(R0+Z):
     * Theorem 1 (Z = 0)  N/(R0+(N-1)Lb) &lt;= X(N) &lt;= N/(R0+(N-1)Lc);
     * Theorem 2 (Z &gt; 0)  N/(R0+Z+(N-1)Lb) &lt;= X(N)
     * &lt;= min(N/(R0+Z+(N-1)Ld), N/(R0+(N-1)Lc)). The upper side is also capped
     * by the bottleneck 1/Lb, the ABA bound the paper pairs it with (Sec. 3).
     *
     * @param L loadings (demands) of the single-server stations
     * @param N population (&gt;= 1)
     * @param Z total loading of the delay station (&gt;= 0)
     * @return {Xlo, Xhi}
     */
    public static double[] pfqn_ibjb_bounds(Matrix L, double N, double Z) {
        double R0 = 0.0;
        double Lb = 0.0;
        double S2 = 0.0;
        int cnt = 0;
        for (int m = 0; m < L.getNumElements(); m++) {
            double v = L.get(m);
            if (v > 0) {
                cnt++;
                R0 += v;
                Lb = Math.max(Lb, v);
                S2 += v * v;
            }
        }
        if (cnt == 0) {
            throw new LineInputException(ErrorId.input("Invalid"),
                    "pfqn_ibjb_bounds needs at least one station with positive loading.");
        }
        if (N < 1) {
            throw new LineInputException(ErrorId.input("Invalid"), "pfqn_ibjb_bounds needs N >= 1.");
        }
        double Lc = S2 / R0;
        double Xlo = N / (R0 + Z + (N - 1) * Lb);
        double Xhi = N / (R0 + (N - 1) * Lc);
        if (Z > 0) {
            double Ld = S2 / (R0 + Z);
            Xhi = Math.min(Xhi, N / (R0 + Z + (N - 1) * Ld));
        }
        Xhi = Math.min(Xhi, 1.0 / Lb);
        return new double[]{Xlo, Xhi};
    }

    /** Delay-free form (Theorem 1). */
    public static double[] pfqn_ibjb_bounds(Matrix L, double N) {
        return pfqn_ibjb_bounds(L, N, 0.0);
    }
}

/**
 * @file Kriz (1984) closed-form throughput bounds
 *
 * Closed-form throughput bounds for single-class closed networks of
 * single-server stations and delay servers: J. Kriz, "Throughput Bounds for
 * Closed Queueing Networks", Perform. Eval. 4 (1984) 1-10. Ported at parity
 * from MATLAB pfqn_kriz_bounds.m.
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

public final class Pfqn_kriz_bounds {
    private Pfqn_kriz_bounds() {}

    /** Every individual bound of {@link #pfqn_kriz_bounds}, NaN where not computed. */
    public static final class Result {
        /** Lower throughput bound (largest valid lower bound). */
        public double Xlo;
        /** Upper throughput bound (smallest valid upper bound). */
        public double Xhi;
        /** Square-root lower bound, Thm 5.1 eq. (26a). */
        public double Ys_lo;
        /** Square-root upper bound, Thm 5.1 eq. (26b). */
        public double Ys_hi;
        /** Exponentiation upper bound, Thm 4.2 eq. (21). */
        public double Ye;
        /** Exponentiation square-root upper bound, Thm 5.2 eq. (28). */
        public double Yes;
        /** Bottleneck (asymptotic) upper bound, eq. (6). */
        public double Xab;
        /** Theorem-3.2 balanced lower bound at the level (NaN at level 0). */
        public double Ylo_i;
        /** Theorem-3.2 balanced upper bound at the level (NaN at level 0). */
        public double Yhi_i;
        /** Hierarchy level actually used (capped at N). */
        public int level;
        /** B(N) = w1 + w2 (t2/t')^N, eq. (22). */
        public double B;
    }

    /**
     * Kriz (1984) bounds. With loadings t_m (= L), T = sum t_m, r = Z + T,
     * t' = max t_m and t'' = T/w (w stations): bottleneck (6), square-root
     * bounds (26a)/(26b), exponentiation bounds (21) and (28), and for level
     * i &gt;= 1 the Theorem-3.2 balanced hierarchy (16), capped at N.
     *
     * @param L     loadings (demands) of the single-server stations
     * @param N     population (&gt;= 1)
     * @param Z     total loading of the delay servers (&gt;= 0)
     * @param level Theorem-3.2 hierarchy level (0: closed forms only)
     * @return every bound, with Xlo/Xhi the tightest valid pair
     */
    public static Result pfqn_kriz_bounds(Matrix L, double N, double Z, int level) {
        int cnt = 0;
        for (int m = 0; m < L.getNumElements(); m++) {
            if (L.get(m) > 0) cnt++;
        }
        if (cnt == 0) {
            throw new LineInputException(ErrorId.input("Invalid"),
                    "pfqn_kriz_bounds needs at least one station with positive loading.");
        }
        if (N < 1) {
            throw new LineInputException(ErrorId.input("Invalid"), "pfqn_kriz_bounds needs N >= 1.");
        }
        double[] t = new double[cnt];
        int k = 0;
        for (int m = 0; m < L.getNumElements(); m++) {
            if (L.get(m) > 0) t[k++] = L.get(m);
        }
        level = Math.max(0, level);
        int w = cnt;
        double T = 0.0;
        double tp = 0.0;
        for (int m = 0; m < w; m++) {
            T += t[m];
            tp = Math.max(tp, t[m]);
        }
        double r = Z + T;
        double tpp = T / w;
        int w1 = 0;
        double t2 = Double.NEGATIVE_INFINITY;
        boolean hasRest = false;
        for (int m = 0; m < w; m++) {
            if (FastMath.abs(t[m] - tp) <= 1e-12 * tp) {
                w1++;
            } else {
                hasRest = true;
                t2 = Math.max(t2, t[m]);
            }
        }
        double B;
        if (hasRest) {
            int w2 = 0;
            for (int m = 0; m < w; m++) {
                if (!(FastMath.abs(t[m] - tp) <= 1e-12 * tp) && FastMath.abs(t[m] - t2) <= 1e-12 * t2) {
                    w2++;
                }
            }
            B = w1 + w2 * FastMath.pow(t2 / tp, N);
        } else {
            B = w1;
        }

        Result res = new Result();
        res.B = B;
        res.Xab = Math.min(N / r, 1.0 / tp);                                   // eq. (6)
        double a1 = ((N - 1) / N) * Z * tp;
        double b1 = r + (N - 1) * tp;
        res.Ys_lo = 2 * N / (b1 + FastMath.sqrt(Math.max(0, b1 * b1 - 4 * a1 * N)));   // eq. (26a)
        double a2 = Z * tpp;
        double b2 = r + (N - 1) * tpp;
        res.Ys_hi = Math.min(2 * N / (b2 + FastMath.sqrt(Math.max(0, b2 * b2 - 4 * a2 * N))), 1.0 / tp); // (26b)
        double y = Math.min((N - 1) / r, 1.0 / tp);
        res.Ye = N / (Z + (N - 1 - Z * y + B) * tp);                           // eq. (21)
        double a = Z * tp;
        double b = Z + (N - 1 + B) * tp;
        res.Yes = 2 * N / (b + FastMath.sqrt(Math.max(0, b * b - 4 * a * N)));      // eq. (28)

        res.Ylo_i = Double.NaN;
        res.Yhi_i = Double.NaN;
        int lev = (int) Math.min(level, N);
        if (lev >= 1) {
            // Theorem 3.2: level lev at N, from level 0 at N-lev upwards
            double n0 = N - lev;
            double ylo = 0.0;
            double yhi = (n0 > 0) ? Math.min(n0 / r, 1.0 / tp) : 0.0;
            for (int j = 1; j <= lev; j++) {
                double n = n0 + j;
                ylo = n / (r + (n - 1 - Z * ylo) * tp);
                yhi = Math.min(n / (r + (n - 1 - Z * yhi) * tpp), 1.0 / tp);
            }
            res.Ylo_i = ylo;
            res.Yhi_i = yhi;
        }
        res.level = lev;

        double Xlo = res.Ys_lo;
        if (!Double.isNaN(res.Ylo_i)) Xlo = Math.max(Xlo, res.Ylo_i);
        double Xhi = Math.min(Math.min(res.Xab, res.Ys_hi), Math.min(res.Ye, res.Yes));
        if (!Double.isNaN(res.Yhi_i)) Xhi = Math.min(Xhi, res.Yhi_i);
        res.Xlo = Xlo;
        res.Xhi = Xhi;
        return res;
    }

    /** Closed forms only (level 0). */
    public static Result pfqn_kriz_bounds(Matrix L, double N, double Z) {
        return pfqn_kriz_bounds(L, N, Z, 0);
    }
}

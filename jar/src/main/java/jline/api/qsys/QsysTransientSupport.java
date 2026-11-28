/**
 * @file Shared numerics of the transient M/M/1 and M/M/1/K solvers
 *
 * Poisson window with rigorously bounded left-out mass and Loader's
 * saddle-point Poisson log-pmf. Ported from MATLAB
 * api/qsys/private/qsys_transient_poiswin.m and qsys_transient_lpois.m
 * (python twins transient._poisson_window and transient._lpois).
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import org.apache.commons.math3.util.FastMath;

final class QsysTransientSupport {
    private QsysTransientSupport() {}

    private static final double[] LOG_FACT = new double[17];

    static {
        double f = 1.0;
        LOG_FACT[0] = 0.0;
        for (int n = 1; n <= 16; n++) {
            f *= n;                    // exact in double up to 16!
            LOG_FACT[n] = Math.log(f);
        }
    }

    /** Poisson window: weights on [nL, nR] and the bounds on the mass left out. */
    static final class PoisWin {
        int nL;
        int nR;
        double[] w;
        double bound;
        double left;
        double right;
    }

    /**
     * Poisson(x) weights w = P(Poisson(x) = nL..nR) on a window whose left-out
     * mass is bounded rigorously: left bounds the mass below nL and right the
     * mass above nR (bound = left + right). The window starts as
     * [x - 12 sqrt(x) - 40, x + 12 sqrt(x) + 40], whose outside is bounded by the
     * Poisson Chernoff bound, and at most tol/4 of mass is then trimmed from
     * each side.
     */
    static PoisWin poiswin(double x, double tol) {
        PoisWin pw = new PoisWin();
        if (x == 0) {
            pw.nL = 0;
            pw.nR = 0;
            pw.w = new double[]{1.0};
            return pw;
        }
        double a = 12 * Math.sqrt(x) + 40;
        long lo = (long) Math.max(0, Math.floor(x - a));
        long hi = (long) Math.ceil(x + a);
        int len = (int) (hi - lo + 1);
        double[] w = new double[len];
        for (int k = 0; k < len; k++) {
            w[k] = FastMath.exp(lpois(lo + k, x));
        }
        double left = (lo > 0) ? chernoff(x, lo - 1) : 0.0;
        double right = chernoff(x, hi + 1);
        double[] cl = new double[len];
        double[] cr = new double[len];
        double acc = 0.0;
        for (int k = 0; k < len; k++) {
            acc += w[k];
            cl[k] = acc;
        }
        acc = 0.0;
        for (int k = 0; k < len; k++) {
            acc += w[len - 1 - k];
            cr[k] = acc;
        }
        int kL = 0;
        int kR = 0;
        for (int k = 0; k < len; k++) {
            if (cl[k] <= tol / 4) kL++;
            if (cr[k] <= tol / 4) kR++;
        }
        kL = Math.min(kL, len - 1);
        kR = Math.min(kR, len - 1 - kL);
        if (kL > 0) left += cl[kL - 1];
        if (kR > 0) right += cr[kR - 1];
        pw.w = new double[len - kL - kR];
        System.arraycopy(w, kL, pw.w, 0, pw.w.length);
        pw.nL = (int) (lo + kL);
        pw.nR = (int) (hi - kR);
        pw.left = left;
        pw.right = right;
        pw.bound = left + right;
        return pw;
    }

    /** Chernoff bound on P(X &gt;= m) for m &gt; x, or on P(X &lt;= m) for m &lt; x. */
    static double chernoff(double x, double m) {
        double u = (m - x) / x;
        if (u <= -1) {
            return FastMath.exp(-x);
        }
        return FastMath.exp(-x * ((1 + u) * FastMath.log1p(u) - u));
    }

    /**
     * Logarithm of the Poisson(x) pmf at the nonnegative integer k, accurate to a
     * few ulps relative to the pmf, by Loader's saddle-point form
     * log p = -stirlerr(k) - bd0(k, x) - log(2 pi k)/2.
     */
    static double lpois(double k, double x) {
        if (k <= 0) {
            return -x;
        }
        return -stirlerr(k) - bd0(k, x) - 0.5 * FastMath.log(2 * Math.PI * k);
    }

    /** log(n!) - log(sqrt(2 pi n) (n/e)^n) for integers n &gt;= 1. */
    private static double stirlerr(double n) {
        if (n <= 15) {
            return LOG_FACT[(int) n] - (n + 0.5) * FastMath.log(n) + n - 0.5 * FastMath.log(2 * Math.PI);
        }
        double nn = n * n;
        final double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260, S3 = 1.0 / 1680, S4 = 1.0 / 1188;
        return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
    }

    /** Deviance k log(k/x) + x - k without cancellation. */
    private static double bd0(double k, double x) {
        if (Math.abs(k - x) < 0.1 * (k + x)) {
            double v = (k - x) / (k + x);
            double s = (k - x) * v;
            double ej = 2 * k * v;
            double v2 = v * v;
            for (int j = 1; j <= 13; j++) {
                ej *= v2;
                s += ej / (2 * j + 1);
            }
            return s;
        }
        return k * FastMath.log(k / x) + x - k;
    }

    /** Running log-sum-exp: s[k] = log(sum_{m&lt;=k} exp(a[m])). */
    static double[] logcumsumexp(double[] a) {
        double[] s = a.clone();
        for (int k = 1; k < a.length; k++) {
            double hi = Math.max(s[k - 1], a[k]);
            if (hi == Double.NEGATIVE_INFINITY) {
                s[k] = Double.NEGATIVE_INFINITY;
            } else {
                s[k] = hi + FastMath.log1p(FastMath.exp(-Math.abs(s[k - 1] - a[k])));
            }
        }
        return s;
    }
}

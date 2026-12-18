/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.util.FastMath;

import jline.io.LineException;
import jline.util.matrix.Matrix;

/**
 * Shared numerical kernels of the exact queueing-system closed forms
 * (Qsys_mmckk, Qsys_gimc, Qsys_mer1, ...): the MATLAB helpers the .m files
 * define as local functions (nchoosek_r, ccdf_inverse) and the MATLAB
 * built-ins they call (gammaln, gammainc, besseli, trapz, cumtrapz).
 */
final class QsysNumerics {

    private QsysNumerics() {}

    /** MATLAB gammaln. */
    static double gammaln(double x) {
        return Gamma.logGamma(x);
    }

    /** MATLAB gammainc(x, a, 'upper'). */
    static double gammaincUpper(double x, double a) {
        if (x <= 0) {
            return 1.0;
        }
        return Gamma.regularizedGammaQ(a, x, 1e-15, Integer.MAX_VALUE);
    }

    /** MATLAB gammainc(x, a, 'lower'). */
    static double gammaincLower(double x, double a) {
        if (x <= 0) {
            return 0.0;
        }
        return Gamma.regularizedGammaP(a, x, 1e-15, Integer.MAX_VALUE);
    }

    /** Binomial coefficient through gammaln, rounded where it is an exact integer. */
    /**
     * The row C(n, 0..n) by the recurrence C(n,k) = C(n,k-1)(n-k+1)/k, each entry
     * rounded to the integer it is while that integer is exact in double, as
     * nchoosekR rounds. While C(n,k-1)(n-k+1) &lt; 2^53 every step is exact, so this
     * is the integer row without three gammaln calls per entry. MATLAB binomRow.
     */
    static double[] binomRow(int n) {
        double[] c = new double[n + 1];
        c[0] = 1;
        for (int k = 1; k <= n; k++) {
            double v = c[k - 1] * (n - k + 1) / k;
            c[k] = v < 4503599627370496.0 ? FastMath.rint(v) : v;
        }
        return c;
    }

    static double nchoosekR(double n, double k) {
        double v = FastMath.exp(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1));
        if (v < FastMath.pow(2, 52)) {
            v = FastMath.rint(v);
        }
        return v;
    }

    /** Bisection inverse of a decreasing ccdf: the t with ccdf(t) = target. */
    static double ccdfInverse(DoubleUnaryOperator ccdf, double target, double hi) {
        if (ccdf.applyAsDouble(0.0) <= target) {
            return 0.0;
        }
        double lo = 0.0;
        while (ccdf.applyAsDouble(hi) > target) {
            hi = 2 * hi;
        }
        for (int it = 1; it <= 200; it++) {
            double mid = (lo + hi) / 2;
            if (ccdf.applyAsDouble(mid) > target) {
                lo = mid;
            } else {
                hi = mid;
            }
            if (hi - lo <= 1e-12 * FastMath.max(1, hi)) {
                break;
            }
        }
        return (lo + hi) / 2;
    }

    /** Checks the MATLAB 'percentiles' option: every entry in (0, 100). */
    static double[] checkPercentiles(double[] pct) {
        if (pct == null) {
            return null;
        }
        for (double r : pct) {
            if (r <= 0 || r >= 100) {
                throw new LineException("percentiles must lie in (0, 100)");
            }
        }
        return pct;
    }

    /** Empty arrays behave as MATLAB [] (option not given). */
    static boolean given(double[] v) {
        return v != null && v.length > 0;
    }

    /** MATLAB besseli(1, x, 1) = I_1(x) exp(-|x|), x >= 0, by its power series. */
    static double besseli1Scaled(double x) {
        if (x == 0) {
            return 0.0;
        }
        double lx2 = FastMath.log(x / 2);
        double sum = 0.0;
        double peak = Double.NEGATIVE_INFINITY;
        for (int k = 0; k < 10000000; k++) {
            double lt = (2 * k + 1) * lx2 - gammaln(k + 1) - gammaln(k + 2) - x;
            double t = FastMath.exp(lt);
            sum += t;
            if (lt > peak) {
                peak = lt;
            } else if (t <= 1e-17 * sum) {
                break;
            }
        }
        return sum;
    }

    /** MATLAB trapz(x, y). */
    static double trapz(double[] x, double[] y) {
        double s = 0.0;
        for (int i = 1; i < x.length; i++) {
            s += (x[i] - x[i - 1]) * (y[i] + y[i - 1]) / 2;
        }
        return s;
    }

    /** MATLAB cumtrapz(x, y). */
    static double[] cumtrapz(double[] x, double[] y) {
        double[] c = new double[x.length];
        for (int i = 1; i < x.length; i++) {
            c[i] = c[i - 1] + (x[i] - x[i - 1]) * (y[i] + y[i - 1]) / 2;
        }
        return c;
    }

    /** MATLAB linspace(a, b, n). */
    static double[] linspace(double a, double b, int n) {
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            x[i] = a + (b - a) * i / (n - 1);
        }
        x[n - 1] = b;
        return x;
    }

    /** A row-vector Matrix holding v. */
    static Matrix row(double[] v) {
        Matrix m = new Matrix(1, v.length);
        for (int i = 0; i < v.length; i++) {
            m.set(0, i, v[i]);
        }
        return m;
    }

    /** A column-vector Matrix holding v. */
    static Matrix col(double[] v) {
        Matrix m = new Matrix(v.length, 1);
        for (int i = 0; i < v.length; i++) {
            m.set(i, 0, v[i]);
        }
        return m;
    }

    /** The entries of a vector Matrix, in linear order. */
    static double[] vec(Matrix m) {
        double[] v = new double[m.getNumElements()];
        for (int i = 0; i < v.length; i++) {
            v[i] = m.get(i);
        }
        return v;
    }
}

/**
 * @file Characteristic maximum M_K for order statistics in Fork-Join analysis
 *
 * @since LINE 3.0
 */
package jline.api.fj;

import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.solvers.BrentSolver;

import jline.util.Maths;

public final class FJ_char_max {
    private FJ_char_max() {}

    /**
     * Characteristic maximum M_K for exponential distribution.
     */
    public static CharMaxResult fj_char_max_exp(int K, double mu) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }
        if (mu <= 0.0) {
            throw new IllegalArgumentException("Rate mu must be positive.");
        }

        double mK = Math.log((double) K) / mu;
        double MK = FJ_harmonic.fj_harmonic(K) / mu;

        return new CharMaxResult(MK, mK);
    }

    /**
     * Characteristic maximum M_K for Erlang-k distribution.
     */
    public static CharMaxResult fj_char_max_erlang(int K, int kStages, double mu) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }
        if (kStages < 1) {
            throw new IllegalArgumentException("Erlang stages must be positive.");
        }
        if (mu <= 0.0) {
            throw new IllegalArgumentException("Rate mu must be positive.");
        }

        double target = 1.0 / K;
        double lo = 0.0;
        double hi = (double) kStages / mu + Math.log((double) K) / mu;
        while (erlangSurvival(hi, kStages, mu) > target) {
            hi *= 2.0;
        }

        for (int iter = 0; iter < 200; iter++) {
            double mid = (lo + hi) / 2.0;
            double sVal = erlangSurvival(mid, kStages, mu);
            if (Math.abs(sVal - target) < 1e-12) {
                break;
            }
            if (sVal > target) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        double mK = (lo + hi) / 2.0;

        double MK = ((double) kStages / mu) * (1.0 + K * Math.exp(-mu * mK)
                * Math.pow(mu * mK, (double) kStages) / Maths.fact((double) kStages));

        return new CharMaxResult(MK, mK);
    }

    /**
     * Characteristic maximum M_K for a general distribution given by its survival
     * function S_X(x) = P(X &gt; x) (the MATLAB 'general' branch of fj_char_max):
     * m_K solves S_X(m_K) = 1/K and M_K = m_K + K * integral_{m_K}^{inf} S_X(x) dx.
     *
     * @param K   number of random variables (positive integer)
     * @param S_X survival function handle
     * @return [MK, mK]
     */
    public static CharMaxResult fj_char_max_general(int K, final DoubleUnaryOperator S_X) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }
        if (S_X == null) {
            throw new IllegalArgumentException("For general distribution, param must be a survival function handle.");
        }

        // Find m_K such that S_X(m_K) = 1/K (fzero on the bracket [0, upper])
        final double target = 1.0 / K;
        double lower = 0.0;
        double upper = 1.0;
        while (S_X.applyAsDouble(upper) > target) {
            upper *= 2.0;
        }
        UnivariateFunction objective = new UnivariateFunction() {
            @Override
            public double value(double x) {
                return S_X.applyAsDouble(x) - target;
            }
        };
        double mK;
        if (objective.value(lower) == 0.0) {
            mK = lower;
        } else if (objective.value(upper) == 0.0) {
            mK = upper;
        } else {
            mK = new BrentSolver(1e-10, 1e-10).solve(10000, objective, lower, upper);
        }

        // M_K = m_K + K * integral_{m_K}^{upper_limit} S_X(x) dx, S_X(upper_limit) <= 1e-10
        double upperLimit = 1.0;
        for (int iter = 0; iter < 100; iter++) {
            if (S_X.applyAsDouble(upperLimit) <= 1e-10) {
                break;
            }
            upperLimit *= 2.0;
        }
        double tailIntegral = 0.0;
        if (upperLimit > mK) {
            UnivariateFunction integrand = new UnivariateFunction() {
                @Override
                public double value(double x) {
                    return S_X.applyAsDouble(x);
                }
            };
            tailIntegral = integral(integrand, mK, upperLimit);
        }
        double MK = mK + K * tailIntegral;

        return new CharMaxResult(MK, mK);
    }

    private static double erlangSurvival(double x, int k, double mu) {
        if (x <= 0.0) return 1.0;
        double S = 0.0;
        for (int i = 0; i < k; i++) {
            S += Math.pow(mu * x, (double) i) / Maths.fact((double) i);
        }
        return Math.exp(-mu * x) * S;
    }

    /**
     * Adaptive Gauss-Kronrod (G7,K15) quadrature of f on [a,b] to the MATLAB
     * integral tolerances (RelTol 1e-8, AbsTol 1e-10), bisecting the panels whose
     * error estimate exceeds the tolerance.
     */
    private static double integral(UnivariateFunction f, double a, double b) {
        if (b <= a) {
            return 0.0;
        }
        double[] est = gk15(f, a, b);
        double tol = Math.max(1e-10, 1e-8 * Math.abs(est[0]));
        return adapt(f, a, b, est[0], est[1], tol, 0);
    }

    private static double adapt(UnivariateFunction f, double a, double b, double I, double err, double tol, int depth) {
        if (err <= tol || depth >= 50 || (b - a) <= 1e-14 * Math.max(1.0, Math.abs(a))) {
            return I;
        }
        double m = 0.5 * (a + b);
        double[] left = gk15(f, a, m);
        double[] right = gk15(f, m, b);
        return adapt(f, a, m, left[0], left[1], tol / 2.0, depth + 1)
                + adapt(f, m, b, right[0], right[1], tol / 2.0, depth + 1);
    }

    private static final double[] GK_X = {
        0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
        0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
        0.586087235467691130294144838258730, 0.405845151377397166906606412076961,
        0.207784955007898467600689403773245, 0.000000000000000000000000000000000 };
    private static final double[] GK_WK = {
        0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
        0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
        0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
        0.204432940075298892414161999234649, 0.209482141084727828012999174891714 };
    private static final double[] GK_WG = {
        0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
        0.381830050505118944950369775488975, 0.417959183673469387755102040816327 };

    /** [K15 estimate, |K15 - G7|] on [a,b]. */
    private static double[] gk15(UnivariateFunction f, double a, double b) {
        double c = 0.5 * (a + b);
        double h = 0.5 * (b - a);
        double fc = f.value(c);
        double resK = fc * GK_WK[7];
        double resG = fc * GK_WG[3];
        for (int j = 0; j < 7; j++) {
            double dx = h * GK_X[j];
            double f1 = f.value(c - dx);
            double f2 = f.value(c + dx);
            resK += GK_WK[j] * (f1 + f2);
            if (j % 2 == 1) {
                resG += GK_WG[j / 2] * (f1 + f2);
            }
        }
        return new double[] { resK * h, Math.abs((resK - resG) * h) };
    }
}

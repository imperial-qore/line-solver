/**
 * @file Order statistics and G(K) bound factors for Fork-Join analysis
 *
 * Computes order statistics (CDF and expected value of the k-th smallest of K
 * i.i.d. random variables) and the G(K) scaling factors used in the
 * mean-variance approximation X_K^max ~ mu + sigma * G(K).
 *
 * @since LINE 3.0
 */
package jline.api.fj;

import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.analysis.UnivariateFunction;

import jline.util.Maths;

public final class FJ_order_stat {
    private FJ_order_stat() {}

    /**
     * Compute G(K) factors for expected maximum approximation.
     */
    public static double fj_gk_bound(int K, String type) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }

        String t = type.toLowerCase();
        if ("exp".equals(t)) {
            return FJ_harmonic.fj_harmonic(K) - 1.0;
        } else if ("uniform".equals(t)) {
            return Math.sqrt(3.0) * (K - 1) / (K + 1);
        } else if ("evd".equals(t)) {
            return Math.sqrt(6.0) * Math.log(K) / Math.PI;
        } else if ("bound".equals(t)) {
            return ((double) (K - 1)) / Math.sqrt(2.0 * K - 1.0);
        } else {
            throw new IllegalArgumentException("Unknown type: " + type + ". Valid: exp, uniform, evd, bound.");
        }
    }

    public static double fj_gk_bound(int K) {
        return fj_gk_bound(K, "exp");
    }

    /**
     * Compute all G(K) bound factors.
     */
    public static GKBoundResult fj_gk_bound_all(int K) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }

        return new GKBoundResult(
                K,
                FJ_harmonic.fj_harmonic(K) - 1.0,
                Math.sqrt(3.0) * (K - 1) / (K + 1),
                Math.sqrt(6.0) * Math.log(K) / Math.PI,
                ((double) (K - 1)) / Math.sqrt(2.0 * K - 1.0)
        );
    }

    /**
     * CDF of the k-th order statistic (k-th smallest) of K i.i.d. random
     * variables at y, together with its expected value (port of MATLAB
     * fj_order_stat with two outputs).
     *
     * <p>F_{Y_k}(y) = sum_{j=k}^{K} C(K,j) F_X(y)^j (1-F_X(y))^{K-j}
     * (F_X(y)^K for k=K). The mean is E[Y_K] = integral_0^inf [1-F_X^K] for the
     * maximum, E[Y_1] = integral_0^inf [1-F_X]^K for the minimum and, for
     * 1&lt;k&lt;K, integral_0^inf t K C(K-1,k-1) f_X(t) F_X(t)^{k-1} (1-F_X(t))^{K-k} dt
     * with the central finite-difference density f_X (eps=1e-8). The horizon is
     * the first u=2^n with F_X(u) &gt;= 0.999999.</p>
     *
     * @param y   value at which the CDF is evaluated
     * @param k   order of the statistic (1 = minimum, K = maximum)
     * @param K   total number of random variables
     * @param F_X CDF function handle
     * @return [F_Yk, E_Yk]
     */
    public static OrderStatResult fj_order_stat(double y, final int k, final int K, final DoubleUnaryOperator F_X) {
        if (k < 1 || k > K) {
            throw new IllegalArgumentException("k must satisfy 1 <= k <= K. Got k=" + k + ", K=" + K + ".");
        }

        double F_Yk = fj_order_stat_cdf(F_X.applyAsDouble(y), k, K);

        UnivariateFunction integrand;
        if (k == K) {
            // Expected value of maximum: E[Y_K] = integral_0^inf [1 - F_X(y)^K] dy
            integrand = new UnivariateFunction() {
                @Override
                public double value(double t) {
                    return 1.0 - Math.pow(F_X.applyAsDouble(t), K);
                }
            };
        } else if (k == 1) {
            // Expected value of minimum: E[Y_1] = integral_0^inf [1 - F_X(y)]^K dy
            integrand = new UnivariateFunction() {
                @Override
                public double value(double t) {
                    return Math.pow(1.0 - F_X.applyAsDouble(t), K);
                }
            };
        } else {
            // General case: E[Y_k] = integral_0^inf y f_{Y_k}(y) dy with
            // f_{Y_k}(y) = K C(K-1,k-1) f_X(y) F_X(y)^{k-1} (1-F_X(y))^{K-k}
            final double epsVal = 1e-8;
            final double coeff = K * Maths.binomialCoeff(K - 1, k - 1);
            integrand = new UnivariateFunction() {
                @Override
                public double value(double t) {
                    double fX = (F_X.applyAsDouble(t + epsVal) - F_X.applyAsDouble(t - epsVal)) / (2.0 * epsVal);
                    double FX = F_X.applyAsDouble(t);
                    return t * coeff * fX * Math.pow(FX, k - 1) * Math.pow(1.0 - FX, K - k);
                }
            };
        }

        // Find reasonable upper limit (where CDF is very close to 1)
        double upperLimit = 1.0;
        for (int iter = 0; iter < 100; iter++) {
            if (F_X.applyAsDouble(upperLimit) >= 0.999999) {
                break;
            }
            upperLimit *= 2.0;
        }
        double E_Yk = integral(integrand, 0.0, upperLimit);

        return new OrderStatResult(F_Yk, E_Yk);
    }

    /**
     * CDF of k-th order statistic of K i.i.d. random variables.
     */
    public static double fj_order_stat_cdf(double FXy, int k, int K) {
        if (k < 1 || k > K) {
            throw new IllegalArgumentException("k must satisfy 1 <= k <= K. Got k=" + k + ", K=" + K + ".");
        }

        if (k == K) {
            // Maximum (K-th order statistic)
            return Math.pow(FXy, K);
        }

        // General k-th order statistic
        double FYk = 0.0;
        for (int j = k; j <= K; j++) {
            FYk += Maths.binomialCoeff(K, j)
                    * Math.pow(FXy, j)
                    * Math.pow(1.0 - FXy, K - j);
        }
        return FYk;
    }

    /**
     * Expected value of the maximum of K i.i.d. random variables via numerical integration.
     */
    public static double fj_order_stat_expected_max(int K, DoubleUnaryOperator cdfFunc, double upperLimit) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }

        // Composite Simpson's rule
        int numPoints = 10001;
        double h = upperLimit / (numPoints - 1);
        double integral = 0.0;
        for (int i = 0; i < numPoints; i++) {
            double t = i * h;
            double cdfVal = cdfFunc.applyAsDouble(t);
            double integrandVal = 1.0 - Math.pow(cdfVal, K);

            double weight;
            if (i == 0 || i == numPoints - 1) {
                weight = 1.0;
            } else if (i % 2 == 1) {
                weight = 4.0;
            } else {
                weight = 2.0;
            }
            integral += weight * integrandVal;
        }
        integral *= h / 3.0;

        return integral;
    }

    /**
     * Expected value of the minimum of K i.i.d. random variables via numerical integration.
     */
    public static double fj_order_stat_expected_min(int K, DoubleUnaryOperator cdfFunc, double upperLimit) {
        if (K < 1) {
            throw new IllegalArgumentException("K must be a positive integer. Got K=" + K + ".");
        }

        // Composite Simpson's rule
        int numPoints = 10001;
        double h = upperLimit / (numPoints - 1);
        double integral = 0.0;
        for (int i = 0; i < numPoints; i++) {
            double t = i * h;
            double cdfVal = cdfFunc.applyAsDouble(t);
            double integrandVal = Math.pow(1.0 - cdfVal, K);

            double weight;
            if (i == 0 || i == numPoints - 1) {
                weight = 1.0;
            } else if (i % 2 == 1) {
                weight = 4.0;
            } else {
                weight = 2.0;
            }
            integral += weight * integrandVal;
        }
        integral *= h / 3.0;

        return integral;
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

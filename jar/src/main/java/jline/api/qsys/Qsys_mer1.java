/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import jline.io.LineNumericalException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/E_r/1 queue by the method of phases: the number of phases in the
 * system has p_n = sum_k c_k x_k^n, where x_1..x_r are the roots inside the
 * unit disk of mu x^(r+1) - (lambda + mu) x^r + lambda = 0 and
 * c_k = (1 - rho) / prod_{j != k} (1 - x_j / x_k). Waiting and sojourn time
 * laws follow from the same roots.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mer1.m}. The fields
 * "roots" and "coeffs" hold Complex[] arrays.
 */
public final class Qsys_mer1 {

    private Qsys_mer1() {}

    public static Map<String, Object> qsys_mer1(double lambda, double mu, int r) {
        return qsys_mer1(lambda, mu, r, null, null, null);
    }

    /**
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles in (0, 100) of W and T, or null
     * @param nmax        last level of queueLengthDist, or null (tail below 1e-14)
     */
    public static Map<String, Object> qsys_mer1(double lambda, final double mu, final int r, double[] tPoints,
                                                double[] percentiles, Integer nmax) {
        double[] pct = checkPercentiles(percentiles);
        if (!(lambda > 0) || !(mu > 0)) {
            throw new LineException("lambda and mu must be positive scalars");
        }
        if (r < 1) {
            throw new LineException("r must be a positive integer");
        }
        double rho = lambda * r / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        // descending coefficients [mu, -(lambda+mu), zeros(r-1), lambda]
        double[] coef = new double[r + 2];
        coef[0] = mu;
        coef[1] = -(lambda + mu);
        coef[r + 1] = lambda;
        List<Complex> inside = new ArrayList<Complex>();
        for (Complex z : roots(coef)) {
            if (z.abs() < 1 - 1e-10) {
                inside.add(z);
            }
        }
        if (inside.size() != r) {
            throw new LineNumericalException(ErrorId.numerical("Root"), String.format(
                    "found %d roots inside the unit disk, expected %d", inside.size(), r));
        }
        final Complex[] x = inside.toArray(new Complex[0]);
        final Complex[] ck = new Complex[r];
        for (int k = 0; k < r; k++) {
            Complex prod = Complex.ONE;
            for (int j = 0; j < r; j++) {
                if (j != k) {
                    prod = prod.multiply(Complex.ONE.subtract(x[j].divide(x[k])));
                }
            }
            ck[k] = new Complex(1 - rho).divide(prod);
        }
        double ES = r / mu, ES2 = r * (r + 1) / (mu * mu), ES3 = r * (r + 1) * (r + 2) / (mu * mu * mu);
        Map<String, Object> m = Qsys_mg1.qsys_mg1(lambda, 1 / ES, FastMath.sqrt(ES2 / (ES * ES) - 1), ES3);

        double xmax = 0, cmax = 0;
        for (int k = 0; k < r; k++) {
            xmax = FastMath.max(xmax, x[k].abs());
            cmax = FastMath.max(cmax, ck[k].abs());
        }
        int nlev;
        if (nmax == null) {
            int nph = (int) FastMath.ceil(FastMath.log(1e-14 * (1 - xmax) / cmax) / FastMath.log(xmax)) + r;
            nph = FastMath.max(nph, r);
            nlev = (int) FastMath.ceil((double) nph / r);
        } else {
            nlev = nmax;
        }
        final int nph = nlev * r;
        final double[] p = new double[nph + 1];
        for (int n = 0; n <= nph; n++) {
            double s = 0;
            for (int k = 0; k < r; k++) {
                s += ck[k].multiply(x[k].pow((double) n)).getReal();
            }
            p[n] = FastMath.max(s, 0);
        }
        double[] q = new double[nlev + 1];
        q[0] = p[0];
        for (int i = 1; i <= nlev; i++) {
            double s = 0;
            for (int j = (i - 1) * r + 1; j <= i * r; j++) {
                s += p[j];
            }
            q[i] = s;
        }
        m.put("queueLengthDist", row(q));
        m.put("phaseDist", row(p));
        m.put("roots", x);
        m.put("coeffs", ck);
        DoubleUnaryOperator Wccdf = t -> {
            if (t < 0) {
                return 1.0;
            }
            Complex s = Complex.ZERO;
            for (int k = 0; k < r; k++) {
                Complex om = Complex.ONE.subtract(x[k]);
                s = s.add(ck[k].multiply(x[k]).divide(om).multiply(om.multiply(-mu * t).exp()));
            }
            return s.getReal();
        };
        DoubleUnaryOperator Tccdf = t -> {
            if (t < 0) {
                return 1.0;
            }
            double s = 0;
            for (int n = 0; n <= nph; n++) {
                s += p[n] * gammaincUpper(mu * t, n + r);
            }
            return s;
        };
        if (given(tPoints)) {
            double[] wc = new double[tPoints.length], tc = new double[tPoints.length];
            for (int i = 0; i < tPoints.length; i++) {
                wc[i] = 1 - Wccdf.applyAsDouble(tPoints[i]);
                tc[i] = 1 - Tccdf.applyAsDouble(tPoints[i]);
            }
            m.put("tPoints", row(tPoints));
            m.put("waitingTimeCdf", row(wc));
            m.put("sojournTimeCdf", row(tc));
        }
        if (given(pct)) {
            double hi = 50 / (mu * (1 - xmax));
            double[] wp = new double[pct.length], tp = new double[pct.length];
            for (int i = 0; i < pct.length; i++) {
                wp[i] = ccdfInverse(Wccdf, 1 - pct[i] / 100, hi);
                tp[i] = ccdfInverse(Tccdf, 1 - pct[i] / 100, hi);
            }
            m.put("percentiles", row(pct));
            m.put("waitingTimePercentile", row(wp));
            m.put("sojournTimePercentile", row(tp));
        }
        m.put("analyzer", String.format("exact:M/E%d/1", r));
        return m;
    }

    /**
     * MATLAB roots: eigenvalues of the companion matrix of the polynomial with
     * descending coefficients c (c[0] != 0), each polished by Newton steps.
     */
    private static Complex[] roots(double[] c) {
        int n = c.length - 1;
        double[][] M = new double[n][n];
        for (int j = 0; j < n; j++) {
            M[0][j] = -c[j + 1] / c[0];
        }
        for (int i = 1; i < n; i++) {
            M[i][i - 1] = 1;
        }
        EigenDecomposition ed = new EigenDecomposition(new Array2DRowRealMatrix(M, false));
        double[] re = ed.getRealEigenvalues();
        double[] im = ed.getImagEigenvalues();
        Complex[] z = new Complex[n];
        for (int i = 0; i < n; i++) {
            Complex zi = new Complex(re[i], im[i]);
            for (int it = 0; it < 3; it++) {
                Complex f = Complex.ZERO, df = Complex.ZERO;
                for (int j = 0; j <= n; j++) {
                    df = df.multiply(zi).add(f);
                    f = f.multiply(zi).add(c[j]);
                }
                if (df.abs() == 0) {
                    break;
                }
                Complex zn = zi.subtract(f.divide(df));
                if (zn.isNaN()) {
                    break;
                }
                zi = zn;
            }
            z[i] = zi;
        }
        return z;
    }
}

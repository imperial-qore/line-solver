/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import static jline.GlobalConstants.Inf;

import jline.util.Pair;
import jline.util.RandomManager;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.analysis.solvers.BrentSolver;
import org.apache.commons.math3.util.FastMath;

import java.io.Serializable;
import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Log-logistic (Fisk) distribution with scale alpha (the median) and shape beta,
 * F(t) = 1 / (1 + (t/alpha)^(-beta)) for t &gt;= 0.
 *
 * <p>Its hazard rate is decreasing for beta &lt;= 1 and unimodal for beta &gt; 1, a
 * shape the Weibull and Gamma families cannot produce. Moment k exists only for
 * k &lt; beta, E[X^k] = alpha^k b/sin(b) with b = k*pi/beta, and the SCV is
 * tan(b)/b - 1 with b = pi/beta. See K. S. Trivedi, A. Bobbio, "Reliability and
 * Availability Engineering", Cambridge Univ. Press, 2017, Sec. 3.2.7.</p>
 */
public class LogLogistic extends ContinuousDistribution implements Serializable {

    /**
     * @param shape shape beta &gt; 0
     * @param scale scale alpha &gt; 0, the median
     */
    public LogLogistic(double shape, double scale) {
        super("LogLogistic", 2, new Pair<Double, Double>(0.0, Inf));
        if (!(shape > 0)) {
            line_error(mfilename(new Object() {
            }), "shape parameter must be > 0.0");
        }
        if (!(scale > 0)) {
            line_error(mfilename(new Object() {
            }), "scale parameter must be > 0.0");
        }
        this.setParam(1, "alpha", scale);
        this.setParam(2, "beta", shape);
    }

    /**
     * Fit shape and scale to a mean and an SCV. The SCV tan(b)/b - 1, b = pi/beta,
     * rises monotonically from 0 to Inf on b in (0, pi/2), so the shape follows from
     * a bracketed root search and the scale from the mean, alpha = MEAN*sin(b)/b.
     */
    public static LogLogistic fitMeanAndSCV(double mean, double scv) {
        if (!(mean > 0) || !(scv > 0) || !Double.isFinite(scv)) {
            line_error(mfilename(new Object() {
            }), "fitMeanAndSCV requires a positive mean and a positive finite SCV");
        }
        double lo = 1e-8;
        double hi = FastMath.PI / 2 * (1 - 1e-15);
        BrentSolver solver = new BrentSolver(1e-15, 1e-15);
        double b = solver.solve(1000, x -> FastMath.tan(x) / x - 1 - scv, lo, hi);
        double shape = FastMath.PI / b;
        double scale = mean * FastMath.sin(b) / b;
        return new LogLogistic(shape, scale);
    }

    public double getScale() {
        return (double) this.getParam(1).getValue();
    }

    public double getShape() {
        return (double) this.getParam(2).getValue();
    }

    /** Raw moment E[X^k], Inf when k &gt;= beta. */
    public double getMoment(int k) {
        double alpha = getScale();
        double beta = getShape();
        if (k == 0) {
            return 1.0;
        }
        if (k >= beta) {
            return Inf;
        }
        double b = k * FastMath.PI / beta;
        return FastMath.pow(alpha, k) * b / FastMath.sin(b);
    }

    @Override
    public double getMean() {
        return getMoment(1);
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    @Override
    public double getSCV() {
        double beta = getShape();
        if (beta <= 2) {
            return Inf;
        }
        double b = FastMath.PI / beta;
        return FastMath.tan(b) / b - 1;
    }

    @Override
    public double getVar() {
        double m = getMean();
        return getSCV() * m * m;
    }

    @Override
    public double getSkewness() {
        double beta = getShape();
        if (beta <= 3) {
            return Inf;
        }
        double m1 = getMoment(1), m2 = getMoment(2), m3 = getMoment(3);
        double var = m2 - m1 * m1;
        return (m3 - 3 * m1 * var - m1 * m1 * m1) / FastMath.pow(var, 1.5);
    }

    @Override
    public double evalCDF(double t) {
        if (t <= 0) {
            return 0.0;
        }
        double z = FastMath.pow(t / getScale(), getShape());
        return Double.isInfinite(z) ? 1.0 : z / (1 + z);
    }

    public double evalPDF(double t) {
        if (t <= 0) {
            double beta = getShape();
            return (t == 0 && beta < 1) ? Inf : (t == 0 && beta == 1 ? 1.0 / getScale() : 0.0);
        }
        double alpha = getScale();
        double beta = getShape();
        double x = t / alpha;
        double xb = FastMath.pow(x, beta);
        return (beta / alpha) * FastMath.pow(x, beta - 1) / ((1 + xb) * (1 + xb));
    }

    /** Quantile alpha*(u/(1-u))^(1/beta). */
    public double evalInvCDF(double u) {
        if (u <= 0) {
            return 0.0;
        }
        if (u >= 1) {
            return Inf;
        }
        return getScale() * FastMath.pow(u / (1 - u), 1.0 / getShape());
    }

    /**
     * E[exp(-sX)] = int_0^1 exp(-s Q(u)) du with the quantile Q: the integrand is
     * bounded by one and needs no truncation of the power-law tail. Composite
     * Gauss-Legendre on a grid graded toward u = 0, where Q varies fastest for small beta.
     */
    @Override
    public double evalLST(double s) {
        if (s == 0) {
            return 1.0;
        }
        final double[] gx = {-0.9061798459386640, -0.5384693101056831, 0.0,
                0.5384693101056831, 0.9061798459386640};
        final double[] gw = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                0.4786286704993665, 0.2369268850561891};
        int n = 2000;
        double sum = 0.0;
        for (int i = 0; i < n; i++) {
            double a = (double) i / n, b = (double) (i + 1) / n;
            double h = (b - a) / 2, c = (a + b) / 2;
            for (int j = 0; j < gx.length; j++) {
                double u = c + h * gx[j];
                sum += h * gw[j] * FastMath.exp(-s * evalInvCDF(u));
            }
        }
        return sum;
    }

    @Override
    public double[] sample(int n, Random random) {
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            x[i] = evalInvCDF(random.nextDouble());
        }
        return x;
    }

    @Override
    public double[] sample(int n) {
        return this.sample(n, RandomManager.getThreadRandomAsRandom());
    }

    /** Raw parameters {shape (beta), scale (alpha)}, the order of Weibull.getProcess. */
    public MatrixCell getProcess() {
        MatrixCell representation = new MatrixCell();
        representation.set(0, Matrix.singleton(getShape()));
        representation.set(1, Matrix.singleton(getScale()));
        return representation;
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import static jline.GlobalConstants.Inf;

import jline.util.Maths;
import jline.util.Pair;
import jline.util.RandomManager;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.integration.IterativeLegendreGaussIntegrator;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.distribution.WeibullDistribution;
import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.util.FastMath;

import java.io.Serializable;
import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * A Weibull distribution
 */
public class Weibull extends ContinuousDistribution implements Serializable {

    public Weibull(double shape, double scale) {
        super("Weibull", 2, new Pair<Double, Double>(0.0, Inf));
        if (shape < 0) {
            line_error(mfilename(new Object() {
            }), "shape parameter must be >= 0.0");
        }
        this.setParam(1, "alpha", scale);
        this.setParam(2, "r", shape);
    }

    public static Weibull fitMeanAndSCV(double mean, double scv) {
        // Fit distribution with given mean and squared coefficient of variation (SCV=variance/mean^2)
        double c = FastMath.sqrt(scv);
        double r = FastMath.pow(c, -1.086); //Justus approximation (1976)
        double alpha = mean / Maths.gammaFunction(1 + 1.0 / r);
        return new Weibull(r, alpha);
    }

    @Override
    public double evalCDF(double t) {
        // Evaluate the cumulative distribution function at t
        double alpha = (double) this.getParam(1).getValue();
        double r = (double) this.getParam(2).getValue();

        if (t <= 0.0) {
            return 0.0;
        } else {
            return 1 - FastMath.exp(-Math.pow(t / alpha, r));
        }
    }

    /**
     * Evaluates the probability density function (PDF) at the given point.
     * Weibull PDF: (r/α)(x/α)^(r-1) * exp(-(x/α)^r)
     *
     * @param t the point at which to evaluate the PDF
     * @return the PDF value at point t
     */
    public double evalPDF(double t) {
        if (t <= 0) {
            return 0.0;
        }
        double alpha = (double) this.getParam(1).getValue(); // scale parameter
        double r = (double) this.getParam(2).getValue(); // shape parameter
        return (r / alpha) * FastMath.pow(t / alpha, r - 1) * FastMath.exp(-FastMath.pow(t / alpha, r));
    }

    @Override
    public double evalLST(double s) {
        // A*(s) = E[exp(-sX)] has no closed form for the Weibull. With
        // y = (x/alpha)^r ~ Exp(1) and y = exp(t),
        //     A*(s) = int_R exp(t - exp(t) - c exp(t/r)) dt,   c = s*alpha,
        // smooth and bounded for every shape. See MATLAB Weibull.evalLST for the
        // window [tlo, thi] (under 1e-17 relative left out). It replaced a
        // 1000-point right-endpoint rectangle sum truncated at
        // alpha*(-log(1e-10))^(1/r), biased low (2.3% at r = 1, s = alpha = 1).
        if (s == 0.0) {
            return 1.0; // A*(0) = 1 exactly; skip the quadrature
        }
        return lstQuadrature(s, 0.0, 1e-300)[0];
    }

    /**
     * The transform at a complex s (Re(s) >= 0), by the same substitution as
     * {@link #evalLST(double)}, the real and imaginary parts integrated
     * separately. The absolute tolerance is 1e-13 times A*(Re(s)), which bounds
     * |A*(s)|, so a part that cancels to near zero still converges.
     */
    @Override
    public Complex evalLST(Complex s) {
        if (s.getImaginary() == 0.0) {
            return new Complex(evalLST(s.getReal()), 0.0);
        }
        final double bound = evalLST(s.getReal());
        final double[] v = lstQuadrature(s.getReal(), s.getImaginary(), Math.max(1e-300, 1e-13 * bound));
        return new Complex(v[0], v[1]);
    }

    private double[] lstQuadrature(double sRe, double sIm, double absTol) {
        final double alpha = (double) this.getParam(1).getValue(); // scale parameter
        final double r = (double) this.getParam(2).getValue(); // shape parameter
        final double cRe = sRe * alpha;
        final double cIm = sIm * alpha;
        final double tlo = -40.0 - r * Math.max(0.0, Math.log(FastMath.hypot(cRe, cIm)));
        double thi = Math.log(745.0);
        if (cRe > 0.0) {
            thi = Math.min(thi, r * Math.log(745.0 / cRe));
        }
        UnivariateFunction re = new UnivariateFunction() {
            @Override
            public double value(double t) {
                final double u = FastMath.exp(t / r);
                return FastMath.exp(t - FastMath.exp(t) - cRe * u) * FastMath.cos(cIm * u);
            }
        };
        IterativeLegendreGaussIntegrator integrator =
                new IterativeLegendreGaussIntegrator(64, 1e-13, absTol, 3, 128);
        final double vRe = integrator.integrate(1000000, re, tlo, thi);
        double vIm = 0.0;
        if (cIm != 0.0) {
            UnivariateFunction im = new UnivariateFunction() {
                @Override
                public double value(double t) {
                    final double u = FastMath.exp(t / r);
                    return -FastMath.exp(t - FastMath.exp(t) - cRe * u) * FastMath.sin(cIm * u);
                }
            };
            IterativeLegendreGaussIntegrator integratorIm =
                    new IterativeLegendreGaussIntegrator(64, 1e-13, absTol, 3, 128);
            vIm = integratorIm.integrate(1000000, im, tlo, thi);
        }
        return new double[]{vRe, vIm};
    }

    @Override
    public double getMean() {
        double alpha = (double) this.getParam(1).getValue();
        double r = (double) this.getParam(2).getValue();

        // Mean of Weibull: scale * Gamma(1 + 1/shape)
        return alpha * Maths.gammaFunction(1 + 1.0 / r);
    }

    @Override
    public double getRate() {
        return 1.0 / this.getMean();
    }

    @Override
    public double getSCV() {
        // Get distribution squared coefficient of variation (SCV = variance / mean^2)
        return getVar() / FastMath.pow(getMean(), 2);
    }

    @Override
    public double getSkewness() {
        double r = (double) this.getParam(2).getValue();
        double gamma1 = Maths.gammaFunction(1 + 1.0 / r);
        double gamma2 = Maths.gammaFunction(1 + 2.0 / r);
        double gamma3 = Maths.gammaFunction(1 + 3.0 / r);

        double numerator = gamma3 - 3 * gamma2 * gamma1 + 2 * FastMath.pow(gamma1, 3);
        double denominator = FastMath.pow(gamma2 - FastMath.pow(gamma1, 2), 1.5);

        return numerator / denominator;
    }

    @Override
    public double getVar() {
        double alpha = (double) this.getParam(1).getValue();
        double r = (double) this.getParam(2).getValue();
        return FastMath.pow(alpha, 2) * (Maths.gammaFunction(1 + 2 / r) - FastMath.pow(Maths.gammaFunction(1 + 1.0 / r), 2));
    }

    @Override
    public double[] sample(int n, Random random) {
        double alpha = (double) this.getParam(1).getValue();
        double r = (double) this.getParam(2).getValue();

        double[] samples = new double[(int) n];
        // Apache Commons Math WeibullDistribution constructor takes (shape, scale) order
        WeibullDistribution weibullDistribution = new WeibullDistribution(r, alpha);
        for (int i = 0; i < n; i++) {
            samples[i] = weibullDistribution.inverseCumulativeProbability(random.nextDouble());
        }
        return samples;
    }

    /**
     * Gets n samples from the distribution
     *
     * @param n - the number of samples
     * @return - n samples from the distribution
     */
    @Override
    public double[] sample(int n) {
        return this.sample(n, RandomManager.getThreadRandomAsRandom());
    }

    public MatrixCell getProcess() {
        // Returns {shape (r), scale (alpha)} for Weibull distribution
        MatrixCell representation = new MatrixCell();
        representation.set(0, Matrix.singleton((Double) this.getParam(2).getValue()));  // shape (r)
        representation.set(1, Matrix.singleton((Double) this.getParam(1).getValue()));  // scale (alpha)
        return representation;
    }

    // =================== PROPERTY ALIASES ===================
    
    /**
     * Property alias for getMean
     */
    public double mean() {
        return getMean();
    }
    
    /**
     * Property alias for getRate
     */
    public double rate() {
        return getRate();
    }
    
    /**
     * Property alias for getSCV
     */
    public double scv() {
        return getSCV();
    }
    
    /**
     * Property alias for getSkewness
     */
    public double skewness() {
        return getSkewness();
    }
    
    /**
     * Property alias for getVar
     */
    public double var() {
        return getVar();
    }
    
    /**
     * Property alias for getProcess
     */
    public MatrixCell process() {
        return getProcess();
    }
}


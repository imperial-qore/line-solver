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
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.integration.IterativeLegendreGaussIntegrator;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.distribution.LogNormalDistribution;
import org.apache.commons.math3.util.FastMath;

import java.io.Serializable;
import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * A Lognormal distribution.
 */

public class Lognormal extends ContinuousDistribution implements Serializable {
    public Lognormal(double mu, double sigma) {
        super("Lognormal", 2, new Pair<Double, Double>(0.0, Inf));
        if (sigma < 0) {
            line_error(mfilename(new Object() {
            }), "sigma parameter must be >= 0.0");
        }
        this.setParam(1, "mu", mu);
        this.setParam(2, "sigma", sigma);
    }

    public static Lognormal fitMeanAndSCV(double mean, double scv) {
        double c = FastMath.sqrt(scv);
        double mu = FastMath.log(mean / FastMath.sqrt(Math.pow(c, 2) + 1));
        double sigma = FastMath.sqrt(Math.log(Math.pow(c, 2) + 1));
        return new Lognormal(mu, sigma);
    }

    @Override
    public double evalCDF(double t) {
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        LogNormalDistribution logNormalDistribution = new LogNormalDistribution(mu, sigma);
        return logNormalDistribution.cumulativeProbability(t);
//        return 0.5 + 0.5 * UTIL.erf((Math.log(t) - mu) / (Math.sqrt(2) * sigma));
    }

    /**
     * Evaluates the probability density function (PDF) at the given point.
     *
     * @param t the point at which to evaluate the PDF
     * @return the PDF value at point t
     */
    public double evalPDF(double t) {
        if (t <= 0) {
            return 0.0;
        }
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        LogNormalDistribution logNormalDistribution = new LogNormalDistribution(mu, sigma);
        return logNormalDistribution.density(t);
    }

    @Override
    public double evalLST(double s) {
        // A*(s) = E[exp(-sX)] has no closed form for the lognormal. With
        // X = exp(mu + sigma z), z standard normal,
        //     A*(s) = int_R phi(z) exp(-s exp(mu + sigma z)) dz,
        // smooth and bounded. See MATLAB Lognormal.evalLST for the window
        // [-40, zhi]. It replaced a 1000-point right-endpoint rectangle sum
        // truncated at exp(mu + 5 sigma), biased low by the tail it dropped.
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

    private double[] lstQuadrature(final double sRe, final double sIm, double absTol) {
        final double mu = (double) this.getParam(1).getValue();
        final double sigma = (double) this.getParam(2).getValue();
        final double zlo = -40.0;
        double zhi = 40.0;
        if (sRe > 0.0) {
            zhi = Math.min(zhi, (Math.log(745.0 / sRe) - mu) / sigma);
        }
        if (!(zhi > zlo)) {
            // the transform is below the underflow floor
            return new double[]{0.0, 0.0};
        }
        final double norm = 1.0 / Math.sqrt(2.0 * Math.PI);
        UnivariateFunction re = new UnivariateFunction() {
            @Override
            public double value(double z) {
                final double x = FastMath.exp(mu + sigma * z);
                return norm * FastMath.exp(-0.5 * z * z - sRe * x) * FastMath.cos(sIm * x);
            }
        };
        IterativeLegendreGaussIntegrator integrator =
                new IterativeLegendreGaussIntegrator(64, 1e-13, absTol, 3, 128);
        final double vRe = integrator.integrate(1000000, re, zlo, zhi);
        double vIm = 0.0;
        if (sIm != 0.0) {
            UnivariateFunction im = new UnivariateFunction() {
                @Override
                public double value(double z) {
                    final double x = FastMath.exp(mu + sigma * z);
                    return -norm * FastMath.exp(-0.5 * z * z - sRe * x) * FastMath.sin(sIm * x);
                }
            };
            IterativeLegendreGaussIntegrator integratorIm =
                    new IterativeLegendreGaussIntegrator(64, 1e-13, absTol, 3, 128);
            vIm = integratorIm.integrate(1000000, im, zlo, zhi);
        }
        return new double[]{vRe, vIm};
    }

    @Override
    public double getMean() {
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        return FastMath.exp(mu + FastMath.pow(sigma, 2) / 2.0);
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    @Override
    public double getSCV() {
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        double ex = FastMath.exp(mu + FastMath.pow(sigma, 2) / 2);
        double var = (Math.exp(Math.pow(sigma, 2)) - 1) * FastMath.exp(2 * mu + FastMath.pow(sigma, 2));
        return var / FastMath.pow(ex, 2);
    }

    @Override
    public double getSkewness() {
        double sigma = (double) this.getParam(2).getValue();
        return (Math.exp(Math.pow(sigma, 2)) + 2) * FastMath.sqrt(Math.exp(Math.pow(sigma, 2)) - 1);
    }

    @Override
    public double getVar() {
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        return (Math.exp(Math.pow(sigma, 2)) - 1) * FastMath.exp(2 * mu + FastMath.pow(sigma, 2));
    }

    @Override
    public double[] sample(int n, Random random) {
        double[] samples = new double[(int) n];
        double mu = (double) this.getParam(1).getValue();
        double sigma = (double) this.getParam(2).getValue();
        for (int i = 0; i < n; i++) {
            double z = random.nextGaussian(); // Standard Normal Distribution
            double value = FastMath.exp(mu + sigma * z); // Log-normal Distribution
            samples[i] = value;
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
        // Returns {mu, sigma} for lognormal distribution
        MatrixCell representation = new MatrixCell();
        representation.set(0, Matrix.singleton((Double) this.getParam(1).getValue()));  // mu
        representation.set(1, Matrix.singleton((Double) this.getParam(2).getValue()));  // sigma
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


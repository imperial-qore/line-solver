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

import java.io.Serializable;
import java.util.Random;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * A defective law: infinite with probability pInf, otherwise distributed as an inner
 * continuous law G, so F(t) = (1-pInf) G(t) tends to 1-pInf &lt; 1.
 *
 * <p>In reliability it models a unit that never fails with probability pInf. The mean
 * is Inf whenever pInf &gt; 0, so every solver refuses it as a service or interarrival
 * time. L(0) = 1-pInf, the total finite mass. See K. S. Trivedi, A. Bobbio,
 * "Reliability and Availability Engineering", Cambridge Univ. Press, 2017,
 * Sec. 3.2.11.</p>
 */
public class Defective extends ContinuousDistribution implements Serializable {

    /**
     * @param dist continuous law on [0,Inf) used with probability 1-pInf
     * @param pInf probability of the mass at infinity, in [0,1)
     */
    public Defective(Distribution dist, double pInf) {
        super("Defective", 2, new Pair<Double, Double>(0.0, Inf));
        if (dist == null || !dist.isContinuous() || !(dist instanceof ContinuousDistribution)) {
            line_error(mfilename(new Object() {
            }), "the first argument must be a continuous distribution");
        }
        if (dist instanceof Defective) {
            line_error(mfilename(new Object() {
            }), "nested Defective laws: combine them into one, pInf = 1-(1-p1)(1-p2)");
        }
        if (!(pInf >= 0 && pInf < 1)) {
            line_error(mfilename(new Object() {
            }), "pInf must lie in [0,1)");
        }
        if (dist.getSupport().getLeft() < 0) {
            line_error(mfilename(new Object() {
            }), "the distribution must be supported on [0,Inf)");
        }
        this.setParam(1, "pInf", pInf);
        this.setParam(2, "dist", dist);
    }

    public Distribution getInner() {
        return (Distribution) this.getParam(2).getValue();
    }

    public double getPInf() {
        return (double) this.getParam(1).getValue();
    }

    @Override
    public double getMean() {
        return getPInf() > 0 ? Inf : getInner().getMean();
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    @Override
    public double getSCV() {
        return getPInf() > 0 ? Inf : getInner().getSCV();
    }

    @Override
    public double getVar() {
        return getPInf() > 0 ? Inf : getInner().getVar();
    }

    @Override
    public double getSkewness() {
        return getPInf() > 0 ? Inf : getInner().getSkewness();
    }

    /** E[X | X &lt; Inf], the mean of the inner law. */
    public double getConditionalMean() {
        return getInner().getMean();
    }

    @Override
    public double evalCDF(double t) {
        if (t < 0) {
            return 0.0;
        }
        return (1 - getPInf()) * getInner().evalCDF(t);
    }

    /** E[exp(-sX)] with exp(-s*Inf) = 0, so L(0) = 1-pInf. */
    @Override
    public double evalLST(double s) {
        return (1 - getPInf()) * getInner().evalLST(s);
    }

    @Override
    public double[] sample(int n, Random random) {
        double pInf = getPInf();
        Distribution y = getInner();
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            x[i] = (random.nextDouble() < pInf) ? Inf : y.sample(1, random)[0];
        }
        return x;
    }

    @Override
    public double[] sample(int n) {
        return this.sample(n, RandomManager.getThreadRandomAsRandom());
    }

    /** Raw parameters {pInf} followed by the inner law's process cells. */
    public MatrixCell getProcess() {
        MatrixCell representation = new MatrixCell();
        representation.set(0, Matrix.singleton(getPInf()));
        Distribution y = getInner();
        if (y instanceof ContinuousDistribution) {
            MatrixCell inner = ((ContinuousDistribution) y).getProcess();
            for (int i = 0; i < inner.size(); i++) {
                representation.set(i + 1, inner.get(i));
            }
        }
        return representation;
    }
}

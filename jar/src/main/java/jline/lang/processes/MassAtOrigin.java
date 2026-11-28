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
 * A law with an atom of probability p0 at zero, otherwise distributed as an inner
 * continuous law G: F(t) = p0 + (1-p0) G(t), t &gt;= 0.
 *
 * <p>In reliability it models a unit that fails on demand with probability p0; as a
 * service time, a fraction p0 of jobs that need no work. E[X^k] = (1-p0) E[Y^k],
 * SCV = (1+SCV_Y)/(1-p0) - 1, L(s) = p0 + (1-p0) L_Y(s). See K. S. Trivedi,
 * A. Bobbio, "Reliability and Availability Engineering", Cambridge Univ. Press, 2017,
 * Sec. 3.2.10.</p>
 */
public class MassAtOrigin extends ContinuousDistribution implements Serializable {

    /**
     * @param dist continuous law on [0,Inf) used with probability 1-p0
     * @param p0   probability of the atom at zero, in [0,1)
     */
    public MassAtOrigin(Distribution dist, double p0) {
        super("MassAtOrigin", 2, new Pair<Double, Double>(0.0, Inf));
        if (dist == null || !dist.isContinuous() || !(dist instanceof ContinuousDistribution)) {
            line_error(mfilename(new Object() {
            }), "the first argument must be a continuous distribution");
        }
        if (dist instanceof Defective) {
            line_error(mfilename(new Object() {
            }), "nest MassAtOrigin inside Defective, not the other way round");
        }
        if (!(p0 >= 0 && p0 < 1)) {
            line_error(mfilename(new Object() {
            }), "p0 must lie in [0,1)");
        }
        if (dist.getSupport().getLeft() < 0) {
            line_error(mfilename(new Object() {
            }), "the distribution must be supported on [0,Inf)");
        }
        this.setParam(1, "p0", p0);
        this.setParam(2, "dist", dist);
        this.support = new Pair<Double, Double>(0.0, dist.getSupport().getRight());
    }

    public Distribution getInner() {
        return (Distribution) this.getParam(2).getValue();
    }

    public double getP0() {
        return (double) this.getParam(1).getValue();
    }

    @Override
    public double getMean() {
        return (1 - getP0()) * getInner().getMean();
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    @Override
    public double getSCV() {
        return (1 + getInner().getSCV()) / (1 - getP0()) - 1;
    }

    @Override
    public double getVar() {
        double m = getMean();
        return getSCV() * m * m;
    }

    @Override
    public double getSkewness() {
        // E[X^k] = q E[Y^k]; rebuild the inner third moment from its mean, SCV, skewness
        Distribution y = getInner();
        double q = 1 - getP0();
        double m = y.getMean();
        double v = y.getSCV() * m * m;
        double m2y = v + m * m;
        double m3y = y.getSkewness() * FastPow.p15(v) + 3 * m * v + m * m * m;
        double m1 = q * m, m2 = q * m2y, m3 = q * m3y;
        double var = m2 - m1 * m1;
        return (m3 - 3 * m1 * var - m1 * m1 * m1) / FastPow.p15(var);
    }

    @Override
    public double evalCDF(double t) {
        if (t < 0) {
            return 0.0;
        }
        double p0 = getP0();
        return p0 + (1 - p0) * getInner().evalCDF(t);
    }

    @Override
    public double evalLST(double s) {
        double p0 = getP0();
        return p0 + (1 - p0) * getInner().evalLST(s);
    }

    @Override
    public double[] sample(int n, Random random) {
        double p0 = getP0();
        Distribution y = getInner();
        double[] x = new double[n];
        for (int i = 0; i < n; i++) {
            x[i] = (random.nextDouble() < p0) ? 0.0 : y.sample(1, random)[0];
        }
        return x;
    }

    @Override
    public double[] sample(int n) {
        return this.sample(n, RandomManager.getThreadRandomAsRandom());
    }

    /** Raw parameters {p0} followed by the inner law's process cells. */
    public MatrixCell getProcess() {
        MatrixCell representation = new MatrixCell();
        representation.set(0, Matrix.singleton(getP0()));
        Distribution y = getInner();
        if (y instanceof ContinuousDistribution) {
            MatrixCell inner = ((ContinuousDistribution) y).getProcess();
            for (int i = 0; i < inner.size(); i++) {
                representation.set(i + 1, inner.get(i));
            }
        }
        return representation;
    }

    static final class FastPow {
        static double p15(double v) {
            return v * Math.sqrt(v);
        }
    }
}

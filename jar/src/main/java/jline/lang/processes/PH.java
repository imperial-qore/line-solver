/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import jline.util.Maths;
import jline.util.RandomManager;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.Random;

import static jline.api.mam.Map_normalize.map_normalize;
import static jline.api.mam.Map_sample.map_sample;

/**
 * A general phase-type (PH) distribution
 */
@SuppressWarnings("unchecked")
public class PH extends Markovian {

    public PH(Matrix alpha, Matrix T) {
        super("PH", 3);

        // Ensure alpha is a row vector (1 x n)
        // If passed as column vector (n x 1), transpose it
        Matrix alphaRow = alpha;
        if (alpha.getNumRows() > 1 && alpha.getNumCols() == 1) {
            alphaRow = alpha.transpose();
        }

        nPhases = alphaRow.getNumElements();

        this.setParam(1, "n", nPhases);
        this.setParam(2, "alpha", alphaRow);
        this.setParam(3, "T", T);
        MatrixCell rep = new MatrixCell();
        rep.set(0, T);
        rep.set(1, T.mult(alphaRow.repmat(nPhases, 1)).scale(-1));
        this.setProcess(rep);
    }

    /**
     * Fits a PH from the mean, the squared coefficient of variation and the skewness.
     *
     * <p>The fit is the acyclic one of {@link APH#fit}, returned as a {@code PH}, as in the
     * MATLAB and Python {@code PH.fit}, whose two-state search falls back to the acyclic fitter.
     *
     * @param mean mean
     * @param scv  squared coefficient of variation
     * @param skew skewness
     * @return the fitted PH
     */
    public static PH fit(double mean, double scv, double skew) {
        return fromAPH(APH.fit(mean, scv, skew));
    }

    /**
     * Fits a PH from the mean, the variance and the skewness.
     *
     * @param mean mean
     * @param var  variance
     * @param skew skewness
     * @return the fitted PH
     */
    public static PH fitCentral(double mean, double var, double skew) {
        return fromAPH(APH.fitCentral(mean, var, skew));
    }

    /**
     * Fits a PH from the mean and the squared coefficient of variation, taking the
     * minimum-skewness third moment of the acyclic class.
     *
     * @param mean mean
     * @param scv  squared coefficient of variation
     * @return the fitted PH
     */
    public static PH fitMeanAndSCV(double mean, double scv) {
        return fromAPH(APH.fitMeanAndSCV(mean, scv));
    }

    /**
     * Fits a PH from the first three raw moments.
     *
     * @param m1 first moment
     * @param m2 second moment
     * @param m3 third moment
     * @return the fitted PH
     */
    public static PH fitRawMoments(double m1, double m2, double m3) {
        return fromAPH(APH.fitRawMoments(m1, m2, m3));
    }

    private static PH fromAPH(APH aph) {
        return new PH(aph.getInitProb(), aph.getSubgenerator());
    }

    /**
     * Evaluates the cumulative distribution function (CDF) at time t.
     * For a PH distribution, CDF(t) = 1 - alpha * exp(T*t) * e
     * where alpha is the initial probability vector, T is the subgenerator,
     * and e is a vector of ones.
     *
     * @param t the time value
     * @return the CDF value at time t
     */
    @Override
    public double evalCDF(double t) {
        if (t <= 0) {
            return 0.0;
        }

        Matrix alpha = getInitProb();
        Matrix T = getSubgenerator();

        // Compute exp(T*t)
        Matrix Tt = Matrix.scaleMult(T, t);
        Matrix expTt = Maths.matrixExp(Tt);

        // Create vector of ones
        Matrix ones = Matrix.ones(T.getNumRows(), 1);

        // CDF(t) = 1 - alpha * exp(T*t) * e
        Matrix result = alpha.mult(expTt).mult(ones);
        return 1.0 - result.get(0, 0);
    }

    @Override
    public double evalLST(double s) {
        return super.evalLST(s);
    }

    public Matrix getInitProb() {
        return (Matrix) this.getParam(2).getValue();
    }

    @Override
    public double getMean() {
        return super.getMean();
    }

    @Override
    public long getNumberOfPhases() {
        // Parameter 1 is stored from the int nPhases, so it boxes to an
        // Integer; casting the boxed value straight to long throws
        return ((Number) this.getParam(1).getValue()).longValue();
    }

    @Override
    public MatrixCell getProcess() {
        MatrixCell res;
        Matrix T = getSubgenerator();

        Matrix ones = new Matrix(T.getNumCols(), 1, T.getNumCols());
        Matrix Te = new Matrix(0, 0, 0);
        Matrix Tepie = new Matrix(0, 0, 0);
        ones.fill(1.0);
        T.mult(ones, Te);
        Te.mult(this.getInitProb(), Tepie);
        //Tepie.removeZeros(0);
        Tepie.changeSign();

        res = map_normalize(T, Tepie);
        return res;
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    @Override
    public double getSCV() {
        return super.getSCV();
    }

    @Override
    public double getSkewness() {
        return super.getSkewness();
    }

    public Matrix getSubgenerator() {
        return (Matrix) this.getParam(3).getValue();
    }

    @Override
    public double getVar() {
        return this.getSCV() * Math.pow(this.getMean(), 2);
    }

    @Override
    public double[] sample(int n) {
        return this.sample(n, RandomManager.getThreadRandomAsRandom());
    }

    @Override
    public double[] sample(int n, Random random) {
        return map_sample(D(0), D(1), n, random);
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
     * Property alias for getInitProb
     */
    public Matrix initProb() {
        return getInitProb();
    }
    
    /**
     * Property alias for getNumberOfPhases
     */
    public long numberOfPhases() {
        return getNumberOfPhases();
    }
    
    /**
     * Property alias for getNumberOfPhases
     */
    public long numPhases() {
        return getNumberOfPhases();
    }
    
    /**
     * Property alias for getProcess
     */
    public MatrixCell process() {
        return getProcess();
    }
    
    /**
     * Property alias for getSubgenerator
     */
    public Matrix subgenerator() {
        return getSubgenerator();
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.processes;

import static jline.GlobalConstants.Inf;

import jline.api.mam.*;
import jline.GlobalConstants;
import jline.util.ComplexOps;
import jline.util.Pair;
import org.apache.commons.math3.complex.Complex;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;
import org.apache.commons.math3.util.FastMath;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/**
 * An abstract class for a Markovian distribution
 */
public class Markovian extends ContinuousDistribution implements Serializable {

    protected MatrixCell process; // Associated renewal process: <0, D0>, <1, D1>, ...
    protected int nPhases;

    /**
     * Creates a new Markovian distribution with the specified name and parameter count.
     * 
     * @param name the name of this distribution type
     * @param numParam the number of parameters
     */
    public Markovian(String name, int numParam) {
        super(name, numParam, new Pair<Double, Double>(0.0, Inf));
        nPhases = 0;
    }

    /**
     * Gets the i-th matrix of the Markovian arrival process representation.
     * 
     * @param i the matrix index (0 for D0, 1 for D1, etc.)
     * @return the matrix at index i
     */
    public Matrix D(int i) {
        return this.process.get(i);
    }

    /**
     * Evaluates the cumulative distribution function at the given point.
     * 
     * @param t the point at which to evaluate the CDF
     * @return the CDF value at point t
     */
    public double evalCDF(double t) {
        Matrix D0 = D(0);
        Matrix D1 = D(1);
        return Map_cdf.map_cdf(D0, D1, Matrix.singleton(t)).toDouble();
    }

    /**
     * Evaluates the cumulative distribution function at multiple points.
     * 
     * @param tset array of points at which to evaluate the CDF
     * @return array of CDF values
     */
    public double[] evalCDF(double[] tset) {
        Matrix D0 = D(0);
        Matrix D1 = D(1);
        return Map_cdf.map_cdf(D0, D1, new Matrix(tset)).toArray1D();
    }

    @Override
    public double evalLST(double s) {
        Matrix pie = Map_pie.map_pie(D(0), D(1));
        Matrix A = D(0);
        Matrix e = Matrix.ones(nPhases, 1);
        Matrix sI = Matrix.eye(nPhases).scale(s);
        return pie.mult((sI.sub(A)).inv()).mult(A.scale(-1)).mult(e).value();
    }

    /**
     * The transform at a COMPLEX argument, pie (sI - D0)^-1 (-D0 e), which is
     * the same closed form as the real overload and is ANALYTIC, so it serves
     * the arguments off the real axis that transform inversion and root location
     * need. Overrides the CDF sum of {@link Distribution#evalLST(Complex)},
     * which would be a truncation where this is exact.
     */
    @Override
    public Complex evalLST(Complex s) {
        final Matrix pie = Map_pie.map_pie(D(0), D(1));
        final Matrix A = D(0);
        final int n = nPhases;
        final Complex[][] M = new Complex[n][n];
        final Complex[] t = new Complex[n];
        for (int i = 0; i < n; i++) {
            double exit = 0.0;
            for (int j = 0; j < n; j++) {
                M[i][j] = new Complex((i == j ? s.getReal() : 0.0) - A.get(i, j),
                        i == j ? s.getImaginary() : 0.0);
                exit += A.get(i, j);
            }
            t[i] = new Complex(-exit, 0.0);
        }
        final Complex[] y = ComplexOps.solve(M, t);
        Complex out = new Complex(0.0, 0.0);
        for (int i = 0; i < n; i++) {
            out = out.add(y[i].multiply(pie.get(i)));
        }
        return out;
    }

    /**
     * Evaluates the mean count at time t.
     * 
     * @param t the time point
     * @return the mean count at time t
     */
    public double evalMeanT(double t) {
        return t / getMean();
    }

    /**
     * Evaluates the variance count at time t.
     * 
     * @param t the time point
     * @return the variance count at time t
     */
    public double evalVarT(double t) {
        Matrix D0 = D(0);
        Matrix D1 = D(1);
        return Map_varcount.map_varcount(D0, D1, t);
    }

    /**
     * Gets the autocorrelation function at the specified lags.
     * 
     * @param lags matrix of lag values
     * @return matrix of autocorrelation values
     */
    public Matrix getACF(Matrix lags) {
        return Map_acf.map_acf(D(0), D(1), lags);
    }

    /**
     * Computes the autocorrelation of the inter-event times at the given lags,
     * supplied as a plain array.
     *
     * @param lags the lags at which to evaluate the autocorrelation
     * @return matrix of autocorrelation values
     */
    public Matrix getACF(double[] lags) {
        return getACF(new Matrix(lags));
    }

    /**
     * Gets the embedded Markov chain transition matrix.
     * 
     * @return the embedded chain matrix
     */
    public Matrix getEmbedded() {
        return Map_embedded.map_embedded(D(0), D(1));
    }

    /**
     * Gets the stationary probability vector of the embedded Markov chain.
     * 
     * @return the embedded chain stationary probabilities
     */
    public Matrix getEmbeddedProb() {
        return Map_pie.map_pie(D(0), D(1));
    }

    /**
     * Gets the index of dispersion for counts (IDC).
     * 
     * @return the IDC value
     */
    public double getIDC() {
        return Map_idc.map_idc(D(0), D(1));
    }

    /**
     * Gets the index of dispersion for counts over the finite horizon t, Var[N(t)]/E[N(t)].
     *
     * @param t the timescale
     * @return the IDC at timescale t
     */
    public double getIDC(double t) {
        MatrixCell D = new MatrixCell();
        D.set(0, D(0));
        D.set(1, D(1));
        return Map_count_var.map_count_var(D, t) / Map_count_mean.map_count_mean(D, t);
    }

    /**
     * Gets the index of dispersion for intervals (IDI).
     * For renewal processes, IDI = IDC.
     * 
     * @return the IDI value
     */
    public double getIDI() {
        return getIDC();
    }

    /**
     * Gets the initial probability vector.
     * 
     * @return the initial probabilities
     */
    public Matrix getInitProb() {
        return getEmbeddedProb();
    }

    /**
     * Gets the mean of this Markovian distribution.
     * 
     * @return the mean value, or NaN if the process contains NaN values
     */
    public double getMean() {
        MatrixCell rep = getProcess();
        if (rep.get(0).hasNaN()) {
            return Double.NaN;
        } else {
            if (isDefectivePH()) {
                return defectivePHMoments(getInitProb(), getSubgenerator(), 1)[0];
            }
            Matrix D0 = D(0);
            Matrix D1 = D(1);
            return Map_mean.map_mean(D0, D1);
        }
    }

    /**
     * Whether this is a DEFECTIVE PH or APH, one whose entry vector sums to less
     * than one, so that with probability 1 - sum(alpha) the law is the atom at
     * zero. Its moments are the UNCONDITIONAL E[X^k] = k! alpha (-T)^-k e, the
     * atom included, as MATLAB Markovian and C++ Distrib::phase_type give them.
     * The map_* route does not apply there: D0 + D1 = T - T e alpha is not a
     * generator, and getProcess renormalizes D0 into a different law.
     *
     * @return true for a PH or APH with sum(alpha) &lt; 1
     */
    protected boolean isDefectivePH() {
        if (!(this instanceof PH) && !(this instanceof APH)) {
            return false;
        }
        Matrix alpha = getInitProb();
        double s = 0.0;
        for (int j = 0; j < alpha.getNumElements(); j++) {
            s += alpha.get(j);
        }
        return s < 1.0 - 1e-10;
    }

    /**
     * Unconditional raw moments E[X^k] = k! alpha (-T)^-k e, k = 1..n, of the
     * phase-type law (alpha, T).
     *
     * @param alpha entry vector (row or column)
     * @param T     subgenerator
     * @param n     highest order
     * @return the n raw moments
     */
    protected static double[] defectivePHMoments(Matrix alpha, Matrix T, int n) {
        int order = T.getNumRows();
        Matrix negT = T.copy();
        negT.changeSign();
        Matrix M = negT.inv();
        double[] v = new double[order];
        for (int j = 0; j < order; j++) {
            v[j] = alpha.get(j);
        }
        double[] out = new double[n];
        for (int k = 1; k <= n; k++) {
            double[] w = new double[order];
            double total = 0.0;
            for (int j = 0; j < order; j++) {
                double acc = 0.0;
                for (int i = 0; i < order; i++) {
                    acc += v[i] * M.get(i, j);
                }
                w[j] = k * acc;
                total += w[j];
            }
            v = w;
            out[k - 1] = total;
        }
        return out;
    }

    /**
     * Sets the mean of this Markovian distribution by scaling the process.
     * 
     */
    public void setMean(double newMean) {
        Matrix D0 = D(0);
        Matrix D1 = D(1);
        if (newMean == 0.0) {
            this.process = Map_scale.map_scale(D0, D1, GlobalConstants.Zero);
        } else {
            this.process = Map_scale.map_scale(D0, D1, newMean);
        }
    }

    /**
     * Gets the first three moments of this distribution.
     * 
     * @return list containing the first, second, and third moments
     */
    public List<Double> getMoments() {
        List<Double> moments = new ArrayList<>();
        if (isDefectivePH()) {
            double[] m = defectivePHMoments(getInitProb(), getSubgenerator(), 3);
            for (int i = 0; i < 3; i++) {
                moments.add(m[i]);
            }
            return moments;
        }
        for (int i = 1; i <= 3; i++) {
            moments.add(Map_moment.map_moment(D(0), D(1), i));
        }
        return moments;
    }

    /**
     * Gets the diagonal rate matrix containing the negative diagonal elements of D0.
     * 
     * @return column vector of rates
     */
    public Matrix getMu() {
        Matrix aph_1 = D(0);
        int size = FastMath.min(aph_1.getNumCols(), aph_1.getNumRows());
        Matrix res = new Matrix(size, 1, size);
        for (int i = 0; i < size; i++) {
            res.set(i, 0, -aph_1.get(i, i));
        }
        return res;
//    	Matrix aph_1 = D(1);
//    	int size = FastMath.min(aph_1.getNumCols(), aph_1.getNumRows());
//    	Matrix res = new Matrix(size, 1, size);
//    	for(int i = 0; i < size; i++) {
//			for(int j = 0; j < size; j++) {
//				res.set(i, 0, res.get(i)+aph_1.get(i, j));
//			}
//    	}
//    	return res;
    }

    /**
     * Gets the number of phases in this Markovian distribution.
     * 
     * @return the number of phases
     */
    public long getNumberOfPhases() {
        MatrixCell PH = this.getProcess();
        return PH.get(1).getNumCols();
    }

    /**
     * Gets the exit probability vector (phi).
     * 
     * @return column vector of exit probabilities for each phase
     */
    public Matrix getPhi() {
        MatrixCell aph = this.getProcess();
        Matrix ones = new Matrix(aph.get(0).getNumRows(), 1, aph.get(0).getNumRows());
        Matrix res = new Matrix(aph.get(1).getNumRows(), 1);
        Matrix mu = getMu();

        ones.fill(1.0);
        aph.get(1).mult(ones, res);
        res.divideRows(mu.getNonZeroValues(), 0);
        return res;
    }

    /**
     * Gets the matrix representation of this Markovian process.
     * 
     * @return MatrixCell containing D0, D1, ... matrices
     */
    public MatrixCell getProcess() {
        return process;
    }

    /**
     * Gets the (D0, D1, ...) representation, as MATLAB's {@code getRepresentation}; same as {@link #getProcess()}.
     *
     * @return MatrixCell whose element k is D_k
     */
    public MatrixCell getRepresentation() {
        return getProcess();
    }

    /**
     * Sets the matrix representation of this Markovian process.
     * 
     * @param D MatrixCell containing D0, D1, ... matrices
     */
    public void setProcess(MatrixCell D) {
        process = D;
    }

    @Override
    public double getRate() {
        return 1.0 / getMean();
    }

    /**
     * Sets the rate of this Markovian distribution by scaling the process.
     * 
     */
    public void setRate(double newRate) {
        Matrix D0 = D(0);
        Matrix D1 = D(1);
        if (newRate == 0.0) {
            this.process = Map_scale.map_scale(D0, D1, 1 / GlobalConstants.Zero);
        } else {
            this.process = Map_scale.map_scale(D0, D1, 1 / newRate);
        }
    }

    public double getSCV() {
        MatrixCell rep = getProcess();
        if (rep.get(0).hasNaN()) {
            return Double.NaN;
        } else {
            if (isDefectivePH()) {
                double[] m = defectivePHMoments(getInitProb(), getSubgenerator(), 2);
                return (m[1] - m[0] * m[0]) / (m[0] * m[0]);
            }
            Matrix D0 = D(0);
            Matrix D1 = D(1);
            return Map_scv.map_scv(D0, D1);
        }
    }

    public double getSkewness() {
        if (isDefectivePH()) {
            double[] m = defectivePHMoments(getInitProb(), getSubgenerator(), 3);
            double m3c = m[2] - 3 * m[1] * m[0] + 2 * m[0] * m[0] * m[0];
            return m3c / FastMath.pow(m[1] - m[0] * m[0], 1.5);
        }
        return Map_skew.map_skew(D(0), D(1));
    }

    /**
     * Gets the subgenerator D0 of the phase-type representation (alpha, D0), as
     * MATLAB's Markovian.getSubgenerator does. It returned D0 + D1, the full
     * generator, before 2026-11-30, so every exit rate -D0*e read through it was
     * zero for Exp, Erlang, HyperExp and Coxian (PH, APH and MPH override it).
     *
     * @return the subgenerator D0
     */
    public Matrix getSubgenerator() {
        return D(0);
    }

    @Override
    public double getVar() {
        if (isDefectivePH()) {
            double[] m = defectivePHMoments(getInitProb(), getSubgenerator(), 2);
            return m[1] - m[0] * m[0];
        }
        return Map_var.map_var(D(0), D(1));
    }

    public double getVariance() {
        MatrixCell rep = getProcess();
        if (rep.get(0).hasNaN()) {
            return Double.NaN;
        } else {
            if (isDefectivePH()) {
                double[] m = defectivePHMoments(getInitProb(), getSubgenerator(), 2);
                return m[1] - m[0] * m[0];
            }
            Matrix D0 = D(0);
            Matrix D1 = D(1);
            return Map_var.map_var(D0, D1);
        }
    }

    public double[] sample(int n) {
        return this.sample(n, null);
    }

    public double[] sample(int n, Random random) {
        return Map_sample.map_sample(D(0), D(1), n, random);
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
     * Property alias for getVariance
     */
    public double variance() {
        return getVariance();
    }
    
    /**
     * Property alias for getACF
     */
    public Matrix acf(int maxLag) {
        // Create a matrix with lags from 0 to maxLag
        int[] lags = new int[maxLag + 1];
        for (int i = 0; i <= maxLag; i++) {
            lags[i] = i;
        }
        return getACF(new Matrix(lags));
    }
    
    /**
     * Property alias for getEmbedded
     */
    public Matrix embedded() {
        return getEmbedded();
    }
    
    /**
     * Property alias for getEmbeddedProb
     */
    public Matrix embeddedProb() {
        return getEmbeddedProb();
    }
    
    /**
     * Property alias for getIDC
     */
    public double idc() {
        return getIDC();
    }
    
    /**
     * Property alias for getIDI
     */
    public double idi() {
        return getIDI();
    }
    
    /**
     * Property alias for getInitProb
     */
    public Matrix initProb() {
        return getInitProb();
    }
    
    /**
     * Property alias for getMoments
     */
    public List<Double> moments() {
        return getMoments();
    }
    
    /**
     * Property alias for getMu
     */
    public Matrix mu() {
        return getMu();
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
     * Property alias for getPhi
     */
    public Matrix phi() {
        return getPhi();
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

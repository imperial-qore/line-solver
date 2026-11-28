/**
 * @file Result of the MMAP[K]/G[K]/1 LCFS-PR matrix product-form analysis
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.List;
import java.util.function.Function;

import org.apache.commons.math3.complex.Complex;

import jline.util.matrix.Matrix;

/** Return value of qsys_mmapgk1_lcfspr, mirroring the MATLAB struct. */
public final class QsysMmapGk1LcfsprResult {
    private final Matrix lambda;
    private final double arrivalRate;
    private final double utilization;
    private final Matrix Q;
    private final Matrix kappa;
    private final List<Matrix> Rk;
    private final Matrix R;
    private final Matrix classMeanQueueLength;
    private final double meanQueueLength;
    private final Matrix meanSojournTime;
    private final Matrix queueLengthDistr;
    private final Matrix classQueueLengthDistr;
    private final Function<Complex, Complex[]> respLST;
    private final Matrix respCDF;
    private final Matrix respPoints;
    private final String analyzer;

    public QsysMmapGk1LcfsprResult(Matrix lambda, double arrivalRate, double utilization,
                                   Matrix Q, Matrix kappa, List<Matrix> Rk, Matrix R,
                                   Matrix classMeanQueueLength, double meanQueueLength,
                                   Matrix meanSojournTime, Matrix queueLengthDistr,
                                   Matrix classQueueLengthDistr, Function<Complex, Complex[]> respLST,
                                   Matrix respCDF, Matrix respPoints, String analyzer) {
        this.lambda = lambda;
        this.arrivalRate = arrivalRate;
        this.utilization = utilization;
        this.Q = Q;
        this.kappa = kappa;
        this.Rk = Rk;
        this.R = R;
        this.classMeanQueueLength = classMeanQueueLength;
        this.meanQueueLength = meanQueueLength;
        this.meanSojournTime = meanSojournTime;
        this.queueLengthDistr = queueLengthDistr;
        this.classQueueLengthDistr = classQueueLengthDistr;
        this.respLST = respLST;
        this.respCDF = respCDF;
        this.respPoints = respPoints;
        this.analyzer = analyzer;
    }

    /** Per-type arrival rates (1 x K). */
    public Matrix getLambda() { return lambda; }
    public double getArrivalRate() { return arrivalRate; }
    public double getUtilization() { return utilization; }
    /** Arrival-phase generator with the busy periods excised (ma x ma). */
    public Matrix getQ() { return Q; }
    /** Stationary vector of Q (1 x ma). */
    public Matrix getKappa() { return kappa; }
    /** The K rate matrices R_k of Takine's Theorem 1. */
    public List<Matrix> getRk() { return Rk; }
    public Matrix getR() { return R; }
    /** E[Y_k], per-type mean number in system (1 x K). */
    public Matrix getClassMeanQueueLength() { return classMeanQueueLength; }
    public double getMeanQueueLength() { return meanQueueLength; }
    /** E[W_k], per-type mean sojourn time (1 x K). */
    public Matrix getMeanSojournTime() { return meanSojournTime; }
    /** P(N = n), n = 0..nMax (1 x nMax+1), or null if not requested. */
    public Matrix getQueueLengthDistr() { return queueLengthDistr; }
    /** P(Y_k = m), m = 0..nMax (K x nMax+1), or null if not requested. */
    public Matrix getClassQueueLengthDistr() { return classQueueLengthDistr; }
    /** s -> per-type E[exp(-s W_k)], admitting complex s. */
    public Function<Complex, Complex[]> getRespLST() { return respLST; }
    /** Per-type sojourn time CDF (K x numel(respPoints)), or null if not requested. */
    public Matrix getRespCDF() { return respCDF; }
    public Matrix getRespPoints() { return respPoints; }
    public String getAnalyzer() { return analyzer; }
}

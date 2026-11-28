/**
 * @file M/M/c/K queueing system analysis
 *
 * Exact closed-form analysis of the M/M/c/K queue (c servers, total system
 * capacity K, blocked arrivals lost). Port of MATLAB qsys_mmck.m and of the
 * python-native qsys_mmck.
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.util.matrix.Matrix;

import static jline.api.qsys.QsysNumerics.*;

public final class Qsys_mmck {
    private Qsys_mmck() {}

    /** Result container for the M/M/c/K metrics. */
    public static class Result {
        /** Mean number of jobs in the system, L. */
        public final double meanQueueLength;
        /** Mean number waiting in queue, Lq. */
        public final double meanQueueLengthQ;
        /** Mean waiting time in queue, Wq (Little's law on the effective rate). */
        public final double meanWaitingTime;
        /** Mean sojourn time, W. */
        public final double meanSojournTime;
        /** Per-server utilization, lambdaEff/(c*mu). */
        public final double utilization;
        /** Effective throughput, lambda*(1 - pK). */
        public final double throughput;
        /** Blocking probability, pK. */
        public final double lossProbability;
        /** Stationary distribution [p_0 .. p_K] (row). */
        public Matrix queueLengthDist;
        /** Variance of the number in system. */
        public double varQueueLength;
        /** Distribution seen by an admitted arrival, p_n/(1-p_K), n = 0..K-1 (row). */
        public Matrix arrivalDist;
        /** Probability that an admitted arrival waits. */
        public double probWait;
        /** Mean waiting time of an arrival that waits. */
        public double condMeanWaitingTime;
        /** Variance of the FCFS waiting time. */
        public double varWaitingTime;
        /** Variance of the FCFS sojourn time. */
        public double varSojournTime;
        /** Time points of the cdfs (null unless requested). */
        public Matrix tPoints;
        /** Waiting-time cdf at tPoints (null unless requested). */
        public Matrix waitingTimeCdf;
        /** Sojourn-time cdf at tPoints (null unless requested). */
        public Matrix sojournTimeCdf;
        /** Requested percentiles (null unless requested). */
        public Matrix percentiles;
        /** Waiting-time percentiles (null unless requested). */
        public Matrix waitingTimePercentile;
        /** Sojourn-time percentiles (null unless requested). */
        public Matrix sojournTimePercentile;
        /** Analyzer label, exact:M/M/c/K. */
        public String analyzer;

        Result(double L, double Lq, double Wq, double W, double util, double tput, double pK) {
            this.meanQueueLength = L;
            this.meanQueueLengthQ = Lq;
            this.meanWaitingTime = Wq;
            this.meanSojournTime = W;
            this.utilization = util;
            this.throughput = tput;
            this.lossProbability = pK;
        }
    }

    /**
     * Analyzes an M/M/c/K queueing system exactly.
     *
     * Stationary distribution (truncated Erlang form): with a = lambda/mu and
     * rho = a/c, p_n prop a^n/n! for n &lt;= c and a^c/c! * rho^(n-c) for
     * c &lt;= n &lt;= K, normalized over the K+1 levels.
     *
     * @param lambda Poisson arrival rate (&gt; 0)
     * @param mu     Per-server exponential service rate (&gt; 0)
     * @param c      Number of servers (&gt;= 1)
     * @param K      System capacity, total jobs allowed (K &gt;= c)
     * @return Result with mean counts, times, utilization, throughput and loss
     */
    public static Result qsys_mmck(double lambda, double mu, int c, int K) {
        return qsys_mmck(lambda, mu, c, K, null, null);
    }

    /**
     * Analyzes an M/M/c/K queueing system exactly, with the FCFS waiting and
     * sojourn time laws of an admitted arrival.
     *
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles in (0, 100) of the waiting/sojourn time, or null
     */
    public static Result qsys_mmck(double lambda, double mu, int c, int K, double[] tPoints,
                                   double[] percentiles) {
        if (lambda <= 0 || mu <= 0 || c < 1 || K < c) {
            throw new IllegalArgumentException("qsys_mmck: require lambda>0, mu>0, c>=1, K>=c");
        }
        double a = lambda / mu;
        double rho = a / c;

        double[] p = new double[K + 1];
        double fact = 1.0; // n! running product
        for (int n = 0; n < c; n++) {
            if (n > 0) fact *= n;   // fact == n! after this line
            p[n] = FastMath.pow(a, n) / fact;
        }
        // fact == (c-1)! on exit; c! = (c-1)! * c
        double cfact = fact * c;
        double acOverCfact = FastMath.pow(a, c) / cfact;
        for (int n = c; n <= K; n++) {
            p[n] = acOverCfact * FastMath.pow(rho, n - c);
        }
        double S = 0.0;
        for (int n = 0; n <= K; n++) S += p[n];
        if (!Double.isFinite(S) || S <= 0) {
            throw new LineNumericalException(ErrorId.numerical("Overflow"),
                    "Stationary distribution failed to normalize (numerical overflow?)");
        }
        for (int n = 0; n <= K; n++) p[n] /= S;

        double L = 0.0, Lq = 0.0;
        for (int n = 0; n <= K; n++) {
            L += n * p[n];
            if (n > c) Lq += (n - c) * p[n];
        }
        double pK = p[K];
        double lambdaEff = lambda * (1.0 - pK);
        double util = lambdaEff / (c * mu);
        double Wq = lambdaEff > 0 ? Lq / lambdaEff : 0.0;
        double W = lambdaEff > 0 ? L / lambdaEff : 0.0;
        Result r = new Result(L, Lq, Wq, W, util, lambdaEff, pK);
        double L2 = 0.0;
        for (int n = 0; n <= K; n++) L2 += (double) n * n * p[n];
        r.queueLengthDist = row(p);
        r.varQueueLength = L2 - L * L;
        final double[] Pi = new double[K];
        for (int n = 0; n < K; n++) Pi[n] = p[n] / (1 - pK);
        r.arrivalDist = row(Pi);
        final double theta = c * mu;
        int nwN = FastMath.max(0, K - c);
        final double[] m = new double[nwN];
        final double[] Piw = new double[nwN];
        double probWait = 0, EW2 = 0;
        for (int j = 0; j < nwN; j++) {
            m[j] = j + 1;
            Piw[j] = Pi[c + j];
            probWait += Piw[j];
            EW2 += Piw[j] * m[j] * (m[j] + 1);
        }
        EW2 /= theta * theta;
        r.probWait = probWait;
        r.condMeanWaitingTime = probWait > 0 ? Wq / probWait : 0.0;
        r.varWaitingTime = EW2 - Wq * Wq;
        r.varSojournTime = EW2 - Wq * Wq + 1 / (mu * mu);
        final double muF = mu;
        final int cF = c;
        DoubleUnaryOperator Wccdf = t -> Qsys_mmckk.waitCcdf(t, Piw, m, theta);
        DoubleUnaryOperator Tccdf = t -> Qsys_mmckk.sojournCcdf(t, Pi, Piw, m, theta, muF, cF);
        if (given(tPoints)) {
            double[] wc = new double[tPoints.length];
            double[] tc = new double[tPoints.length];
            for (int i = 0; i < tPoints.length; i++) {
                wc[i] = 1 - Wccdf.applyAsDouble(tPoints[i]);
                tc[i] = 1 - Tccdf.applyAsDouble(tPoints[i]);
            }
            r.tPoints = row(tPoints);
            r.waitingTimeCdf = row(wc);
            r.sojournTimeCdf = row(tc);
        }
        if (given(percentiles)) {
            checkPercentiles(percentiles);
            double hiT = (K + 50) / FastMath.min(mu, theta);
            double[] wp = new double[percentiles.length];
            double[] tp = new double[percentiles.length];
            for (int i = 0; i < percentiles.length; i++) {
                wp[i] = ccdfInverse(Wccdf, 1 - percentiles[i] / 100, hiT);
                tp[i] = ccdfInverse(Tccdf, 1 - percentiles[i] / 100, hiT);
            }
            r.percentiles = row(percentiles);
            r.waitingTimePercentile = row(wp);
            r.sojournTimePercentile = row(tp);
        }
        r.analyzer = String.format("exact:M/M/%d/%d", c, K);
        return r;
    }
}

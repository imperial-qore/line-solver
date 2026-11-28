/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.util.FastMath;

import jline.io.LineException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/M/c/K/K finite-source (machine repair) queue: K sources, each
 * operating for an Exp(alpha) time before requesting an Exp(mu) service at one
 * of c servers, FCFS. Birth-death chain in log space; the waiting time of an
 * arrival is a mixture of Erlang laws of rate c mu weighted by the arrival
 * distribution Pi_n = (K - n) p_n / (K - L).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mmckk.m}.
 */
public final class Qsys_mmckk {

    private Qsys_mmckk() {}

    public static Map<String, Object> qsys_mmckk(double alpha, double mu, int c, int K) {
        return qsys_mmckk(alpha, mu, c, K, null, null);
    }

    /**
     * @param alpha       operating (think) rate of one source
     * @param mu          service rate of one server
     * @param c           number of servers
     * @param K           number of sources, K >= c
     * @param tPoints     time points for the waiting/sojourn cdfs, or null
     * @param percentiles percentiles in (0, 100) of the waiting/sojourn time, or null
     * @return the result struct (same field names as MATLAB)
     */
    public static Map<String, Object> qsys_mmckk(double alpha, double mu, int c, int K,
                                                 double[] tPoints, double[] percentiles) {
        if (!(alpha > 0) || Double.isInfinite(alpha)) {
            throw new LineException("alpha must be a positive real scalar");
        }
        if (!(mu > 0) || Double.isInfinite(mu)) {
            throw new LineException("mu must be a positive real scalar");
        }
        if (c < 1) {
            throw new LineException("c must be a positive integer");
        }
        if (K < c) {
            throw new LineException("K must be an integer >= c");
        }
        double[] pct = checkPercentiles(percentiles);
        double[] logp = new double[K + 1];
        double mx = Double.NEGATIVE_INFINITY;
        for (int n = 0; n <= K; n++) {
            logp[n] = gammaln(K + 1) - gammaln(n + 1) - gammaln(K - n + 1) + n * FastMath.log(alpha / mu);
            if (n > c) {
                logp[n] += gammaln(n + 1) - gammaln(c + 1) - (n - c) * FastMath.log(c);
            }
            mx = FastMath.max(mx, logp[n]);
        }
        final double[] p = new double[K + 1];
        double S = 0;
        for (int n = 0; n <= K; n++) {
            p[n] = FastMath.exp(logp[n] - mx);
            S += p[n];
        }
        double L = 0, L2 = 0, Lq = 0;
        for (int n = 0; n <= K; n++) {
            p[n] /= S;
            L += n * p[n];
            L2 += (double) n * n * p[n];
            Lq += FastMath.max(n - c, 0) * p[n];
        }
        double X = alpha * (K - L);
        final double[] Pi = new double[K];
        for (int n = 0; n < K; n++) {
            Pi[n] = (K - n) * p[n] / (K - L);
        }
        final double theta = c * mu;
        int nwN = FastMath.max(0, K - c);
        final double[] m = new double[nwN];
        final double[] Piw = new double[nwN];
        double probWait = 0, EW = 0, EW2 = 0;
        for (int j = 0; j < nwN; j++) {
            int nw = c + j;
            m[j] = nw - c + 1;
            Piw[j] = Pi[nw];
            probWait += Piw[j];
            EW += Piw[j] * m[j];
            EW2 += Piw[j] * m[j] * (m[j] + 1);
        }
        EW /= theta;
        EW2 /= theta * theta;

        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("meanQueueLength", L);
        result.put("varQueueLength", L2 - L * L);
        result.put("meanQueueLengthQ", Lq);
        result.put("meanWaitingTime", EW);
        result.put("varWaitingTime", EW2 - EW * EW);
        result.put("meanSojournTime", EW + 1 / mu);
        result.put("varSojournTime", EW2 - EW * EW + 1 / (mu * mu));
        result.put("probWait", probWait);
        result.put("condMeanWaitingTime", probWait > 0 ? EW / probWait : 0.0);
        result.put("throughput", X);
        result.put("utilization", X / (c * mu));
        result.put("meanOperating", K - L);
        result.put("queueLengthDist", row(p));
        result.put("arrivalDist", row(Pi));
        final double muF = mu;
        final int cF = c;
        DoubleUnaryOperator Wccdf = t -> waitCcdf(t, Piw, m, theta);
        DoubleUnaryOperator Tccdf = t -> sojournCcdf(t, Pi, Piw, m, theta, muF, cF);
        if (given(tPoints)) {
            double[] wc = new double[tPoints.length];
            double[] tc = new double[tPoints.length];
            for (int i = 0; i < tPoints.length; i++) {
                wc[i] = 1 - Wccdf.applyAsDouble(tPoints[i]);
                tc[i] = 1 - Tccdf.applyAsDouble(tPoints[i]);
            }
            result.put("tPoints", row(tPoints));
            result.put("waitingTimeCdf", row(wc));
            result.put("sojournTimeCdf", row(tc));
        }
        if (given(pct)) {
            double hiT = (K + 50) / FastMath.min(mu, theta);
            double[] wp = new double[pct.length];
            double[] tp = new double[pct.length];
            for (int i = 0; i < pct.length; i++) {
                wp[i] = ccdfInverse(Wccdf, 1 - pct[i] / 100, hiT);
                tp[i] = ccdfInverse(Tccdf, 1 - pct[i] / 100, hiT);
            }
            result.put("percentiles", row(pct));
            result.put("waitingTimePercentile", row(wp));
            result.put("sojournTimePercentile", row(tp));
        }
        result.put("analyzer", String.format("exact:M/M/%d/%d/%d", c, K, K));
        return result;
    }

    /** Ccdf of the FCFS waiting time: an Erlang(m, theta) mixture with weights Piw. */
    static double waitCcdf(double t, double[] Piw, double[] m, double theta) {
        if (t < 0) {
            return 1.0;
        }
        double v = 0;
        for (int j = 0; j < m.length; j++) {
            v += Piw[j] * gammaincUpper(theta * t, m[j]);
        }
        return v;
    }

    /** Ccdf of the sojourn time: the waiting-time mixture convolved with Exp(mu). */
    static double sojournCcdf(double t, double[] Pi, double[] Piw, double[] m, double theta,
                              double mu, int c) {
        if (t < 0) {
            return 1.0;
        }
        double c0 = 0;
        for (int n = 0; n < FastMath.min(c, Pi.length); n++) {
            c0 += Pi[n];
        }
        double v = c0 * FastMath.exp(-mu * t);
        if (m.length == 0) {
            return v;
        }
        if (c == 1) {
            for (int j = 0; j < m.length; j++) {
                v += Piw[j] * gammaincUpper(mu * t, m[j] + 1);
            }
        } else {
            double d = theta - mu;
            for (int j = 0; j < m.length; j++) {
                double lower = gammaincLower(d * t, m[j]);
                double cross = 0;
                if (lower > 0) {
                    cross = FastMath.exp(m[j] * FastMath.log(theta / d) - mu * t + FastMath.log(lower));
                }
                v += Piw[j] * (gammaincUpper(theta * t, m[j]) + cross);
            }
        }
        return v;
    }
}

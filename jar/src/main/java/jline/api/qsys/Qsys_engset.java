/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.io.LineException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact Engset loss system M/G/c/c/K: K sources with Exp(alpha) idle times
 * and c servers without waiting room; a request finding all servers busy is
 * lost. The distribution of busy servers is the truncated binomial (Engset),
 * insensitive to the service law beyond its mean 1/mu. The call congestion
 * is the time congestion seen by a system with K-1 sources.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_engset.m}.
 */
public final class Qsys_engset {

    private Qsys_engset() {}

    public static Map<String, Object> qsys_engset(double alpha, double mu, int c, int K) {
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
        double beta = alpha / mu;
        double[] p = engsetDist(beta, c, K);
        double callCong;
        if (K > 1) {
            double[] pK1 = engsetDist(beta, FastMath.min(c, K - 1), K - 1);
            // with K-1 others and c = K servers a request is never lost
            callCong = c <= K - 1 ? pK1[pK1.length - 1] : 0.0;
        } else {
            callCong = 0.0;
        }
        double EN = 0, EN2 = 0;
        for (int n = 0; n <= c; n++) {
            EN += n * p[n];
            EN2 += (double) n * n * p[n];
        }
        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("timeCongestion", p[c]);
        result.put("callCongestion", callCong);
        result.put("offeredRate", alpha * (K - EN));
        result.put("throughput", mu * EN);
        result.put("meanBusyServers", EN);
        result.put("varBusyServers", EN2 - EN * EN);
        result.put("utilization", EN / c);
        result.put("meanSojournTime", 1 / mu);
        result.put("queueLengthDist", row(p));
        result.put("analyzer", String.format("exact:Engset M/G/%d/%d/%d", c, c, K));
        return result;
    }

    private static double[] engsetDist(double beta, int c, int K) {
        double[] logp = new double[c + 1];
        double mx = Double.NEGATIVE_INFINITY;
        for (int n = 0; n <= c; n++) {
            logp[n] = gammaln(K + 1) - gammaln(n + 1) - gammaln(K - n + 1) + n * FastMath.log(beta);
            mx = FastMath.max(mx, logp[n]);
        }
        double[] p = new double[c + 1];
        double S = 0;
        for (int n = 0; n <= c; n++) {
            p[n] = FastMath.exp(logp[n] - mx);
            S += p[n];
        }
        for (int n = 0; n <= c; n++) {
            p[n] /= S;
        }
        return p;
    }
}

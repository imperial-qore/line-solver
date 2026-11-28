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
 * Exact Erlang loss system M/M/c/c (insensitive: also M/G/c/c with mean
 * service 1/mu): truncated Poisson distribution of busy servers and the
 * Erlang-B blocking probability from the stable recursion
 * B_k = A B_{k-1} / (k + A B_{k-1}).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mmcc.m}.
 */
public final class Qsys_mmcc {

    private Qsys_mmcc() {}

    public static Map<String, Object> qsys_mmcc(double lambda, double mu, int c) {
        if (!(lambda > 0)) {
            throw new LineException("lambda must be a positive scalar");
        }
        if (!(mu > 0)) {
            throw new LineException("mu must be a positive scalar");
        }
        if (c < 1) {
            throw new LineException("c must be a positive integer");
        }
        double A = lambda / mu;
        double B = 1;
        for (int k = 1; k <= c; k++) {
            B = A * B / (k + A * B);
        }
        double[] logp = new double[c + 1];
        double mx = Double.NEGATIVE_INFINITY;
        for (int n = 0; n <= c; n++) {
            logp[n] = n * FastMath.log(A) - gammaln(n + 1);
            mx = FastMath.max(mx, logp[n]);
        }
        double[] p = new double[c + 1];
        double S = 0;
        for (int n = 0; n <= c; n++) {
            p[n] = FastMath.exp(logp[n] - mx);
            S += p[n];
        }
        double EN2 = 0;
        for (int n = 0; n <= c; n++) {
            p[n] /= S;
            EN2 += (double) n * n * p[n];
        }
        double EN = A * (1 - B);
        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("blockingProb", B);
        result.put("throughput", lambda * (1 - B));
        result.put("lostRate", lambda * B);
        result.put("offeredTraffic", A);
        result.put("carriedTraffic", EN);
        result.put("overflowTraffic", A * B);
        result.put("meanQueueLength", EN);
        result.put("varQueueLength", EN2 - EN * EN);
        result.put("utilization", EN / c);
        result.put("meanSojournTime", 1 / mu);
        result.put("queueLengthDist", row(p));
        result.put("analyzer", String.format("exact:M/M/%d/%d", c, c));
        return result;
    }
}

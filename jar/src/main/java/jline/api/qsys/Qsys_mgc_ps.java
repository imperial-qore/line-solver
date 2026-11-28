/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/G/c-PS queue (c servers shared in processor sharing): insensitive,
 * so the number in system has the M/M/c law. Mean sojourn time by Little.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mgc_ps.m}.
 */
public final class Qsys_mgc_ps {

    private Qsys_mgc_ps() {}

    public static Map<String, Object> qsys_mgc_ps(double lambda, double mu, int c) {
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
        double a = A / c;
        if (a >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: lambda/(c mu) = %g >= 1", a));
        }
        double B = 1;
        for (int k = 1; k <= c; k++) {
            B = A * B / (k + A * B);
        }
        double C = c * B / (c - A * (1 - B));
        double EQ = C * a / (1 - a);
        double VQ = a * C * (1 + a - a * C) / FastMath.pow(1 - a, 2);
        double EN = EQ + A;
        double VN = VQ + A * (1 + C);

        int ntail = (int) FastMath.max(0, FastMath.ceil(FastMath.log(1e-14 * (1 - a)) / FastMath.log(a)));
        double[] logp = new double[c + 1 + ntail];
        for (int n = 0; n <= c; n++) {
            logp[n] = n * FastMath.log(A) - gammaln(n + 1);
        }
        double logpc = logp[c];
        for (int j = 1; j <= ntail; j++) {
            logp[c + j] = logpc + j * FastMath.log(a);
        }
        double[] lognorm = new double[c + 1];
        double mx = Double.NEGATIVE_INFINITY;
        for (int n = 0; n <= c; n++) {
            lognorm[n] = n < c ? logp[n] : logpc - FastMath.log(1 - a);
            mx = FastMath.max(mx, lognorm[n]);
        }
        double se = 0;
        for (double v : lognorm) {
            se += FastMath.exp(v - mx);
        }
        double logP0 = -(mx + FastMath.log(se));
        double[] pn = new double[logp.length];
        for (int n = 0; n < logp.length; n++) {
            pn[n] = FastMath.exp(logp[n] + logP0);
        }
        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("meanQueueLength", EN);
        result.put("varQueueLength", VN);
        result.put("meanSojournTime", EN / lambda);
        result.put("throughput", lambda);
        result.put("utilization", a);
        result.put("queueLengthDist", row(pn));
        result.put("tailRatio", a);
        result.put("analyzer", String.format("exact:M/G/%d-PS", c));
        return result;
    }
}

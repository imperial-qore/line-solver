/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/D/1 queue: the M/G/1 measures with cs = 0 and E[S^3] = 1/mu^3,
 * plus the queue-length distribution from the embedded-chain recursion
 * P_n = (P_0 Abar_{n-1} + sum_{j=1}^{n-1} P_j Abar_{n-j}) / a_0, where
 * a_0 = exp(-rho) and Abar_k = P(Poisson(rho) > k).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_md1.m}.
 */
public final class Qsys_md1 {

    private Qsys_md1() {}

    public static Map<String, Object> qsys_md1(double lambda, double mu) {
        return qsys_md1(lambda, mu, null);
    }

    /**
     * @param nmax last level of queueLengthDist, or null (until the tail is below 1e-14)
     */
    public static Map<String, Object> qsys_md1(double lambda, double mu, Integer nmax) {
        if (!(lambda > 0) || !(mu > 0)) {
            throw new LineException("lambda and mu must be positive scalars");
        }
        double rho = lambda / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        Map<String, Object> m = Qsys_mg1.qsys_mg1(lambda, mu, 0, 1 / (mu * mu * mu));
        int cap = nmax != null ? nmax : 100000;
        double[] P = new double[cap + 1];
        P[0] = 1 - rho;
        double a0 = FastMath.exp(-rho);
        double[] Ab = new double[cap + 1];
        for (int k = 0; k <= cap; k++) {
            Ab[k] = gammaincLower(rho, k + 1);
            if (Ab[k] == 0) {
                break;
            }
        }
        double mass = P[0];
        int last = cap;
        for (int n = 1; n <= cap; n++) {
            double s = P[0] * Ab[n - 1];
            for (int j = 1; j <= n - 1; j++) {
                if (Ab[n - j] == 0) {
                    continue;
                }
                s += P[j] * Ab[n - j];
            }
            P[n] = s / a0;
            mass += P[n];
            if (nmax == null && 1 - mass < 1e-14) {
                last = n;
                break;
            }
        }
        double[] Pl = new double[last + 1];
        System.arraycopy(P, 0, Pl, 0, last + 1);
        m.put("queueLengthDist", row(Pl));
        m.put("analyzer", "exact:M/D/1");
        return m;
    }
}

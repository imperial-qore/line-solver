/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import jline.io.LineNumericalException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact M/H2/1 queue: service Exp(mu1) w.p. p1, else Exp(mu2). The
 * queue-length distribution is P_n = C1 z1^-n + C2 z2^-n with z1 &lt; z2 the
 * roots outside the unit disk of a quadratic, and the waiting and sojourn
 * times are mixtures of two exponentials.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mh21.m}.
 */
public final class Qsys_mh21 {

    private Qsys_mh21() {}

    public static Map<String, Object> qsys_mh21(double lambda, double p1, double mu1, double mu2) {
        return qsys_mh21(lambda, p1, mu1, mu2, null, null, null);
    }

    /**
     * @param tPoints     time points of the waiting/sojourn cdfs, or null
     * @param percentiles percentiles in (0, 100) of W and T, or null
     * @param nmax        last level of queueLengthDist, or null (tail below 1e-14)
     */
    public static Map<String, Object> qsys_mh21(double lambda, double p1, double mu1, double mu2,
                                                double[] tPoints, double[] percentiles, Integer nmax) {
        double[] pct = checkPercentiles(percentiles);
        if (!(lambda > 0) || !(mu1 > 0) || !(mu2 > 0)) {
            throw new LineException("lambda, mu1 and mu2 must be positive scalars");
        }
        if (!(p1 >= 0) || p1 > 1) {
            throw new LineException("p1 must lie in [0, 1]");
        }
        double p2 = 1 - p1;
        double rho = lambda * (p1 / mu1 + p2 / mu2);
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double a1 = lambda / mu1, a2 = lambda / mu2;
        // real parts of the roots of [a1 a2, -(a1 + a2 + a1 a2), 1 + a1 + a2 - rho], sorted
        double qa = a1 * a2, qb = -(a1 + a2 + a1 * a2), qc = 1 + a1 + a2 - rho;
        double disc = qb * qb - 4 * qa * qc;
        double z1, z2;
        if (disc >= 0) {
            double sq = FastMath.sqrt(disc);
            double qq = -0.5 * (qb + FastMath.copySign(sq, qb));
            double r1 = qq / qa, r2 = qc / qq;
            z1 = FastMath.min(r1, r2);
            z2 = FastMath.max(r1, r2);
        } else {
            z1 = -qb / (2 * qa);
            z2 = z1;
        }
        if (FastMath.abs(z1 - z2) < 1e-10 * FastMath.max(1, FastMath.abs(z2))) {
            throw new LineNumericalException(ErrorId.numerical("Root"),
                    "the two roots coincide; use qsys_mg1 or qsys_mm1 for this service law");
        }
        double C1 = (z1 - 1) * (1 - rho * z2) / (z1 - z2);
        double C2 = (z2 - 1) * (1 - rho * z1) / (z2 - z1);
        final double mua = lambda * (z1 - 1), mub = lambda * (z2 - 1);
        final double pia = C1 * z1 / (z1 - 1), pib = C2 * z2 / (z2 - 1);
        DoubleUnaryOperator hp = s -> 1 - lambda * (p1 * mu1 / ((mu1 + s) * (mu1 + s))
                + p2 * mu2 / ((mu2 + s) * (mu2 + s)));
        final double wa = -(1 - rho) / hp.applyAsDouble(-mua);
        final double wb = -(1 - rho) / hp.applyAsDouble(-mub);

        double ES = p1 / mu1 + p2 / mu2;
        double ES2 = 2 * (p1 / (mu1 * mu1) + p2 / (mu2 * mu2));
        double ES3 = 6 * (p1 / (mu1 * mu1 * mu1) + p2 / (mu2 * mu2 * mu2));
        Map<String, Object> m = Qsys_mg1.qsys_mg1(lambda, 1 / ES, FastMath.sqrt(FastMath.max(ES2 / (ES * ES) - 1, 0)), ES3);

        int nm = nmax != null ? nmax
                : (int) FastMath.max(1, FastMath.ceil(FastMath.log(1e-14) / FastMath.log(1 / z1)));
        double[] P = new double[nm + 1];
        for (int n = 0; n <= nm; n++) {
            P[n] = C1 * FastMath.pow(z1, -n) + C2 * FastMath.pow(z2, -n);
        }
        m.put("queueLengthDist", row(P));
        m.put("roots", row(new double[]{z1, z2}));
        m.put("sojournRates", row(new double[]{mua, mub}));
        m.put("sojournWeights", row(new double[]{pia, pib}));
        m.put("waitingWeights", row(new double[]{wa, wb}));
        DoubleUnaryOperator Wccdf = t -> t < 0 ? 1.0 : wa * FastMath.exp(-mua * t) + wb * FastMath.exp(-mub * t);
        DoubleUnaryOperator Tccdf = t -> t < 0 ? 1.0 : pia * FastMath.exp(-mua * t) + pib * FastMath.exp(-mub * t);
        if (given(tPoints)) {
            double[] wc = new double[tPoints.length], tc = new double[tPoints.length];
            for (int i = 0; i < tPoints.length; i++) {
                wc[i] = 1 - Wccdf.applyAsDouble(tPoints[i]);
                tc[i] = 1 - Tccdf.applyAsDouble(tPoints[i]);
            }
            m.put("tPoints", row(tPoints));
            m.put("waitingTimeCdf", row(wc));
            m.put("sojournTimeCdf", row(tc));
        }
        if (given(pct)) {
            double hi = 50 / FastMath.min(mua, mub);
            double[] wp = new double[pct.length], tp = new double[pct.length];
            for (int i = 0; i < pct.length; i++) {
                wp[i] = ccdfInverse(Wccdf, 1 - pct[i] / 100, hi);
                tp[i] = ccdfInverse(Tccdf, 1 - pct[i] / 100, hi);
            }
            m.put("percentiles", row(pct));
            m.put("waitingTimePercentile", row(wp));
            m.put("sojournTimePercentile", row(tp));
        }
        m.put("analyzer", "exact:M/H2/1");
        return m;
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineInputException;

import static jline.api.qsys.QsysNumerics.*;

/**
 * Exact busy-period measures of the M/G/1 queue (Takacs): the moments of the
 * busy period and of the number served in it, the idle period, and, given
 * the service LST, the busy-period LST from the fixed point
 * B*(s) = S*(s + lambda - lambda B*(s)).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1_busy.m}.
 */
public final class Qsys_mg1_busy {

    private Qsys_mg1_busy() {}

    public static Map<String, Object> qsys_mg1_busy(double lambda, double mu, double cs) {
        return qsys_mg1_busy(lambda, mu, cs, null, null, null);
    }

    /**
     * @param ES3     third moment of the service time, or null
     * @param lst     service LST S*(s), or null
     * @param sPoints points s >= 0 where to evaluate the busy-period LST, or null
     */
    public static Map<String, Object> qsys_mg1_busy(double lambda, double mu, double cs, Double ES3,
                                                    DoubleUnaryOperator lst, double[] sPoints) {
        if (!(lambda > 0) || !(mu > 0) || !(cs >= 0)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "lambda and mu must be positive scalars and cs non-negative");
        }
        double rho = lambda / mu;
        if (rho >= 1) {
            throw new LineInputException(ErrorId.input("Unstable"),
                    String.format("unstable system: rho = %g >= 1", rho));
        }
        double ES = 1 / mu;
        double ES2 = (1 + cs * cs) / (mu * mu);
        double EBP = ES / (1 - rho);
        double EBP2 = ES2 / FastMath.pow(1 - rho, 3);
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanBusyPeriod", EBP);
        res.put("varBusyPeriod", EBP2 - EBP * EBP);
        if (ES3 != null) {
            res.put("thirdMomentBusyPeriod", ES3 / FastMath.pow(1 - rho, 4)
                    + 3 * lambda * ES2 * ES2 / FastMath.pow(1 - rho, 5));
        }
        res.put("meanServed", 1 / (1 - rho));
        res.put("varServed", (rho * (1 - rho) + lambda * lambda * ES2) / FastMath.pow(1 - rho, 3));
        res.put("meanIdlePeriod", 1 / lambda);
        res.put("busyFraction", rho);
        res.put("busyPeriodRate", lambda * (1 - rho));
        if (given(sPoints)) {
            if (lst == null) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "sPoints needs the service LST (option 'lst')");
            }
            for (double s : sPoints) {
                if (s < 0) {
                    throw new LineInputException(ErrorId.input("Argument"), "sPoints must be non-negative");
                }
            }
            double[] v = new double[sPoints.length];
            for (int k = 0; k < sPoints.length; k++) {
                double s = sPoints[k];
                double b = 0;
                for (int it = 1; it <= 100000; it++) {
                    double bn = lst.applyAsDouble(s + lambda - lambda * b);
                    if (FastMath.abs(bn - b) <= 1e-14) {
                        b = bn;
                        break;
                    }
                    b = bn;
                }
                v[k] = b;
            }
            res.put("sPoints", row(sPoints));
            res.put("busyPeriodLst", row(v));
        }
        res.put("analyzer", "exact:M/G/1-busy");
        return res;
    }
}

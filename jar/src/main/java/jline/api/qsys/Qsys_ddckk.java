/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;

import org.apache.commons.math3.util.FastMath;

import jline.io.LineException;

/**
 * Exact D/D/c/K/K finite-source queue: K sources with a deterministic
 * operating time EO, c servers with a deterministic service time ES. In the
 * periodic steady state either the servers saturate (K >= c (1 + EO/ES)) or
 * no source ever waits, so the per-server utilization is
 * a = min(1, K / (c (1 + EO/ES))).
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_ddckk.m}.
 */
public final class Qsys_ddckk {

    private Qsys_ddckk() {}

    public static Map<String, Object> qsys_ddckk(double EO, double ES, int c, int K) {
        if (!(EO >= 0) || Double.isInfinite(EO)) {
            throw new LineException("EO must be a non-negative real scalar");
        }
        if (!(ES > 0) || Double.isInfinite(ES)) {
            throw new LineException("ES must be a positive real scalar");
        }
        if (c < 1) {
            throw new LineException("c must be a positive integer");
        }
        if (K < c) {
            throw new LineException("K must be an integer >= c");
        }
        double z = EO / ES;
        double a = FastMath.min(1, K / (c * (1 + z)));
        double X = c * a / ES;
        double ET = K / X - EO;
        double EW = FastMath.max(ET - ES, 0);
        ET = EW + ES;
        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("meanQueueLength", X * ET);
        result.put("meanQueueLengthQ", X * EW);
        result.put("meanWaitingTime", EW);
        result.put("meanSojournTime", ET);
        result.put("throughput", X);
        result.put("utilization", a);
        result.put("meanOperating", X * EO);
        result.put("analyzer", String.format("exact:D/D/%d/%d/%d", c, K, K));
        return result;
    }
}

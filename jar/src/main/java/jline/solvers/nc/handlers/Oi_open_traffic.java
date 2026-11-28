/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.nc.handlers;

import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;

/**
 * Station traffic of an OPEN network.
 *
 * <p>Port of {@code matlab/src/solvers/NC/oi_open_traffic.m}: {@code lam[r]} is
 * the class-r arrival rate at its Source and {@code L(i,r) = lam[r] * V(i,r)}
 * the class-r traffic offered to station i, with the visits normalized to the
 * Source. Shared by {@link Solver_oi_open_analyzer} and
 * {@link Solver_oi_open_cdfrespt}.
 */
public final class Oi_open_traffic {
    private Oi_open_traffic() {}

    /** Station traffic and Source rates. */
    public static final class Result {
        /** (M x K) class-r traffic offered to station i. */
        public final Matrix L;
        /** (K) class-r arrival rate at its Source (0 when not finite or negative). */
        public final double[] lam;

        public Result(Matrix L, double[] lam) {
            this.L = L;
            this.lam = lam;
        }
    }

    public static Result oi_open_traffic(NetworkStruct sn) {
        int M = sn.nstations;
        int K = sn.nclasses;
        double[] lam = new double[K];
        Matrix V = Solver_nc_oi_mixed.refVisits(sn);
        for (int r = 0; r < K; r++) {
            int ref = (int) sn.refstat.get(r);
            lam[r] = sn.rates.get(ref, r);
            if (!Double.isFinite(lam[r]) || lam[r] < 0) {
                lam[r] = 0;
            }
        }
        Matrix L = new Matrix(M, K);
        for (int ist = 0; ist < M; ist++) {
            for (int r = 0; r < K; r++) {
                L.set(ist, r, V.get(ist, r) * lam[r]);
            }
        }
        return new Result(L, lam);
    }
}

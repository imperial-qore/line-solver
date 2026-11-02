/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mam.handlers;

import jline.io.LineException;
import jline.solvers.mam.MAMFJResult;

import java.util.ArrayList;
import java.util.List;

import jline.api.fj.FJConvert;
import jline.api.fj.FJInfo;
import jline.api.fj.FJValidation;
import jline.lang.NetworkStruct;
import jline.lib.fjcodes.FJArrival;
import jline.lib.fjcodes.MainFJ.FJPercentileResult;
import jline.lib.fjcodes.FJService;
import jline.lib.fjcodes.MainFJ;
import jline.util.Pair;
import jline.util.matrix.Matrix;

public final class Solver_mam_fj {
    private Solver_mam_fj() {}

    public static MAMFJResult solver_mam_fj(NetworkStruct sn) {
        return solver_mam_fj(sn, new double[]{0.50, 0.90, 0.95, 0.99}, 100, "NARE");
    }

    public static MAMFJResult solver_mam_fj(NetworkStruct sn, double[] percentiles) {
        return solver_mam_fj(sn, percentiles, 100, "NARE");
    }

    public static MAMFJResult solver_mam_fj(NetworkStruct sn, double[] percentiles, int C) {
        return solver_mam_fj(sn, percentiles, C, "NARE");
    }

    /**
     * Solve Fork-Join network using FJ_codes algorithm.
     */
    public static MAMFJResult solver_mam_fj(NetworkStruct sn, double[] percentiles, int C, String tMode) {
        Pair<Boolean, FJInfo> homogCheck = FJValidation.isHomogeneous(sn);
        boolean isValid = homogCheck.getLeft();
        FJInfo fjInfo = homogCheck.getRight();
        if (!isValid || fjInfo == null) {
            throw new IllegalArgumentException(
                    "Network is not a valid Fork-Join topology. "
                            + "Required: Source -> Fork -> K Queues -> Join -> Sink");
        }

        Pair<java.util.List<FJArrival>, java.util.List<FJService>> params = FJConvert.extractFJParams(sn, fjInfo);
        FJArrival[] arrivals = params.getLeft().toArray(new FJArrival[0]);
        FJService[] services = params.getRight().toArray(new FJService[0]);

        List<FJPercentileResult> percentileResults = new ArrayList<FJPercentileResult>();

        // Highest requested percentile (0-1 probability scale), used to size the
        // QBD truncation.
        double pMax = 0.0;
        for (double p : percentiles) {
            if (p > pMax) pMax = p;
        }

        int[] usedC = new int[sn.nclasses];
        for (int r = 0; r < sn.nclasses; r++) {
            try {
                // see _kb/06-solver-catalog.md for rationale
                int Cr = C;
                if (Cr <= 0) {
                    double rho = arrivals[r].lambda / services[r].mu;
                    if (!(rho > 0.0) || rho >= 1.0) {
                        Cr = 100;  // saturated/unknown: fall back to conservative
                    } else {
                        double tail = Math.max(1e-6, (1.0 - pMax) / 10.0);
                        int est = (int) Math.ceil(Math.log(tail) / Math.log(rho));
                        Cr = Math.max(20, Math.min(100, est));
                    }
                }
                usedC[r] = Cr;
                FJPercentileResult result = MainFJ.mainFJ(arrivals[r], services[r], percentiles, fjInfo.K, Cr, tMode);
                percentileResults.add(result);
            } catch (Exception e) {
                throw LineException.create(LineException.errorIdOf(e), "FJ_codes failed for class " + r + ": " + e.getMessage(), e);
            }
        }

        // The fork-to-join mean comes from the 21-point grid solver_mam_fj.m inverts, closed at p = 0 and p = 1 as there
        // (fj_mean_from_percentiles in C++). Integrating the four stored percentiles instead put 2.6 for 3.5.
        double[] dense = new double[21];
        for (int k = 0; k < 19; k++) dense[k] = 0.01 + 0.05 * k;
        dense[19] = 0.99;
        dense[20] = 0.999;
        double[] meanRT = new double[sn.nclasses];
        for (int r = 0; r < sn.nclasses; r++) {
            double[] rtp = MainFJ.mainFJ(arrivals[r], services[r], dense, fjInfo.K, usedC[r], tMode).RTp;
            double acc = 0.5 * dense[0] * rtp[0];
            for (int i = 0; i + 1 < dense.length; i++) {
                acc += 0.5 * (dense[i + 1] - dense[i]) * (rtp[i] + rtp[i + 1]);
            }
            acc += 0.5 * (1.0 - dense[dense.length - 1]) * (rtp[rtp.length - 1] + 1.1 * rtp[rtp.length - 1]);
            meanRT[r] = acc;
        }

        Matrix QN = new Matrix(sn.nstations, sn.nclasses);
        Matrix RN = new Matrix(sn.nstations, sn.nclasses);
        Matrix TN = new Matrix(sn.nstations, sn.nclasses);
        Matrix UN = new Matrix(sn.nstations, sn.nclasses);
        Matrix XN = new Matrix(1, sn.nclasses);

        // Every branch sees the whole arrival stream (a Fork sends one task down each link), so a branch is an M/M/1 at
        // rate lambda and the Join carries the synchronisation delay, fork-to-join mean minus one branch; this used to
        // divide all four branch metrics by K and leave the Join at zero (F62).
        for (int r = 0; r < sn.nclasses; r++) {
            double lambda = arrivals[r].lambda;
            double mu = services[r].mu;
            double rho = lambda / mu;
            double branchRT = 1.0 / (mu - lambda);

            XN.set(0, r, lambda);

            for (int qIdx : fjInfo.queueIndices) {
                int station = (int) sn.nodeToStation.get(qIdx);
                UN.set(station, r, rho);
                TN.set(station, r, lambda);
                QN.set(station, r, rho / (1.0 - rho));
                RN.set(station, r, branchRT);
            }
            int[] passThrough = new int[]{fjInfo.forkIdx, fjInfo.sourceIdx, fjInfo.sinkIdx};
            for (int nd : passThrough) {
                if (nd >= 0 && sn.nodeToStation.get(nd) >= 0) {
                    TN.set((int) sn.nodeToStation.get(nd), r, lambda);
                }
            }
            if (fjInfo.joinIdx >= 0 && sn.nodeToStation.get(fjInfo.joinIdx) >= 0) {
                int jst = (int) sn.nodeToStation.get(fjInfo.joinIdx);
                double sync = meanRT[r] - branchRT;
                TN.set(jst, r, lambda);
                RN.set(jst, r, sync);
                QN.set(jst, r, lambda * sync);
            }
        }

        return new MAMFJResult(QN, UN, RN, TN, XN, percentileResults);
    }

    /**
     * Interpolate percentile from stored results.
     */
    public static double interpolatePercentile(double[] storedPercentiles, double[] storedValues, double targetPercentile) {
        for (int i = 0; i < storedPercentiles.length - 1; i++) {
            if (targetPercentile >= storedPercentiles[i] && targetPercentile <= storedPercentiles[i + 1]) {
                double t = (targetPercentile - storedPercentiles[i])
                        / (storedPercentiles[i + 1] - storedPercentiles[i]);
                return storedValues[i] + t * (storedValues[i + 1] - storedValues[i]);
            }
        }

        if (targetPercentile < storedPercentiles[0]) {
            return storedValues[0];
        } else {
            return storedValues[storedValues.length - 1];
        }
    }
}

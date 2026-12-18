/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mam.handlers;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineNumericalException;
import jline.solvers.mam.MAMFJResult;

import java.util.ArrayList;
import java.util.List;

import jline.api.fj.FJConvert;
import jline.api.fj.FJInfo;
import jline.api.fj.FJValidation;
import jline.api.mam.Qbd_mapmap1;
import jline.api.mam.QbdMapMap1Result;
import jline.lang.NetworkStruct;
import jline.lib.fjcodes.FJArrival;
import jline.lib.fjcodes.MainFJ.FJPercentileResult;
import jline.lib.fjcodes.FJService;
import jline.lib.fjcodes.MainFJ;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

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

        // Stability (solver_mam_fj.m): every branch sees the whole arrival stream of the class, so
        // lambda >= mu is an unstable branch queue; the closed forms below would report a negative
        // QN and RN, and MainFJ stops on the same condition with an unclassified error.
        for (int r = 0; r < arrivals.length; r++) {
            if (arrivals[r].lambda >= services[r].mu) {
                throw new LineNumericalException(ErrorId.numerical("Instability"),
                        "solver_mam_fj: class " + (r + 1) + " offers each fork-join branch a load of at least one: "
                                + "arrival rate " + arrivals[r].lambda + " >= service rate " + services[r].mu
                                + " (rho = lambda/mu must be < 1).");
            }
        }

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

        // The fork-to-join mean comes from the grid solver_mam_fj.m inverts, [0.0025:0.005:0.9975, 0.999, 0.9995,
        // 0.9999], by mam_fj_mean there (fj_mean_from_percentiles in C++): a trapezoid from Q(0) = 0 and an
        // exponential tail closure beyond the last level (it used to close at Q(1) = 1.1 Q(0.999)).
        double[] dense = new double[203];
        for (int k = 0; k < 200; k++) dense[k] = 0.0025 + 0.005 * k;
        dense[200] = 0.999;
        dense[201] = 0.9995;
        dense[202] = 0.9999;
        double[] meanRT = new double[sn.nclasses];
        for (int r = 0; r < sn.nclasses; r++) {
            double[] rtp = MainFJ.mainFJ(arrivals[r], services[r], dense, fjInfo.K, usedC[r], tMode).RTp;
            meanRT[r] = meanFromPercentiles(dense, rtp);
        }

        Matrix QN = new Matrix(sn.nstations, sn.nclasses);
        Matrix RN = new Matrix(sn.nstations, sn.nclasses);
        Matrix TN = new Matrix(sn.nstations, sn.nclasses);
        Matrix UN = new Matrix(sn.nstations, sn.nclasses);
        Matrix XN = new Matrix(1, sn.nclasses);

        // Every branch sees the whole arrival stream (a Fork sends one task down each link), so a branch is the
        // MAP/MAP/1 queue qbd_mapmap1 solves exactly on the processes the gate admitted (the M/M/1 closed forms are
        // exact for Exp/Exp only), and the Join carries the synchronisation delay, fork-to-join mean minus one branch.
        for (int r = 0; r < sn.nclasses; r++) {
            double lambda = arrivals[r].lambda;
            double mu = services[r].mu;
            double rho = lambda / mu;
            int srcSt = (int) sn.nodeToStation.get(fjInfo.sourceIdx);
            int q0St = (int) sn.nodeToStation.get(fjInfo.queueIndices[0]);
            MatrixCell arvMap = sn.proc.get(sn.stations.get(srcSt)).get(sn.jobclasses.get(r));
            MatrixCell svcMap = sn.proc.get(sn.stations.get(q0St)).get(sn.jobclasses.get(r));
            QbdMapMap1Result branch = Qbd_mapmap1.qbd_mapmap1(arvMap, svcMap);
            double branchQN = branchQlen(arvMap.get(0), branch.getR(), branch.getA_1());
            double branchRT = branchQN / lambda;

            XN.set(0, r, lambda);

            for (int qIdx : fjInfo.queueIndices) {
                int station = (int) sn.nodeToStation.get(qIdx);
                UN.set(station, r, rho);
                TN.set(station, r, lambda);
                QN.set(station, r, branchQN);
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
     * Mean number in a MAP/MAP/1 queue in closed form, from the rate matrix R of
     * its QBD: pi_n = pi_0 R^n, with pi_0 solving pi_0 (B0 + R A_-1) = 0 and
     * pi_0 (I-R)^-1 e = 1, so QN = pi_0 R (I-R)^-2 e. The QN of qbd_mapmap1 sums a
     * truncated level vector (QBD_pi, 100 levels), which loses about 2e-9 at
     * rho = 1/2 and broke the M/M/1 closed form rho/(1-rho) a branch must
     * reproduce to 1e-10.
     *
     * @param arvD0 the D0 block of the arrival MAP (B0 = D0a kron I)
     * @param R     the rate matrix of the QBD
     * @param Am    the downward block A_-1 = I kron D1s
     * @return the mean number in the queue, service included
     */
    static double branchQlen(Matrix arvD0, Matrix R, Matrix Am) {
        int d = R.getNumRows();
        int ns = d / arvD0.getNumRows();
        Matrix B0 = arvD0.kron(Matrix.eye(ns));
        Matrix IR = Matrix.eye(d).sub(R);
        Matrix h = IR.leftMatrixDivide(Matrix.ones(d, 1));
        // pi_0 (B0 + R A_-1) = 0 has rank d-1: its last equation is replaced by
        // the normalization pi_0 h = 1
        Matrix M = B0.add(R.mult(Am));
        for (int i = 0; i < d; i++) {
            M.set(i, d - 1, h.get(i, 0));
        }
        Matrix rhs = new Matrix(d, 1);
        rhs.set(d - 1, 0, 1.0);
        Matrix pi0 = M.transpose().leftMatrixDivide(rhs);
        Matrix v = IR.leftMatrixDivide(h);
        return pi0.transpose().mult(R).mult(v).get(0, 0);
    }

    /**
     * E[X] = integral_0^1 Q(p) dp from the percentile function (solver_mam_fj.m mam_fj_mean): a trapezoid on
     * [0, p_n] from Q(0) = 0, closed on (p_n, 1] with the exponential tail the last two levels imply,
     * eta = log((1-p_{n-1})/(1-p_n)) / (q_n - q_{n-1}), whose integral is (1-p_n)(q_n + 1/eta).
     */
    static double meanFromPercentiles(double[] p, double[] q) {
        int n = p.length;
        double eta = Math.log((1.0 - p[n - 2]) / (1.0 - p[n - 1])) / (q[n - 1] - q[n - 2]);
        if (!(eta > 0.0) || Double.isInfinite(eta)) {
            throw new LineNumericalException(ErrorId.numerical("Degenerate"),
                    "solver_mam_fj: the fork-join response-time percentiles are not increasing in the tail, "
                            + "so no tail decay rate can be read off them.");
        }
        double acc = 0.5 * p[0] * q[0];
        for (int i = 0; i + 1 < n; i++) {
            acc += 0.5 * (p[i + 1] - p[i]) * (q[i] + q[i + 1]);
        }
        return acc + (1.0 - p[n - 1]) * (q[n - 1] + 1.0 / eta);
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

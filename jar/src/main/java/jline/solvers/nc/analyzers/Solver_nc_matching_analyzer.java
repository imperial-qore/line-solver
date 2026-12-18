/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.nc.analyzers;

import jline.api.qsys.Qsys_match_fcfm;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ImpatienceType;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.SchedStrategy;
import jline.lang.NodeParam;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.nodes.Station;
import jline.solvers.SolverOptions;
import jline.solvers.nc.NCResult;
import jline.util.matrix.Matrix;

import java.util.Map;

import static jline.io.InputOutput.line_warning;

/**
 * SolverNC route for a Matching (SchedStrategy.FCFM) node: the exact analysis
 * of an open model Source -&gt; Matching -&gt; Sink, the FCFM stochastic
 * matching model of Comte (2022), through {@link Qsys_match_fcfm}.
 *
 * <p>Twins of MATLAB {@code sn_is_matching_model.m}, {@code sn_matching_refusal.m}
 * and {@code solver_nc_matching_analyzer.m}.
 */
public final class Solver_nc_matching_analyzer {

    private Solver_nc_matching_analyzer() {
    }

    /** Index of the first Matching (FCFM) station, or -1 if the model has none. */
    public static int matchingStation(NetworkStruct sn) {
        if (sn == null || sn.sched == null || sn.stations == null) {
            return -1;
        }
        for (int ist = 0; ist < sn.stations.size(); ist++) {
            if (sn.sched.get(sn.stations.get(ist)) == SchedStrategy.FCFM) {
                return ist;
            }
        }
        return -1;
    }

    /** True when the model has a Matching (FCFM) station. */
    public static boolean sn_is_matching_model(NetworkStruct sn) {
        return matchingStation(sn) >= 0;
    }

    private static int sourceStation(NetworkStruct sn) {
        for (int ist = 0; ist < sn.stations.size(); ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (sn.nodetype.get(ind) == NodeType.Source) {
                return ist;
            }
        }
        return -1;
    }

    private static Matrix compatibility(NetworkStruct sn, int qist) {
        int ind = (int) sn.stationToNode.get(qist);
        NodeParam np = sn.nodeparam == null ? null : sn.nodeparam.get(sn.nodes.get(ind));
        Matrix G = (np instanceof QueueNodeParam) ? ((QueueNodeParam) np).compatibility : null;
        int K = sn.nclasses;
        Matrix B = new Matrix(K, K);
        if (G != null) {
            for (int i = 0; i < Math.min(K, G.getNumRows()); i++) {
                for (int j = 0; j < Math.min(K, G.getNumCols()); j++) {
                    B.set(i, j, G.get(i, j) != 0 ? 1 : 0);
                }
            }
        }
        return B;
    }

    private static double[] arrivalRates(NetworkStruct sn, int srcist) {
        int K = sn.nclasses;
        double[] lam = new double[K];
        for (int r = 0; r < K; r++) {
            double v = sn.rates.get(srcist, r);
            lam[r] = (Double.isFinite(v) && v > 0) ? v : 0.0;
        }
        return lam;
    }

    private static String className(NetworkStruct sn, int r) {
        return (sn.classnames != null && r < sn.classnames.size()) ? sn.classnames.get(r) : String.valueOf(r);
    }

    /**
     * "" when a model with a Matching node fits the exact product-form route,
     * otherwise the reason it does not: open classes only with Poisson
     * arrivals, the Matching node as the only station besides the Source,
     * Source -&gt; Matching -&gt; Sink routing without class switching, no
     * patience, and every visiting class compatible with some class.
     */
    public static String sn_matching_refusal(NetworkStruct sn) {
        int qist = matchingStation(sn);
        if (qist < 0) {
            return "The model has no Matching node.";
        }
        int K = sn.nclasses;
        for (int r = 0; r < K; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                return "A Matching node accepts open classes only.";
            }
        }
        int srcist = sourceStation(sn);
        int nfcfm = 0;
        boolean others = false;
        for (int ist = 0; ist < sn.stations.size(); ist++) {
            if (sn.sched.get(sn.stations.get(ist)) == SchedStrategy.FCFM) {
                nfcfm++;
            }
            if (ist != srcist && ist != qist) {
                others = true;
            }
        }
        if (others || nfcfm > 1 || srcist < 0) {
            return "SolverNC solves a Matching node in isolation (Source -> Matching -> Sink); "
                    + "other stations in the same model are not supported. Use SolverCTMC.";
        }
        if (sn.nchains != sn.nclasses) {
            return "SolverNC does not support class switching around a Matching node.";
        }
        double[] lam = arrivalRates(sn, srcist);
        Station src = sn.stations.get(srcist);
        Map<JobClass, ProcessType> srcProc = sn.procid == null ? null : sn.procid.get(src);
        for (int r = 0; r < K; r++) {
            ProcessType pt = srcProc == null ? null : srcProc.get(sn.jobclasses.get(r));
            if (lam[r] > 0 && pt != ProcessType.EXP) {
                return "The Matching node product form needs Poisson arrivals; class " + className(sn, r)
                        + " has a non-exponential arrival process. Use SolverCTMC.";
            }
        }
        // sn.rt is indexed by stateful node; an exit to the Sink folds back onto the Source
        int qsf = (int) sn.stationToStateful.get(qist);
        int ssf = (int) sn.stationToStateful.get(srcist);
        for (int r = 0; r < K; r++) {
            if (lam[r] <= 0) {
                continue;
            }
            if (Math.abs(sn.rt.get(qsf * K + r, ssf * K + r) - 1.0) > 1e-12) {
                return "Class " + className(sn, r) + " does not leave the Matching node to the Sink; "
                        + "SolverNC requires Source -> Matching -> Sink routing.";
            }
            if (Math.abs(sn.rt.get(ssf * K + r, qsf * K + r) - 1.0) > 1e-12) {
                return "Class " + className(sn, r)
                        + " is not routed from the Source to the Matching node with probability 1.";
            }
        }
        if (sn.impatienceClass != null) {
            Map<JobClass, ImpatienceType> ic = sn.impatienceClass.get(sn.stations.get(qist));
            if (ic != null) {
                for (ImpatienceType t : ic.values()) {
                    if (t != null) {
                        return "Patience at a Matching node breaks the product form; use SolverCTMC (with setCap).";
                    }
                }
            }
        }
        Matrix G = compatibility(sn, qist);
        for (int r = 0; r < K; r++) {
            if (lam[r] <= 0) {
                continue;
            }
            boolean any = false;
            for (int s = 0; s < K; s++) {
                any |= G.get(r, s) != 0;
            }
            if (!any) {
                return "Class " + className(sn, r)
                        + " has no compatible class at the Matching node, so its jobs are never matched.";
            }
        }
        return "";
    }

    /**
     * Exact analysis of Source -&gt; Matching -&gt; Sink by Qsys_match_fcfm. At
     * the Matching station QN is the mean number waiting, TN the matched rate,
     * RN QN over the accepted arrival rate, UN 0. When the node has no capacity
     * and NCond fails, QN and RN are Inf and lG is Inf.
     */
    public static NCResult solver_nc_matching_analyzer(NetworkStruct sn, SolverOptions options) {
        long tstart = System.nanoTime();
        String why = sn_matching_refusal(sn);
        if (!why.isEmpty()) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), why);
        }
        int qist = matchingStation(sn);
        int srcist = sourceStation(sn);
        int M = sn.nstations;
        int K = sn.nclasses;
        double[] lam = arrivalRates(sn, srcist);
        Matrix lamM = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            lamM.set(0, r, lam[r]);
        }
        double cap = sn.cap == null ? Double.POSITIVE_INFINITY : sn.cap.get(qist);
        Qsys_match_fcfm.Result match = Qsys_match_fcfm.qsys_match_fcfm(lamM, compatibility(sn, qist), cap);

        Matrix QN = new Matrix(M, K);
        Matrix UN = new Matrix(M, K);
        Matrix RN = new Matrix(M, K);
        Matrix TN = new Matrix(M, K);
        for (int r = 0; r < K; r++) {
            TN.set(srcist, r, lam[r]);
        }
        double lG;
        if (match.stable) {
            for (int r = 0; r < K; r++) {
                QN.set(qist, r, match.Q.get(r));
                TN.set(qist, r, match.X.get(r));
                RN.set(qist, r, match.W.get(r));
            }
            lG = Math.log(match.Z);
        } else {
            for (int r = 0; r < K; r++) {
                if (lam[r] > 0) {
                    QN.set(qist, r, Double.POSITIVE_INFINITY);
                    RN.set(qist, r, Double.POSITIVE_INFINITY);
                    TN.set(qist, r, Double.NaN);
                }
            }
            lG = Double.POSITIVE_INFINITY;
            line_warning("solver_nc_matching_analyzer", "The Matching node is unstable: the arrival rates violate "
                    + "NCond (lambda(I) < lambda(N(I)) for every independent set I of classes). Set a capacity with setCap.");
        }
        Matrix XN = new Matrix(1, K);
        for (int r = 0; r < K; r++) {
            XN.set(0, r, TN.get(qist, r));
        }
        NCResult res = new NCResult();
        res.QN = QN;
        res.UN = UN;
        res.RN = RN;
        res.TN = TN;
        res.CN = RN.copy();
        res.XN = XN;
        res.lG = lG;
        res.it = 1;
        res.method = "matching";
        res.runtime = (System.nanoTime() - tstart) / 1.0e9;
        res.match = match;
        return res;
    }
}

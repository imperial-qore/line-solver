/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.solvers.fluid;

import jline.GlobalConstants;
import jline.api.aoi.Aoi_is_aoi;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.nodes.Station;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/**
 * Port of {@code fluid_mfq_admits.m} and {@code fluid_is_single_queue.m}: can the
 * {@code mfq} fluid method (and its alias {@code aoi}) run as itself on this model?
 *
 * <p>The Markovian fluid queue answers ONE open station, Source -> Queue -> Sink.
 * Off that shape {@code mfq} RESOLVES to {@code matrix}
 * ({@link SolverFluid#resolveMethod}), the fallback the analyzer has always taken;
 * stating it before the gate makes the gate check, and the result name, the method
 * that answers. One predicate, two callers (the resolution and the analyzer's own
 * fallback in runAnalyzer), as in MATLAB, native python and C++.</p>
 *
 * <p>Three arms, tried in the analyzer's order: the age-of-information shape
 * ({@link Aoi_is_aoi}); the priority branch, taken when the classes carry distinct
 * priorities (a class-independent finite positive service rate, a MAP {D0,D1}
 * arrival for every open class, at least one of them modulated); the plain branch,
 * stated for ONE open class. Closed classes are refused by the feature set rather
 * than here.</p>
 *
 * <p>A model the priority arm admits is answered by
 * {@link jline.solvers.fluid.analyzers.MFQPrioAnalyzer}, the port of
 * {@code solver_mfq_prio.m}.</p>
 */
public final class FluidMfqAdmits {

    /** The verdict. */
    public static final class Verdict {
        /** True when 'mfq' may run as itself. */
        public final boolean ok;
        /** The refusal, or the empty string when {@link #ok}. */
        public final String reason;
        /** True when the age-of-information arm is the one that runs. */
        public final boolean isAoI;

        Verdict(boolean ok, String reason, boolean isAoI) {
            this.ok = ok;
            this.reason = reason;
            this.isAoI = isAoI;
        }
    }

    private FluidMfqAdmits() {
    }

    /**
     * The reason {@code sn} is not the single-queue shape, or null when it is.
     * Port of {@code fluid_is_single_queue.m}; node-level, as the reference is.
     *
     * @param sn the network struct
     * @return the reference's errorMsg, or null
     */
    public static String singleQueueReason(NetworkStruct sn) {
        return singleQueue(sn).error;
    }

    /**
     * The source and queue STATION indices of the single-queue shape, or null off it.
     *
     * @param sn the network struct
     * @return {sourceStation, queueStation}, or null
     */
    public static int[] singleQueueStations(NetworkStruct sn) {
        Shape t = singleQueue(sn);
        return t.error == null ? new int[]{t.sourceStation, t.queueStation} : null;
    }

    private static final class Shape {
        String error;
        int sourceStation = -1;
        int queueStation = -1;
    }

    private static Shape singleQueue(NetworkStruct sn) {
        Shape t = new Shape();
        boolean anyOpen = false;
        for (int r = 0; r < sn.nclasses; r++) {
            if (Double.isInfinite(sn.njobs.get(r))) {
                anyOpen = true;
                break;
            }
        }
        if (!anyOpen) {
            t.error = "Not an open model - all classes are closed";
            return t;
        }
        int nsrc = 0, nq = 0, nsink = 0, srcNode = -1, qNode = -1;
        for (int i = 0; i < sn.nnodes; i++) {
            NodeType nt = sn.nodetype.get(i);
            if (nt == NodeType.Source) {
                nsrc++;
                srcNode = i;
            } else if (nt == NodeType.Queue) {
                nq++;
                qNode = i;
            } else if (nt == NodeType.Sink) {
                nsink++;
            }
        }
        if (nsrc == 0) { t.error = "No source node found"; return t; }
        if (nsrc > 1) { t.error = "Multiple source nodes found (" + nsrc + ")"; return t; }
        if (nsink == 0) { t.error = "No sink node found"; return t; }
        if (nsink > 1) { t.error = "Multiple sink nodes found (" + nsink + ")"; return t; }
        if (nq == 0) { t.error = "No queue node found"; return t; }
        if (nq > 1) {
            t.error = "Multiple queue nodes found (" + nq + ") - MFQ supports single queue only";
            return t;
        }
        int sst = (int) sn.nodeToStation.get(srcNode);
        int qst = (int) sn.nodeToStation.get(qNode);
        if (sst < 0 || qst < 0) {
            t.error = "MFQ requires source and queue to be stations";
            return t;
        }
        double c = sn.nservers.get(qst);
        if (c > 1 && !Double.isInfinite(c)) {
            t.error = "Multi-server queue (c=" + (long) c + ") not supported - MFQ requires c=1 or c=Inf";
            return t;
        }
        // No self-loop at the queue. rt is over the stateful nodes; the reference
        // indexes it with the station index, which coincides on this shape.
        int isf = (int) sn.nodeToStateful.get(qNode);
        if (sn.rt != null && isf >= 0) {
            for (int k = 0; k < sn.nclasses; k++) {
                int idx = isf * sn.nclasses + k;
                if (idx < sn.rt.getNumRows() && idx < sn.rt.getNumCols() && sn.rt.get(idx, idx) > 0) {
                    t.error = "Self-loop detected at queue - violates independence assumption";
                    return t;
                }
            }
        }
        t.sourceStation = sst;
        t.queueStation = qst;
        return t;
    }

    /**
     * Port of {@code fluid_mfq_admits.m}.
     *
     * @param sn the network struct
     * @return the verdict
     */
    public static Verdict admits(NetworkStruct sn) {
        if (Aoi_is_aoi.aoi_is_aoi(sn).isAoI()) {
            return new Verdict(true, "", true);
        }
        Shape top = singleQueue(sn);
        if (top.error != null) {
            return new Verdict(false, "The 'mfq' method is a single-queue fluid model (Source -> Queue -> Sink, "
                    + "one or infinitely many servers): " + top.error + ".", false);
        }
        int nopen = 0;
        for (int r = 0; r < sn.nclasses; r++) {
            if (Double.isInfinite(sn.njobs.get(r))) {
                nopen++;
            }
        }
        // the same test the analyzer switches on: distinct priorities over ALL classes
        Set<Double> prios = new HashSet<Double>();
        if (sn.classprio != null) {
            for (int r = 0; r < sn.classprio.length(); r++) {
                prios.add(sn.classprio.get(r));
            }
        }
        if (prios.size() > 1) {
            return admitsPriority(sn, top);
        }
        if (nopen != 1) {
            return new Verdict(false, "The 'mfq' method reads the arrival and service processes of one open "
                    + "class and this model has " + nopen + "; several classes are served only by its "
                    + "priority branch (distinct class priorities).", false);
        }
        return new Verdict(true, "", false);
    }

    private static Verdict admitsPriority(NetworkStruct sn, Shape top) {
        String rateMsg = "The priority branch of 'mfq' needs a finite positive service rate for every open class.";
        int qi = top.queueStation;
        int si = top.sourceStation;
        double mu0 = Double.NaN;
        boolean anyOpen = false;
        for (int k = 0; k < sn.nclasses; k++) {
            if (!Double.isInfinite(sn.njobs.get(k))) {
                continue;
            }
            anyOpen = true;
            double mu = sn.rates.get(qi, k);
            if (Double.isNaN(mu) || Double.isInfinite(mu) || mu <= 0) {
                return new Verdict(false, rateMsg, false);
            }
            if (Double.isNaN(mu0)) {
                mu0 = mu;
            }
        }
        if (!anyOpen) {
            return new Verdict(false, rateMsg, false);
        }
        for (int k = 0; k < sn.nclasses; k++) {
            if (Double.isInfinite(sn.njobs.get(k))
                    && Math.abs(sn.rates.get(qi, k) - mu0) > GlobalConstants.FineTol * Math.max(1.0, mu0)) {
                return new Verdict(false, "The priority branch of 'mfq' is a fluid priority queue drained at "
                        + "one rate, so it needs a class-independent service rate.", false);
            }
        }
        long nph = 1;
        Station src = sn.stations.get(si);
        Map<JobClass, MatrixCell> srcProc = (sn.proc == null) ? null : sn.proc.get(src);
        for (int k = 0; k < sn.nclasses; k++) {
            if (!Double.isInfinite(sn.njobs.get(k))) {
                continue;
            }
            MatrixCell proc = (srcProc == null) ? null : srcProc.get(sn.jobclasses.get(k));
            Matrix d0 = (proc == null || proc.size() < 2) ? null : proc.get(0);
            if (d0 == null || d0.getNumRows() == 0 || d0.getNumRows() != d0.getNumCols()) {
                return new Verdict(false, "The priority branch of 'mfq' needs a MAP {D0,D1} arrival process "
                        + "for class " + (k + 1) + ".", false);
            }
            nph *= d0.getNumRows();
        }
        if (nph < 2) {
            return new Verdict(false, "The priority branch of 'mfq' needs at least one Markov-modulated "
                    + "(multi-phase) arrival process: with exponential arrivals its fluid model degenerates.", false);
        }
        return new Verdict(true, "", false);
    }
}

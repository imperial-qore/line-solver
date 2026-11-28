/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sn;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.DropStrategy;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.QueueNodeParam;
import jline.util.matrix.Matrix;

import java.util.Map;

/**
 * The isolated order-independent (OI) loss queue.
 *
 * <p>Port of {@code matlab/src/api/sn/sn_is_oi_loss.m}. True for an open
 * Source -&gt; Queue -&gt; Sink system (any number of classes, each visiting the
 * queue once) whose queue is an order-independent station (SchedStrategy.OI,
 * or PAS with an all-zero swap graph, with a service-rate function) holding a
 * finite total capacity or a finite per-class capacity for some open class,
 * with arrivals beyond it lost (DropStrategy.Drop, or the WaitingQueue default
 * of a class-cap-only station, which a Source-fed queue cannot honour and
 * every state-space solver drops). This is the regime of
 * {@link jline.api.qsys.Qsys_oi_loss} (Berezner, Krzesinski 1996): the loss
 * queue is exact only in isolation, since truncation destroys
 * quasi-reversibility.
 */
public final class SnIsOiLoss {

    private SnIsOiLoss() {
    }

    /**
     * @param sn network structure
     * @return true if the model is an isolated OI loss queue
     */
    public static boolean snIsOiLoss(NetworkStruct sn) {
        return queueStation(sn) >= 0;
    }

    /** True when a capacity read off sn.cap / sn.classcap is finite (the JAR writes none as MaxInt). */
    public static boolean isFiniteCap(double v) {
        return Double.isFinite(v) && v < (double) jline.GlobalConstants.MaxInt;
    }

    /**
     * @param sn network structure
     * @return the queue's station index (0-based) when the model is an isolated
     *         OI loss queue, -1 otherwise
     */
    public static int queueStation(NetworkStruct sn) {
        if (sn == null || sn.nclosedjobs != 0 || sn.nodetype == null || sn.nodetype.size() != 3) {
            return -1;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            if (!Double.isInfinite(sn.njobs.get(r))) {
                return -1;
            }
        }
        int qnode = -1;
        int snode = -1;
        int nsink = 0;
        for (int a = 0; a < 3; a++) {
            NodeType t = sn.nodetype.get(a);
            if (t == NodeType.Queue && qnode < 0) {
                qnode = a;
            } else if (t == NodeType.Source && snode < 0) {
                snode = a;
            } else if (t == NodeType.Sink) {
                nsink++;
            } else {
                return -1;
            }
        }
        if (qnode < 0 || snode < 0 || nsink != 1) {
            return -1;
        }
        int q = (int) sn.nodeToStation.get(qnode);
        int src = (int) sn.nodeToStation.get(snode);
        if (q < 0 || src < 0) {
            return -1;
        }
        SchedStrategy s = sn.sched.get(sn.stations.get(q));
        if (s != SchedStrategy.OI && s != SchedStrategy.PAS) {
            return -1;
        }
        NodeParam np = sn.nodeparam != null ? sn.nodeparam.get(sn.nodes.get(qnode)) : null;
        if (!(np instanceof QueueNodeParam)) {
            return -1;
        }
        QueueNodeParam qp = (QueueNodeParam) np;
        if (qp.swapGraph == null || qp.svcRateFun == null) {
            return -1;
        }
        Matrix sg = qp.swapGraph;
        if (sg.isEmpty()) {
            return -1;
        }
        for (int i = 0; i < sg.getNumRows(); i++) {
            for (int j = 0; j < sg.getNumCols(); j++) {
                if (sg.get(i, j) != 0) {
                    return -1;
                }
            }
        }
        boolean finite = isFiniteCap(sn.cap.get(q));
        for (int r = 0; r < sn.nclasses && !finite; r++) {
            finite = isFiniteCap(sn.classcap.get(q, r));
        }
        if (!finite) {
            return -1;
        }
        if (sn.lldscaling != null && !sn.lldscaling.isEmpty()) {
            return -1;
        }
        if (sn.cdscaling != null && !sn.cdscaling.isEmpty()) {
            return -1;
        }
        if (sn.jdscaling != null && !sn.jdscaling.isEmpty()) {
            return -1;
        }
        Map<JobClass, DropStrategy> rules = sn.droprule != null ? sn.droprule.get(sn.stations.get(q)) : null;
        for (int r = 0; r < sn.nclasses; r++) {
            if (!(sn.rates.get(src, r) > 0)) {
                continue;
            }
            if (rules != null) {
                DropStrategy d = rules.get(sn.jobclasses.get(r));
                if (d != null && d != DropStrategy.Drop && d != DropStrategy.WaitingQueue) {
                    return -1;
                }
            }
            int c = -1;
            for (int cc = 0; cc < sn.nchains; cc++) {
                if (sn.chains.get(cc, r) != 0) {
                    c = cc;
                    break;
                }
            }
            if (c < 0) {
                return -1;
            }
            Matrix vis = sn.visits.get(c);
            double vs = vis.get((int) sn.stationToStateful.get(src), r);
            double vq = vis.get((int) sn.stationToStateful.get(q), r);
            if (!(vs > 0) || Math.abs(vq / vs - 1) > 1e-9) {
                return -1;      // feedback or bypass: not a single-visit loss queue
            }
        }
        return q;
    }
}

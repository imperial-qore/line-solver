/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.api.sn;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ImpatienceType;
import jline.lang.constant.RoutingStrategy;
import jline.lang.nodes.Node;
import jline.lang.nodes.Station;
import jline.solvers.AvgHandle;
import jline.util.matrix.Matrix;

import java.util.Map;

/**
 * Arrival rates at stations fed by a JSQ or SQ(d) dispatcher, from flow balance.
 * Port of MATLAB sn_arvr_state_dependent_balance.m.
 *
 * <p>snGetArvRFromTput reads the routing matrix, which for a state-dependent
 * dispatcher holds only the static RAND split: under JSQ it reported ArvR
 * 0.5/0.5 at two stations whose throughputs were 0.57/0.42. At a station a job
 * leaves only by completing service (no finite buffer, no impatience, no
 * retrial) arrivals and departures balance in steady state, so ArvR = Tput there
 * whatever the routing. Residence times derived from the same static visit
 * ratios are rescaled by Tput over the STATIC arrival rate, recomputed here from
 * TN: the AN passed in may be measured (JMT, LDES, SSA), and scaling by
 * Tput/measured ArvR (~1) left WN at the static visit ratio. Other stations are
 * left as computed.</p>
 */
public final class SnArvRStateDependentBalance {

    private SnArvRStateDependentBalance() {
    }

    /**
     * @return {AN, WN}, corrected copies (WN may be null when none was given)
     */
    public static Matrix[] apply(NetworkStruct sn, Matrix AN, Matrix TN, Matrix WN) {
        if (sn == null || AN == null || TN == null || AN.isEmpty() || TN.isEmpty()
                || sn.routing == null || sn.rtnodes == null) {
            return new Matrix[]{AN, WN};
        }
        int I = sn.nnodes;
        int K = sn.nclasses;
        boolean[][] fed = new boolean[sn.nstations][K];
        boolean any = false;
        for (int ind = 0; ind < I; ind++) {
            Node node = sn.nodes.get(ind);
            Map<JobClass, RoutingStrategy> row = sn.routing.get(node);
            if (row == null) {
                continue;
            }
            for (int r = 0; r < K; r++) {
                RoutingStrategy rs = row.get(sn.jobclasses.get(r));
                if (rs != RoutingStrategy.JSQ && rs != RoutingStrategy.SQ) {
                    continue;
                }
                for (int jnd = 0; jnd < I; jnd++) {
                    if (sn.isstation.get(jnd) == 0) {
                        continue;
                    }
                    for (int s = 0; s < K; s++) {
                        if (sn.rtnodes.get(ind * K + r, jnd * K + s) > 0) {
                            fed[(int) sn.nodeToStation.get(jnd)][s] = true;
                            any = true;
                        }
                    }
                }
            }
        }
        if (!any) {
            return new Matrix[]{AN, WN};
        }
        Matrix ANc = AN.copy();
        Matrix WNc = (WN == null || WN.isEmpty()) ? WN : WN.copy();
        Matrix ANstatic = (WNc == null || WNc.isEmpty()) ? null
                : SnGetArvRFromTput.snGetArvRFromTput(sn, TN, new AvgHandle());
        for (int ist = 0; ist < sn.nstations; ist++) {
            Station st = sn.stations.get(ist);
            for (int s = 0; s < K; s++) {
                if (!fed[ist][s] || ist >= ANc.getNumRows() || s >= ANc.getNumCols()) {
                    continue;
                }
                if (Double.isFinite(sn.cap.get(ist))
                        || (sn.classcap != null && Double.isFinite(sn.classcap.get(ist, s)))) {
                    continue;
                }
                JobClass jc = sn.jobclasses.get(s);
                if (sn.impatienceClass != null && sn.impatienceClass.get(st) != null) {
                    ImpatienceType it = sn.impatienceClass.get(st).get(jc);
                    if (it != null) {
                        continue;
                    }
                }
                if (sn.retrialProc != null && sn.retrialProc.get(st) != null
                        && sn.retrialProc.get(st).get(jc) != null) {
                    continue;
                }
                ANc.set(ist, s, TN.get(ist, s));
                if (ANstatic != null && ANstatic.get(ist, s) > 0) {
                    WNc.set(ist, s, WNc.get(ist, s) * TN.get(ist, s) / ANstatic.get(ist, s));
                }
            }
        }
        return new Matrix[]{ANc, WNc};
    }
}

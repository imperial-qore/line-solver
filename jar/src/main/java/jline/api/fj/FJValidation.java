/**
 * Fork-Join topology validation
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
package jline.api.fj;

import java.util.ArrayList;
import java.util.List;

import jline.GlobalConstants;
import jline.api.sn.SnHasForkJoin;
import jline.api.sn.SnIsOpenModel;
import jline.api.sn.SnJoinQuorum;
import jline.util.Pair;

import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Station;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class FJValidation {
    private FJValidation() {}

    /**
     * Checks for a single fork-join pair with homogeneous parallel branches
     * (port of MATLAB fj_is_homogeneous).
     *
     * <p>This is NOT a test for the presence of Fork/Join nodes: most fork-join
     * models fail this predicate. It tests membership in the homogeneous class on
     * which the FJ_codes tail approximation of Qiu, Perez and Harrison (IFIP
     * Performance 2015) is defined: open classes only, a single fork-join pair
     * (paired in sn.fj), no quorum, K Queue nodes routed Fork-&gt;Queue-&gt;Join,
     * identical PH service representations across the K queues (within
     * FineTol) for every class, and FCFS or PS scheduling.</p>
     *
     * @param sn the network structure to test
     * @return the verdict paired with the fork-join info; when the verdict is
     *         false the info carries the reason in {@link FJInfo#errorMsg}
     */
    public static Pair<Boolean, FJInfo> isHomogeneous(NetworkStruct sn) {
        int sourceIdx = -1;
        int sinkIdx = -1;
        for (int i = 0; i < sn.nnodes; i++) {
            if (sourceIdx < 0 && sn.nodetype.get(i) == NodeType.Source) {
                sourceIdx = i;
            }
            if (sinkIdx < 0 && sn.nodetype.get(i) == NodeType.Sink) {
                sinkIdx = i;
            }
        }

        // Check if model has open classes only
        if (!SnIsOpenModel.snIsOpenModel(sn)) {
            return reject(sourceIdx, sinkIdx, "FJ_codes only supports open queueing models.");
        }

        // Check if network has fork-join
        if (!SnHasForkJoin.snHasForkJoin(sn)) {
            return reject(sourceIdx, sinkIdx, "Network does not contain Fork-Join structure.");
        }

        // Find Fork and Join nodes
        List<Integer> forkIndices = new ArrayList<Integer>();
        List<Integer> joinIndices = new ArrayList<Integer>();
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) == NodeType.Fork) {
                forkIndices.add(Integer.valueOf(i));
            } else if (sn.nodetype.get(i) == NodeType.Join) {
                joinIndices.add(Integer.valueOf(i));
            }
        }

        if (forkIndices.isEmpty() || joinIndices.isEmpty()) {
            return reject(sourceIdx, sinkIdx, "Network must contain both Fork and Join nodes.");
        }

        // FJ_codes supports single Fork-Join pair
        if (forkIndices.size() > 1) {
            return reject(sourceIdx, sinkIdx, "FJ_codes only supports a single Fork-Join pair. Found multiple Fork nodes.");
        }
        if (joinIndices.size() > 1) {
            return reject(sourceIdx, sinkIdx, "FJ_codes only supports a single Fork-Join pair. Found multiple Join nodes.");
        }

        int forkIdx = forkIndices.get(0).intValue();
        int joinIdx = joinIndices.get(0).intValue();

        // Check if Fork and Join are paired using sn.fj matrix
        if (sn.fj == null || sn.fj.get(forkIdx, joinIdx) == 0) {
            return reject(sourceIdx, sinkIdx,
                    String.format("Fork node %d and Join node %d are not paired.", forkIdx + 1, joinIdx + 1));
        }

        // FJ_codes computes the response-time tail of an AND-join: mainFJ synchronises
        // on the LAST branch and has no parameter for a quorum, so a k-of-n model routed
        // here would come back with the all-join tail under a quorum's name -- the same
        // number for every k. Refuse it by name instead; the black-box route
        // fj_tail_ordstat covers the quorum.
        int nsib = 0;
        for (int a = 0; a < sn.connmatrix.getNumCols(); a++) {
            if (sn.connmatrix.get(forkIdx, a) != 0) {
                nsib++;
            }
        }
        for (int r0 = 0; r0 < sn.nclasses; r0++) {
            if (SnJoinQuorum.snJoinQuorum(sn, sn.nodes.get(joinIdx), sn.jobclasses.get(r0), nsib) < nsib) {
                return reject(sourceIdx, sinkIdx, String.format("Join node %d fires on a quorum for class %d. FJ_codes "
                        + "synchronises on every branch and has no quorum, so it cannot answer this "
                        + "model; use the forktail method of getPerctRespT, which takes the k-th order "
                        + "statistic (fj_tail_ordstat).", joinIdx + 1, r0 + 1));
            }
        }

        // Find queues between Fork and Join: Queue nodes that receive routing from
        // the Fork and route to the Join (rtnodes is indexed by (node,class) pairs)
        int R = sn.nclasses;
        List<Integer> queueIdx = new ArrayList<Integer>();
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) != NodeType.Queue) {
                continue;
            }
            boolean hasForkInput = false;
            boolean hasJoinOutput = false;
            for (int r = 0; r < R && !(hasForkInput && hasJoinOutput); r++) {
                for (int s = 0; s < R; s++) {
                    if (sn.rtnodes.get(forkIdx * R + r, i * R + s) > 0) {
                        hasForkInput = true;
                    }
                    if (sn.rtnodes.get(i * R + r, joinIdx * R + s) > 0) {
                        hasJoinOutput = true;
                    }
                }
            }
            if (hasForkInput && hasJoinOutput) {
                queueIdx.add(Integer.valueOf(i));
            }
        }

        if (queueIdx.isEmpty()) {
            return reject(sourceIdx, sinkIdx, "No Queue nodes found between Fork and Join.");
        }

        int K = queueIdx.size();
        int[] queueIndicesArr = new int[K];
        for (int i = 0; i < K; i++) {
            queueIndicesArr[i] = queueIdx.get(i).intValue();
        }

        // Validate homogeneous service distributions across parallel queues:
        // for each class, all K queues must have the same PH representation
        int firstQueueIdx = queueIndicesArr[0];
        Station firstStation = sn.stations.get((int) sn.nodeToStation.get(firstQueueIdx));
        for (int r = 0; r < R; r++) {
            JobClass jobClass = sn.jobclasses.get(r);
            MatrixCell firstPH = (sn.proc == null || sn.proc.get(firstStation) == null)
                    ? null : sn.proc.get(firstStation).get(jobClass);
            if (!isValidProc(firstPH)) {
                return reject(sourceIdx, sinkIdx, String.format(
                        "Queue %d has no valid service distribution for class %d.", firstQueueIdx + 1, r + 1));
            }
            for (int k = 1; k < K; k++) {
                int queueIdx_k = queueIndicesArr[k];
                Station station_k = sn.stations.get((int) sn.nodeToStation.get(queueIdx_k));
                MatrixCell ph_k = (sn.proc == null || sn.proc.get(station_k) == null)
                        ? null : sn.proc.get(station_k).get(jobClass);
                if (!isValidProc(ph_k)) {
                    return reject(sourceIdx, sinkIdx, String.format(
                            "Queue %d has no valid service distribution for class %d.", queueIdx_k + 1, r + 1));
                }
                // Compare PH representations (must be identical): number of phases,
                // then sizes and entries of both matrices within FineTol
                if (ph_k.get(0).getNumElements() != firstPH.get(0).getNumElements()
                        || !sameSize(ph_k.get(0), firstPH.get(0))
                        || !sameSize(ph_k.get(1), firstPH.get(1))
                        || ph_k.get(0).sub(firstPH.get(0)).elementMaxAbs() > GlobalConstants.FineTol
                        || ph_k.get(1).sub(firstPH.get(1)).elementMaxAbs() > GlobalConstants.FineTol) {
                    return reject(sourceIdx, sinkIdx, String.format("Queues have heterogeneous service distributions "
                            + "for class %d. FJ_codes requires homogeneous servers.", r + 1));
                }
            }
        }

        // Validate supported scheduling strategies (FCFS or PS)
        for (int k = 0; k < K; k++) {
            Station station = sn.stations.get((int) sn.nodeToStation.get(queueIndicesArr[k]));
            SchedStrategy sched = sn.sched.get(station);
            if (sched != SchedStrategy.FCFS && sched != SchedStrategy.PS) {
                return reject(sourceIdx, sinkIdx, String.format(
                        "Queue %d has unsupported scheduling strategy. FJ_codes supports FCFS or PS only.",
                        queueIndicesArr[k] + 1));
            }
        }

        // All validations passed
        FJInfo fjInfo = new FJInfo(K, forkIdx, joinIdx, queueIndicesArr, sourceIdx, sinkIdx, true, "");
        return new Pair<Boolean, FJInfo>(Boolean.TRUE, fjInfo);
    }

    private static Pair<Boolean, FJInfo> reject(int sourceIdx, int sinkIdx, String errorMsg) {
        return new Pair<Boolean, FJInfo>(Boolean.FALSE,
                new FJInfo(0, -1, -1, new int[0], sourceIdx, sinkIdx, false, errorMsg));
    }

    private static boolean isValidProc(MatrixCell ph) {
        return ph != null && ph.size() >= 2 && ph.get(0) != null && ph.get(1) != null
                && !ph.get(0).isEmpty() && !Double.isNaN(ph.get(0).get(0, 0));
    }

    private static boolean sameSize(Matrix a, Matrix b) {
        return a.getNumRows() == b.getNumRows() && a.getNumCols() == b.getNumCols();
    }
}

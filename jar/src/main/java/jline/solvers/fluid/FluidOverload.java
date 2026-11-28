/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.fluid;

import jline.GlobalConstants;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.util.matrix.Matrix;

/**
 * Reports an overloaded open station as non-stationary. Twin of
 * matlab/src/solvers/FLD/fluid_mark_overloaded.m.
 *
 * <p>A steady-state fluid solve integrates the drift to a finite horizon. At an
 * open station whose offered load exceeds its capacity there is no fixed point to
 * reach: the queue grows for as long as the integration runs, so the value at the
 * end of the horizon is a property of the horizon and of the ODE solver's step
 * control, not of the model.</p>
 *
 * <p>The test is the solve's own flow balance, read after the fact: a
 * finite-server station that is saturated (total utilization within CoarseTol of
 * 1) and at which an OPEN class departs more slowly than it arrives is not
 * stationary. Such an entry gets QLen = RespT = +Infinity, the marker SolverMVA
 * and SolverNC use for an unstable open station, and the system response time of
 * its chain follows. Util and Tput (the saturated departure rate) do not depend
 * on the horizon and are left as computed. Reading the balance rather than the
 * traffic equations is deliberate: a station downstream of a saturated one is fed
 * at the saturated station's departure rate, and may well be stable.</p>
 */
public final class FluidOverload {

    private FluidOverload() {
    }

    /**
     * Marks the overloaded open station-class entries of QN, RN and CN in place.
     *
     * @return true when at least one entry was marked
     */
    public static boolean mark(NetworkStruct sn, Matrix QN, Matrix UN, Matrix RN, Matrix TN, Matrix AN, Matrix CN) {
        if (sn == null || QN == null || UN == null || TN == null || AN == null) {
            return false;
        }
        int M = sn.nstations;
        int K = sn.nclasses;
        if (QN.getNumRows() != M || QN.getNumCols() != K
                || UN.getNumRows() != M || UN.getNumCols() != K
                || TN.getNumRows() != M || TN.getNumCols() != K
                || AN.getNumRows() != M || AN.getNumCols() != K) {
            return false;
        }
        double tol = GlobalConstants.CoarseTol;
        boolean any = false;
        for (int ist = 0; ist < M; ist++) {
            int ind = (int) sn.stationToNode.get(ist);
            if (sn.nodetype.get(ind) == NodeType.Source || Double.isInfinite(sn.nservers.get(ist))) {
                continue;
            }
            double usum = 0.0;
            for (int r = 0; r < K; r++) {
                double u = UN.get(ist, r);
                if (!Double.isNaN(u)) {
                    usum += u;
                }
            }
            if (usum < 1.0 - tol) {
                continue;
            }
            for (int r = 0; r < K; r++) {
                if (!Double.isInfinite(sn.njobs.get(r))) {
                    continue;
                }
                double a = AN.get(ist, r);
                if (a > 0 && TN.get(ist, r) < a * (1.0 - tol)) {
                    any = true;
                    QN.set(ist, r, Double.POSITIVE_INFINITY);
                    if (RN != null && RN.getNumRows() == M && RN.getNumCols() == K) {
                        RN.set(ist, r, Double.POSITIVE_INFINITY);
                    }
                    if (CN != null && !CN.isEmpty()) {
                        int n = CN.getNumRows() * CN.getNumCols();
                        int idx = -1;
                        if (n == K) {
                            idx = r;
                        } else if (sn.chains != null) {
                            for (int c = 0; c < sn.chains.getNumRows(); c++) {
                                if (sn.chains.get(c, r) > 0) {
                                    idx = c;
                                    break;
                                }
                            }
                        }
                        if (idx >= 0 && idx < n) {
                            if (CN.getNumRows() == 1) {
                                CN.set(0, idx, Double.POSITIVE_INFINITY);
                            } else {
                                CN.set(idx, 0, Double.POSITIVE_INFINITY);
                            }
                        }
                    }
                }
            }
        }
        return any;
    }
}

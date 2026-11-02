/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ctmc;

import jline.api.sn.SnPatienceHandles;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.BalkingStrategy;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.util.matrix.MatrixCell;

import java.util.Map;

/**
 * Can the state machinery (State.afterEvent) serve the impatience laws a model
 * declares? Port of MATLAB solver_ctmc_state_supports.m.
 *
 * <p>The explicit-generator methods of SolverCTMC and both engines of SolverSSA
 * drive the same afterEvent code, so the rules a feature name cannot state live
 * here, asked as a predicate: the analyzers raise on it and supportsModelMethod
 * answers from it, so the report and the run cannot differ. Reneging, Balking
 * and Retrial are DECLARED by both solvers; the rules are about the LAW behind
 * them: reneging with a non-exponential patience, balking outside QUEUE_LENGTH,
 * a non-exponential retrial delay, a finite maxAttempts, an orbit abandonment
 * (the state machinery has no orbit-abandonment event), a retrial station
 * serving more than one class.</p>
 */
public final class CtmcStateSupports {

    private CtmcStateSupports() {
    }

    /**
     * @param sn         network structure
     * @param solverName "SolverCTMC" or "SolverSSA", named in the refusal
     * @return the refusal, or the empty string when the model may run
     */
    public static String reason(NetworkStruct sn, String solverName) {
        if (sn == null || sn.stations == null) {
            return "";
        }
        // RENEGE fires at (waiting jobs) * impatienceMu with no per-job patience phase, so the law
        // must be EXPONENTIAL, not merely Markovian (MATLAB sn_patience_exp_refusal)
        String patWhy = SnPatienceHandles.expRefusal(sn);
        if (!patWhy.isEmpty()) {
            return patWhy + " Use SolverLDES or SolverJMT for any other patience.";
        }
        for (Station st : sn.stations) {
            for (JobClass jc : sn.jobclasses) {
                BalkingStrategy bs = get(sn.balkingStrategy, st, jc);
                if (bs != null && bs != BalkingStrategy.QUEUE_LENGTH) {
                    return solverName + " supports only QUEUE_LENGTH balking. "
                            + "Use SolverLDES or SolverJMT for wait-time-based balking.";
                }
            }
        }
        for (Station st : sn.stations) {
            boolean stationHasRetrial = false;
            for (JobClass jc : sn.jobclasses) {
                if (get(sn.retrialProc, st, jc) == null) {
                    continue;
                }
                stationHasRetrial = true;
                ProcessType rt = get(sn.retrialType, st, jc);
                if (rt != null && rt != ProcessType.EXP) {
                    return solverName + " supports only exponential (memoryless) retrial delay. "
                            + "Use SolverLDES for a non-exponential retrial delay (SolverMAM requires an exponential one too).";
                }
                Integer maxAtt = get(sn.retrialMaxAttempts, st, jc);
                if (maxAtt != null && maxAtt >= 0) {
                    return solverName + " supports only unlimited retrials (maxAttempts=-1). "
                            + "Use SolverLDES for finite max-attempts.";
                }
                if (get(sn.orbitImpatience, st, jc) != null) {
                    return solverName + " does not model abandonment from the retrial orbit "
                            + "(setOrbitImpatience). Use SolverMAM or SolverLDES.";
                }
            }
            if (stationHasRetrial) {
                int served = 0;
                for (JobClass jc : sn.jobclasses) {
                    MatrixCell p = get(sn.proc, st, jc);
                    if (p != null && p.size() > 0 && p.get(0) != null && !p.get(0).hasNaN()) {
                        served++;
                    }
                }
                if (served > 1) {
                    return solverName + " supports retrial only for single-class stations. "
                            + "Use SolverLDES for multi-class retrial.";
                }
            }
        }
        return "";
    }

    private static <V> V get(Map<Station, Map<JobClass, V>> map, Station st, JobClass jc) {
        if (map == null) {
            return null;
        }
        Map<JobClass, V> row = map.get(st);
        return (row == null) ? null : row.get(jc);
    }
}

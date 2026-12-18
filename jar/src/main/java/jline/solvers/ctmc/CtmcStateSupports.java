/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ctmc;

import jline.api.sn.SnPatienceHandles;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.BalkingStrategy;
import jline.lang.constant.NodeType;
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
        // A Matching (FCFM) station is the exception: its word keeps a patience phase per
        // waiting job (MatchingStation.afterEvent), so any Markovian law runs there.
        int R = sn.jobclasses == null ? 0 : sn.jobclasses.size();
        for (int ist = 0; ist < sn.stations.size(); ist++) {
            boolean fcfm = jline.lang.state.MatchingStation.isMatching(sn, ist);
            for (int r = 0; r < R; r++) {
                String patWhy = fcfm ? SnPatienceHandles.refusal(sn, ist, r) : SnPatienceHandles.expRefusal(sn, ist, r);
                if (!patWhy.isEmpty()) {
                    return fcfm ? patWhy : patWhy + " Use SolverLDES or SolverJMT for any other patience.";
                }
            }
            // the word of a Matching station is enumerated up to its capacity
            if (fcfm && jline.lang.state.MatchingStation.capacity(sn, ist) < 0) {
                int ind = (int) sn.stationToNode.get(ist);
                return solverName + " needs a finite capacity at Matching node " + sn.nodenames.get(ind)
                        + " (setCap). Use SolverNC for the infinite-buffer product form.";
            }
        }
        // A BMAP is declared for its ARRIVAL use (a Source emitting batches,
        // Solver_ctmc_bmap). As a SERVICE it is a bulk server (BMSP), which
        // completes several jobs per firing and which the state machinery does
        // not represent.
        if (sn.procid != null && sn.nodetype != null && sn.stationToNode != null) {
            for (int ist = 0; ist < sn.stations.size(); ist++) {
                int ind = (int) sn.stationToNode.get(ist);
                if (sn.nodetype.get(ind) == NodeType.Source) {
                    continue;
                }
                for (JobClass jc : sn.jobclasses) {
                    if (get(sn.procid, sn.stations.get(ist), jc) == ProcessType.BMAP) {
                        return solverName + " does not model a BMAP service (a bulk server completing a batch "
                                + "per firing) at " + sn.nodenames.get(ind) + ". Use SolverLDES.";
                    }
                }
            }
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
                if (maxAtt != null && maxAtt > 0) {
                    // A finite maxAttempts is an attempt-level block of the CTMC
                    // (jline.lang.state.RetrialAttempts), served for an OPEN class under
                    // the LINEAR policy with persistent customers and no orbital search.
                    String why = finiteAttemptsRefusal(sn, st, jc, solverName);
                    if (!why.isEmpty()) {
                        return why;
                    }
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

    /** Why a finite-attempt retrial cannot be served, or the empty string (Python _finite_attempts_refusal). */
    private static String finiteAttemptsRefusal(NetworkStruct sn, Station st, JobClass jc, String solverName) {
        if (!"SolverCTMC".equals(solverName)) {
            return solverName + " supports only unlimited retrials (maxAttempts=-1). Use SolverCTMC or SolverLDES "
                    + "for a finite maxAttempts.";
        }
        String name = st.getName();
        int r = sn.jobclasses.indexOf(jc);
        if (r >= 0 && !Double.isInfinite(sn.njobs.get(r))) {
            return solverName + " cannot lose closed-class jobs after their last retrial at " + name + ": the chain "
                    + "would empty. A finite maxAttempts needs an open class.";
        }
        Integer pol = get(sn.retrialPolicy, st, jc);
        if (pol != null && pol.intValue() == jline.lang.constant.RetrialPolicy.CONSTANT) {
            return solverName + " serves a finite maxAttempts only under the LINEAR retrial policy at " + name
                    + ": the CONSTANT policy retries the oldest orbiting job. Use SolverLDES.";
        }
        Double persist = get(sn.orbitPersistProb, st, jc);
        if (persist != null && persist < 1) {
            return solverName + " does not combine a finite maxAttempts with non-persistent customers at " + name
                    + ". Use SolverLDES.";
        }
        Double search = get(sn.orbitSearchProb, st, jc);
        if (search != null && search > 0) {
            return solverName + " does not combine a finite maxAttempts with orbital search at " + name
                    + ". Use SolverLDES.";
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

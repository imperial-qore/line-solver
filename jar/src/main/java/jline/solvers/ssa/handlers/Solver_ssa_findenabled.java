package jline.solvers.ssa.handlers;

import java.util.HashMap;
import java.util.Map;

import jline.GlobalConstants;
import jline.lang.NetworkStruct;
import jline.lang.Sync;
import jline.lang.constant.EventType;
import jline.lang.constant.NodeType;
import jline.lang.state.AfterEventContext;
import jline.lang.state.BasBlock;
import jline.lang.state.EventCache;
import jline.lang.state.State;
import jline.lang.state.ToMarginal;
import jline.solvers.ssa.SolverSSA;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Solver_ssa_findenabled {
    private Solver_ssa_findenabled() {}

    public static void solver_ssa_findenabled(NetworkStruct sn,
                                              EventCache eventCache,
                                              int A,
                                              Map<Integer, Integer> node_a,
                                              Map<Integer, Map<Integer, Matrix>> next_state,
                                              Map<Integer, Matrix> stateCell,
                                              Map<Integer, EventType> event_a,
                                              Map<Integer, Integer> class_a,
                                              boolean isSimulation,
                                              Map<Integer, Double> outprob_a,
                                              Map<Integer, Integer> node_p,
                                              int local,
                                              Map<Integer, EventType> event_p,
                                              Map<Integer, Integer> class_p,
                                              Map<Integer, Double> outprob_p,
                                              Map<Integer, Double> prob_sync_p,
                                              Map<Integer, Sync> sync,
                                              Map<Integer, Integer> node_a_sf,
                                              Map<Integer, Integer> node_p_sf,
                                              Map<Integer, Matrix> startRatesSamples,
                                              Map<Integer, Matrix> preemptRatesSamples,
                                              Map<Integer, int[][]> enabled_tags,
                                              Map<Integer, Matrix> depRatesSamples,
                                              int samples_collected,
                                              Map<Integer, Matrix> arvRatesSamples,
                                              Map<Integer, Matrix> dlyRatesSamples,
                                              int[] cacheVarW,
                                              Matrix csmask,
                                              Map<Integer, Double> enabled_rates,
                                              Map<Integer, Integer> enabled_sync,
                                              Map<Integer, int[]> enabled_fcr,
                                              Map<Integer, Map<Integer, Matrix>> enabled_next,
                                              SolverSSA solverSSA,
                                              AfterEventContext aectx) {
        // The two halves' annotations are kept per action so the tag rates can be
        // accumulated at the point where the transition is declared enabled.
        Map<Integer, jline.io.Ret.EventResult> resultA = new HashMap<Integer, jline.io.Ret.EventResult>();
        Map<Integer, jline.io.Ret.EventResult> resultP = new HashMap<Integer, jline.io.Ret.EventResult>();
        // see _kb/06-solver-catalog.md for rationale
        int nreg = sn.nregions;
        boolean fcrOn = nreg > 0;
        double[][] fcrClassCap = null, fcrXcur = null;
        double[] fcrGlobalCap = null, fcrMemCap = null;
        boolean[][] fcrMemberMask = null;
        Matrix[] fcrA = null, fcrB = null;
        if (fcrOn) {
            int Kf = sn.nclasses;
            fcrClassCap = new double[nreg][Kf];
            fcrXcur = new double[nreg][Kf];
            fcrGlobalCap = new double[nreg];
            fcrMemCap = new double[nreg];
            fcrMemberMask = new boolean[nreg][];
            fcrA = new Matrix[nreg];
            fcrB = new Matrix[nreg];
            for (int f = 0; f < nreg; f++) {
                Matrix Rmat = sn.region.get(f);
                int M = Rmat.getNumRows();
                java.util.List<Integer> members = new java.util.ArrayList<Integer>();
                Matrix memMatMember = (sn.regionmaxmem != null && sn.regionmaxmem.size() > f) ? sn.regionmaxmem.get(f) : null;
                // membership is read from sn.regionmembers, never re-derived from -1: a region
                // bounded only by regionlincon (an LQN2QN thread pool) reads as empty otherwise
                boolean[] mask = jline.api.sn.SnRegionMembers.snRegionMembers(sn, f, Rmat, memMatMember);
                for (int i = 0; i < M; i++) {
                    if (mask[i]) { members.add(i); }
                }
                fcrMemberMask[f] = mask;
                for (int r = 0; r < Kf; r++) {
                    double v = Double.POSITIVE_INFINITY;
                    for (int i : members) { double x = Rmat.get(i, r); if (x != -1) { v = Math.min(v, x); } }
                    fcrClassCap[f][r] = v;
                }
                double g = Double.POSITIVE_INFINITY;
                for (int i : members) { double x = Rmat.get(i, Kf); if (x != -1) { g = Math.min(g, x); } }
                fcrGlobalCap[f] = g;
                double mc = Double.POSITIVE_INFINITY;
                Matrix mm = (sn.regionmaxmem != null && sn.regionmaxmem.size() > f) ? sn.regionmaxmem.get(f) : null;
                if (mm != null) {
                    for (int i : members) { double x = mm.get(i, 0); if (x != -1) { mc = Math.min(mc, x); } }
                }
                fcrMemCap[f] = mc;
                if (sn.regionlincon != null && sn.regionlincon.containsKey(f)) {
                    MatrixCell ab = sn.regionlincon.get(f);
                    if (ab != null && ab.size() >= 2 && ab.get(0) != null && ab.get(1) != null) {
                        fcrA[f] = ab.get(0);
                        fcrB[f] = ab.get(1);
                    }
                }
                for (int i : members) {
                    int ind_i = (int) sn.stationToNode.get(i);
                    int isf_i = (int) sn.stationToStateful.get(i);
                    Matrix nirM = ToMarginal.toMarginal(sn, ind_i, stateCell.get(isf_i), null, null, null, null, null).nir;
                    for (int r = 0; r < Kf; r++) { fcrXcur[f][r] += nirM.get(0, r); }
                }
            }
        }
        // Global (Whittle) rate scaling declared through setGlobalDependence. It
        // reads the FULL population matrix, so it is a constant within one state
        // and factors out of the per-transition rates, as in Solver_ctmc.
        Matrix gdNow = (sn.gdscaling != null) ? gdFactorNow(sn, stateCell) : null;
        for (int act = 0; act < A; act++) {
            Map<Integer, Matrix> rate_a = new HashMap<Integer, Matrix>();
            int isf_a = (int) sn.nodeToStateful.get(node_a.get(act));
            int isf_p = -1;
            // next_state[act] = stateCell.mapValues { it.copy() }.toMutableMap()
            Map<Integer, Matrix> initial = new HashMap<Integer, Matrix>();
            for (Map.Entry<Integer, Matrix> entry : stateCell.entrySet()) {
                Matrix v = entry.getValue();
                initial.put(entry.getKey(), v != null ? v.copy() : null);
            }
            next_state.put(act, initial);

            // see _kb/06-solver-catalog.md for rationale
            boolean noPromote = State.immfeedSelfLoop(sn, event_a.get(act),
                    node_a.get(act), node_p.get(act), class_p.get(act));

            // solverSSA.run {... } — inline the block
            {
                jline.io.Ret.EventResult eventResult = State.afterEvent(sn,
                        node_a.get(act),
                        stateCell.get(isf_a),
                        event_a.get(act),
                        class_a.get(act),
                        isSimulation,
                        eventCache,
                        aectx,
                        noPromote);
                resultA.put(act, eventResult);
                if (!eventResult.outspace.isEmpty()) {
                    next_state.get(act).put((int) sn.nodeToStateful.get(node_a.get(act)), eventResult.outspace);
                } else {
                    next_state.get(act).remove((int) sn.nodeToStateful.get(node_a.get(act)));
                }
                if (!eventResult.outrate.isEmpty()) {
                    rate_a.put(act, eventResult.outrate);
                } else {
                    rate_a.remove(act);
                }
                if (!eventResult.outprob.isEmpty()) {
                    outprob_a.put(act, eventResult.outprob.toDouble());
                } else {
                    outprob_a.remove(act);
                }
            }

            if (!next_state.get(act).containsKey(isf_a) || !rate_a.containsKey(act)) {
                continue;
            }

            // PHASE matters as much as DEP: refreshSync emits phase moves as
            // active station events, so phase-type service would otherwise
            // advance unscaled.
            if (gdNow != null && sn.isstation.get(node_a.get(act)) == 1.0
                    && (event_a.get(act) == EventType.DEP || event_a.get(act) == EventType.PHASE)) {
                int istGd = (int) sn.nodeToStation.get(node_a.get(act));
                double fGd = gdNow.get(istGd, class_a.get(act));
                Matrix scaled = rate_a.get(act).copy();
                for (int ig = 0; ig < scaled.length(); ig++) {
                    scaled.set(ig, scaled.get(ig) * fGd);
                }
                rate_a.put(act, scaled);
            }

            // True BAS (BUG-110): the departure arcs of a blocking station are handled
            // apart, since one action then has several outcomes at different rates.
            if (event_a.get(act) == EventType.DEP && BasBlock.isBlocking(sn, node_a.get(act))
                    && !node_p.get(act).equals(local) && !noPromote
                    && sn.isstateful.get(node_p.get(act), 0) == 1.0) {
                basEnabled(sn, act, eventCache, isSimulation, aectx, stateCell, node_a.get(act),
                        class_a.get(act), node_p.get(act), event_p.get(act), class_p.get(act),
                        resultA.get(act), rate_a.get(act), outprob_a.get(act), sync.get(act),
                        startRatesSamples, preemptRatesSamples, enabled_tags, depRatesSamples, arvRatesSamples,
                        samples_collected, enabled_rates, enabled_sync, enabled_next);
                continue;
            }

            // see _kb/06-solver-catalog.md for rationale
            int numRowsA = next_state.get(act).get(isf_a).getNumRows();
            for (int ia = 0; ia < numRowsA; ia++) {
                if (Double.isNaN(rate_a.get(act).get(ia)) || rate_a.get(act).get(ia) == 0.0) {
                    // handling degenerate rate values
                    rate_a.get(act).set(ia, GlobalConstants.Zero);
                }

                Matrix hash_check = next_state.get(act).get(isf_a);
                boolean hash_found = false;
                for (int col = 0; col < hash_check.getNumCols(); col++) {
                    if (hash_check.get(ia, col) != -1.0) {
                        hash_found = true;
                        break;
                    }
                }

                if (!hash_found) {
                    continue;
                }

                // A delayed hit is the ONLY cache transition that empties the node:
                // the request merges onto the in-flight fetch and is held in block B,
                // so it departs later in the hit class and is otherwise
                // indistinguishable there from a true hit.
                boolean isMergeA = false;
                if (cacheVarW != null && isf_a < cacheVarW.length && cacheVarW[isf_a] >= 0
                        && event_a.get(act) == EventType.READ) {
                    Matrix rowsA = next_state.get(act).get(isf_a);
                    Matrix preA = stateCell.get(isf_a);
                    int eA = rowsA.getNumCols() - cacheVarW[isf_a];
                    int eP = preA.getNumCols() - cacheVarW[isf_a];
                    if (eA >= sn.nclasses && eP >= sn.nclasses) {
                        double sA = 0, sP = 0;
                        for (int c = eA - sn.nclasses; c < eA; c++) { sA += rowsA.get(ia, c); }
                        for (int c = eP - sn.nclasses; c < eP; c++) { sP += preA.get(0, c); }
                        isMergeA = (sA - sP) == -1.0;
                    }
                }

                // boolean update_cond = true;
                if (rate_a.get(act).get(ia) > 0) {
                    if (!node_p.get(act).equals(local)) {
                        isf_p = (int) sn.nodeToStateful.get(node_p.get(act));
                        if (node_p.get(act).equals(node_a.get(act))) {
                            // self-loop

                            jline.io.Ret.EventResult eventResult = State.afterEvent(sn,
                                    node_p.get(act),
                                    next_state.get(act).get(isf_a),
                                    event_p.get(act),
                                    class_p.get(act),
                                    isSimulation,
                                    eventCache,
                                    aectx);
                            resultP.put(act, eventResult);
                            if (!eventResult.outspace.isEmpty()) {
                                next_state.get(act).put(isf_p, eventResult.outspace);
                            } else {
                                next_state.get(act).remove(isf_p);
                            }
                            if (!eventResult.outprob.isEmpty()) {
                                outprob_p.put(act, eventResult.outprob.toDouble());
                            }
                        } else {
                            // departure
                            jline.io.Ret.EventResult eventResult = State.afterEvent(sn,
                                    node_p.get(act),
                                    next_state.get(act).get(isf_p),
                                    event_p.get(act),
                                    class_p.get(act),
                                    isSimulation,
                                    eventCache,
                                    aectx);

                            resultP.put(act, eventResult);
                            if (!eventResult.outspace.isEmpty()) {
                                next_state.get(act).put(isf_p, eventResult.outspace);
                            } else {
                                next_state.get(act).remove(isf_p);
                            }
                            if (!eventResult.outprob.isEmpty()) {
                                outprob_p.put(act, eventResult.outprob.toDouble());
                            }
                        }

                        if (next_state.get(act).containsKey(isf_p)) {
                            // Check if the source node (node_a) has state-dependent routing
                            if (node_a.get(act) < sn.nnodes && sn.isstatedep.get(node_a.get(act), 2) == 1.0) {
                                // see _kb/06-solver-catalog.md for rationale
                                Map<jline.lang.nodes.Node, Matrix> stateCell_node = new HashMap<jline.lang.nodes.Node, Matrix>();
                                for (Map.Entry<Integer, Matrix> entry : stateCell.entrySet()) {
                                    Integer stateful_index = entry.getKey();
                                    Matrix matrix = entry.getValue();
                                    if (stateful_index != null && stateful_index < sn.stateful.size()) {
                                        jline.lang.nodes.Node node = sn.stateful.get(stateful_index);
                                        if (node != null) {
                                            stateCell_node.put(node, matrix);
                                        }
                                    }
                                }
                                Map<jline.lang.nodes.Node, Matrix> nextState_node = new HashMap<jline.lang.nodes.Node, Matrix>();
                                for (Map.Entry<Integer, Matrix> entry : next_state.get(act).entrySet()) {
                                    Integer stateful_index = entry.getKey();
                                    Matrix matrix = entry.getValue();
                                    if (stateful_index != null && stateful_index < sn.stateful.size()) {
                                        jline.lang.nodes.Node node = sn.stateful.get(stateful_index);
                                        if (node != null) {
                                            nextState_node.put(node, matrix);
                                        }
                                    }
                                }
                                jline.util.Pair<Map<jline.lang.nodes.Node, Matrix>, Map<jline.lang.nodes.Node, Matrix>> nodePairs =
                                        new jline.util.Pair<Map<jline.lang.nodes.Node, Matrix>, Map<jline.lang.nodes.Node, Matrix>>(
                                                stateCell_node, nextState_node);
                                prob_sync_p.put(act, sync.get(act).passive.get(0).getProb(nodePairs));
                            } else {
                                prob_sync_p.put(act, sync.get(act).passive.get(0).getProb());
                            }
                        } else {
                            prob_sync_p.put(act, 0.0);
                        }
                    }
                    if (next_state.get(act).containsKey(isf_a)) {
                        if (node_p.get(act).equals(local)) {
                            prob_sync_p.put(act, 1.0);
                        }
                        if (!Double.isNaN(rate_a.get(act).toDouble())) {
                            if (next_state.get(act).size() == stateCell.size()) {
                                // see _kb/06-solver-catalog.md for rationale
                                boolean blockFCR = false;
                                int[] fcrMark = null;
                                if (fcrOn && !node_p.get(act).equals(local) && node_p.get(act) < sn.nnodes) {
                                    int jp = (int) sn.nodeToStation.get(node_p.get(act));
                                    if (jp >= 0) {
                                        int ja = (int) sn.nodeToStation.get(node_a.get(act));
                                        int cc = class_p.get(act);
                                        int dropIdFcr = jline.lang.constant.DropStrategy.Drop.getID();
                                        for (int f = 0; f < nreg; f++) {
                                            boolean[] mask = fcrMemberMask[f];
                                            boolean waitqCc = (sn.regionrule == null || sn.regionrule.isEmpty())
                                                    || sn.regionrule.get(f, cc) != dropIdFcr;
                                            if (jp < mask.length && mask[jp] && (ja < 0 || ja >= mask.length || !mask[ja])) {
                                                double[] xn = fcrXcur[f].clone();
                                                xn[cc] += 1;
                                                boolean bad = false;
                                                double tot = 0;
                                                for (int r = 0; r < sn.nclasses; r++) {
                                                    tot += xn[r];
                                                    if (xn[r] > fcrClassCap[f][r]) { bad = true; break; }
                                                }
                                                if (!bad && tot > fcrGlobalCap[f]) { bad = true; }
                                                if (!bad && !Double.isInfinite(fcrMemCap[f])) {
                                                    double mem = 0;
                                                    for (int r = 0; r < sn.nclasses; r++) { mem += sn.regionsz.get(f, r) * xn[r]; }
                                                    if (mem > fcrMemCap[f]) { bad = true; }
                                                }
                                                if (!bad && fcrA[f] != null && fcrB[f] != null) {
                                                    int C = fcrA[f].getNumRows();
                                                    for (int q = 0; q < C; q++) {
                                                        double lhs = 0;
                                                        for (int r = 0; r < sn.nclasses; r++) { lhs += fcrA[f].get(q, r) * xn[r]; }
                                                        if (lhs > fcrB[f].get(q, 0)) { bad = true; break; }
                                                    }
                                                }
                                                if (bad) {
                                                    if (waitqCc) {
                                                        fcrMark = new int[]{f, cc, node_p.get(act), 0}; // park
                                                    } else {
                                                        fcrMark = new int[]{f, cc, node_p.get(act), 2}; // DROP: destroyed
                                                    }
                                                    break;
                                                }
                                            } else if (jp < mask.length && mask[jp]
                                                    && ja >= 0 && ja < mask.length && mask[ja]
                                                    && cc != class_a.get(act)) {
                                                // exit + gated re-entry; DROP destroys on refusal
                                                fcrMark = new int[]{f, cc, node_p.get(act), waitqCc ? 1 : 3};
                                                break;
                                            }
                                        }
                                    }
                                }
                                if (fcrMark != null) {
                                    // suppress the passive application: the job leaves the
                                    // upstream node; the entry is resolved at application time
                                    int isf_pk = (int) sn.nodeToStateful.get(node_p.get(act));
                                    next_state.get(act).put(isf_pk, stateCell.get(isf_pk).copy());
                                    // A state-dependent route keeps the probability evaluated above on the admitted move: its closure
                                    // reads the pre-event state and the active pointer only, so it is the same when the region refuses.
                                    if (!(node_a.get(act) < sn.nnodes && sn.isstatedep.get(node_a.get(act), 2) == 1.0)) {
                                        prob_sync_p.put(act, sync.get(act).passive.get(0).getProb());
                                    }
                                }
                                // A true-BAS become-blocked outcome holds the job at the
                                // active station, so it is not a departure either.
                                if (event_a.get(act) == EventType.DEP && !blockFCR) {
                                    isf_p = (int) sn.nodeToStateful.get(node_p.get(act));
                                    node_a_sf.put(act, isf_a);
                                    node_p_sf.put(act, isf_p);

                                    // Matrix original_departure = depRatesSamples.get(class_a.get(act));
                                    // Matrix original_arrival = arvRatesSamples.get(class_p.get(act));
                                    double added_value = (outprob_a.get(act) * outprob_p.get(act)
                                            * rate_a.get(act).get(ia) * prob_sync_p.get(act));

                                    int a_sf_act = node_a_sf.get(act);
                                    int p_sf_act = node_p_sf.get(act);

                                    double dep_value = (depRatesSamples.get(samples_collected - 1)
                                            .get(class_a.get(act), a_sf_act) + added_value);
                                    double arv_val = (arvRatesSamples.get(samples_collected - 1)
                                            .get(class_p.get(act), p_sf_act) + added_value);

                                    depRatesSamples.get(samples_collected - 1)
                                            .set(class_a.get(act), a_sf_act, dep_value);
                                    arvRatesSamples.get(samples_collected - 1)
                                            .set(class_p.get(act), p_sf_act, arv_val);
                                }
                                if (node_p.get(act) < local
                                        && csmask.get(class_a.get(act), class_p.get(act)) != 1.0
                                        && sn.nodetype.get(node_p.get(act)) != NodeType.Source
                                        && (rate_a.get(act).get(ia) * prob_sync_p.get(act) > 0)) {
                                    // Error: state-dependent routing violates the class switching mask
                                    throw new RuntimeException("Error: state-dependent routing at node "
                                            + node_a.get(act) + " violates the class switching mask (node "
                                            + node_a.get(act) + " -> node " + node_p.get(act) + ", class "
                                            + class_a.get(act) + " -> class " + class_p.get(act) + ").");
                                }

                                if (isMergeA && !blockFCR && dlyRatesSamples != null) {
                                    // Weighted like enabled_rates, NOT like depRates:
                                    // for a simulated READ the item is already sampled
                                    // from pread, so folding outprob_a back in would
                                    // count p(k) twice.
                                    Matrix dm = dlyRatesSamples.get(samples_collected - 1);
                                    double dlyAdd = rate_a.get(act).get(ia) * prob_sync_p.get(act);
                                    dm.set(class_a.get(act), isf_a,
                                            dm.get(class_a.get(act), isf_a) + dlyAdd);
                                }
                                if (!blockFCR) {
                                    int ctr = enabled_rates.size();
                                    enabled_rates.put(ctr, rate_a.get(act).get(ia) * prob_sync_p.get(act));
                                    enabled_sync.put(ctr, act);
                                    if (fcrMark != null && enabled_fcr != null) {
                                        enabled_fcr.put(ctr, fcrMark);
                                    }
                                    // START/PREEMPT tags of this arc, weighted like
                                    // enabled_rates: they annotate the transition itself,
                                    // so their rate is its rate. Written for EVERY action,
                                    // not only for departures -- a retrial or a polling
                                    // switchover starts service without being a DEP, and
                                    // the arrival half of a departure is where most starts
                                    // happen.
                                    double wTag = rate_a.get(act).get(ia) * prob_sync_p.get(act);
                                    java.util.List<int[]> tagsHere = new java.util.ArrayList<int[]>();
                                    accumulateTags(sn, startRatesSamples, preemptRatesSamples, samples_collected - 1,
                                            isf_a, resultA.get(act), ia, wTag, tagsHere);
                                    if (!node_p.get(act).equals(local)) {
                                        accumulateTags(sn, startRatesSamples, preemptRatesSamples, samples_collected - 1,
                                                isf_p, resultP.get(act), 0, wTag, tagsHere);
                                    }
                                    if (enabled_tags != null) {
                                        enabled_tags.put(ctr, tagsHere.toArray(new int[tagsHere.size()][]));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /**
     * The enabled transitions of a DEP at a true-BAS blocking station (BUG-110), as in the
     * CTMC generator: per departure arc of the held block (BasBlock.depArcs), a held job's
     * transfer into exactly this target at the immediate rate without routing probability
     * (the route was drawn when it blocked), or a completion still in service at the DEP
     * rate times free/in-service of its class; and, when the destination refuses such a
     * completion, the become-blocked move that holds one more job for this target, at the
     * completion rate times the probability of routing here. The DEP fires on the row with
     * its block, which the state machine carries through, and each outcome sets its own
     * block. A become-blocked move is not a departure, so it adds no DEP/ARV rate.
     */
    private static void basEnabled(NetworkStruct sn, int act, EventCache eventCache, boolean isSimulation,
                                   AfterEventContext aectx, Map<Integer, Matrix> stateCell,
                                   int na, int ca, int npn, EventType ep, int cp,
                                   jline.io.Ret.EventResult resA, Matrix ra, Double outprobA, Sync syncAct,
                                   Map<Integer, Matrix> startRatesSamples, Map<Integer, Matrix> preemptRatesSamples,
                                   Map<Integer, int[][]> enabled_tags, Map<Integer, Matrix> depRatesSamples,
                                   Map<Integer, Matrix> arvRatesSamples, int samples_collected,
                                   Map<Integer, Double> enabled_rates, Map<Integer, Integer> enabled_sync,
                                   Map<Integer, Map<Integer, Matrix>> enabled_next) {
        int isfA = (int) sn.nodeToStateful.get(na);
        int isfP = (int) sn.nodeToStateful.get(npn);
        int[] codes = BasBlock.codes(sn, na);
        Matrix cur = stateCell.get(isfA);
        int[] h = BasBlock.held(codes, cur);
        Matrix oa = resA.outspace;
        double pa = outprobA != null ? outprobA : 1.0;
        boolean sdr = na < sn.nnodes && sn.isstatedep.get(na, 2) == 1.0;
        for (BasBlock.DepArc arc : BasBlock.depArcs(sn, na, codes, cur, ca, npn, cp)) {
            int[] hh = arc.transfer ? arc.heldAfter : h;
            for (int k = 0; k < oa.getNumRows(); k++) {
                boolean valid = false;
                for (int col = 0; col < oa.getNumCols(); col++) {
                    if (oa.get(k, col) != -1.0) {
                        valid = true;
                        break;
                    }
                }
                if (!valid) {
                    continue;
                }
                double rate = arc.transfer ? BasBlock.TRANSFER_RATE
                        : (k < ra.length() ? ra.get(k) : 0.0) * arc.factor;
                if (Double.isNaN(rate) || rate <= 0) {
                    continue;
                }
                Matrix rowA = BasBlock.withHeld(oa.getRow(k), codes, hh);
                Matrix pin = (npn == na) ? rowA : stateCell.get(isfP);
                jline.io.Ret.EventResult resP = State.afterEvent(sn, npn, pin, ep, cp, isSimulation, eventCache, aectx);
                if (resP.outspace == null || resP.outspace.isEmpty()) {
                    if (arc.transfer) {
                        continue;
                    }
                    BasBlock.BlockArc blk = BasBlock.blockArc(sn, na, codes, cur, ca, npn, cp);
                    if (blk == null) {
                        continue;
                    }
                    Map<Integer, Matrix> after = copyCell(stateCell);
                    after.put(isfA, rowA);
                    double ps = sdr ? sdrProb(sn, syncAct, stateCell, after) : syncAct.passive.get(0).getProb();
                    if (rate * ps <= 0) {
                        continue;
                    }
                    Map<Integer, Matrix> next = copyCell(stateCell);
                    next.put(isfA, blk.row);
                    int ctr = enabled_rates.size();
                    enabled_rates.put(ctr, rate * ps);
                    enabled_sync.put(ctr, act);
                    enabled_next.put(ctr, next);
                    if (enabled_tags != null) {
                        enabled_tags.put(ctr, new int[0][]);
                    }
                    continue;
                }
                for (int ip = 0; ip < resP.outspace.getNumRows(); ip++) {
                    Matrix rowP = resP.outspace.getRow(ip);
                    Map<Integer, Matrix> next = copyCell(stateCell);
                    next.put(isfA, rowA);
                    next.put(isfP, rowP);
                    double ps;
                    if (arc.transfer) {
                        ps = 1.0;
                    } else if (sdr) {
                        ps = sdrProb(sn, syncAct, stateCell, next);
                    } else {
                        ps = syncAct.passive.get(0).getProb();
                    }
                    double pp = (resP.outprob != null && ip < resP.outprob.length()) ? resP.outprob.get(ip) : 1.0;
                    double eff = rate * ps;
                    if (eff * pp <= 0) {
                        continue;
                    }
                    double added = pa * pp * eff;
                    Matrix dm = depRatesSamples.get(samples_collected - 1);
                    dm.set(ca, isfA, dm.get(ca, isfA) + added);
                    Matrix am = arvRatesSamples.get(samples_collected - 1);
                    am.set(cp, isfP, am.get(cp, isfP) + added);
                    int ctr = enabled_rates.size();
                    enabled_rates.put(ctr, eff);
                    enabled_sync.put(ctr, act);
                    enabled_next.put(ctr, next);
                    java.util.List<int[]> tagsHere = new java.util.ArrayList<int[]>();
                    accumulateTags(sn, startRatesSamples, preemptRatesSamples, samples_collected - 1,
                            isfA, resA, k, eff, tagsHere);
                    accumulateTags(sn, startRatesSamples, preemptRatesSamples, samples_collected - 1,
                            isfP, resP, ip, eff, tagsHere);
                    if (enabled_tags != null) {
                        enabled_tags.put(ctr, tagsHere.toArray(new int[tagsHere.size()][]));
                    }
                }
            }
        }
    }

    private static Map<Integer, Matrix> copyCell(Map<Integer, Matrix> cell) {
        Map<Integer, Matrix> out = new HashMap<Integer, Matrix>();
        for (Map.Entry<Integer, Matrix> e : cell.entrySet()) {
            out.put(e.getKey(), e.getValue() != null ? e.getValue().copy() : null);
        }
        return out;
    }

    /** The passive routing probability of a state-dependent route, before and after. */
    private static double sdrProb(NetworkStruct sn, Sync syncAct, Map<Integer, Matrix> before,
                                  Map<Integer, Matrix> after) {
        Map<jline.lang.nodes.Node, Matrix> b = new HashMap<jline.lang.nodes.Node, Matrix>();
        Map<jline.lang.nodes.Node, Matrix> a = new HashMap<jline.lang.nodes.Node, Matrix>();
        for (Map.Entry<Integer, Matrix> e : before.entrySet()) {
            if (e.getKey() != null && e.getKey() < sn.stateful.size()) {
                b.put(sn.stateful.get(e.getKey()), e.getValue());
            }
        }
        for (Map.Entry<Integer, Matrix> e : after.entrySet()) {
            if (e.getKey() != null && e.getKey() < sn.stateful.size()) {
                a.put(sn.stateful.get(e.getKey()), e.getValue());
            }
        }
        return syncAct.passive.get(0).getProb(
                new jline.util.Pair<Map<jline.lang.nodes.Node, Matrix>, Map<jline.lang.nodes.Node, Matrix>>(b, a));
    }

    /**
     * Add the START/PREEMPT counts of one successor row to the per-sample rate
     * accumulators, and append them to TAGSHERE as [statefulIndex, class] pairs
     * so the trace can report the tags of the transition that actually fires.
     */
    private static void accumulateTags(NetworkStruct sn, Map<Integer, Matrix> startRatesSamples,
                                       Map<Integer, Matrix> preemptRatesSamples, int sample, int isf,
                                       jline.io.Ret.EventResult res, int row, double w,
                                       java.util.List<int[]> tagsHere) {
        if (res == null || w == 0 || startRatesSamples == null || isf < 0) {
            return;
        }
        Matrix startM = startRatesSamples.get(sample);
        Matrix preemptM = preemptRatesSamples.get(sample);
        if (startM == null || preemptM == null) {
            return;
        }
        for (int r = 0; r < sn.nclasses; r++) {
            double st = res.startOf(row, r);
            if (st != 0) {
                startM.set(r, isf, startM.get(r, isf) + w * st);
                for (int c = 0; c < (int) st; c++) {
                    tagsHere.add(new int[]{isf, r, 0});
                }
            }
            double pr = res.preemptOf(row, r);
            if (pr != 0) {
                preemptM.set(r, isf, preemptM.get(r, isf) + w * pr);
                for (int c = 0; c < (int) pr; c++) {
                    tagsHere.add(new int[]{isf, r, 1});
                }
            }
        }
    }

    /**
     * Evaluates the global (Whittle) rate scaling phi(n) on the CURRENT
     * sample-path state, returning the (nstations x nclasses) matrix of
     * scalings. Solver_ctmc tabulates phi once per state of the enumerated
     * space; a simulator has one state at a time, so the same factorization
     * applies with the table collapsed to a single row.
     */
    private static Matrix gdFactorNow(NetworkStruct sn, Map<Integer, Matrix> stateCell) {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix n = new Matrix(M, K);
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.isstation.get(ind, 0) != 1.0) {
                continue;
            }
            int isf = (int) sn.nodeToStateful.get(ind);
            int ist = (int) sn.nodeToStation.get(ind);
            Matrix nir = ToMarginal.toMarginal(sn, ind, stateCell.get(isf), null, null, null, null, null).nir;
            for (int r = 0; r < K; r++) {
                n.set(ist, r, nir.get(0, r));
            }
        }
        Matrix v = sn.gdscaling.apply(n);
        Matrix out = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            for (int r = 0; r < K; r++) {
                double f;
                if (v.length() == 1) {
                    f = v.get(0);
                } else if (v.getNumCols() == 1) {
                    f = v.get(i, 0);
                } else {
                    f = v.get(i, r);
                }
                if (!Double.isFinite(f) || f < 0) {
                    throw new IllegalArgumentException("The global dependence handle returned a non-finite or negative scaling.");
                }
                out.set(i, r, f);
            }
        }
        return out;
    }
}

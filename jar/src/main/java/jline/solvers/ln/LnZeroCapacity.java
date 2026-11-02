/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ln;

import jline.lang.constant.CallType;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.LayeredNetworkElement;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.processes.Distribution;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

/**
 * Reference tasks trapped at a zero-capacity element. Mirrors matlab/src/solvers/LN/ln_zero_capacity.m.
 *
 * <p>A processor or a non-reference task of multiplicity 0 never serves a request. A reference task that reaches one
 * through synchronous calls with positive probability ends, in steady state, with all of its users stuck on that call
 * path (nested blocking): every throughput it drives is 0, the response times along the path are Inf, and each task,
 * entry and activity on the path holds the requests stuck below it, the dead task holding those queued at it. A
 * trapped request holds task threads only, never a processor, so the other reference tasks are solved as if the
 * trapped ones were absent.
 *
 * <p>Indices are the 0-based absolute element indices of {@link LayeredNetworkStruct}.
 */
final class LnZeroCapacity {

    /** zero-capacity processors and tasks */
    final boolean[] dead;
    /** reference tasks whose users are all trapped */
    final boolean[] trapped;
    /** elements on a blocked call path */
    final boolean[] onroute;
    /** requests each element holds in the trapped state */
    final double[] held;
    /** elements no live reference task or open arrival reaches, to drop from the layers */
    final boolean[] ignore;
    /** true when some reference task or open arrival is still served */
    boolean live = true;
    /** non-empty when the trapped state is ambiguous or does not exist */
    String reason = "";

    private final LayeredNetworkStruct lqn;
    private final int nidx;
    private final int[] state;     // 0 unvisited, 1 on the stack, 2 done
    private final boolean[] reach; // a request to this entry is trapped at a zero-capacity element
    private final int[] blockAct;  // activity a request to an entry is stuck at
    private final int[] next;      // entry it waits on there, -1 when the activity waits for its dead processor

    private LnZeroCapacity(LayeredNetworkStruct lqn) {
        this.lqn = lqn;
        this.nidx = lqn.nidx;
        this.dead = new boolean[nidx];
        this.trapped = new boolean[nidx];
        this.onroute = new boolean[nidx];
        this.held = new double[nidx];
        this.ignore = new boolean[nidx];
        this.state = new int[nidx];
        this.reach = new boolean[nidx];
        this.blockAct = new int[nidx];
        this.next = new int[nidx];
    }

    /** True when some reference task is trapped. */
    boolean anyTrapped() {
        for (boolean b : trapped) {
            if (b) {
                return true;
            }
        }
        return false;
    }

    boolean anyDead() {
        for (boolean b : dead) {
            if (b) {
                return true;
            }
        }
        return false;
    }

    static LnZeroCapacity compute(LayeredNetworkStruct lqn) {
        LnZeroCapacity zc = new LnZeroCapacity(lqn);
        zc.analyze();
        return zc;
    }

    private double mult(int idx) {
        return lqn.mult.get(0, idx);
    }

    private boolean isRef(int idx) {
        return idx < lqn.isref.length() && lqn.isref.get(0, idx) != 0;
    }

    private int parent(int idx) {
        return (int) lqn.parent.get(0, idx);
    }

    private int type(int idx) {
        return (int) lqn.type.get(0, idx);
    }

    private String name(int idx) {
        return lqn.names.get(idx);
    }

    private List<Integer> entriesOf(int t) {
        List<Integer> l = lqn.entriesof.get(t);
        return l == null ? new ArrayList<Integer>() : l;
    }

    private static String num(double v) {
        if (Double.isInfinite(v)) {
            return v > 0 ? "Inf" : "-Inf";
        }
        if (v == Math.rint(v)) {
            return String.valueOf((long) v);
        }
        return String.format("%g", v);
    }

    private void analyze() {
        int ntt = lqn.tshift + lqn.ntasks;
        boolean anyDead = false;
        for (int idx = 0; idx < ntt; idx++) {
            dead[idx] = mult(idx) == 0 && lqn.sched.get(idx) != SchedStrategy.INF && !isRef(idx);
            anyDead = anyDead || dead[idx];
        }
        if (!anyDead) {
            return;
        }

        // Entries from which a zero-capacity element is reached through synchronous calls
        java.util.Arrays.fill(next, -2);
        for (int e = lqn.eshift; e < lqn.eshift + lqn.nentries; e++) {
            entryRoute(e);
            if (!reason.isEmpty()) {
                return;
            }
        }

        // Requests that no trapped state can absorb
        for (int cidx = 0; cidx < lqn.ncalls; cidx++) {
            int tgt = (int) lqn.callpair.get(cidx, 1);
            if (lqn.calltype.get(cidx) == CallType.FWD && reach[tgt]) {
                reason = String.format("Entry %s forwards requests to %s, which reaches a zero-capacity "
                                + "element: forwarding into a blocked call path is not supported.",
                        name((int) lqn.callpair.get(cidx, 0)), name(tgt));
                return;
            }
        }
        boolean[] arv = new boolean[nidx];
        if (lqn.arrival != null) {
            for (int e = lqn.eshift; e < lqn.eshift + lqn.nentries; e++) {
                Distribution d = lqn.arrival.get(e);
                arv[e] = d != null;
                if (arv[e] && reach[e]) {
                    reason = String.format("Entry %s has an open arrival stream and reaches a zero-capacity element, "
                            + "where its requests accumulate without bound: the model has no steady state.", name(e));
                    return;
                }
            }
        }

        // Trapped reference tasks and the requests held along their call paths
        List<Integer> refs = new ArrayList<Integer>();
        for (int t = lqn.tshift; t < ntt; t++) {
            if (isRef(t)) {
                refs.add(t);
            }
        }
        double[] incoming = new double[nidx];
        int[] nroutes = new int[nidx];
        for (int t : refs) {
            List<Integer> ents = new ArrayList<Integer>();
            for (int e : entriesOf(t)) {
                if (reach[e]) {
                    ents.add(e);
                }
            }
            if (ents.isEmpty()) {
                continue;
            }
            if (ents.size() > 1) {
                reason = String.format("Reference task %s reaches a zero-capacity element from %d of its entries: "
                        + "how its users divide between the blocked paths depends on the initial state.",
                        name(t), ents.size());
                return;
            }
            trapped[t] = true;
            double h = mult(t);
            mark(t, h);
            int e = ents.get(0);
            boolean first = true;
            while (true) {
                int tt = parent(e);
                if (dead[tt]) {
                    mark(e, h); // requests queued at a task with no threads
                    mark(tt, h);
                    break;
                }
                if (!first) {
                    incoming[tt] += h;
                    nroutes[tt]++;
                    h = Math.min(h, taskCap(tt));
                    mark(tt, h);
                }
                first = false;
                mark(e, h);
                mark(blockAct[e], h);
                if (next[e] < 0) {
                    onroute[parent(tt)] = true; // its dead processor
                    break;
                }
                e = next[e];
            }
        }
        for (int tt = 0; tt < nidx; tt++) {
            if (nroutes[tt] > 1 && incoming[tt] > taskCap(tt)) {
                reason = String.format("Task %s has %s threads and is on the blocked call paths of several reference "
                                + "tasks that send it %s requests: which of them hold its threads depends on the "
                                + "initial state.", name(tt), num(mult(tt)), num(incoming[tt]));
                return;
            }
        }
        for (int idx = 0; idx < ntt; idx++) {
            if (onroute[idx] && lqn.repl.get(0, idx) > 1) {
                reason = String.format("%s is replicated and on a call path blocked at a zero-capacity element, "
                        + "which is not supported.", name(idx));
                return;
            }
        }

        // What the reference tasks that are not trapped, and the open arrivals, still reach
        List<Integer> liveStarts = new ArrayList<Integer>();
        for (int t : refs) {
            if (!trapped[t]) {
                liveStarts.add(t);
            }
        }
        for (int e = 0; e < nidx; e++) {
            if (arv[e]) {
                liveStarts.add(e);
            }
        }
        boolean[] liveSet = reachFrom(liveStarts);
        for (int cidx = 0; cidx < lqn.ncalls; cidx++) {
            int src = (int) lqn.callpair.get(cidx, 0);
            int tgt = (int) lqn.callpair.get(cidx, 1);
            if (lqn.calltype.get(cidx) == CallType.ASYNC && liveSet[src] && (reach[tgt] || dead[parent(tgt)])) {
                reason = String.format("Activity %s calls %s asynchronously, which reaches a zero-capacity element "
                        + "where its requests accumulate without bound: the model has no steady state.",
                        name(src), name(tgt));
                return;
            }
        }
        for (int idx = 0; idx < nidx; idx++) {
            if (liveSet[idx] && dead[idx]) {
                reason = String.format("%s has zero capacity and is reached by a reference task that is not trapped "
                        + "there, through a call that cannot block it.", name(idx));
                return;
            }
        }
        for (int tt = lqn.tshift; tt < ntt; tt++) {
            if (liveSet[tt] && held[tt] > 0 && !Double.isInfinite(taskCap(tt)) && !isRef(tt)) {
                reason = String.format("Task %s is reached by a reference task that is not trapped, while %s of its "
                                + "%s threads are held forever by requests blocked at a zero-capacity element.",
                        name(tt), num(held[tt]), num(mult(tt)));
                return;
            }
        }
        boolean anyLive = false;
        for (boolean b : liveSet) {
            anyLive = anyLive || b;
        }
        live = anyLive;

        // Drop from the layers the processors and tasks only the trapped part reaches
        List<Integer> trappedList = new ArrayList<Integer>();
        for (int t = 0; t < nidx; t++) {
            if (trapped[t]) {
                trappedList.add(t);
            }
        }
        boolean[] fromTrapped = reachFrom(trappedList);
        for (int idx = 0; idx < ntt; idx++) {
            ignore[idx] = (fromTrapped[idx] || dead[idx]) && !liveSet[idx];
        }
        for (int idx = lqn.eshift; idx < lqn.ashift + lqn.nacts; idx++) {
            ignore[idx] = ignore[parent(idx)];
        }
    }

    private void mark(int idx, double h) {
        onroute[idx] = true;
        held[idx] += h;
    }

    /** threads of a task, Inf at an infinite server or at a non-task */
    private double taskCap(int tt) {
        if (tt >= lqn.tshift && tt < lqn.tshift + lqn.ntasks && lqn.sched.get(tt) != SchedStrategy.INF) {
            return mult(tt);
        }
        return Double.POSITIVE_INFINITY;
    }

    /** True when a request to entry e is trapped at a zero-capacity element. */
    private boolean entryRoute(int e) {
        if (state[e] == 2) {
            return reach[e];
        }
        if (state[e] == 1 || !reason.isEmpty()) {
            return false; // a call cycle cannot reach anything new
        }
        state[e] = 1;
        boolean r = false;
        int tk = parent(e);
        if (dead[tk]) {
            r = true;
        } else {
            List<Integer> starts = actsAfter(e);
            List<Integer> acts = actClosure(starts, new ArrayList<Integer>());
            if (dead[parent(tk)]) {
                // the first activity never gets the processor
                if (starts.size() != 1) {
                    reason = String.format("Entry %s starts %d activities on zero-capacity processor %s: "
                            + "how its requests divide between them depends on the initial state.",
                            name(e), starts.size(), name(parent(tk)));
                } else {
                    r = true;
                    blockAct[e] = starts.get(0);
                    next[e] = -1;
                }
            } else {
                List<Integer> cand = new ArrayList<Integer>();
                List<List<Integer>> candCall = new ArrayList<List<Integer>>();
                for (int a : acts) {
                    List<Integer> dc = new ArrayList<Integer>();
                    List<Integer> calls = lqn.callsof.get(a);
                    if (calls != null) {
                        for (int ci : calls) {
                            if (lqn.calltype.get(ci) == CallType.SYNC
                                    && lqn.callproc_mean.getOrDefault(ci, 0.0) > 0
                                    && entryRoute((int) lqn.callpair.get(ci, 1))) {
                                dc.add(ci);
                            }
                        }
                    }
                    if (!dc.isEmpty()) {
                        cand.add(a);
                        candCall.add(dc);
                    }
                }
                // an activity behind another blocked one on every path is never reached
                List<Integer> keep = new ArrayList<Integer>();
                List<List<Integer>> keepCall = new ArrayList<List<Integer>>();
                for (int k = 0; k < cand.size(); k++) {
                    List<Integer> others = new ArrayList<Integer>(cand);
                    others.remove(k);
                    if (actClosure(starts, others).contains(cand.get(k))) {
                        keep.add(cand.get(k));
                        keepCall.add(candCall.get(k));
                    }
                }
                if (keep.size() > 1 || (keep.size() == 1 && keepCall.get(0).size() > 1)) {
                    reason = String.format("Entry %s reaches a zero-capacity element along more than one call "
                            + "path: how its requests divide between them depends on the initial state.", name(e));
                } else if (keep.size() == 1) {
                    r = true;
                    blockAct[e] = keep.get(0);
                    next[e] = (int) lqn.callpair.get(keepCall.get(0).get(0), 1);
                }
            }
        }
        reach[e] = r;
        state[e] = 2;
        return r;
    }

    /** activities that directly follow entry or activity i in its own task */
    private List<Integer> actsAfter(int i) {
        List<Integer> s = new ArrayList<Integer>();
        for (int j = 0; j < nidx; j++) {
            if (lqn.graph.get(i, j) > 0 && type(j) == LayeredNetworkElement.ACTIVITY && parent(j) == parent(i)) {
                s.add(j);
            }
        }
        return s;
    }

    /** activities reached from starts without passing through blocked */
    private List<Integer> actClosure(List<Integer> starts, List<Integer> blocked) {
        Set<Integer> seen = new LinkedHashSet<Integer>();
        ArrayDeque<Integer> stack = new ArrayDeque<Integer>();
        for (int a : starts) {
            if (!blocked.contains(a)) {
                stack.push(a);
            }
        }
        while (!stack.isEmpty()) {
            int a = stack.pop();
            if (!seen.add(a)) {
                continue;
            }
            for (int b : actsAfter(a)) {
                if (!seen.contains(b) && !blocked.contains(b)) {
                    stack.push(b);
                }
            }
        }
        return new ArrayList<Integer>(seen);
    }

    /** elements a request from the tasks or entries in starts can visit */
    private boolean[] reachFrom(List<Integer> starts) {
        boolean[] seen = new boolean[nidx];
        ArrayDeque<Integer> stack = new ArrayDeque<Integer>(starts);
        while (!stack.isEmpty()) {
            int i = stack.pop();
            if (i < 0 || seen[i]) {
                continue;
            }
            seen[i] = true;
            switch (type(i)) {
                case LayeredNetworkElement.TASK:
                    stack.push(parent(i));
                    if (isRef(i)) {
                        for (int e : entriesOf(i)) {
                            stack.push(e);
                        }
                    }
                    break;
                case LayeredNetworkElement.ENTRY:
                case LayeredNetworkElement.ACTIVITY:
                    stack.push(parent(i));
                    for (int j = 0; j < nidx; j++) {
                        if (lqn.graph.get(i, j) > 0) {
                            stack.push(j);
                        }
                    }
                    break;
                default:
                    break;
            }
        }
        return seen;
    }
}

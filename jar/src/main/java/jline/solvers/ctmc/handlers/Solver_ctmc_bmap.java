package jline.solvers.ctmc.handlers;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.io.Ret;
import jline.lang.Event;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.Sync;
import jline.lang.constant.EventType;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.lang.state.State;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Batch emissions of a Source whose class arrives by a BMAP, for the CTMC
 * generator (Python {@code _bmap_source_groups} / {@code _batch_arrival_arcs}
 * and {@code api/state/batch_source.py}).
 *
 * <p>A BMAP stream is {@code {D0, D1, D_1, ..., D_B}} ({@code sn.proc} layout,
 * with {@code D1 = sum_b D_b}): from modulating phase {@code k} the Source emits
 * a batch of {@code b} jobs and moves to phase {@code j} at rate
 * {@code D_b(k,j)}. The ordinary Source departure of the state machinery reads
 * the aggregate {@code D1} and so emits one job per epoch, so the departure
 * actions of a BMAP class are left out of the per-action loop of
 * {@link Solver_ctmc} and expanded here: each emission is split over the
 * multinomial allocations of its {@code b} jobs to the Source's routing
 * destinations (each job routed independently), and the arrivals are applied
 * one after another. A job its destination refuses is lost, while the emission
 * and its phase move still happen, as for a single arrival lost at a full
 * station. Arcs are grouped by (class, batch size, accepted and lost counts per
 * destination), so the departure and arrival rates count jobs, not epochs.
 */
public final class Solver_ctmc_bmap {

    private Solver_ctmc_bmap() {
    }

    /** The arcs of one batch outcome. */
    public static final class Group {
        /** Rate matrix over the enumerated states. */
        public final Matrix arcs;
        /** The Source departure record of the class. */
        public final Event active;
        /** Stateful index of the Source. */
        public final int isfSrc;
        /** The BMAP class. */
        public final int classSrc;
        /** Batch size. */
        public final int b;
        /** Accepted arrivals, as {stateful destination, class, count}. */
        public final List<int[]> accepted;
        /**
         * One passive record per job: the destination's sync passive when the job
         * was accepted, a parked {@link RegionArrival} when it was lost.
         */
        public final List<Object> passives;

        Group(Matrix arcs, Event active, int isfSrc, int classSrc, int b, List<int[]> accepted, List<Object> passives) {
            this.arcs = arcs;
            this.active = active;
            this.isfSrc = isfSrc;
            this.classSrc = classSrc;
            this.b = b;
            this.accepted = accepted;
            this.passives = passives;
        }
    }

    /** True when station {@code ist} is a Source whose class {@code r} arrives by a BMAP. */
    static boolean isBmapSourceClass(NetworkStruct sn, int ist, int r) {
        if (ist < 0 || sn.procid == null || ist >= sn.stations.size() || r >= sn.jobclasses.size()) {
            return false;
        }
        Station st = sn.stations.get(ist);
        if (sn.nodetype.get((int) sn.stationToNode.get(ist)) != NodeType.Source) {
            return false;
        }
        Map<JobClass, ProcessType> row = sn.procid.get(st);
        return row != null && row.get(sn.jobclasses.get(r)) == ProcessType.BMAP;
    }

    /** True when some Source class of {@code sn} arrives by a BMAP. */
    public static boolean hasBmapSource(NetworkStruct sn) {
        if (sn.procid == null || sn.stations == null) {
            return false;
        }
        for (int ist = 0; ist < sn.stations.size(); ist++) {
            for (int r = 0; r < sn.nclasses; r++) {
                if (isBmapSourceClass(sn, ist, r)) return true;
            }
        }
        return false;
    }

    /**
     * {@code {[source node, class] -> [action, ...]}} of the BMAP Source
     * classes; each listed action pairs the class's Source departure with one
     * routing destination. State-dependent routing out of such a Source is
     * refused: its weights are drawn per departure from the pre-event state,
     * which a batch of several jobs leaving at once does not define.
     */
    public static Map<List<Integer>, List<Integer>> sourceGroups(NetworkStruct sn, Map<Integer, Sync> sync) {
        Map<List<Integer>, List<Integer>> groups = new LinkedHashMap<List<Integer>, List<Integer>>();
        for (int a = 0; a < sync.size(); a++) {
            Sync act = sync.get(a);
            Event active = act.active.get(0);
            int nodeA = active.getNode();
            if (active.getEvent() != EventType.DEP || sn.isstation.get(nodeA, 0) != 1.0) {
                continue;
            }
            int r = active.getJobClass();
            if (!isBmapSourceClass(sn, (int) sn.nodeToStation.get(nodeA), r)) {
                continue;
            }
            Event passive = act.passive.get(0);
            if (passive.getNode() >= sn.nnodes) {
                continue;
            }
            if (sn.isstatedep.get(nodeA, 2) != 0.0 && passive.getProbFun() != null) {
                throw new LineUnsupportedException(ErrorId.unsupported("Routing"),
                        "SolverCTMC cannot route the BMAP arrivals of class " + sn.classnames.get(r)
                                + " by a state-dependent rule at " + sn.nodenames.get(nodeA)
                                + ": a batch leaves at once, so a per-departure rule does not define where its "
                                + "jobs go. Use PROB or RAND routing.");
            }
            List<Integer> key = Arrays.asList(nodeA, r);
            List<Integer> acts = groups.get(key);
            if (acts == null) {
                acts = new ArrayList<Integer>();
                groups.put(key, acts);
            }
            acts.add(a);
        }
        return groups;
    }

    /** Hashable int row. */
    private static final class RowKey {
        final int[] v;
        final int h;

        RowKey(int[] v) {
            this.v = v;
            this.h = Arrays.hashCode(v);
        }

        @Override
        public boolean equals(Object o) {
            return o instanceof RowKey && Arrays.equals(v, ((RowKey) o).v);
        }

        @Override
        public int hashCode() {
            return h;
        }
    }

    /** One way the jobs of a batch land: successor state, probability, per-destination outcome, tags. */
    private static final class Landing {
        final int[] state;
        final double w;
        final int[] acc;
        final int[] lost;
        /** (destination node, event result, successor row) of each accepted arrival. */
        final List<Object[]> tags;

        Landing(int[] state, double w, int[] acc, int[] lost, List<Object[]> tags) {
            this.state = state;
            this.w = w;
            this.acc = acc;
            this.lost = lost;
            this.tags = tags;
        }
    }

    /**
     * Arcs of the BMAP Source emissions, grouped by outcome; the START/PREEMPT
     * tags of each accepted arrival go to {@code startFilt}/{@code preemptFilt}.
     */
    public static List<Group> arcs(NetworkStruct sn, Map<Integer, Sync> sync, Map<List<Integer>, List<Integer>> bmapGroups,
                                   Matrix stateSpaceHashed, Matrix[][] startFilt, Matrix[][] preemptFilt) {
        int nStates = stateSpaceHashed.getNumRows();
        int width = stateSpaceHashed.getNumCols();
        Map<RowKey, Integer> globalHash = new HashMap<RowKey, Integer>();
        int[][] hashed = new int[nStates][width];
        for (int s = 0; s < nStates; s++) {
            for (int j = 0; j < width; j++) hashed[s][j] = (int) stateSpaceHashed.get(s, j);
            globalHash.put(new RowKey(hashed[s]), s);
        }
        Map<String, Group> groups = new LinkedHashMap<String, Group>();
        for (Map.Entry<List<Integer>, List<Integer>> entry : bmapGroups.entrySet()) {
            int nodeSrc = entry.getKey().get(0);
            int r = entry.getKey().get(1);
            List<Integer> acts = entry.getValue();
            int isfSrc = (int) sn.nodeToStateful.get(nodeSrc);
            Matrix srcSpace = sn.space.get(sn.stateful.get(isfSrc));
            int ndest = acts.size();
            double[] probs = new double[ndest];
            int[][] dests = new int[ndest][3];
            for (int i = 0; i < ndest; i++) {
                Event p = sync.get(acts.get(i)).passive.get(0);
                double pr = p.getProb();
                probs[i] = Double.isNaN(pr) ? 1.0 : pr;
                int nodeP = p.getNode();
                dests[i][0] = nodeP;
                dests[i][1] = sn.isstateful.get(nodeP, 0) == 1.0 ? (int) sn.nodeToStateful.get(nodeP) : -1;
                dests[i][2] = p.getJobClass();
            }
            for (int s = 0; s < nStates; s++) {
                jline.util.LineTimeout.checkpoint("CTMC generator construction");
                int[] state = hashed[s];
                Matrix srcRow = srcSpace.getRow(state[isfSrc]);
                for (Object[] dep : sourceBatchDepartures(sn, nodeSrc, srcRow, r)) {
                    int srcIdx = Matrix.matchrow(srcSpace, (Matrix) dep[0]);
                    if (srcIdx < 0) {
                        continue;
                    }
                    double rate = (Double) dep[1];
                    int b = (Integer) dep[2];
                    for (Object[] alloc : multinomialAllocations(b, probs)) {
                        int[] counts = (int[]) alloc[0];
                        double pmult = (Double) alloc[1];
                        List<Integer> jobs = new ArrayList<Integer>();
                        for (int i = 0; i < counts.length; i++) for (int c = 0; c < counts[i]; c++) jobs.add(i);
                        int[] base = state.clone();
                        base[isfSrc] = srcIdx;
                        List<Landing> landings = new ArrayList<Landing>();
                        applyBatch(sn, jobs, 0, dests, base, 1.0, new int[ndest], new int[ndest],
                                new ArrayList<Object[]>(), landings);
                        for (Landing l : landings) {
                            Integer ns = globalHash.get(new RowKey(l.state));
                            if (ns == null) {
                                continue;
                            }
                            double eff = rate * pmult * l.w;
                            StringBuilder gk = new StringBuilder().append(nodeSrc).append('|').append(r).append('|').append(b);
                            for (int i = 0; i < ndest; i++) gk.append('|').append(l.acc[i]).append(',').append(l.lost[i]);
                            String key = gk.toString();
                            Group g = groups.get(key);
                            if (g == null) {
                                g = newGroup(sn, sync, acts, dests, isfSrc, r, b, l.acc, l.lost, nStates);
                                groups.put(key, g);
                            }
                            g.arcs.set(s, ns, g.arcs.get(s, ns) + eff);
                            for (Object[] tag : l.tags) {
                                Solver_ctmc.addAuxFilt(startFilt, preemptFilt, sn, (Integer) tag[0], s, ns, eff,
                                        (Ret.EventResult) tag[1], (Integer) tag[2]);
                            }
                        }
                    }
                }
            }
        }
        return new ArrayList<Group>(groups.values());
    }

    /**
     * Successor rows of a BMAP Source emission, one per (batch size, entry
     * phase): {@code [new row, rate D_b(k,j), b]}, with {@code k} the current
     * phase of the class. The Source row is {@code [buf | srv | var]}, as
     * {@code State.afterEvent} splits it at an EXT station, with the class's
     * modulating phase held as one token in its block of {@code srv}.
     */
    static List<Object[]> sourceBatchDepartures(NetworkStruct sn, int ind, Matrix row, int r) {
        List<Object[]> out = new ArrayList<Object[]>();
        int ist = (int) sn.nodeToStation.get(ind);
        int R = sn.nclasses;
        Matrix K = Matrix.extractRows(sn.phasessz, ist, ist + 1, null);
        Matrix Ks = Matrix.extractRows(sn.phaseshift, ist, ist + 1, null);
        int sumK = (int) K.elementSum();
        int vrt = 0;
        for (int rr = 0; rr < R; rr++) {
            vrt += (int) sn.nvars.get(ind, R + rr);
        }
        int srvStart = row.getNumCols() - sumK - vrt;
        MatrixCell D = sn.proc.get(sn.stations.get(ist)).get(sn.jobclasses.get(r));
        int nph = (int) K.get(r);
        int shift = (int) Ks.get(r);
        for (int k = 0; k < nph; k++) {
            int col = srvStart + shift + k;
            if (row.get(0, col) <= 0) {
                continue;
            }
            for (int bi = 2; bi < D.size(); bi++) {
                Matrix Db = D.get(bi);
                for (int j = 0; j < nph; j++) {
                    double rate = Db.get(k, j);
                    if (rate <= 0) {
                        continue;
                    }
                    Matrix nrow = row.copy();
                    nrow.set(0, col, nrow.get(0, col) - 1);
                    nrow.set(0, srvStart + shift + j, nrow.get(0, srvStart + shift + j) + 1);
                    out.add(new Object[]{nrow, rate, bi - 1});
                }
            }
        }
        return out;
    }

    /**
     * Allocations of {@code b} independent jobs over destinations with
     * {@code probs}: {@code [counts, multinomial probability]} for every count
     * vector summing to {@code b} with positive probability.
     */
    static List<Object[]> multinomialAllocations(int b, double[] probs) {
        List<Object[]> out = new ArrayList<Object[]>();
        int n = probs.length;
        if (n == 0) {
            return out;
        }
        List<int[]> all = new ArrayList<int[]>();
        allocate(0, b, new int[n], all);
        for (int[] counts : all) {
            double p = factorial(b);
            for (int i = 0; i < n; i++) {
                p *= Math.pow(probs[i], counts[i]) / factorial(counts[i]);
            }
            if (p > 0) {
                out.add(new Object[]{counts, p});
            }
        }
        return out;
    }

    private static void allocate(int i, int left, int[] cur, List<int[]> out) {
        if (i == cur.length - 1) {
            int[] c = cur.clone();
            c[i] = left;
            out.add(c);
            return;
        }
        for (int c = left; c >= 0; c--) {
            cur[i] = c;
            allocate(i + 1, left - c, cur, out);
        }
        cur[i] = 0;
    }

    private static double factorial(int n) {
        double f = 1.0;
        for (int i = 2; i <= n; i++) f *= i;
        return f;
    }

    /** Land a batch's jobs one at a time (Python {@code _apply_batch}). */
    private static void applyBatch(NetworkStruct sn, List<Integer> jobs, int i, int[][] dests, int[] st, double w,
                                   int[] acc, int[] lost, List<Object[]> tags, List<Landing> out) {
        if (i == jobs.size()) {
            out.add(new Landing(st, w, acc, lost, tags));
            return;
        }
        int d = jobs.get(i);
        int nodeP = dests[d][0];
        int isfP = dests[d][1];
        int classP = dests[d][2];
        Ret.EventResult res = isfP < 0 ? null
                : State.afterEventHashed(sn, nodeP, (double) st[isfP], EventType.ARV, classP);
        List<Integer> nxt = new ArrayList<Integer>();
        if (res != null && res.outspace != null) {
            for (int ip = 0; ip < res.outspace.getNumElements(); ip++) {
                if (res.outspace.get(ip) >= 0) nxt.add(ip);
            }
        }
        if (nxt.isEmpty()) {
            int[] lost2 = lost.clone();
            lost2[d] += 1;
            applyBatch(sn, jobs, i + 1, dests, st, w, acc, lost2, tags, out);
            return;
        }
        Matrix outprob = res.outprob;
        for (int ip : nxt) {
            double p = outprob != null && ip < outprob.getNumElements() ? outprob.get(ip) : 1.0;
            if (p <= 0) {
                continue;
            }
            int[] st2 = st.clone();
            st2[isfP] = (int) res.outspace.get(ip);
            int[] acc2 = acc.clone();
            acc2[d] += 1;
            List<Object[]> tags2 = new ArrayList<Object[]>(tags);
            tags2.add(new Object[]{nodeP, res, ip});
            applyBatch(sn, jobs, i + 1, dests, st2, w * p, acc2, lost, tags2, out);
        }
    }

    private static Group newGroup(NetworkStruct sn, Map<Integer, Sync> sync, List<Integer> acts, int[][] dests,
                                  int isfSrc, int r, int b, int[] acc, int[] lost, int nStates) {
        List<int[]> accepted = new ArrayList<int[]>();
        List<Object> passives = new ArrayList<Object>();
        for (int i = 0; i < acts.size(); i++) {
            Event p = sync.get(acts.get(i)).passive.get(0);
            if (acc[i] > 0) {
                boolean merged = false;
                for (int[] e : accepted) {
                    if (e[0] == dests[i][1] && e[1] == dests[i][2]) {
                        e[2] += acc[i];
                        merged = true;
                        break;
                    }
                }
                if (!merged) accepted.add(new int[]{dests[i][1], dests[i][2], acc[i]});
            }
            for (int c = 0; c < acc[i]; c++) passives.add(p);
            for (int c = 0; c < lost[i]; c++) {
                passives.add(new RegionArrival(dests[i][0], dests[i][2], true, false, p.getProb()));
            }
        }
        return new Group(new Matrix(nStates, nStates), sync.get(acts.get(0)).active.get(0), isfSrc, r, b,
                accepted, passives);
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.state;

import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * The true-BAS held-job block of a blocking station's local state (BUG-110).
 *
 * <p>A station that blocks after service holds a completed job at its server until the
 * job's destination has room. The trailing block of the local row (nvars column 2R)
 * holds one counter per TARGET CODE {@code code(r, jst, s) = 1 + r + R*(s + R*jst)}
 * (0-based r, jst, s): how many completed class-r jobs the station holds for station
 * jst, where they will enter as class s. A multi-server station (a Delay, a multiserver
 * queue) can hold several jobs at once, one per server that completed towards a full
 * destination, each released only into its own target and as its own class.
 *
 * <p>Before BUG-110 a single {0,1} column recorded only THAT a job was held: the
 * second completion towards a full destination was re-served instead of held, a held
 * job was released into whichever destination freed first and as any class, and the
 * chain split into many closed communicating classes.
 *
 * <p>Same encoding and rules as Python native {@code ctmc_ssg.bas_*}. The code set is
 * derived from {@code sn} alone (see {@link #codes(NetworkStruct, int)}).
 */
public final class BasBlock {

    /** LINE's immediate rate, used for every vanishing move, here a held job's transfer. */
    public static final double TRANSFER_RATE = 1.0e7;

    private BasBlock() {
    }

    /** A departure arc: the rate factor, the held block after it (null = unchanged), and
     *  whether it is the transfer of a held job. */
    public static final class DepArc {
        public final double factor;
        public final int[] heldAfter;
        public final boolean transfer;

        DepArc(double factor, int[] heldAfter, boolean transfer) {
            this.factor = factor;
            this.heldAfter = heldAfter;
            this.transfer = transfer;
        }
    }

    /** A become-blocked arc: the rate factor and the local row after the job is held. */
    public static final class BlockArc {
        public final double factor;
        public final Matrix row;

        BlockArc(double factor, Matrix row) {
            this.factor = factor;
            this.row = row;
        }
    }

    public static int code(NetworkStruct sn, int r, int jst, int s) {
        int R = sn.nclasses;
        return 1 + r + R * (s + R * jst);
    }

    /** Inverse of {@link #code}: {r, jst, s}, all 0-based. */
    public static int[] decode(NetworkStruct sn, int code) {
        int R = sn.nclasses;
        int c = code - 1;
        int r = c % R;
        c /= R;
        int s = c % R;
        return new int[]{r, c / R, s};
    }

    /** True when node ind is a true-BAS blocking station of sn. */
    public static boolean isBlocking(NetworkStruct sn, int ind) {
        return sn.isbasblocking != null && ind >= 0 && ind < sn.isbasblocking.length()
                && sn.isbasblocking.get(ind) == 1;
    }

    /**
     * Sorted target codes of the true-BAS blocking station at node ind, read from sn.
     *
     * @see #codes(NetworkStruct, int, Matrix, Matrix)
     */
    public static int[] codes(NetworkStruct sn, int ind) {
        return codes(sn, ind, sn.isbasblocking, sn.isbasdestination);
    }

    /**
     * Sorted target codes of node ind: one per (held class r, destination station jst,
     * arriving class s) such that the routing sends class r at ind to class s at jst with
     * positive probability and jst is a BAS destination for class s. A destination that
     * can hold the whole closed population never refuses and is left out.
     *
     * <p>The destination mask is {@code sn.isbasdestination}, the union over blocking
     * stations, rather than a per-station mask, because a per-station declaration does
     * not survive into sn ({@code sn.droprule} is normalized at infinite-capacity
     * stations). Where several blocking stations declare differently this can list a
     * code a per-station mask would not; such a counter is simply never incremented.
     *
     * @param isbasblocking    (nnodes x 1) blocking flags
     * @param isbasdestination (nstations x nclasses) destination mask
     */
    public static int[] codes(NetworkStruct sn, int ind, Matrix isbasblocking, Matrix isbasdestination) {
        if (isbasblocking == null || ind >= isbasblocking.length() || isbasblocking.get(ind) != 1
                || isbasdestination == null || sn.rt == null || sn.rt.isEmpty()) {
            return new int[0];
        }
        int R = sn.nclasses;
        int isf = (int) sn.nodeToStateful.get(ind);
        double total = 0;
        boolean finite = true;
        for (int r = 0; r < sn.njobs.length(); r++) {
            double v = sn.njobs.get(r);
            if (Double.isInfinite(v) || Double.isNaN(v)) {
                finite = false;
            } else {
                total += v;
            }
        }
        List<Integer> out = new ArrayList<Integer>();
        for (int jst = 0; jst < sn.nstations; jst++) {
            int jnd = (int) sn.stationToNode.get(jst);
            int jsf = (int) sn.nodeToStateful.get(jnd);
            if (jsf < 0) {
                continue;
            }
            if (finite && sn.cap != null && jst < sn.cap.length() && sn.cap.get(jst) >= total) {
                continue;
            }
            for (int s = 0; s < R; s++) {
                if (jst >= isbasdestination.getNumRows() || isbasdestination.get(jst, s) != 1) {
                    continue;
                }
                for (int r = 0; r < R; r++) {
                    int i = isf * R + r;
                    int j = jsf * R + s;
                    if (i < sn.rt.getNumRows() && j < sn.rt.getNumCols() && sn.rt.get(i, j) > 0) {
                        int c = code(sn, r, jst, s);
                        if (!out.contains(c)) {
                            out.add(c);
                        }
                    }
                }
            }
        }
        int[] res = new int[out.size()];
        for (int k = 0; k < res.length; k++) {
            res[k] = out.get(k);
        }
        java.util.Arrays.sort(res);
        return res;
    }

    /** Width of the block: one counter per code, at least one column. */
    public static int ncols(int[] codes) {
        return Math.max(1, codes.length);
    }

    public static int indexOf(int[] codes, int code) {
        for (int k = 0; k < codes.length; k++) {
            if (codes[k] == code) {
                return k;
            }
        }
        return -1;
    }

    /** True when station ist serves one job at a time (not INF, at most one server). */
    public static boolean singleServer(NetworkStruct sn, int ist) {
        if (sn.sched != null && sn.sched.get(sn.stations.get(ist)) == SchedStrategy.INF) {
            return false;
        }
        return sn.nservers.get(ist) <= 1;
    }

    /** Held counts per code, read from the trailing block of a local row. */
    public static int[] held(int[] codes, Matrix row) {
        int nc = ncols(codes);
        int w = row.length();
        int[] h = new int[nc];
        for (int k = 0; k < nc; k++) {
            h[k] = (int) Math.rint(row.get(w - nc + k));
        }
        return h;
    }

    public static boolean anyHeld(int[] h) {
        for (int v : h) {
            if (v > 0) {
                return true;
            }
        }
        return false;
    }

    /** Copy of a local row (1 x w) with its trailing block set to h. */
    public static Matrix withHeld(Matrix row, int[] codes, int[] h) {
        int nc = ncols(codes);
        int w = row.length();
        Matrix out = new Matrix(1, w);
        for (int j = 0; j < w; j++) {
            out.set(0, j, row.get(j));
        }
        for (int k = 0; k < nc; k++) {
            out.set(0, w - nc + k, k < h.length ? h[k] : 0);
        }
        return out;
    }

    /** {sir, held} per class: jobs in service, and jobs held among them. */
    private static double[][] sirHeld(NetworkStruct sn, int ind, int[] codes, Matrix row, int[] h) {
        int R = sn.nclasses;
        State.StateMarginalStatistics ms = ToMarginal.toMarginal(sn, ind, row, null, null, null, null, null);
        double[] sir = new double[R];
        for (int r = 0; r < R; r++) {
            sir[r] = ms.sir.get(0, r);
        }
        double[] hc = new double[R];
        for (int k = 0; k < codes.length; k++) {
            hc[decode(sn, codes[k])[0]] += h[k];
        }
        return new double[][]{sir, hc};
    }

    private static int stationOf(NetworkStruct sn, int node) {
        if (node < 0 || node >= sn.nnodes) {
            return -1;
        }
        return (int) sn.nodeToStation.get(node);
    }

    /**
     * The departure arcs of class_a at blocking station ind_a towards class_p at node_p,
     * from the pre-event local row. With nothing held: one ordinary arc. Otherwise the
     * transfer of a held job for exactly this target (rate TRANSFER_RATE, no routing
     * probability, block minus one) and, unless the station is single-server, the
     * completion of a job still in service at factor free/in-service of its class.
     */
    public static List<DepArc> depArcs(NetworkStruct sn, int indA, int[] codes, Matrix row,
                                       int classA, int nodeP, int classP) {
        List<DepArc> arcs = new ArrayList<DepArc>();
        int[] h = held(codes, row);
        if (!anyHeld(h)) {
            arcs.add(new DepArc(1.0, null, false));
            return arcs;
        }
        int jstP = stationOf(sn, nodeP);
        int k = jstP >= 0 ? indexOf(codes, code(sn, classA, jstP, classP)) : -1;
        if (k >= 0 && h[k] > 0) {
            int[] h2 = h.clone();
            h2[k] -= 1;
            arcs.add(new DepArc(1.0, h2, true));
        }
        int ist = (int) sn.nodeToStation.get(indA);
        if (!singleServer(sn, ist)) {
            double[][] sh = sirHeld(sn, indA, codes, row, h);
            double nr = sh[0][classA];
            double free = nr - sh[1][classA];
            if (nr > 0 && free > 0) {
                arcs.add(new DepArc(free / nr, null, false));
            }
        }
        return arcs;
    }

    /**
     * Become-blocked arc for a completion of class_a refused by class_p at node_p, or null:
     * the factor free/in-service of class_a and the row with one more job held for that
     * target. A single-server station already holding a job has no server left.
     */
    public static BlockArc blockArc(NetworkStruct sn, int indA, int[] codes, Matrix row,
                                    int classA, int nodeP, int classP) {
        int jstP = stationOf(sn, nodeP);
        if (jstP < 0) {
            return null;
        }
        int k = indexOf(codes, code(sn, classA, jstP, classP));
        if (k < 0) {
            return null;
        }
        int[] h = held(codes, row);
        int ist = (int) sn.nodeToStation.get(indA);
        if (singleServer(sn, ist) && anyHeld(h)) {
            return null;
        }
        double[][] sh = sirHeld(sn, indA, codes, row, h);
        double nr = sh[0][classA];
        double free = nr - sh[1][classA];
        if (nr <= 0 || free <= 0) {
            return null;
        }
        int[] h2 = h.clone();
        h2[k] += 1;
        return new BlockArc(free / nr, withHeld(row, codes, h2));
    }

    /**
     * Appends the held block to every row of a station's local space: each row is
     * widened by ncols zero columns and repeated once per admissible held vector (per
     * class at most its jobs in service across its codes, a single-server station at
     * most one job in total). Called while nvars(ind, 2R) already holds the width.
     */
    public static Matrix appendHeld(NetworkStruct sn, int ind, Matrix space) {
        int[] codes = codes(sn, ind);
        int nc = ncols(codes);
        int R = sn.nclasses;
        int ist = (int) sn.nodeToStation.get(ind);
        boolean single = singleServer(sn, ist);
        int w = space.getNumCols();
        List<double[]> rows = new ArrayList<double[]>();
        for (int i = 0; i < space.getNumRows(); i++) {
            Matrix ext = new Matrix(1, w + nc);
            for (int j = 0; j < w; j++) {
                ext.set(0, j, space.get(i, j));
            }
            int[] cap = new int[R];
            if (codes.length > 0) {
                State.StateMarginalStatistics ms = ToMarginal.toMarginal(sn, ind, ext, null, null, null, null, null);
                for (int r = 0; r < R; r++) {
                    cap[r] = (int) Math.rint(ms.sir.get(0, r));
                }
            }
            for (int[] h : heldCombos(sn, codes, cap, single)) {
                double[] out = new double[w + nc];
                for (int j = 0; j < w; j++) {
                    out[j] = space.get(i, j);
                }
                for (int k = 0; k < nc; k++) {
                    out[w + k] = h[k];
                }
                rows.add(out);
            }
        }
        Matrix res = new Matrix(rows.size(), w + nc);
        for (int i = 0; i < rows.size(); i++) {
            for (int j = 0; j < w + nc; j++) {
                res.set(i, j, rows.get(i)[j]);
            }
        }
        return res;
    }

    /** Every held vector a row with in-service counts cap may carry, lexicographic. */
    static List<int[]> heldCombos(NetworkStruct sn, int[] codes, int[] cap, boolean single) {
        int R = sn.nclasses;
        int nc = ncols(codes);
        List<List<Integer>> byClass = new ArrayList<List<Integer>>();
        for (int r = 0; r < R; r++) {
            byClass.add(new ArrayList<Integer>());
        }
        for (int k = 0; k < codes.length; k++) {
            byClass.get(decode(sn, codes[k])[0]).add(k);
        }
        List<int[]> out = new ArrayList<int[]>();
        rec(0, new int[nc], byClass, cap, single, out);
        return out;
    }

    private static void rec(int r, int[] h, List<List<Integer>> byClass, int[] cap, boolean single,
                            List<int[]> out) {
        int R = byClass.size();
        if (r == R) {
            int sum = 0;
            for (int v : h) {
                sum += v;
            }
            if (!single || sum <= 1) {
                out.add(h.clone());
            }
            return;
        }
        List<Integer> ks = byClass.get(r);
        int c = r < cap.length ? cap[r] : 0;
        if (ks.isEmpty() || c <= 0) {
            rec(r + 1, h, byClass, cap, single, out);
            return;
        }
        List<int[]> splits = new ArrayList<int[]>();
        compositions(ks.size(), c, new int[ks.size()], 0, splits);
        for (int[] split : splits) {
            for (int q = 0; q < ks.size(); q++) {
                h[ks.get(q)] = split[q];
            }
            rec(r + 1, h, byClass, cap, single, out);
            for (int q = 0; q < ks.size(); q++) {
                h[ks.get(q)] = 0;
            }
        }
    }

    /** All n-tuples of nonnegative ints with sum at most cap, lexicographic. */
    private static void compositions(int n, int cap, int[] cur, int pos, List<int[]> out) {
        if (pos == n) {
            out.add(cur.clone());
            return;
        }
        for (int v = 0; v <= cap; v++) {
            cur[pos] = v;
            compositions(n, cap - v, cur, pos + 1, out);
        }
        cur[pos] = 0;
    }
}

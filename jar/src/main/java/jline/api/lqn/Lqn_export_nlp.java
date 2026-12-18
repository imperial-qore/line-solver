/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.lqn;

import jline.lang.constant.CallType;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.processes.Distribution;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

/**
 * A layered queueing network as ONE nonlinear program: linear constraints over
 * the flows, the service-time composition and the closures, plus a sum-of-squares
 * objective over the QD-AMVA congestion and Little laws, zero at the fixed point.
 *
 * <p>Twin of python's {@code line_solver.api.lqn.lqn_export_nlp}. Python EMITS the
 * program as a standalone script; that part is python-only by design, and this
 * class builds the SAME PROGRAM in memory instead: the same variable layout
 * (Xe, Xa, Xc, W, S, R, Q, Qt, BC, BR, GH, GT, SA, in that order), the same rows of
 * AEQ and AUB in the same order, the same residuals in the same order, and the
 * same refusals, so the solution vector is comparable component by component.
 * The laws, the counting argument and the AND-fork closure are documented in the
 * python module docstring and in {@code _kb/03-api-layer.md}.</p>
 *
 * <p>The rate functions are differentiated by COMPLEX STEP over
 * {@link LqnNlpComplex}, as python differentiates them, and a declared
 * queue-dependent multiplier is an expression in {@code n} of the shared grammar
 * of {@link LqnLld}.</p>
 *
 * <p>ONE DOCUMENTED DIVERGENCE: when the Newton ladder finds no root, python falls
 * back to scipy's {@code trust-constr}; this port, like the MATLAB and C++ ones,
 * falls back to a projected Levenberg-Marquardt descent on the same merit
 * ({@link Program#lmFallback}), then polishes. No model the ladder solves
 * reaches either.</p>
 */
public final class Lqn_export_nlp {

    private Lqn_export_nlp() {
    }

    /** PRE_AND marks the JOINED PREDECESSORS of a join. */
    static final int PRE_AND = 2;
    /** POST_AND marks the BRANCH HEADS of a fork. */
    static final int POST_AND = 12;

    /** What {@code fork} accepts. */
    public static final String[] FORK_MODES = {"refuse", "exp"};

    static final double INF = Double.POSITIVE_INFINITY;

    // ------------------------------------------------------------------
    // public entry points
    // ------------------------------------------------------------------

    /** The program of a model with no declared rate multiplier, alpha 20, forks refused. */
    public static Program build(LayeredNetworkStruct lqn) {
        return build(lqn, null, 20.0, "refuse");
    }

    /** The program of a model with no declared rate multiplier, alpha 20, forks refused. */
    public static Program build(LayeredNetwork model) {
        return build(model.getStruct(), null, 20.0, "refuse");
    }

    /** As {@link #build(LayeredNetworkStruct, Map, double, String)}, from the model. */
    public static Program build(LayeredNetwork model, Map<String, ?> lld, double alpha, String fork) {
        return build(model.getStruct(), lld, alpha, fork);
    }

    /**
     * Build the nonlinear program of a layered model.
     *
     * @param lqn   the layered struct
     * @param lld   queue-dependent rate multipliers, {station name: expression in n}, or null
     * @param alpha sharpness of the softmin standing in for min(n, m)
     * @param fork  "refuse" or "exp", how to treat an AND-fork/join block
     * @return the program
     * @throws LqnNlpExportException when the model uses a feature the form cannot express
     */
    public static Program build(LayeredNetworkStruct lqn, Map<String, ?> lld, double alpha, String fork) {
        boolean ok = false;
        for (String m : FORK_MODES) {
            if (m.equals(fork)) {
                ok = true;
            }
        }
        if (!ok) {
            throw new LqnNlpExportException("fork takes 'refuse' or 'exp', got " + pyStr(fork));
        }
        Params p = collect(lqn, fork);
        attachLld(p, lld, alpha);
        return new Program(p);
    }

    static String pyStr(Object s) {
        return s == null ? "None" : "'" + s + "'";
    }

    // ------------------------------------------------------------------
    // struct accessors, python's lqn_balance_equations helpers
    // ------------------------------------------------------------------

    static double at(Matrix m, int i) {
        if (m == null || i < 0) {
            return Double.NaN;
        }
        if (m.getNumRows() == 1) {
            return i < m.getNumCols() ? m.get(0, i) : Double.NaN;
        }
        if (m.getNumCols() == 1) {
            return i < m.getNumRows() ? m.get(i, 0) : Double.NaN;
        }
        return Double.NaN;
    }

    /** An entry of a struct vector, 0 where python's {@code _atv} reads past it. */
    static double atv(Matrix m, int i) {
        double v = at(m, i);
        return Double.isNaN(v) ? 0.0 : v;
    }

    static String elemName(LayeredNetworkStruct lqn, int idx) {
        String nm = lqn.names == null ? null : lqn.names.get(idx);
        return (nm == null || nm.isEmpty()) ? ("#" + idx) : nm;
    }

    static String callName(LayeredNetworkStruct lqn, int cidx) {
        String nm = lqn.callnames == null ? null : lqn.callnames.get(cidx);
        return (nm == null || nm.isEmpty()) ? ("C" + cidx) : nm;
    }

    static int parent(LayeredNetworkStruct lqn, int idx) {
        double v = at(lqn.parent, idx);
        return Double.isNaN(v) ? 0 : (int) v;
    }

    static double mult(LayeredNetworkStruct lqn, int idx) {
        return at(lqn.mult, idx);
    }

    static double maxmult(LayeredNetworkStruct lqn, int idx) {
        return at(lqn.maxmult, idx);
    }

    static double repl(LayeredNetworkStruct lqn, int idx) {
        double r = at(lqn.repl, idx);
        return Double.isNaN(r) ? 1.0 : r;
    }

    static boolean isref(LayeredNetworkStruct lqn, int tidx) {
        double v = at(lqn.isref, tidx);
        return !Double.isNaN(v) && v != 0;
    }

    static SchedStrategy schedOf(LayeredNetworkStruct lqn, int idx) {
        SchedStrategy s = lqn.sched == null ? null : lqn.sched.get(idx);
        return s == null ? SchedStrategy.PS : s;
    }

    static double hostdem(LayeredNetworkStruct lqn, int aidx) {
        if (lqn.hostdem == null) {
            return 0.0;
        }
        Distribution d = lqn.hostdem.get(aidx);
        if (d == null) {
            return 0.0;
        }
        double m = d.getMean();
        return Double.isNaN(m) ? 0.0 : m;
    }

    static List<Integer> entriesOf(LayeredNetworkStruct lqn, int tidx) {
        List<Integer> e = lqn.entriesof == null ? null : lqn.entriesof.get(tidx);
        return e == null ? new ArrayList<Integer>() : e;
    }

    static List<Integer> actsOf(LayeredNetworkStruct lqn, int eidx) {
        List<Integer> a = lqn.actsof == null ? null : lqn.actsof.get(eidx);
        return a == null ? new ArrayList<Integer>() : a;
    }

    static int callSrc(LayeredNetworkStruct lqn, int c) {
        return (int) lqn.callpair.get(c, 0);
    }

    static int callDst(LayeredNetworkStruct lqn, int c) {
        return (int) lqn.callpair.get(c, 1);
    }

    static CallType callType(LayeredNetworkStruct lqn, int c) {
        CallType ct = lqn.calltype == null ? null : lqn.calltype.get(c);
        return ct == null ? CallType.SYNC : ct;
    }

    static double graph(LayeredNetworkStruct lqn, int i, int j) {
        Matrix G = lqn.graph;
        if (G == null || i < 0 || j < 0 || i >= G.getNumRows() || j >= G.getNumCols()) {
            return 0.0;
        }
        return G.get(i, j);
    }

    static boolean isFinite(double x) {
        return !Double.isNaN(x) && !Double.isInfinite(x);
    }

    // ------------------------------------------------------------------
    // scope
    // ------------------------------------------------------------------

    static final class Block {
        int entry;
        int join;
        List<Integer> tails;
        List<List<Integer>> branches;
        /** Quorum K of the join, 1 &lt;= K &lt;= number of branches (K = N is the AND-join). */
        int quorum;
        String label;
    }

    static List<Block> scopeCheck(LayeredNetworkStruct lqn, String fork) {
        List<String> bad = new ArrayList<String>();
        int nidx = lqn.nidx;
        int tshift = lqn.tshift;
        int ashift = lqn.ashift;

        for (int c = 0; c < lqn.ncalls; c++) {
            CallType ct = callType(lqn, c);
            if (ct != CallType.SYNC) {
                String kind = ct == CallType.ASYNC ? "asynchronous" : "forwarding";
                bad.add(kind + " call: " + callName(lqn, c));
            }
        }

        if (lqn.arrival != null) {
            for (Integer e : new TreeSet<Integer>(lqn.arrival.keySet())) {
                if (lqn.arrival.get(e) != null) {
                    bad.add("open arrival at entry " + elemName(lqn, e));
                }
            }
        }

        for (int idx = 0; idx < nidx; idx++) {
            if (repl(lqn, idx) > 1) {
                bad.add("replication of " + elemName(lqn, idx) + " (repl=" + LqnLld.pyG(repl(lqn, idx)) + ")");
            }
        }

        if (lqn.actphase != null) {
            for (int a = 0; a < lqn.nacts; a++) {
                double ph = at(lqn.actphase, a);
                if (!Double.isNaN(ph) && ph > 1) {
                    bad.add("phase-2 activity " + elemName(lqn, ashift + a));
                }
            }
        }

        if (lqn.hassetup != null) {
            for (int t = 0; t < lqn.ntasks; t++) {
                double v = at(lqn.hassetup, tshift + t);
                if (!Double.isNaN(v) && v != 0) {
                    bad.add("setup time on task " + elemName(lqn, tshift + t));
                }
            }
        }

        if (lqn.iscache != null) {
            for (int t = 0; t < lqn.ntasks; t++) {
                double v = at(lqn.iscache, tshift + t);
                if (!Double.isNaN(v) && v != 0) {
                    bad.add("cache task " + elemName(lqn, tshift + t));
                }
            }
        }

        List<String> forkbad = new ArrayList<String>();
        List<Block> blocks = forkBlocks(lqn, fork, forkbad);
        bad.addAll(forkbad);

        if (lqn.lincon != null) {
            for (Integer idx : new TreeSet<Integer>(lqn.lincon.keySet())) {
                bad.add("admission region on " + elemName(lqn, idx));
            }
        }

        for (int a = 0; a < lqn.nacts; a++) {
            int aidx = ashift + a;
            List<Integer> owners = new ArrayList<Integer>();
            for (int e : entriesOf(lqn, parent(lqn, aidx))) {
                if (actsOf(lqn, e).contains(aidx)) {
                    owners.add(e);
                }
            }
            if (owners.size() > 1) {
                StringBuilder sb = new StringBuilder();
                for (int i = 0; i < owners.size(); i++) {
                    if (i > 0) {
                        sb.append(", ");
                    }
                    sb.append(elemName(lqn, owners.get(i)));
                }
                bad.add("activity " + elemName(lqn, aidx) + " shared by entries " + sb);
            } else if (owners.isEmpty()) {
                bad.add("activity " + elemName(lqn, aidx) + " bound to no entry");
            }
        }

        List<Integer> refs = new ArrayList<Integer>();
        for (int t = 0; t < lqn.ntasks; t++) {
            if (isref(lqn, tshift + t)) {
                refs.add(tshift + t);
            }
        }
        if (refs.isEmpty()) {
            bad.add("no reference task: nothing drives the model");
        }
        for (int tidx : refs) {
            int ne = entriesOf(lqn, tidx).size();
            if (ne != 1) {
                bad.add("reference task " + elemName(lqn, tidx) + " has " + ne + " entries, expected 1");
            }
        }

        if (!bad.isEmpty()) {
            throw new LqnNlpExportException("cannot express this model as linear constraints plus a nonlinear "
                    + "objective:\n  " + join(bad, "\n  "));
        }
        return blocks;
    }

    static String join(Collection<String> parts, String sep) {
        StringBuilder sb = new StringBuilder();
        boolean first = true;
        for (String s : parts) {
            if (!first) {
                sb.append(sep);
            }
            sb.append(s);
            first = false;
        }
        return sb.toString();
    }

    // ------------------------------------------------------------------
    // AND-fork blocks
    // ------------------------------------------------------------------

    private static final Comparator<List<Integer>> TUPLE_ORDER = new Comparator<List<Integer>>() {
        @Override
        public int compare(List<Integer> a, List<Integer> b) {
            int n = Math.min(a.size(), b.size());
            for (int i = 0; i < n; i++) {
                int c = Integer.compare(a.get(i), b.get(i));
                if (c != 0) {
                    return c;
                }
            }
            return Integer.compare(a.size(), b.size());
        }
    };

    /**
     * The AND-fork/join blocks of the model, and every AND marking outside one,
     * python's {@code _fork_blocks}: heads sharing a predecessor are grouped and
     * each group is followed to where its branches reconverge.
     */
    static List<Block> forkBlocks(LayeredNetworkStruct lqn, String fork, List<String> bad) {
        int ashift = lqn.ashift;
        int nacts = lqn.nacts;
        Matrix post = lqn.actposttype;
        Matrix pre = lqn.actpretype;
        Matrix quo = lqn.actquorum;
        Set<Integer> allacts = new HashSet<Integer>();
        for (int a = ashift; a < ashift + nacts; a++) {
            allacts.add(a);
        }
        List<Integer> marked = new ArrayList<Integer>();
        for (int a = ashift; a < ashift + nacts; a++) {
            if ((int) atv(post, a) == POST_AND || (int) atv(pre, a) == PRE_AND) {
                marked.add(a);
            }
        }
        List<Block> blocks = new ArrayList<Block>();
        if (marked.isEmpty()) {
            return blocks;
        }
        if (!"exp".equals(fork)) {
            for (int a : marked) {
                bad.add("AND-fork or AND-join at activity " + elemName(lqn, a)
                        + " (pass fork='exp' to carry it under the exponential-branch closure)");
            }
            return blocks;
        }

        Set<Integer> placed = new HashSet<Integer>();
        for (int t = 0; t < lqn.ntasks; t++) {
            int tidx = lqn.tshift + t;
            List<Integer> ents = new ArrayList<Integer>(new TreeSet<Integer>(entriesOf(lqn, tidx)));
            for (int eidx : ents) {
                TreeSet<Integer> As = new TreeSet<Integer>();
                for (int a : actsOf(lqn, eidx)) {
                    if (allacts.contains(a)) {
                        As.add(a);
                    }
                }
                if (As.isEmpty()) {
                    continue;
                }
                final List<Integer> A = new ArrayList<Integer>(As);
                final Map<Integer, List<Integer>> succ = new HashMap<Integer, List<Integer>>();
                Map<Integer, List<Integer>> prd = new HashMap<Integer, List<Integer>>();
                for (int a : A) {
                    List<Integer> s = new ArrayList<Integer>();
                    List<Integer> q = new ArrayList<Integer>();
                    for (int b : A) {
                        if (graph(lqn, a, b) != 0) {
                            s.add(b);
                        }
                        if (graph(lqn, b, a) != 0) {
                            q.add(b);
                        }
                    }
                    succ.put(a, s);
                    prd.put(a, q);
                }
                Reach reach = new Reach(succ);

                TreeMap<List<Integer>, List<Integer>> groups = new TreeMap<List<Integer>, List<Integer>>(TUPLE_ORDER);
                for (int a : A) {
                    if ((int) atv(post, a) == POST_AND) {
                        List<Integer> key = new ArrayList<Integer>(prd.get(a));
                        java.util.Collections.sort(key);
                        List<Integer> g = groups.get(key);
                        if (g == null) {
                            g = new ArrayList<Integer>();
                            groups.put(key, g);
                        }
                        g.add(a);
                    }
                }
                for (Map.Entry<List<Integer>, List<Integer>> kv : groups.entrySet()) {
                    List<Integer> key = kv.getKey();
                    List<Integer> H = kv.getValue();
                    String[] why = new String[1];
                    Block blk = readBlock(lqn, A, H, key, reach, prd, post, pre, quo, why);
                    if (blk == null) {
                        bad.add(why[0]);
                        continue;
                    }
                    blk.entry = eidx;
                    List<String> src = new ArrayList<String>();
                    for (int a : key) {
                        src.add(elemName(lqn, a));
                    }
                    String s = join(src, "+");
                    blk.label = (s.isEmpty() ? elemName(lqn, eidx) : s) + " -> " + elemName(lqn, blk.join);
                    blocks.add(blk);
                    placed.addAll(H);
                    placed.addAll(blk.tails);
                }
            }
        }
        for (int a : marked) {
            if (!placed.contains(a)) {
                bad.add("AND marking at activity " + elemName(lqn, a) + " outside any well-formed fork/join block");
            }
        }
        return blocks;
    }

    private static final class Reach {
        final Map<Integer, List<Integer>> succ;

        Reach(Map<Integer, List<Integer>> succ) {
            this.succ = succ;
        }

        Set<Integer> from(int start) {
            Set<Integer> seen = new HashSet<Integer>();
            List<Integer> stack = new ArrayList<Integer>();
            stack.add(start);
            while (!stack.isEmpty()) {
                int x = stack.remove(stack.size() - 1);
                if (seen.contains(x)) {
                    continue;
                }
                seen.add(x);
                stack.addAll(succ.get(x));
            }
            return seen;
        }
    }

    private static Block readBlock(LayeredNetworkStruct lqn, List<Integer> A, List<Integer> H, List<Integer> srcs,
                                   Reach reach, Map<Integer, List<Integer>> prd, Matrix post, Matrix pre, Matrix quo,
                                   String[] why) {
        List<Integer> Hs = new ArrayList<Integer>(H);
        java.util.Collections.sort(Hs);
        List<String> hn = new ArrayList<String>();
        for (int h : Hs) {
            hn.add(elemName(lqn, h));
        }
        String lbl = join(hn, "+");
        if (H.size() < 2) {
            why[0] = "AND-fork at " + lbl + " has one branch";
            return null;
        }
        List<Set<Integer>> Rs = new ArrayList<Set<Integer>>();
        for (int h : H) {
            Rs.add(reach.from(h));
        }
        Set<Integer> common = new HashSet<Integer>(Rs.get(0));
        for (int i = 1; i < Rs.size(); i++) {
            common.retainAll(Rs.get(i));
        }
        if (common.isEmpty()) {
            why[0] = "the AND-fork branches at " + lbl + " never reconverge, so the entry has no single completion";
            return null;
        }
        List<Integer> cands = new ArrayList<Integer>();
        for (int x : new TreeSet<Integer>(common)) {
            if ((int) atv(quo, x) > 0 && reach.from(x).containsAll(common)) {
                cands.add(x);
            }
        }
        if (cands.size() != 1) {
            why[0] = "the AND-fork branches at " + lbl + " do not meet at one join target";
            return null;
        }
        int j = cands.get(0);
        List<Integer> tails = new ArrayList<Integer>();
        for (int a : A) {
            if ((int) atv(pre, a) == PRE_AND && prd.get(j).contains(a)) {
                tails.add(a);
            }
        }
        if (tails.size() != H.size()) {
            why[0] = "the join " + elemName(lqn, j) + " takes " + tails.size() + " AND predecessors where the fork at "
                    + lbl + " opens " + H.size() + " branches";
            return null;
        }
        int q = (int) atv(quo, j);
        if (q < 1 || q > H.size()) {
            why[0] = "quorum join at " + elemName(lqn, j) + " fires on " + q + " of " + H.size()
                    + " branches, which no order statistic describes";
            return null;
        }
        if (q < H.size() && H.size() > 15) {
            // fj_ordstat_exp leaves its exact alternating sum for a genuine quorum
            // over more than MAXEXACT = 15 branches (fj_quorum_moments), which the
            // program could not differentiate by complex step
            why[0] = "quorum join at " + elemName(lqn, j) + " fires on " + q + " of " + H.size()
                    + " branches; the k-th order statistic is exact only up to 15 branches";
            return null;
        }
        List<List<Integer>> branches = new ArrayList<List<Integer>>();
        for (Set<Integer> r : Rs) {
            TreeSet<Integer> b = new TreeSet<Integer>(r);
            b.removeAll(common);
            branches.add(new ArrayList<Integer>(b));
        }
        Set<Integer> seen = new HashSet<Integer>();
        for (int i = 0; i < branches.size(); i++) {
            List<Integer> br = branches.get(i);
            if (br.isEmpty()) {
                why[0] = "branch " + elemName(lqn, H.get(i)) + " of the AND-fork at " + lbl + " is empty";
                return null;
            }
            for (int a : br) {
                if (seen.contains(a)) {
                    why[0] = "the AND-fork branches at " + lbl + " overlap, so they are not independent";
                    return null;
                }
            }
            seen.addAll(br);
        }
        for (int i = 0; i < branches.size(); i++) {
            List<Integer> br = branches.get(i);
            for (int a : br) {
                for (int b : prd.get(a)) {
                    if (!br.contains(b) && !srcs.contains(b)) {
                        why[0] = "activity " + elemName(lqn, a) + " is inside a branch of the AND-fork at " + lbl
                                + " but is also entered from " + elemName(lqn, b) + ", so the branch is not a block";
                        return null;
                    }
                }
                if ((int) atv(post, a) == POST_AND && a != H.get(i)) {
                    why[0] = "AND-fork at " + elemName(lqn, a) + " nested inside a branch of the one at " + lbl;
                    return null;
                }
                if ((int) atv(pre, a) == PRE_AND && !tails.contains(a)) {
                    why[0] = "AND-join at " + elemName(lqn, a) + " nested inside a branch of the fork at " + lbl;
                    return null;
                }
            }
            boolean work = false;
            for (int a : br) {
                if (hostdem(lqn, a) > 0) {
                    work = true;
                }
                for (int c = 0; c < lqn.ncalls; c++) {
                    if (callSrc(lqn, c) == a) {
                        work = true;
                    }
                }
            }
            if (!work) {
                why[0] = "branch " + elemName(lqn, H.get(i)) + " of the AND-fork at " + lbl
                        + " has no host demand and no call, so its completion time is identically zero";
                return null;
            }
        }
        Block blk = new Block();
        blk.join = j;
        blk.tails = tails;
        blk.branches = branches;
        blk.quorum = q;
        return blk;
    }

    // ------------------------------------------------------------------
    // parameter collection
    // ------------------------------------------------------------------

    /** The model's parameters, in the program's own 0-based positions. */
    static final class Params {
        String[] hosts;
        double[] hostMult;
        double[] hostMaxmult;
        boolean[] hostInf;
        String[] tasks;
        int[] taskHost;
        double[] taskMult;
        boolean[] taskInf;
        boolean[] taskIsref;
        double[] taskThink;
        String[] entries;
        int[] entryTask;
        String[] acts;
        int[] actTask;
        int[] actEntry;
        double[] actDemand;
        double[] actVisits;
        String[] calls;
        int[] callAct;
        int[] callEntry;
        double[] callMean;
        int[] callCallerTask;
        int[] forkEntry;
        int[][][] forkBranches;
        int[] forkQuorum;
        String[] forkLabel;
        int[] entryOrder;
        double alpha;
        String[] hostLld;
        String[] taskLld;
        int hshift;
        int tshift;
        int eshift;
        int ashift;
    }

    static Params collect(LayeredNetworkStruct lqn, String fork) {
        List<Block> blocks = scopeCheck(lqn, fork);
        int nh = lqn.nhosts;
        int nt = lqn.ntasks;
        int ne = lqn.nentries;
        int na = lqn.nacts;
        int nc = lqn.ncalls;
        Params p = new Params();
        p.hshift = lqn.hshift;
        p.tshift = lqn.tshift;
        p.eshift = lqn.eshift;
        p.ashift = lqn.ashift;

        Map<Integer, Integer> hpos = new HashMap<Integer, Integer>();
        Map<Integer, Integer> tpos = new HashMap<Integer, Integer>();
        Map<Integer, Integer> epos = new HashMap<Integer, Integer>();
        Map<Integer, Integer> apos = new HashMap<Integer, Integer>();
        for (int h = 0; h < nh; h++) {
            hpos.put(p.hshift + h, h);
        }
        for (int t = 0; t < nt; t++) {
            tpos.put(p.tshift + t, t);
        }
        for (int e = 0; e < ne; e++) {
            epos.put(p.eshift + e, e);
        }
        for (int a = 0; a < na; a++) {
            apos.put(p.ashift + a, a);
        }

        double[] visits = LqnBalanceEquations.actVisits(lqn);

        p.hosts = new String[nh];
        p.hostMult = new double[nh];
        p.hostMaxmult = new double[nh];
        p.hostInf = new boolean[nh];
        for (int h = 0; h < nh; h++) {
            int i = p.hshift + h;
            p.hosts[h] = elemName(lqn, i);
            p.hostMult[h] = mult(lqn, i);
            p.hostMaxmult[h] = effMult(lqn, i);
            p.hostInf[h] = isInf(lqn, i);
        }
        p.tasks = new String[nt];
        p.taskHost = new int[nt];
        p.taskMult = new double[nt];
        p.taskInf = new boolean[nt];
        p.taskIsref = new boolean[nt];
        p.taskThink = new double[nt];
        for (int t = 0; t < nt; t++) {
            int i = p.tshift + t;
            p.tasks[t] = elemName(lqn, i);
            p.taskHost[t] = hpos.get(parent(lqn, i));
            p.taskMult[t] = mult(lqn, i);
            p.taskInf[t] = isInf(lqn, i);
            p.taskIsref[t] = isref(lqn, i);
            p.taskThink[t] = LqnBalanceEquations.refThinkTime(lqn, i);
        }
        p.entries = new String[ne];
        p.entryTask = new int[ne];
        for (int e = 0; e < ne; e++) {
            int i = p.eshift + e;
            p.entries[e] = elemName(lqn, i);
            p.entryTask[e] = tpos.get(parent(lqn, i));
        }
        p.acts = new String[na];
        p.actTask = new int[na];
        p.actEntry = new int[na];
        p.actDemand = new double[na];
        p.actVisits = new double[na];
        for (int a = 0; a < na; a++) {
            int i = p.ashift + a;
            p.acts[a] = elemName(lqn, i);
            p.actTask[a] = tpos.get(parent(lqn, i));
            p.actEntry[a] = epos.get(LqnBalanceEquations.entryOfActivity(lqn, i));
            p.actDemand[a] = hostdem(lqn, i);
            p.actVisits[a] = visits[i + 1];
        }
        p.calls = new String[nc];
        p.callAct = new int[nc];
        p.callEntry = new int[nc];
        p.callMean = new double[nc];
        p.callCallerTask = new int[nc];
        for (int c = 0; c < nc; c++) {
            p.calls[c] = callName(lqn, c);
            p.callAct[c] = apos.get(callSrc(lqn, c));
            p.callEntry[c] = epos.get(callDst(lqn, c));
            p.callMean[c] = callMean(lqn, c);
            p.callCallerTask[c] = p.actTask[p.callAct[c]];
        }
        int nb = blocks.size();
        p.forkEntry = new int[nb];
        p.forkBranches = new int[nb][][];
        p.forkLabel = new String[nb];
        p.forkQuorum = new int[nb];
        for (int b = 0; b < nb; b++) {
            Block blk = blocks.get(b);
            p.forkEntry[b] = epos.get(blk.entry);
            p.forkQuorum[b] = blk.quorum;
            p.forkBranches[b] = new int[blk.branches.size()][];
            for (int i = 0; i < blk.branches.size(); i++) {
                List<Integer> br = blk.branches.get(i);
                p.forkBranches[b][i] = new int[br.size()];
                for (int k = 0; k < br.size(); k++) {
                    p.forkBranches[b][i][k] = apos.get(br.get(k));
                }
            }
            p.forkLabel[b] = blk.label;
        }
        p.entryOrder = entryOrder(p);
        return p;
    }

    /** A delay station: an infinite server, or an unbounded multiplicity. */
    static boolean isInf(LayeredNetworkStruct lqn, int idx) {
        return Double.isInfinite(mult(lqn, idx)) || schedOf(lqn, idx) == SchedStrategy.INF;
    }

    /** Servers the offered work can reach: maxmult, or the declared count where it is unset. */
    static double effMult(LayeredNetworkStruct lqn, int idx) {
        double mm = maxmult(lqn, idx);
        return (Double.isNaN(mm) || mm <= 0) ? mult(lqn, idx) : mm;
    }

    static double callMean(LayeredNetworkStruct lqn, int c) {
        Double v = lqn.callproc_mean == null ? null : lqn.callproc_mean.get(c);
        double y = v == null ? 1.0 : v;
        if (!isFinite(y) || y < 0) {
            throw new LqnNlpExportException("call " + callName(lqn, c) + " has a non-finite mean count "
                    + LqnLld.pyRepr(y));
        }
        return y;
    }

    /** Entries with every callee before its caller. */
    static int[] entryOrder(Params p) {
        int ne = p.entries.length;
        List<Set<Integer>> dep = new ArrayList<Set<Integer>>();
        for (int e = 0; e < ne; e++) {
            dep.add(new HashSet<Integer>());
        }
        for (int c = 0; c < p.calls.length; c++) {
            dep.get(p.actEntry[p.callAct[c]]).add(p.callEntry[c]);
        }
        int[] order = new int[ne];
        int n = 0;
        boolean[] done = new boolean[ne];
        while (n < ne) {
            boolean progressed = false;
            for (int e = 0; e < ne; e++) {
                if (done[e]) {
                    continue;
                }
                boolean all = true;
                for (int d : dep.get(e)) {
                    if (!done[d]) {
                        all = false;
                    }
                }
                if (all) {
                    done[e] = true;
                    order[n++] = e;
                    progressed = true;
                }
            }
            if (!progressed) {
                List<String> stuck = new ArrayList<String>();
                for (int e = 0; e < ne; e++) {
                    if (!done[e]) {
                        stuck.add(p.entries[e]);
                    }
                }
                throw new LqnNlpExportException("cyclic call graph over entries: " + join(stuck, ", "));
            }
        }
        return order;
    }

    // ------------------------------------------------------------------
    // queue-dependent rates
    // ------------------------------------------------------------------

    /** Python's {@code softmin}, over complex so the rate functions differentiate by complex step. */
    public static LqnNlpComplex softmin(LqnNlpComplex a, LqnNlpComplex b, double alpha) {
        LqnNlpComplex lo;
        LqnNlpComplex hi;
        if (a.re <= b.re) {
            lo = a;
            hi = b;
        } else {
            lo = b;
            hi = a;
        }
        LqnNlpComplex gap = hi.sub(lo);
        if (gap.re * alpha > 700.0) {
            return lo;
        }
        LqnNlpComplex w = gap.mul(-alpha).exp();
        return lo.add(gap.mul(w).div(w.add(LqnNlpComplex.real(1.0))));
    }

    static void attachLld(Params p, Map<String, ?> lld, double alpha) {
        if (!isFinite(alpha) || alpha <= 0) {
            throw new LqnNlpExportException("the softmin sharpness alpha must be finite and positive, got "
                    + LqnLld.pyRepr(alpha));
        }
        p.alpha = alpha;
        p.hostLld = new String[p.hosts.length];
        p.taskLld = new String[p.tasks.length];
        Arrays.fill(p.hostLld, "1.0");
        Arrays.fill(p.taskLld, "1.0");
        if (lld == null || lld.isEmpty()) {
            return;
        }
        List<String> bad = new ArrayList<String>();
        for (String key : new TreeSet<String>(lld.keySet())) {
            Object src = lld.get(key);
            if (src instanceof double[] || src instanceof int[] || src instanceof Object[] || src instanceof List
                    || src instanceof Matrix) {
                bad.add(key + ": a tabulated lldscaling row is not smooth -- its interpolant has a corner at every "
                        + "knot. Pass an expression in n instead.");
                continue;
            }
            if (!(src instanceof String)) {
                bad.add(key + ": a queue-dependent rate is an expression in n, not " + pyTypeName(src));
                continue;
            }
            List<int[]> where = new ArrayList<int[]>();
            for (int i = 0; i < p.hosts.length; i++) {
                if (p.hosts[i].equals(key)) {
                    where.add(new int[]{0, i});
                }
            }
            for (int i = 0; i < p.tasks.length; i++) {
                if (p.tasks[i].equals(key)) {
                    where.add(new int[]{1, i});
                }
            }
            if (where.isEmpty()) {
                bad.add(key + ": no processor or task by that name");
                continue;
            }
            if (where.size() > 1) {
                bad.add(key + ": names both a processor and a task");
                continue;
            }
            String why = LqnLld.check((String) src);
            if (!why.isEmpty()) {
                bad.add(key + ": " + why);
                continue;
            }
            int[] w = where.get(0);
            if (w[0] == 0) {
                p.hostLld[w[1]] = (String) src;
            } else {
                p.taskLld[w[1]] = (String) src;
            }
        }
        if (!bad.isEmpty()) {
            throw new LqnNlpExportException("cannot use these queue-dependent rates:\n  " + join(bad, "\n  "));
        }
    }

    /** Python's {@code type(x).__name__} for the values a config can carry. */
    public static String pyTypeName(Object o) {
        if (o == null) {
            return "NoneType";
        }
        if (o instanceof Integer || o instanceof Long || o instanceof Short) {
            return "int";
        }
        if (o instanceof Double || o instanceof Float) {
            return "float";
        }
        if (o instanceof Boolean) {
            return "bool";
        }
        if (o instanceof String) {
            return "str";
        }
        if (o instanceof Map) {
            return "dict";
        }
        if (o instanceof List) {
            return "list";
        }
        return o.getClass().getSimpleName();
    }

    /** A station's rate as a function of the jobs present, over complex. */
    public interface Rate {
        LqnNlpComplex eval(LqnNlpComplex n);
    }

    static Rate rate(final double mult, final boolean inf, final String lld, final double alpha) {
        if (inf || Double.isInfinite(mult)) {
            return new Rate() {
                @Override
                public LqnNlpComplex eval(LqnNlpComplex n) {
                    return n;
                }
            };
        }
        final LqnNlpComplex m = LqnNlpComplex.real(mult);
        if (lld.trim().equals("1.0")) {
            return new Rate() {
                @Override
                public LqnNlpComplex eval(LqnNlpComplex n) {
                    return softmin(n, m, alpha);
                }
            };
        }
        final LqnLld f = LqnLld.compile(lld.trim());
        return new Rate() {
            @Override
            public LqnNlpComplex eval(LqnNlpComplex n) {
                return softmin(n, m, alpha).mul(f.eval(n));
            }
        };
    }

    static double rateReal(Rate f, double n) {
        return f.eval(LqnNlpComplex.real(n)).re;
    }

    /** Derivative of a rate function by complex step, python's {@code drate}. */
    public static double drate(Rate f, double n) {
        return f.eval(LqnNlpComplex.of(n, 1e-20)).im / 1e-20;
    }

    /**
     * E[max] of the branch completion times, python's {@code fj_max_exp}:
     * {@link #fjOrdstatExp(double[], int)} with k = n, the AND-join.
     */
    public static double fjMaxExp(double[] m) {
        return fjOrdstatExp(m, m.length);
    }

    /**
     * Mean of the k-th smallest of n independent EXPONENTIAL branch completion
     * times of means m, the instant a k-of-n (quorum) join fires: python's
     * {@code fj_ordstat_exp} in the emitted script, LINE's fj_ordstat_exp with
     * the reciprocals cleared,
     * E[X_(k)] = sum_{j=s+1..n} (-1)^(j-s-1) C(j-1,s) e_j, s = n-k,
     * e_j = sum over |S| = j of prod_{i in S} m_i / sum_{i in S} prod_{l in S, l != i} m_l.
     * A subset holding a zero-mean branch contributes zero (the limit of
     * 1/sum 1/m), which counts that branch toward the quorum.
     */
    public static double fjOrdstatExp(double[] m, int k) {
        int n = m.length;
        int nstrag = n - k;
        double tot = 0.0;
        for (int mask = 1; mask < (1 << n); mask++) {
            if (Integer.bitCount(mask) <= nstrag) {
                continue;
            }
            double num = 1.0;
            double den = 0.0;
            int size = 0;
            for (int i = 0; i < n; i++) {
                if (((mask >> i) & 1) == 0) {
                    continue;
                }
                size++;
                num = num * m[i];
                double q = 1.0;
                for (int j = 0; j < n; j++) {
                    if (j != i && ((mask >> j) & 1) != 0) {
                        q = q * m[j];
                    }
                }
                den = den + q;
            }
            if (num == 0.0) {
                continue; // a zero-mean branch: 1/sum 1/m -> 0
            }
            tot = tot + ordstatCoef(size, nstrag) * num / den;
        }
        return tot;
    }

    static LqnNlpComplex fjMaxExp(LqnNlpComplex[] m) {
        return fjOrdstatExp(m, m.length);
    }

    /** {@link #fjOrdstatExp(double[], int)} at a complex argument, for the complex step. */
    static LqnNlpComplex fjOrdstatExp(LqnNlpComplex[] m, int k) {
        int n = m.length;
        int nstrag = n - k;
        LqnNlpComplex tot = LqnNlpComplex.real(0.0);
        for (int mask = 1; mask < (1 << n); mask++) {
            if (Integer.bitCount(mask) <= nstrag) {
                continue;
            }
            LqnNlpComplex num = LqnNlpComplex.real(1.0);
            LqnNlpComplex den = LqnNlpComplex.real(0.0);
            int size = 0;
            for (int i = 0; i < n; i++) {
                if (((mask >> i) & 1) == 0) {
                    continue;
                }
                size++;
                num = num.mul(m[i]);
                LqnNlpComplex q = LqnNlpComplex.real(1.0);
                for (int j = 0; j < n; j++) {
                    if (j != i && ((mask >> j) & 1) != 0) {
                        q = q.mul(m[j]);
                    }
                }
                den = den.add(q);
            }
            if (num.re == 0.0 && num.im == 0.0) {
                continue; // a zero-mean branch: 1/sum 1/m -> 0
            }
            tot = tot.add(num.mul(ordstatCoef(size, nstrag)).div(den));
        }
        return tot;
    }

    /** (-1)^(size-nstrag-1) * C(size-1, nstrag), the weight of a subset of this size. */
    private static double ordstatCoef(int size, int nstrag) {
        double c = 1.0;
        for (int r = 0; r < nstrag; r++) {
            c = c * (size - 1 - r) / (r + 1);
        }
        return ((size - nstrag) % 2 == 1 ? 1.0 : -1.0) * c;
    }

    /** Gradient of {@link #fjMaxExp} by complex step per coordinate, python's {@code mgrad}. */
    public static double[] mgrad(double[] u) {
        return mgrad(u, u.length);
    }

    /**
     * Gradient of {@link #fjOrdstatExp(double[], int)} at quorum k by complex
     * step per coordinate, python's {@code mgrad} over its {@code fj_ordstat_exp(m, q)} closure.
     */
    public static double[] mgrad(double[] u, int k) {
        double[] g = new double[u.length];
        for (int j = 0; j < u.length; j++) {
            LqnNlpComplex[] z = new LqnNlpComplex[u.length];
            for (int i = 0; i < u.length; i++) {
                z[i] = LqnNlpComplex.of(u[i], i == j ? 1e-20 : 0.0);
            }
            g[j] = fjOrdstatExp(z, k).im / 1e-20;
        }
        return g;
    }

    // ------------------------------------------------------------------
    // the program
    // ------------------------------------------------------------------

    /** What {@link Program#solve} returns. */
    public static final class Result {
        public final double[] x;
        public final String message;
        public final int niter;
        /** true when the Newton ladder reached a root, false when the fallback ran. */
        public final boolean newton;

        Result(double[] x, String message, int niter, boolean newton) {
            this.x = x;
            this.message = message;
            this.niter = niter;
            this.newton = newton;
        }
    }

    /** What {@link Program#lmFallback} returns: the iterate and the merit it passed through. */
    public static final class LmTrace {
        public final double[] x;
        public final int iterations;
        public final List<Double> merit;

        LmTrace(double[] x, int iterations, List<Double> merit) {
            this.x = x;
            this.iterations = iterations;
            this.merit = merit;
        }
    }

    /**
     * The program, built in memory. Field and method names follow the python
     * script's; every array is in the program's own 0-based positions.
     */
    public static final class Program {
        public final String[] HOSTS;
        public final double[] HOST_MULT;
        public final double[] HOST_MAXMULT;
        public final boolean[] HOST_INF;
        public final String[] TASKS;
        public final int[] TASK_HOST;
        public final double[] TASK_MULT;
        public final boolean[] TASK_INF;
        public final boolean[] TASK_ISREF;
        public final double[] TASK_THINK;
        public final String[] ENTRIES;
        public final int[] ENTRY_TASK;
        public final int[] ENTRY_ORDER;
        public final String[] ACTS;
        public final int[] ACT_TASK;
        public final int[] ACT_ENTRY;
        public final double[] ACT_DEMAND;
        public final double[] ACT_VISITS;
        public final String[] CALLS;
        public final int[] CALL_ACT;
        public final int[] CALL_ENTRY;
        public final double[] CALL_MEAN;
        public final int[] CALL_CALLER_TASK;
        public final int[] FORK_ENTRY;
        public final int[][][] FORK_BRANCHES;
        /** Quorum of each fork block's join (equal to its branch count for an AND-join). */
        public final int[] FORK_QUORUM;
        public final String[] FORK_LABEL;
        public final double SOFTMIN_ALPHA;
        public final String[] HOST_LLD;
        public final String[] TASK_LLD;
        public final boolean[] HOST_RATE_CAPPED;
        public final Rate[] HOST_RATE;
        public final Rate[] TASK_RATE;

        public final int NH;
        public final int NT;
        public final int NE;
        public final int NA;
        public final int NC;
        public final int NFORK;
        public final int NR;
        public final int NGH;
        public final int NGT;
        public final int NVAR;
        public final int NRES;

        public final int[][] ACTS_OF_HOST;
        public final int[][] ACTS_OF_ENTRY;
        public final int[][] CALLS_OF_ACT;
        public final int[][] CALLS_INTO_ENTRY;
        public final int[][] CALLS_INTO_TASK;
        public final int[][] ENTRIES_OF_TASK;
        public final boolean[] FORK_ACTS;
        public final int[][] BLOCKS_OF_ENTRY;
        public final int[][] SEQ_ACTS_OF_ENTRY;
        public final int[] REF_TASKS;
        public final int[] REF_ENTRY;
        public final boolean[] TASK_DELAY;
        public final boolean[] HOST_DELAY;
        public final double[] TASK_POP;
        public final int[][] SIBLING_ACTS;
        public final int[][] SIBLING_CALLS;
        public final int[] QD_HOSTS;
        public final int[] QD_TASKS;
        /** GH_OF[h], the position of host h among QD_HOSTS, -1 when it carries none. */
        public final int[] GH_OF;
        public final int[] GT_OF;
        public final double[] HOST_NTOT;
        public final double[] TASK_NTOT;
        public final double[] HOST_DELTA;
        public final double[] TASK_DELTA;

        /** Variable blocks in layout order, with their sizes. */
        public final String[] BLOCK_NAMES = {"Xe", "Xa", "Xc", "W", "S", "R", "Q", "Qt", "BC", "BR", "GH", "GT", "SA"};
        public final int[] BLOCK_SIZES;
        public final Map<String, Integer> OFFSET;

        public final double[][] AEQ;
        public final double[] BEQ;
        public final double[][] AUB;
        public final double[] BUB;

        public final double[][] RES_LIN;
        public final double[] RES_CONST;
        final int[] bilK;
        final int[] bilI;
        final int[] bilJ;
        final double[] bilC;
        final int[] nlK;
        final Rate[] nlF;
        final double[] nlS;
        final double[] nlC;
        final double[][] nlA;
        final int[] mnlK;
        final double[] mnlS;
        final int[] mnlQ;
        final double[][] mnlA0;
        final double[][][] mnlA;

        /** Position in the python layout of the model's element shifts, for the analyzer. */
        public final int hshift;
        public final int tshift;
        public final int eshift;
        public final int ashift;

        Program(Params p) {
            HOSTS = p.hosts;
            HOST_MULT = p.hostMult;
            HOST_MAXMULT = p.hostMaxmult;
            HOST_INF = p.hostInf;
            TASKS = p.tasks;
            TASK_HOST = p.taskHost;
            TASK_MULT = p.taskMult;
            TASK_INF = p.taskInf;
            TASK_ISREF = p.taskIsref;
            TASK_THINK = p.taskThink;
            ENTRIES = p.entries;
            ENTRY_TASK = p.entryTask;
            ENTRY_ORDER = p.entryOrder;
            ACTS = p.acts;
            ACT_TASK = p.actTask;
            ACT_ENTRY = p.actEntry;
            ACT_DEMAND = p.actDemand;
            ACT_VISITS = p.actVisits;
            CALLS = p.calls;
            CALL_ACT = p.callAct;
            CALL_ENTRY = p.callEntry;
            CALL_MEAN = p.callMean;
            CALL_CALLER_TASK = p.callCallerTask;
            FORK_ENTRY = p.forkEntry;
            FORK_BRANCHES = p.forkBranches;
            FORK_QUORUM = p.forkQuorum;
            FORK_LABEL = p.forkLabel;
            SOFTMIN_ALPHA = p.alpha;
            HOST_LLD = p.hostLld;
            TASK_LLD = p.taskLld;
            hshift = p.hshift;
            tshift = p.tshift;
            eshift = p.eshift;
            ashift = p.ashift;

            NH = HOSTS.length;
            NT = TASKS.length;
            NE = ENTRIES.length;
            NA = ACTS.length;
            NC = CALLS.length;

            HOST_RATE_CAPPED = new boolean[NH];
            HOST_RATE = new Rate[NH];
            for (int h = 0; h < NH; h++) {
                HOST_RATE_CAPPED[h] = HOST_LLD[h].trim().equals("1.0");
                HOST_RATE[h] = rate(HOST_MULT[h], HOST_INF[h], HOST_LLD[h], SOFTMIN_ALPHA);
            }
            TASK_RATE = new Rate[NT];
            for (int t = 0; t < NT; t++) {
                TASK_RATE[t] = rate(TASK_MULT[t], TASK_INF[t], TASK_LLD[t], SOFTMIN_ALPHA);
            }

            ACTS_OF_HOST = new int[NH][];
            for (int h = 0; h < NH; h++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int a = 0; a < NA; a++) {
                    if (TASK_HOST[ACT_TASK[a]] == h) {
                        l.add(a);
                    }
                }
                ACTS_OF_HOST[h] = ints(l);
            }
            ACTS_OF_ENTRY = new int[NE][];
            CALLS_INTO_ENTRY = new int[NE][];
            for (int e = 0; e < NE; e++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int a = 0; a < NA; a++) {
                    if (ACT_ENTRY[a] == e) {
                        l.add(a);
                    }
                }
                ACTS_OF_ENTRY[e] = ints(l);
                List<Integer> c2 = new ArrayList<Integer>();
                for (int c = 0; c < NC; c++) {
                    if (CALL_ENTRY[c] == e) {
                        c2.add(c);
                    }
                }
                CALLS_INTO_ENTRY[e] = ints(c2);
            }
            CALLS_OF_ACT = new int[NA][];
            for (int a = 0; a < NA; a++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int c = 0; c < NC; c++) {
                    if (CALL_ACT[c] == a) {
                        l.add(c);
                    }
                }
                CALLS_OF_ACT[a] = ints(l);
            }
            CALLS_INTO_TASK = new int[NT][];
            ENTRIES_OF_TASK = new int[NT][];
            for (int t = 0; t < NT; t++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int c = 0; c < NC; c++) {
                    if (ENTRY_TASK[CALL_ENTRY[c]] == t) {
                        l.add(c);
                    }
                }
                CALLS_INTO_TASK[t] = ints(l);
                List<Integer> l2 = new ArrayList<Integer>();
                for (int e = 0; e < NE; e++) {
                    if (ENTRY_TASK[e] == t) {
                        l2.add(e);
                    }
                }
                ENTRIES_OF_TASK[t] = ints(l2);
            }

            NFORK = FORK_ENTRY.length;
            FORK_ACTS = new boolean[NA];
            for (int[][] blk : FORK_BRANCHES) {
                for (int[] br : blk) {
                    for (int a : br) {
                        FORK_ACTS[a] = true;
                    }
                }
            }
            BLOCKS_OF_ENTRY = new int[NE][];
            SEQ_ACTS_OF_ENTRY = new int[NE][];
            for (int e = 0; e < NE; e++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int b = 0; b < NFORK; b++) {
                    if (FORK_ENTRY[b] == e) {
                        l.add(b);
                    }
                }
                BLOCKS_OF_ENTRY[e] = ints(l);
                List<Integer> s = new ArrayList<Integer>();
                for (int a : ACTS_OF_ENTRY[e]) {
                    if (!FORK_ACTS[a]) {
                        s.add(a);
                    }
                }
                SEQ_ACTS_OF_ENTRY[e] = ints(s);
            }

            List<Integer> refs = new ArrayList<Integer>();
            for (int t = 0; t < NT; t++) {
                if (TASK_ISREF[t]) {
                    refs.add(t);
                }
            }
            REF_TASKS = ints(refs);
            NR = REF_TASKS.length;
            REF_ENTRY = new int[NR];
            for (int ri = 0; ri < NR; ri++) {
                REF_ENTRY[ri] = ENTRIES_OF_TASK[REF_TASKS[ri]][0];
            }

            TASK_DELAY = new boolean[NT];
            TASK_POP = new double[NT];
            for (int t = 0; t < NT; t++) {
                TASK_DELAY[t] = TASK_INF[t] || TASK_MULT[t] == INF;
                TASK_POP[t] = TASK_MULT[t];
            }
            HOST_DELAY = new boolean[NH];
            for (int h = 0; h < NH; h++) {
                HOST_DELAY[h] = HOST_INF[h] || HOST_MULT[h] == INF;
            }

            SIBLING_ACTS = new int[NA][];
            for (int a = 0; a < NA; a++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int ap : ACTS_OF_HOST[TASK_HOST[ACT_TASK[a]]]) {
                    if (ACT_TASK[ap] == ACT_TASK[a]) {
                        l.add(ap);
                    }
                }
                SIBLING_ACTS[a] = ints(l);
            }
            SIBLING_CALLS = new int[NC][];
            for (int c = 0; c < NC; c++) {
                List<Integer> l = new ArrayList<Integer>();
                for (int cp : CALLS_INTO_TASK[ENTRY_TASK[CALL_ENTRY[c]]]) {
                    if (CALL_CALLER_TASK[cp] == CALL_CALLER_TASK[c]) {
                        l.add(cp);
                    }
                }
                SIBLING_CALLS[c] = ints(l);
            }

            List<Integer> qh = new ArrayList<Integer>();
            GH_OF = new int[NH];
            Arrays.fill(GH_OF, -1);
            for (int h = 0; h < NH; h++) {
                if (!HOST_DELAY[h] && ACTS_OF_HOST[h].length > 0) {
                    GH_OF[h] = qh.size();
                    qh.add(h);
                }
            }
            QD_HOSTS = ints(qh);
            List<Integer> qt = new ArrayList<Integer>();
            GT_OF = new int[NT];
            Arrays.fill(GT_OF, -1);
            for (int t = 0; t < NT; t++) {
                if (!TASK_DELAY[t] && CALLS_INTO_TASK[t].length > 0) {
                    GT_OF[t] = qt.size();
                    qt.add(t);
                }
            }
            QD_TASKS = ints(qt);
            NGH = QD_HOSTS.length;
            NGT = QD_TASKS.length;

            HOST_NTOT = new double[NH];
            HOST_DELTA = new double[NH];
            for (int h = 0; h < NH; h++) {
                TreeSet<Integer> ts = new TreeSet<Integer>();
                for (int a : ACTS_OF_HOST[h]) {
                    ts.add(ACT_TASK[a]);
                }
                HOST_NTOT[h] = tot(ts, TASK_POP);
                HOST_DELTA[h] = delta(HOST_NTOT[h]);
            }
            TASK_NTOT = new double[NT];
            TASK_DELTA = new double[NT];
            for (int t = 0; t < NT; t++) {
                TreeSet<Integer> ts = new TreeSet<Integer>();
                for (int c : CALLS_INTO_TASK[t]) {
                    ts.add(CALL_CALLER_TASK[c]);
                }
                TASK_NTOT[t] = tot(ts, TASK_POP);
                TASK_DELTA[t] = delta(TASK_NTOT[t]);
            }

            BLOCK_SIZES = new int[]{NE, NA, NC, NA, NE, NC, NA, NC, NC, NR, NGH, NGT, NFORK > 0 ? NE : 0};
            OFFSET = new LinkedHashMap<String, Integer>();
            int off = 0;
            for (int i = 0; i < BLOCK_NAMES.length; i++) {
                OFFSET.put(BLOCK_NAMES[i], off);
                off += BLOCK_SIZES[i];
            }
            NVAR = off;

            // ---------------- linear block ----------------
            List<double[]> aeq = new ArrayList<double[]>();
            List<Double> beq = new ArrayList<Double>();
            List<double[]> aub = new ArrayList<double[]>();
            List<Double> bub = new ArrayList<Double>();

            for (int c = 0; c < NC; c++) {
                double[] r = new double[NVAR];
                r[col("Xc", c)] = 1.0;
                r[col("Xa", CALL_ACT[c])] -= CALL_MEAN[c];
                aeq.add(r);
                beq.add(0.0);
            }
            for (int e = 0; e < NE; e++) {
                if (TASK_ISREF[ENTRY_TASK[e]]) {
                    continue;
                }
                double[] r = new double[NVAR];
                r[col("Xe", e)] = 1.0;
                for (int c : CALLS_INTO_ENTRY[e]) {
                    r[col("Xc", c)] -= 1.0;
                }
                aeq.add(r);
                beq.add(0.0);
            }
            for (int a = 0; a < NA; a++) {
                double[] r = new double[NVAR];
                r[col("Xa", a)] = 1.0;
                r[col("Xe", ACT_ENTRY[a])] -= ACT_VISITS[a];
                aeq.add(r);
                beq.add(0.0);
            }
            for (int h = 0; h < NH; h++) {
                if (!HOST_DELAY[h]) {
                    continue;
                }
                for (int a : ACTS_OF_HOST[h]) {
                    double[] r = new double[NVAR];
                    r[col("W", a)] = 1.0;
                    aeq.add(r);
                    beq.add(ACT_DEMAND[a]);
                }
            }
            for (int e = 0; e < NE; e++) {
                if (BLOCKS_OF_ENTRY[e].length > 0) {
                    continue;
                }
                double[] r = new double[NVAR];
                r[col("S", e)] = 1.0;
                composeRow(r, ACTS_OF_ENTRY[e], -1.0);
                aeq.add(r);
                beq.add(0.0);
            }
            if (NFORK > 0) {
                for (int e = 0; e < NE; e++) {
                    double[] r = new double[NVAR];
                    r[col("SA", e)] = 1.0;
                    composeRow(r, ACTS_OF_ENTRY[e], -1.0);
                    aeq.add(r);
                    beq.add(0.0);
                }
            }
            for (int c = 0; c < NC; c++) {
                if (TASK_DELAY[ENTRY_TASK[CALL_ENTRY[c]]]) {
                    double[] r = new double[NVAR];
                    r[col("R", c)] = 1.0;
                    r[col("S", CALL_ENTRY[c])] -= 1.0;
                    aeq.add(r);
                    beq.add(0.0);
                }
            }
            for (int ri = 0; ri < NR; ri++) {
                int t = REF_TASKS[ri];
                double[] r = new double[NVAR];
                r[col("Xe", REF_ENTRY[ri])] = TASK_THINK[t];
                r[col("BR", ri)] = 1.0;
                aeq.add(r);
                beq.add(TASK_MULT[t]);
            }
            for (int h = 0; h < NH; h++) {
                if (HOST_DELAY[h] || !HOST_RATE_CAPPED[h]) {
                    continue;
                }
                double[] r = new double[NVAR];
                for (int a : ACTS_OF_HOST[h]) {
                    r[col("Xa", a)] += ACT_DEMAND[a];
                }
                aub.add(r);
                bub.add(HOST_MULT[h]);
            }
            for (int t = 0; t < NT; t++) {
                if (TASK_ISREF[t] || TASK_DELAY[t] || CALLS_INTO_TASK[t].length == 0) {
                    continue;
                }
                double[] r = new double[NVAR];
                for (int c : CALLS_INTO_TASK[t]) {
                    r[col("BC", c)] = 1.0;
                }
                aub.add(r);
                bub.add(TASK_MULT[t]);
            }
            for (int h = 0; h < NH; h++) {
                if (HOST_DELAY[h] || HOST_NTOT[h] == INF || ACTS_OF_HOST[h].length == 0) {
                    continue;
                }
                double[] r = new double[NVAR];
                for (int a : ACTS_OF_HOST[h]) {
                    r[col("Q", a)] = 1.0;
                }
                aub.add(r);
                bub.add(HOST_NTOT[h]);
            }
            for (int t = 0; t < NT; t++) {
                if (TASK_DELAY[t] || TASK_NTOT[t] == INF || CALLS_INTO_TASK[t].length == 0) {
                    continue;
                }
                double[] r = new double[NVAR];
                for (int c : CALLS_INTO_TASK[t]) {
                    r[col("Qt", c)] = 1.0;
                }
                aub.add(r);
                bub.add(TASK_NTOT[t]);
            }
            AEQ = aeq.toArray(new double[0][]);
            BEQ = doubles(beq);
            AUB = aub.toArray(new double[0][]);
            BUB = doubles(bub);

            // ---------------- residuals ----------------
            List<double[]> lin = new ArrayList<double[]>();
            List<Double> cst = new ArrayList<Double>();
            List<int[]> bilIdx = new ArrayList<int[]>();
            List<Double> bilCoef = new ArrayList<Double>();
            List<Object[]> nlt = new ArrayList<Object[]>();
            List<Object[]> mnl = new ArrayList<Object[]>();
            int k = 0;
            for (int a = 0; a < NA; a++) {
                double[] r = new double[NVAR];
                r[col("Q", a)] = 1.0;
                lin.add(r);
                cst.add(0.0);
                bilIdx.add(new int[]{k, col("Xa", a), col("W", a)});
                bilCoef.add(-1.0);
                k++;
            }
            for (int c = 0; c < NC; c++) {
                double[] r = new double[NVAR];
                r[col("Qt", c)] = 1.0;
                lin.add(r);
                cst.add(0.0);
                bilIdx.add(new int[]{k, col("Xc", c), col("R", c)});
                bilCoef.add(-1.0);
                k++;
            }
            for (int c = 0; c < NC; c++) {
                double[] r = new double[NVAR];
                r[col("BC", c)] = 1.0;
                lin.add(r);
                cst.add(0.0);
                bilIdx.add(new int[]{k, col("Xc", c), sent(CALL_ENTRY[c])});
                bilCoef.add(-1.0);
                k++;
            }
            for (int ri = 0; ri < NR; ri++) {
                int e = REF_ENTRY[ri];
                double[] r = new double[NVAR];
                r[col("BR", ri)] = 1.0;
                lin.add(r);
                cst.add(0.0);
                bilIdx.add(new int[]{k, col("Xe", e), col("S", e)});
                bilCoef.add(-1.0);
                k++;
            }
            for (int e = 0; e < NE; e++) {
                if (BLOCKS_OF_ENTRY[e].length == 0) {
                    continue;
                }
                double[] r = new double[NVAR];
                r[col("S", e)] = 1.0;
                composeRow(r, SEQ_ACTS_OF_ENTRY[e], -1.0);
                lin.add(r);
                cst.add(0.0);
                for (int b : BLOCKS_OF_ENTRY[e]) {
                    double[][] A = new double[FORK_BRANCHES[b].length][NVAR];
                    for (int i = 0; i < FORK_BRANCHES[b].length; i++) {
                        composeRow(A[i], FORK_BRANCHES[b][i], 1.0);
                    }
                    mnl.add(new Object[]{k, -1.0, A, FORK_QUORUM[b]});
                }
                k++;
            }
            for (int h = 0; h < NH; h++) {
                if (HOST_DELAY[h]) {
                    continue;
                }
                int g = col("GH", GH_OF[h]);
                for (int a : ACTS_OF_HOST[h]) {
                    double[] r = new double[NVAR];
                    for (double[] jw : qbarHostTerms(h, a, -ACT_DEMAND[a])) {
                        r[(int) jw[0]] += jw[1];
                    }
                    lin.add(r);
                    cst.add(-ACT_DEMAND[a]);
                    bilIdx.add(new int[]{k, col("W", a), g});
                    bilCoef.add(1.0);
                    k++;
                }
            }
            for (int c = 0; c < NC; c++) {
                int e = CALL_ENTRY[c];
                int t = ENTRY_TASK[e];
                if (TASK_DELAY[t]) {
                    continue;
                }
                double[] r = new double[NVAR];
                r[col("S", e)] = -1.0;
                lin.add(r);
                cst.add(0.0);
                bilIdx.add(new int[]{k, col("R", c), col("GT", GT_OF[t])});
                bilCoef.add(1.0);
                for (double[] jw : qbarTaskTerms(t, c, -1.0)) {
                    bilIdx.add(new int[]{k, col("S", e), (int) jw[0]});
                    bilCoef.add(jw[1]);
                }
                k++;
            }
            for (int h : QD_HOSTS) {
                double[] r = new double[NVAR];
                r[col("GH", GH_OF[h])] = 1.0;
                lin.add(r);
                cst.add(0.0);
                double[] arow = new double[NVAR];
                for (int a : ACTS_OF_HOST[h]) {
                    arow[col("Q", a)] += HOST_DELTA[h];
                }
                nlt.add(new Object[]{k, HOST_RATE[h], -1.0, 1.0, arow});
                k++;
            }
            for (int t : QD_TASKS) {
                double[] r = new double[NVAR];
                r[col("GT", GT_OF[t])] = 1.0;
                lin.add(r);
                cst.add(0.0);
                double[] arow = new double[NVAR];
                for (int c : CALLS_INTO_TASK[t]) {
                    arow[col("Qt", c)] += TASK_DELTA[t];
                }
                nlt.add(new Object[]{k, TASK_RATE[t], -1.0, 1.0, arow});
                k++;
            }
            RES_LIN = lin.toArray(new double[0][]);
            RES_CONST = doubles(cst);
            NRES = RES_LIN.length;
            int nb = bilIdx.size();
            bilK = new int[nb];
            bilI = new int[nb];
            bilJ = new int[nb];
            bilC = new double[nb];
            for (int i = 0; i < nb; i++) {
                bilK[i] = bilIdx.get(i)[0];
                bilI[i] = bilIdx.get(i)[1];
                bilJ[i] = bilIdx.get(i)[2];
                bilC[i] = bilCoef.get(i);
            }
            int nn = nlt.size();
            nlK = new int[nn];
            nlF = new Rate[nn];
            nlS = new double[nn];
            nlC = new double[nn];
            nlA = new double[nn][];
            for (int i = 0; i < nn; i++) {
                Object[] o = nlt.get(i);
                nlK[i] = (Integer) o[0];
                nlF[i] = (Rate) o[1];
                nlS[i] = (Double) o[2];
                nlC[i] = (Double) o[3];
                nlA[i] = (double[]) o[4];
            }
            int nm = mnl.size();
            mnlK = new int[nm];
            mnlS = new double[nm];
            mnlQ = new int[nm];
            mnlA0 = new double[nm][];
            mnlA = new double[nm][][];
            for (int i = 0; i < nm; i++) {
                Object[] o = mnl.get(i);
                mnlK[i] = (Integer) o[0];
                mnlS[i] = (Double) o[1];
                mnlA[i] = (double[][]) o[2];
                mnlQ[i] = (Integer) o[3];
                mnlA0[i] = new double[mnlA[i].length];
            }
        }

        private void composeRow(double[] r, int[] acts, double sign) {
            for (int a : acts) {
                r[col("W", a)] += sign * ACT_VISITS[a];
                for (int c : CALLS_OF_ACT[a]) {
                    r[col("R", c)] += sign * ACT_VISITS[a] * CALL_MEAN[c];
                }
            }
        }

        private static double tot(Collection<Integer> ts, double[] pop) {
            double tot = 0.0;
            for (int t : ts) {
                if (pop[t] == INF) {
                    return INF;
                }
                tot += pop[t];
            }
            return tot;
        }

        private static double delta(double tot) {
            if (tot == INF) {
                return 1.0;
            }
            return tot > 0 ? (tot - 1.0) / tot : 0.0;
        }

        /** Absolute column of variable BLOCK at index I. */
        public int col(String block, int i) {
            return OFFSET.get(block) + i;
        }

        /** Column of the entry's thread-seconds: SA when the model forks, else S. */
        public int sent(int e) {
            return NFORK > 0 ? col("SA", e) : col("S", e);
        }

        /** Size of variable block NAME. */
        public int blockSize(String name) {
            for (int i = 0; i < BLOCK_NAMES.length; i++) {
                if (BLOCK_NAMES[i].equals(name)) {
                    return BLOCK_SIZES[i];
                }
            }
            throw new IllegalArgumentException("no variable block " + name);
        }

        /** Variable block NAME of the iterate X. */
        public double[] block(double[] x, String name) {
            int off = OFFSET.get(name);
            return Arrays.copyOfRange(x, off, off + blockSize(name));
        }

        public List<String> varNames() {
            List<String> out = new ArrayList<String>();
            for (int b = 0; b < BLOCK_NAMES.length; b++) {
                String nm = BLOCK_NAMES[b];
                for (int i = 0; i < BLOCK_SIZES[b]; i++) {
                    String label;
                    if (nm.equals("Xe") || nm.equals("S") || nm.equals("SA")) {
                        label = ENTRIES[i];
                    } else if (nm.equals("Xa") || nm.equals("W") || nm.equals("Q")) {
                        label = ACTS[i];
                    } else if (nm.equals("BR")) {
                        label = TASKS[REF_TASKS[i]];
                    } else if (nm.equals("GH")) {
                        label = HOSTS[QD_HOSTS[i]];
                    } else if (nm.equals("GT")) {
                        label = TASKS[QD_TASKS[i]];
                    } else {
                        label = CALLS[i];
                    }
                    out.add(nm + "[" + label + "]");
                }
            }
            return out;
        }

        /** g times the arrival-instant estimate at host H for activity A, as (column, coefficient) pairs. */
        public List<double[]> qbarHostTerms(int h, int a, double g) {
            List<double[]> out = new ArrayList<double[]>();
            for (int ap : ACTS_OF_HOST[h]) {
                out.add(new double[]{col("Q", ap), g});
            }
            double pop = TASK_POP[ACT_TASK[a]];
            if (pop != INF && pop > 0) {
                for (int ap : SIBLING_ACTS[a]) {
                    out.add(new double[]{col("Q", ap), -g / pop});
                }
            }
            return out;
        }

        public List<double[]> qbarTaskTerms(int t, int c, double g) {
            List<double[]> out = new ArrayList<double[]>();
            for (int cp : CALLS_INTO_TASK[t]) {
                out.add(new double[]{col("Qt", cp), g});
            }
            double pop = TASK_POP[CALL_CALLER_TASK[c]];
            if (pop != INF && pop > 0) {
                for (int cp : SIBLING_CALLS[c]) {
                    out.add(new double[]{col("Qt", cp), -g / pop});
                }
            }
            return out;
        }

        // ---------------- evaluation ----------------

        private double[] mnlArgs(int i, double[] x) {
            double[][] A = mnlA[i];
            double[] u = new double[A.length];
            for (int r = 0; r < A.length; r++) {
                u[r] = mnlA0[i][r] + dot(A[r], x);
            }
            return u;
        }

        public double[] residuals(double[] x) {
            double[] r = new double[NRES];
            for (int k = 0; k < NRES; k++) {
                r[k] = RES_CONST[k] + dot(RES_LIN[k], x);
            }
            for (int i = 0; i < bilK.length; i++) {
                r[bilK[i]] += bilC[i] * x[bilI[i]] * x[bilJ[i]];
            }
            for (int i = 0; i < nlK.length; i++) {
                double u = dot(nlA[i], x) + nlC[i];
                r[nlK[i]] += nlS[i] * rateReal(nlF[i], u);
            }
            for (int i = 0; i < mnlK.length; i++) {
                r[mnlK[i]] += mnlS[i] * fjOrdstatExp(mnlArgs(i, x), mnlQ[i]);
            }
            return r;
        }

        public double[][] jacobian(double[] x) {
            double[][] J = new double[NRES][];
            for (int k = 0; k < NRES; k++) {
                J[k] = RES_LIN[k].clone();
            }
            for (int i = 0; i < bilK.length; i++) {
                J[bilK[i]][bilI[i]] += bilC[i] * x[bilJ[i]];
                J[bilK[i]][bilJ[i]] += bilC[i] * x[bilI[i]];
            }
            for (int i = 0; i < nlK.length; i++) {
                double u = dot(nlA[i], x) + nlC[i];
                double d = nlS[i] * drate(nlF[i], u);
                for (int j = 0; j < NVAR; j++) {
                    J[nlK[i]][j] += d * nlA[i][j];
                }
            }
            for (int i = 0; i < mnlK.length; i++) {
                double[] g = mgrad(mnlArgs(i, x), mnlQ[i]);
                double[][] A = mnlA[i];
                for (int j = 0; j < NVAR; j++) {
                    double s = 0.0;
                    for (int r = 0; r < A.length; r++) {
                        s += g[r] * A[r][j];
                    }
                    J[mnlK[i]][j] += mnlS[i] * s;
                }
            }
            return J;
        }

        public double objective(double[] x) {
            double[] r = residuals(x);
            return dot(r, r);
        }

        // ---------------- starting point ----------------

        public double qdPopHost(double[] Q, int h) {
            double s = 0.0;
            for (int a : ACTS_OF_HOST[h]) {
                s += Q[a];
            }
            return 1.0 + HOST_DELTA[h] * s;
        }

        public double qdPopTask(double[] Qt, int t) {
            double s = 0.0;
            for (int c : CALLS_INTO_TASK[t]) {
                s += Qt[c];
            }
            return 1.0 + TASK_DELTA[t] * s;
        }

        public double qbarHost(double[] Q, int h, int a) {
            double pop = TASK_POP[ACT_TASK[a]];
            double tot = 0.0;
            for (int ap : ACTS_OF_HOST[h]) {
                tot += Q[ap];
            }
            double own = 0.0;
            for (int ap : SIBLING_ACTS[a]) {
                own += Q[ap];
            }
            return tot - ((pop != INF && pop > 0) ? own / pop : 0.0);
        }

        public double qbarTask(double[] Qt, int t, int c) {
            double pop = TASK_POP[CALL_CALLER_TASK[c]];
            double tot = 0.0;
            for (int cp : CALLS_INTO_TASK[t]) {
                tot += Qt[cp];
            }
            double own = 0.0;
            for (int cp : SIBLING_CALLS[c]) {
                own += Qt[cp];
            }
            return tot - ((pop != INF && pop > 0) ? own / pop : 0.0);
        }

        private double compose(int[] acts, double[] W, double[] R) {
            double s = 0.0;
            for (int a : acts) {
                s += ACT_VISITS[a] * W[a];
                for (int c : CALLS_OF_ACT[a]) {
                    s += ACT_VISITS[a] * CALL_MEAN[c] * R[c];
                }
            }
            return s;
        }

        /** One pass of the relations at the given queue lengths: {W, S, SA, R, Xe, Xa, Xc}. */
        double[][] sweep(double[] Q, double[] Qt) {
            double[] W = new double[NA];
            for (int h = 0; h < NH; h++) {
                for (int a : ACTS_OF_HOST[h]) {
                    if (HOST_DELAY[h]) {
                        W[a] = ACT_DEMAND[a];
                    } else {
                        W[a] = ACT_DEMAND[a] * (1.0 + qbarHost(Q, h, a)) / rateReal(HOST_RATE[h], qdPopHost(Q, h));
                    }
                }
            }
            double[] S = new double[NE];
            double[] SA = new double[NE];
            double[] R = new double[NC];
            for (int e : ENTRY_ORDER) {
                SA[e] = compose(ACTS_OF_ENTRY[e], W, R);
                if (BLOCKS_OF_ENTRY[e].length > 0) {
                    double s = compose(SEQ_ACTS_OF_ENTRY[e], W, R);
                    for (int b : BLOCKS_OF_ENTRY[e]) {
                        double[] m = new double[FORK_BRANCHES[b].length];
                        for (int i = 0; i < m.length; i++) {
                            m[i] = compose(FORK_BRANCHES[b][i], W, R);
                        }
                        s += fjOrdstatExp(m, FORK_QUORUM[b]);
                    }
                    S[e] = s;
                } else {
                    S[e] = SA[e];
                }
                int t = ENTRY_TASK[e];
                for (int c : CALLS_INTO_ENTRY[e]) {
                    if (TASK_DELAY[t]) {
                        R[c] = S[e];
                    } else {
                        R[c] = S[e] * (1.0 + qbarTask(Qt, t, c)) / rateReal(TASK_RATE[t], qdPopTask(Qt, t));
                    }
                }
            }
            double[] Xe = new double[NE];
            double[] Xa = new double[NA];
            double[] Xc = new double[NC];
            for (int ri = 0; ri < NR; ri++) {
                int t = REF_TASKS[ri];
                int e = REF_ENTRY[ri];
                double cyc = TASK_THINK[t] + S[e];
                Xe[e] = cyc > 0 ? TASK_MULT[t] / cyc : 0.0;
            }
            for (int i = ENTRY_ORDER.length - 1; i >= 0; i--) {
                int e = ENTRY_ORDER[i];
                if (!TASK_ISREF[ENTRY_TASK[e]]) {
                    double s = 0.0;
                    for (int c : CALLS_INTO_ENTRY[e]) {
                        s += Xc[c];
                    }
                    Xe[e] = s;
                }
                for (int a : ACTS_OF_ENTRY[e]) {
                    Xa[a] = ACT_VISITS[a] * Xe[e];
                    for (int c : CALLS_OF_ACT[a]) {
                        Xc[c] = CALL_MEAN[c] * Xa[a];
                    }
                }
            }
            return new double[][]{W, S, SA, R, Xe, Xa, Xc};
        }

        /**
         * A point satisfying every linear relation, after WARM fixed-point sweeps of
         * the QD-AMVA laws, python's {@code initial_point}.
         */
        public double[] initialPoint(int warm) {
            double[] Q = new double[NA];
            double[] Qt = new double[NC];
            double[][] s = null;
            for (int it = 0; it < Math.max(0, warm) + 1; it++) {
                s = sweep(Q, Qt);
                double[] W = s[0];
                double[] R = s[3];
                double[] Xa = s[5];
                double[] Xc = s[6];
                for (int a = 0; a < NA; a++) {
                    Q[a] = Xa[a] * W[a];
                }
                for (int c = 0; c < NC; c++) {
                    Qt[c] = Xc[c] * R[c];
                }
            }
            s = sweep(Q, Qt);
            double[] W = s[0];
            double[] S = s[1];
            double[] SA = s[2];
            double[] R = s[3];
            double[] Xe = s[4];
            double[] Xa = s[5];
            double[] Xc = s[6];
            double[] x = new double[NVAR];
            System.arraycopy(Xe, 0, x, OFFSET.get("Xe"), NE);
            System.arraycopy(Xa, 0, x, OFFSET.get("Xa"), NA);
            System.arraycopy(Xc, 0, x, OFFSET.get("Xc"), NC);
            System.arraycopy(W, 0, x, OFFSET.get("W"), NA);
            System.arraycopy(S, 0, x, OFFSET.get("S"), NE);
            if (NFORK > 0) {
                System.arraycopy(SA, 0, x, OFFSET.get("SA"), NE);
            }
            System.arraycopy(R, 0, x, OFFSET.get("R"), NC);
            double[] Qs = warm != 0 ? Q : new double[NA];
            double[] Qts = warm != 0 ? Qt : new double[NC];
            System.arraycopy(Qs, 0, x, OFFSET.get("Q"), NA);
            System.arraycopy(Qts, 0, x, OFFSET.get("Qt"), NC);
            for (int c = 0; c < NC; c++) {
                x[col("BC", c)] = Xc[c] * SA[CALL_ENTRY[c]];
            }
            for (int ri = 0; ri < NR; ri++) {
                int e = REF_ENTRY[ri];
                x[col("BR", ri)] = Xe[e] * S[e];
            }
            for (int h : QD_HOSTS) {
                x[col("GH", GH_OF[h])] = rateReal(HOST_RATE[h], qdPopHost(Qs, h));
            }
            for (int t : QD_TASKS) {
                x[col("GT", GT_OF[t])] = rateReal(TASK_RATE[t], qdPopTask(Qts, t));
            }
            return x;
        }

        // ---------------- solve ----------------

        private double[] eqResidual(double[] x) {
            double[] f = new double[AEQ.length];
            for (int i = 0; i < AEQ.length; i++) {
                f[i] = dot(AEQ[i], x) - BEQ[i];
            }
            return f;
        }

        private double maxUbViolation(double[] x) {
            double m = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < AUB.length; i++) {
                m = Math.max(m, dot(AUB[i], x) - BUB[i]);
            }
            return m;
        }

        /**
         * Newton on the square system [residuals; AEQ x - BEQ] = 0, each step the
         * minimum-norm least-squares solution, python's {@code polish}.
         */
        public double[] polish(double[] x0, int iters) {
            double[] x = x0.clone();
            double[] best = x.clone();
            double bobj = objective(x);
            double scale = x.length > 0 ? 1.0 + maxAbs(x) : 1.0;
            for (int it = 0; it < iters; it++) {
                double[] res = residuals(x);
                double[] eq = eqResidual(x);
                double[][] J = jacobian(x);
                int m = NRES + AEQ.length;
                double[][] JF = new double[m][];
                double[] F = new double[m];
                for (int k = 0; k < NRES; k++) {
                    JF[k] = J[k];
                    F[k] = -res[k];
                }
                for (int i = 0; i < AEQ.length; i++) {
                    JF[NRES + i] = AEQ[i];
                    F[NRES + i] = -eq[i];
                }
                double[] dx = lstsq(JF, F, NVAR);
                for (int i = 0; i < NVAR; i++) {
                    x[i] += dx[i];
                }
                if (min(x) < -1e-6 * scale) {
                    break;
                }
                if (AUB.length > 0 && maxUbViolation(x) > 1e-6 * scale) {
                    break;
                }
                double obj = objective(x);
                if (obj < bobj) {
                    best = x.clone();
                    bobj = obj;
                }
                if (norm(dx) <= 1e-14 * (1.0 + norm(x))) {
                    break;
                }
            }
            for (int i = 0; i < best.length; i++) {
                best[i] = Math.max(best[i], 0.0);
            }
            return best;
        }

        public double[] polish(double[] x0) {
            return polish(x0, 50);
        }

        /** A root of the square system, feasible to the bounds and the inequalities. */
        public boolean solved(double[] x) {
            double scale = 1.0 + (x.length > 0 ? maxAbs(x) : 0.0);
            if (x.length > 0 && min(x) < -1e-9 * scale) {
                return false;
            }
            if (AUB.length > 0 && maxUbViolation(x) > 1e-7 * scale) {
                return false;
            }
            if (AEQ.length > 0 && maxAbs(eqResidual(x)) > 1e-9 * scale) {
                return false;
            }
            return NRES == 0 || maxAbs(residuals(x)) <= 1e-10 * scale;
        }

        /**
         * Newton from an escalating warm start (WARM, then 5, 20 and 100 sweeps),
         * python's {@code solve}; when no rung reaches a root, the projected
         * Levenberg-Marquardt fallback from the best rung's start, then a polish.
         */
        public Result solve(int warm, int maxiter) {
            List<Integer> ladder = new ArrayList<Integer>();
            ladder.add(Math.max(0, warm));
            for (int w : new int[]{5, 20, 100}) {
                if (w > warm) {
                    ladder.add(w);
                }
            }
            double[] bestX0 = null;
            double bestObj = Double.POSITIVE_INFINITY;
            for (int w : ladder) {
                double[] x0 = initialPoint(w);
                double[] x = polish(x0);
                if (solved(x)) {
                    return new Result(x, "Newton polish reached a feasible root from " + w + " warm sweep"
                            + (w == 1 ? "" : "s") + ".", 0, true);
                }
                double obj = objective(x0);
                if (obj < bestObj) {
                    bestX0 = x0;
                    bestObj = obj;
                }
            }
            if (bestX0 == null) {
                bestX0 = initialPoint(ladder.get(0));
            }
            LmTrace lm = lmFallback(bestX0, maxiter);
            double[] x = polish(lm.x);
            return new Result(x, "Newton found no feasible root from " + ladder.get(ladder.size() - 1)
                    + " warm sweeps; projected Levenberg-Marquardt ran " + lm.iterations
                    + " iterations, then Newton polished.", lm.iterations, false);
        }

        /** The merit the fallback descends: residuals, equality and inequality violations squared. */
        public double merit(double[] x) {
            double[] r = residuals(x);
            double[] eq = eqResidual(x);
            double phi = dot(r, r) + dot(eq, eq);
            for (int i = 0; i < AUB.length; i++) {
                double v = Math.max(0.0, dot(AUB[i], x) - BUB[i]);
                phi += v * v;
            }
            return phi;
        }

        /**
         * Projected Levenberg-Marquardt on {@link #merit} over x &gt;= 0, the fallback
         * the MATLAB, JAR and C++ ports share in place of python's trust-constr.
         */
        public LmTrace lmFallback(double[] x0, int maxiter) {
            double[] x = new double[NVAR];
            for (int i = 0; i < NVAR; i++) {
                x[i] = Math.max(x0[i], 0.0);
            }
            List<Double> trace = new ArrayList<Double>();
            double phi = merit(x);
            trace.add(phi);
            double mu = -1;
            int it = 0;
            while (it < maxiter && phi > 1e-30) {
                it++;
                double[] res = residuals(x);
                double[] eq = eqResidual(x);
                double[][] J = jacobian(x);
                List<double[]> rows = new ArrayList<double[]>();
                List<Double> G = new ArrayList<Double>();
                for (int k = 0; k < NRES; k++) {
                    rows.add(J[k]);
                    G.add(res[k]);
                }
                for (int i = 0; i < AEQ.length; i++) {
                    rows.add(AEQ[i]);
                    G.add(eq[i]);
                }
                for (int i = 0; i < AUB.length; i++) {
                    double v = dot(AUB[i], x) - BUB[i];
                    if (v > 0) {
                        rows.add(AUB[i]);
                        G.add(v);
                    }
                }
                double[][] JtJ = new double[NVAR][NVAR];
                double[] JtG = new double[NVAR];
                for (int r = 0; r < rows.size(); r++) {
                    double[] row = rows.get(r);
                    double g = G.get(r);
                    for (int i = 0; i < NVAR; i++) {
                        if (row[i] == 0) {
                            continue;
                        }
                        JtG[i] += row[i] * g;
                        for (int j = 0; j < NVAR; j++) {
                            JtJ[i][j] += row[i] * row[j];
                        }
                    }
                }
                if (mu < 0) {
                    double dmax = 0.0;
                    for (int i = 0; i < NVAR; i++) {
                        dmax = Math.max(dmax, JtJ[i][i]);
                    }
                    mu = 1e-3 * (dmax > 0 ? dmax : 1.0);
                }
                boolean accepted = false;
                boolean tiny = false;
                while (!accepted) {
                    double[][] M = new double[NVAR][NVAR];
                    double[] rhs = new double[NVAR];
                    for (int i = 0; i < NVAR; i++) {
                        System.arraycopy(JtJ[i], 0, M[i], 0, NVAR);
                        M[i][i] += mu;
                        rhs[i] = -JtG[i];
                    }
                    double[] d = solveSpd(M, rhs);
                    if (d == null || norm(d) <= 1e-14 * (1.0 + norm(x))) {
                        tiny = true;
                        break;
                    }
                    double[] xn = new double[NVAR];
                    for (int i = 0; i < NVAR; i++) {
                        xn[i] = Math.max(x[i] + d[i], 0.0);
                    }
                    double pn = merit(xn);
                    if (pn < phi) {
                        x = xn;
                        phi = pn;
                        mu /= 3.0;
                        accepted = true;
                        trace.add(phi);
                    } else {
                        mu *= 2.0;
                        if (mu > 1e300) {
                            tiny = true;
                            break;
                        }
                    }
                }
                if (tiny) {
                    break;
                }
            }
            return new LmTrace(x, it, trace);
        }
    }

    // ------------------------------------------------------------------
    // dense helpers
    // ------------------------------------------------------------------

    static int[] ints(List<Integer> l) {
        int[] out = new int[l.size()];
        for (int i = 0; i < out.length; i++) {
            out[i] = l.get(i);
        }
        return out;
    }

    static double[] doubles(List<Double> l) {
        double[] out = new double[l.size()];
        for (int i = 0; i < out.length; i++) {
            out[i] = l.get(i);
        }
        return out;
    }

    static double dot(double[] a, double[] b) {
        double s = 0.0;
        for (int i = 0; i < a.length; i++) {
            s += a[i] * b[i];
        }
        return s;
    }

    static double norm(double[] a) {
        return Math.sqrt(dot(a, a));
    }

    static double maxAbs(double[] a) {
        double m = 0.0;
        for (double v : a) {
            m = Math.max(m, Math.abs(v));
        }
        return m;
    }

    static double min(double[] a) {
        double m = Double.POSITIVE_INFINITY;
        for (double v : a) {
            m = Math.min(m, v);
        }
        return m;
    }

    /**
     * Minimum-norm least-squares solution of A x = b, numpy's {@code lstsq} with
     * its default cutoff: singular values at or below eps*max(m,n)*s_max are dropped.
     */
    static double[] lstsq(double[][] A, double[] b, int n) {
        int m = A.length;
        if (m == 0 || n == 0) {
            return new double[n];
        }
        RealMatrix M = new Array2DRowRealMatrix(A, false);
        SingularValueDecomposition svd = new SingularValueDecomposition(M);
        double[] s = svd.getSingularValues();
        RealMatrix U = svd.getU();
        RealMatrix V = svd.getV();
        double smax = 0.0;
        for (double v : s) {
            smax = Math.max(smax, v);
        }
        double tol = Math.ulp(1.0) * Math.max(m, n) * smax;
        double[] x = new double[n];
        for (int k = 0; k < s.length; k++) {
            if (s[k] <= tol) {
                continue;
            }
            double c = 0.0;
            for (int i = 0; i < m; i++) {
                c += U.getEntry(i, k) * b[i];
            }
            c /= s[k];
            for (int j = 0; j < n; j++) {
                x[j] += V.getEntry(j, k) * c;
            }
        }
        return x;
    }

    /** Solve a symmetric positive-definite system by Cholesky; null when it is not. */
    static double[] solveSpd(double[][] M, double[] b) {
        int n = b.length;
        double[][] L = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double s = M[i][j];
                for (int k = 0; k < j; k++) {
                    s -= L[i][k] * L[j][k];
                }
                if (i == j) {
                    if (!(s > 0) || Double.isInfinite(s)) {
                        return null;
                    }
                    L[i][i] = Math.sqrt(s);
                } else {
                    L[i][j] = s / L[j][j];
                }
            }
        }
        double[] y = new double[n];
        for (int i = 0; i < n; i++) {
            double s = b[i];
            for (int k = 0; k < i; k++) {
                s -= L[i][k] * y[k];
            }
            y[i] = s / L[i][i];
        }
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double s = y[i];
            for (int k = i + 1; k < n; k++) {
                s -= L[k][i] * x[k];
            }
            x[i] = s / L[i][i];
        }
        return x;
    }
}

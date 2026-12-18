/**
 * Fork-join visits from an auxiliary single-token Petri net.
 *
 * One net per closed set of parent states of a chain, carrying ONE parent
 * token, so the net follows a single job through the fork-join structure and
 * its place throughputs, read against the reference station, ARE the visits
 * per parent cycle. The net is solved on its marking graph by default
 * ("marking"); "ctmc" hands the same net to SolverCTMC, which carries the
 * enabling state of every transition beside the marking and so needs many times
 * the states for the same visits. A class with a spawn (sn.classspawn) emits a
 * token of the spawned class at the station it leaves; the spawned token walks
 * first and the trigger's continuation waits until every surplus token has
 * died at the Sink or at a node it cannot leave. See
 * matlab/src/api/sn/sn_fj_visits_spn.m, of which this is a port.
 */
package jline.api.sn;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import jline.lang.ClosedClass;
import jline.lang.Mode;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.RoutingMatrix;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.ForkNodeParam;
import jline.lang.nodeparam.JoinNodeParam;
import jline.lang.nodes.Node;
import jline.lang.nodes.Place;
import jline.lang.nodes.Transition;
import jline.lang.processes.DiscreteSampler;
import jline.lang.processes.Exp;
import jline.solvers.NetworkAvgTable;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.SolverCTMC;
import jline.util.matrix.Matrix;

import static jline.api.mc.Ctmc_solve.ctmc_solve;

public final class SnFjVisitsSpn {

    private SnFjVisitsSpn() {
    }

    /** What the net of one chain produced. */
    public static final class Result {
        /** ARRIVALS at each node per parent cycle (a Join carries its task inflow), nnodes x nclasses. */
        public Matrix nodevisits;
        /** DEPARTURES per parent cycle (a Join releases one parent), nstateful x nclasses. */
        public Matrix visits;
        /** "ok", "empty", or the reason the net could not be solved. */
        public String status = "ok";
    }

    private static final class ModeSpec {
        double rate;
        List<String> inNames = new ArrayList<String>();
        List<Integer> inCounts = new ArrayList<Integer>();
        List<String> outNames = new ArrayList<String>();
        List<Integer> outCounts = new ArrayList<Integer>();
        boolean inh;

        ModeSpec(double rate, boolean inh) {
            this.rate = rate;
            this.inh = inh;
        }

        ModeSpec in(String name, int n) {
            inNames.add(name);
            inCounts.add(Integer.valueOf(n));
            return this;
        }

        ModeSpec out(String name, int n) {
            outNames.add(name);
            outCounts.add(Integer.valueOf(n));
            return this;
        }
    }

    private static final class TransSpec {
        String name;
        List<ModeSpec> modes = new ArrayList<ModeSpec>();

        TransSpec(String name) {
            this.name = name;
        }
    }

    private static final class Ticket {
        int join;
        String name;
        int ntot;
        int cls;
    }

    /**
     * Node visits per chain: ARRIVALS per parent cycle, nnodes x nclasses.
     *
     * @throws RuntimeException if the net of a chain cannot be solved
     */
    public static List<Matrix> snFjVisitsSpn(NetworkStruct sn) {
        return snFjVisitsSpn(sn, "marking");
    }

    public static List<Matrix> snFjVisitsSpn(NetworkStruct sn, String method) {
        List<Result> res = snFjVisitsSpnChains(sn, method);
        List<Matrix> out = new ArrayList<Matrix>();
        for (int c = 0; c < res.size(); c++) {
            String st = res.get(c).status;
            if (!"ok".equals(st) && !"empty".equals(st)) {
                throw new RuntimeException("snFjVisitsSpn: chain " + c + ": " + st);
            }
            out.add(res.get(c).nodevisits);
        }
        return out;
    }

    /** One {@link Result} per chain. */
    public static List<Result> snFjVisitsSpnChains(NetworkStruct sn) {
        return snFjVisitsSpnChains(sn, "marking");
    }

    /**
     * Overwrite sn.visits of every chain that crosses a Fork with the
     * departures per parent cycle. A chain whose net cannot be solved keeps
     * the visits it had; the returned list names it.
     */
    public static List<String> snFjVisitsSpnApply(NetworkStruct sn) {
        List<String> unsolved = new ArrayList<String>();
        boolean anyFork = false;
        for (int i = 0; i < sn.nnodes; i++) anyFork = anyFork || sn.nodetype.get(i) == NodeType.Fork;
        if (!anyFork) return unsolved;
        List<Result> res = snFjVisitsSpnChains(sn, "marking");
        for (int c = 0; c < res.size(); c++) {
            Result rc = res.get(c);
            if ("empty".equals(rc.status)) continue;
            if (!"ok".equals(rc.status)) {
                unsolved.add("chain " + c + ": " + rc.status);
                continue;
            }
            boolean crosses = false;
            for (int i = 0; i < sn.nnodes; i++) {
                if (sn.nodetype.get(i) != NodeType.Fork) continue;
                for (int s = 0; s < sn.nclasses; s++) crosses = crosses || rc.nodevisits.get(i, s) > 0;
            }
            if (!crosses) continue;
            Matrix v = sn.visits.get(Integer.valueOf(c));
            Matrix inchainC = sn.inchain.get(c);
            if (v == null || inchainC == null) continue;
            for (int k = 0; k < inchainC.length(); k++) {
                int s = (int) inchainC.get(k);
                for (int isf = 0; isf < sn.nstateful; isf++) v.set(isf, s, rc.visits.get(isf, s));
            }
        }
        return unsolved;
    }

    /** One {@link Result} per chain; method is "marking" or "ctmc". */
    public static List<Result> snFjVisitsSpnChains(NetworkStruct sn, String method) {
        int I = sn.nnodes;
        int K = sn.nclasses;
        Matrix refstatchain = SnGetRefstatChain.snGetRefstatChain(sn, sn.inchain);
        // a spawn fires on a SERVICE completion, so only at a station
        int[] spawn = new int[K];
        for (int r = 0; r < K; r++) {
            spawn[r] = (sn.classspawn != null && r < sn.classspawn.length()) ? (int) sn.classspawn.get(r) : -1;
        }
        boolean[] isst = new boolean[I];
        for (int i = 0; i < I; i++) isst[i] = sn.nodeToStation.get(i) >= 0;
        List<Result> out = new ArrayList<Result>();
        for (int c = 0; c < sn.nchains; c++) {
            Result res = new Result();
            Matrix nv = new Matrix(I, K);
            Matrix dep = new Matrix(I, K);
            Matrix inchainC = sn.inchain.get(c);
            int nin = (inchainC == null) ? 0 : inchainC.length();
            int[] inchain = new int[nin];
            for (int k = 0; k < nin; k++) inchain[k] = (int) inchainC.get(k);
            int anchor = (int) sn.stationToNode.get((int) refstatchain.get(c));
            // one net per closed set of parent states: under parent-class
            // release a chain can split into classes that never exchange a parent
            boolean[][] covered = new boolean[I][K];
            List<int[]> starts = new ArrayList<int[]>();
            List<boolean[][]> seens = new ArrayList<boolean[][]>();
            List<Double> weights = new ArrayList<Double>();
            for (int k = 0; k < nin; k++) {
                int r = inchain[k];
                int i0 = (int) sn.stationToNode.get((int) sn.refstat.get(r));
                if (covered[i0][r] || rowSum(sn, i0, r) <= 0) continue;
                boolean[][] seen = component(sn, i0, r, spawn, isst);
                double w = 0;
                for (int q = 0; q < nin; q++) {
                    int rq = inchain[q];
                    int iq = (int) sn.stationToNode.get((int) sn.refstat.get(rq));
                    double nj = sn.njobs.get(rq);
                    if (seen[iq][rq] && !covered[iq][rq] && !Double.isInfinite(nj) && !Double.isNaN(nj)) w += nj;
                }
                for (int i = 0; i < I; i++)
                    for (int s = 0; s < K; s++) covered[i][s] = covered[i][s] || seen[i][s];
                starts.add(new int[]{i0, r});
                seens.add(seen);
                weights.add(Double.valueOf(w));
            }
            // a closed chain with no job of its own (one fed only by
            // classspawn) has no parent to follow; its spawner's net walks it
            boolean closed = true;
            double pop = 0;
            for (int k = 0; k < nin; k++) {
                double nj = sn.njobs.get(inchain[k]);
                if (Double.isInfinite(nj) || Double.isNaN(nj)) closed = false;
                else pop += nj;
            }
            if (starts.isEmpty() || (closed && pop <= 0)) {
                res.status = "empty";
            } else {
                double wtot = 0;
                for (Double w : weights) wtot += w.doubleValue();
                for (int k = 0; k < starts.size(); k++) {
                    if (wtot > 0 && weights.get(k).doubleValue() <= 0) continue; // no job starts here: its share is zero
                    Matrix nvk = new Matrix(I, K);
                    Matrix depk = new Matrix(I, K);
                    String st = solveComponent(sn, starts.get(k), seens.get(k), anchor, inchain, nvk, depk, method,
                            spawn, isst);
                    if (!"ok".equals(st)) {
                        res.status = st;
                        nv = new Matrix(I, K);
                        dep = new Matrix(I, K);
                        break;
                    }
                    double share = (wtot > 0) ? weights.get(k).doubleValue() / wtot : 1.0 / starts.size();
                    for (int i = 0; i < I; i++) {
                        for (int s = 0; s < K; s++) {
                            nv.set(i, s, nv.get(i, s) + share * nvk.get(i, s));
                            dep.set(i, s, dep.get(i, s) + share * depk.get(i, s));
                        }
                    }
                }
            }
            res.nodevisits = nv;
            res.visits = new Matrix(sn.nstateful, K);
            for (int isf = 0; isf < sn.nstateful; isf++) {
                int nd = (int) sn.statefulToNode.get(isf);
                for (int s = 0; s < K; s++) res.visits.set(isf, s, dep.get(nd, s));
            }
            out.add(res);
        }
        return out;
    }

    private static double rowSum(NetworkStruct sn, int i, int r) {
        int K = sn.nclasses;
        double s = 0;
        for (int y = 0; y < sn.nnodes * K; y++) s += sn.rtnodes.get(i * K + r, y);
        return s;
    }

    /** States (node, class) a parent token starting at (i0, r0), and the tokens it spawns, can occupy. */
    private static boolean[][] component(NetworkStruct sn, int i0, int r0, int[] spawn, boolean[] isst) {
        int I = sn.nnodes;
        int K = sn.nclasses;
        boolean[][] seen = new boolean[I][K];
        List<int[]> todo = new ArrayList<int[]>();
        todo.add(new int[]{i0, r0});
        while (!todo.isEmpty()) {
            int[] x = todo.remove(todo.size() - 1);
            if (seen[x[0]][x[1]]) continue;
            seen[x[0]][x[1]] = true;
            for (int y = 0; y < I * K; y++) {
                if (sn.rtnodes.get(x[0] * K + x[1], y) > 0) todo.add(new int[]{y / K, y % K});
            }
            if (spawn[x[1]] >= 0 && isst[x[0]]) todo.add(new int[]{x[0], spawn[x[1]]});
            if (sn.nodetype.get(x[0]) == NodeType.Fork) {
                // the parent reappears at the paired Join in ITS class
                for (int jn = 0; jn < I; jn++) {
                    if (sn.fj.get(x[0], jn) > 0) todo.add(new int[]{jn, x[1]});
                }
            }
        }
        return seen;
    }

    /** (ntasks, prob) pairs for the link Fork f -> node j in class r, ascending in ntasks. */
    private static TreeMap<Integer, Double> linkDist(NetworkStruct sn, int f, int r, int j) {
        int n = 1;
        double pr = 1.0;
        TreeMap<Integer, Double> base = new TreeMap<Integer, Double>();
        Object po = (sn.nodeparam != null) ? sn.nodeparam.get(sn.nodes.get(f)) : null;
        if (po instanceof ForkNodeParam) {
            ForkNodeParam fp = (ForkNodeParam) po;
            DiscreteSampler dist = (fp.fanOutDist != null) ? fp.fanOutDist[j][r] : null;
            if (dist != null) {
                Matrix pv = (Matrix) dist.getParam(1).getValue();
                Matrix xv = (Matrix) dist.getParam(2).getValue();
                for (int e = 0; e < pv.length(); e++) {
                    if (pv.get(e) > 0) {
                        Integer key = Integer.valueOf((int) Math.round(xv.get(e)));
                        Double old = base.get(key);
                        base.put(key, Double.valueOf((old == null ? 0.0 : old.doubleValue()) + pv.get(e)));
                    }
                }
            } else if (fp.fanOutLink != null) {
                n = (int) Math.round(fp.fanOutLink.get(j, r));
            } else if (!Double.isNaN(fp.fanOut)) {
                n = (int) Math.round(fp.fanOut);
            }
            if (fp.fanOutProb != null) pr = fp.fanOutProb.get(j, r);
        }
        if (base.isEmpty()) base.put(Integer.valueOf(n), Double.valueOf(1.0));
        TreeMap<Integer, Double> out = new TreeMap<Integer, Double>();
        for (Map.Entry<Integer, Double> e : base.entrySet()) {
            out.put(e.getKey(), Double.valueOf(e.getValue().doubleValue() * pr));
        }
        if (pr < 1.0) {
            Double old = out.get(Integer.valueOf(0));
            out.put(Integer.valueOf(0), Double.valueOf((old == null ? 0.0 : old.doubleValue()) + (1.0 - pr)));
        }
        return out;
    }

    private static String inName(NetworkStruct sn, int i, int r) {
        return ((sn.nodetype.get(i) == NodeType.Join) ? "A" : "N") + i + "_" + r;
    }

    private static String outName(NetworkStruct sn, int i, int r) {
        return ((sn.nodetype.get(i) == NodeType.Join) ? "O" : "N") + i + "_" + r;
    }

    private static String solveComponent(NetworkStruct sn, int[] start, boolean[][] seen, int anchor,
                                         int[] inchain, Matrix nv, Matrix dep, String method,
                                         int[] spawn, boolean[] isst) {
        int I = sn.nnodes;
        int K = sn.nclasses;
        List<String> placeNames = new ArrayList<String>();
        List<TransSpec> trans = new ArrayList<TransSpec>();
        List<Ticket> tickets = new ArrayList<Ticket>();
        LinkedHashMap<String, String> pend = new LinkedHashMap<String, String>();
        LinkedHashMap<String, String> defer = new LinkedHashMap<String, String>(); // continuations of a spawn
        boolean kill = false;
        for (int i = 0; i < I; i++) {
            for (int r = 0; r < K; r++) {
                if (!seen[i][r]) continue;
                addPlace(placeNames, inName(sn, i, r));
                addPlace(placeNames, outName(sn, i, r));
            }
        }
        for (int i = 0; i < I; i++) {
            for (int r = 0; r < K; r++) {
                if (!seen[i][r]) continue;
                List<int[]> dests = new ArrayList<int[]>();
                List<Double> dprob = new ArrayList<Double>();
                for (int y = 0; y < I * K; y++) {
                    double p = sn.rtnodes.get(i * K + r, y);
                    if (p > 0) {
                        dests.add(new int[]{y / K, y % K});
                        dprob.add(Double.valueOf(p));
                    }
                }
                NodeType nt = sn.nodetype.get(i);
                if (nt == NodeType.Join) {
                    // an arrival in class r joins the common waiting place
                    addPlace(placeNames, "W" + i);
                    addPlace(placeNames, "Ctl");
                    TransSpec ta = new TransSpec("TA" + i + "_" + r);
                    ta.modes.add(new ModeSpec(1.0, false).in(inName(sn, i, r), 1).out("W" + i, 1).out("Ctl", 1));
                    trans.add(ta);
                }
                if (nt != NodeType.Fork) {
                    if (!dests.isEmpty() && spawn[r] >= 0 && isst[i]) {
                        // the spawned token walks; the continuation is deferred
                        // until the surplus token it adds (Kill) has died
                        String sp = inName(sn, i, spawn[r]);
                        addPlace(placeNames, "Kill");
                        kill = true;
                        TransSpec t = new TransSpec("T" + outName(sn, i, r));
                        for (int k = 0; k < dests.size(); k++) {
                            String tgt = inName(sn, dests.get(k)[0], dests.get(k)[1]);
                            String dn = "D" + tgt;
                            addPlace(placeNames, dn);
                            defer.put(dn, tgt);
                            t.modes.add(new ModeSpec(dprob.get(k).doubleValue(), false)
                                    .in(outName(sn, i, r), 1).out(sp, 1).out(dn, 1).out("Kill", 1));
                        }
                        trans.add(t);
                    } else if (!dests.isEmpty()) {
                        TransSpec t = new TransSpec("T" + outName(sn, i, r));
                        for (int k = 0; k < dests.size(); k++) {
                            // inh marks the Sink's wrap to the Source, held back while a
                            // sibling of a join-less fork is still to be absorbed
                            t.modes.add(new ModeSpec(dprob.get(k).doubleValue(), nt == NodeType.Sink)
                                    .in(outName(sn, i, r), 1)
                                    .out(inName(sn, dests.get(k)[0], dests.get(k)[1]), 1));
                        }
                        trans.add(t);
                    }
                    continue;
                }
                int jn = -1;
                int njn = 0;
                for (int j = 0; j < I; j++) {
                    if (sn.fj.get(i, j) > 0) {
                        if (jn < 0) jn = j;
                        njn++;
                    }
                }
                if (njn > 1) return "fork with several joins";
                List<List<Map.Entry<Integer, Double>>> dists = new ArrayList<List<Map.Entry<Integer, Double>>>();
                int nreal = 1;
                for (int k = 0; k < dests.size(); k++) {
                    List<Map.Entry<Integer, Double>> d =
                            new ArrayList<Map.Entry<Integer, Double>>(linkDist(sn, i, r, dests.get(k)[0]).entrySet());
                    dists.add(d);
                    nreal *= d.size();
                }
                TransSpec tf = new TransSpec("T" + outName(sn, i, r));
                for (int q = 0; q < nreal; q++) {
                    // the q-th realisation: one (count, prob) pair per link
                    int rem = q;
                    double prob = 1.0;
                    int ntot = 0;
                    ModeSpec md = new ModeSpec(1.0, false).in(outName(sn, i, r), 1);
                    for (int k = 0; k < dests.size(); k++) {
                        Map.Entry<Integer, Double> e = dists.get(k).get(rem % dists.get(k).size());
                        rem /= dists.get(k).size();
                        int n = e.getKey().intValue();
                        prob *= e.getValue().doubleValue();
                        ntot += n;
                        if (n > 0) {
                            // CONTROL: siblings wait in a pending place and move one
                            // at a time (Ctl + tokens in motion = 1)
                            String tgt = inName(sn, dests.get(k)[0], dests.get(k)[1]);
                            String pn = "P" + tgt;
                            addPlace(placeNames, pn);
                            md.out(pn, n);
                            pend.put(pn, tgt);
                        }
                    }
                    addPlace(placeNames, "Ctl");
                    md.out("Ctl", 1);
                    if (jn >= 0) {
                        Ticket tk = new Ticket();
                        tk.join = jn;
                        tk.name = "K" + i + "_" + r + "_" + q;
                        tk.ntot = ntot;
                        tk.cls = r;
                        addPlace(placeNames, tk.name);
                        tickets.add(tk);
                        md.out(tk.name, 1);
                    } else if (ntot > 1) {
                        // no join closes this fork: all siblings but one die at the Sink
                        addPlace(placeNames, "Kill");
                        kill = true;
                        md.out("Kill", ntot - 1);
                    }
                    md.rate = prob;
                    if (prob > 0) tf.modes.add(md);
                }
                trans.add(tf);
            }
        }
        Map<Integer, TransSpec> joinTrans = new TreeMap<Integer, TransSpec>();
        for (Ticket tk : tickets) {
            TransSpec tj = joinTrans.get(Integer.valueOf(tk.join));
            if (tj == null) {
                tj = new TransSpec("TJ" + tk.join);
                joinTrans.put(Integer.valueOf(tk.join), tj);
                addPlace(placeNames, "W" + tk.join);
            }
            double req = -1;
            Object po = (sn.nodeparam != null) ? sn.nodeparam.get(sn.nodes.get(tk.join)) : null;
            if (po instanceof JoinNodeParam) {
                JoinNodeParam jp = (JoinNodeParam) po;
                Double v = (jp.joinRequired != null) ? jp.joinRequired.get(sn.jobclasses.get(tk.cls)) : null;
                if (v != null) req = v.doubleValue();
            }
            if (tk.ntot < Math.max(req, 1)) continue; // the join can never fire on this realisation
            String o = "O" + tk.join + "_" + tk.cls;
            addPlace(placeNames, o);
            tj.modes.add(new ModeSpec(1.0, false).in(tk.name, 1).in("Ctl", 1).in("W" + tk.join, tk.ntot).out(o, 1));
        }
        trans.addAll(joinTrans.values());
        if (kill) {
            // a surplus token dies at the Sink or at a node it cannot leave
            TransSpec tk = new TransSpec("TKill");
            for (int i = 0; i < I; i++) {
                NodeType nt = sn.nodetype.get(i);
                for (int r = 0; r < K; r++) {
                    if (seen[i][r] && (nt == NodeType.Sink
                            || (nt != NodeType.Fork && nt != NodeType.Join && rowSum(sn, i, r) <= 0))) {
                        tk.modes.add(new ModeSpec(1.0, false).in(outName(sn, i, r), 1).in("Kill", 1).out("Ctl", 1));
                    }
                }
            }
            if (tk.modes.isEmpty()) return "surplus tokens with no Sink or end node to die at";
            addPlace(placeNames, "Ctl");
            trans.add(tk);
        }
        for (Map.Entry<String, String> e : pend.entrySet()) {
            TransSpec tp = new TransSpec("TP" + e.getKey());
            tp.modes.add(new ModeSpec(1.0, false).in(e.getKey(), 1).in("Ctl", 1).out(e.getValue(), 1));
            trans.add(tp);
        }
        for (Map.Entry<String, String> e : defer.entrySet()) {
            TransSpec td = new TransSpec("T" + e.getKey());
            td.modes.add(new ModeSpec(1.0, true).in(e.getKey(), 1).in("Ctl", 1).out(e.getValue(), 1));
            trans.add(td);
        }

        String startName = outName(sn, start[0], start[1]);
        Map<String, Double> tput = new HashMap<String, Double>();
        if (!"ctmc".equals(method)) {
            String st = tokenGame(trans, placeNames, startName, kill, tput);
            if (!"ok".equals(st)) return st;
        } else {
            String st = solveWithCtmc(trans, placeNames, startName, kill, tput);
            if (!"ok".equals(st)) return st;
        }
        double ref = 0;
        for (int r : inchain) {
            if (seen[anchor][r]) ref += tp(tput, outName(sn, anchor, r));
        }
        if (Double.isNaN(ref) || Double.isInfinite(ref) || ref < 1e-12) return "deadlock";
        for (int i = 0; i < I; i++) {
            for (int r = 0; r < K; r++) {
                if (!seen[i][r]) continue;
                nv.set(i, r, tp(tput, inName(sn, i, r)) / ref);
                dep.set(i, r, tp(tput, outName(sn, i, r)) / ref);
            }
        }
        return "ok";
    }

    /** Stationary place throughputs of the net, from its marking graph. */
    private static String tokenGame(List<TransSpec> trans, List<String> placeNames, String startName,
                                    boolean kill, Map<String, Double> tput) {
        final int maxStates = 10000;
        int P = placeNames.size();
        Map<String, Integer> idx = new HashMap<String, Integer>();
        for (int k = 0; k < P; k++) idx.put(placeNames.get(k), Integer.valueOf(k));
        List<ModeSpec> modes = new ArrayList<ModeSpec>();
        for (TransSpec ts : trans) {
            for (ModeSpec md : ts.modes) {
                if (md.rate > 0) modes.add(md);
            }
        }
        int kidx = idx.containsKey("Kill") ? idx.get("Kill").intValue() : -1;
        int[] m0 = new int[P];
        m0[idx.get(startName).intValue()] = 1;
        // markings are looked up in lexicographic order; the list keeps discovery order
        TreeMap<int[], Integer> states = new TreeMap<int[], Integer>(new Comparator<int[]>() {
            @Override
            public int compare(int[] x, int[] y) {
                for (int k = 0; k < x.length; k++) {
                    if (x[k] != y[k]) return x[k] < y[k] ? -1 : 1;
                }
                return 0;
            }
        });
        List<int[]> order = new ArrayList<int[]>();
        states.put(m0, Integer.valueOf(0));
        order.add(m0);
        List<int[]> edges = new ArrayList<int[]>(); // from, to, mode
        for (int h = 0; h < order.size(); h++) {
            int[] mk = order.get(h);
            for (int q = 0; q < modes.size(); q++) {
                ModeSpec md = modes.get(q);
                if (md.inh && kill && kidx >= 0 && mk[kidx] >= 1) continue;
                boolean enabled = true;
                int[] need = new int[P];
                for (int a = 0; a < md.inNames.size(); a++) {
                    need[idx.get(md.inNames.get(a)).intValue()] += md.inCounts.get(a).intValue();
                }
                for (int k = 0; k < P; k++) enabled = enabled && mk[k] >= need[k];
                if (!enabled) continue;
                int[] nx = mk.clone();
                for (int k = 0; k < P; k++) nx[k] -= need[k];
                for (int b = 0; b < md.outNames.size(); b++) {
                    nx[idx.get(md.outNames.get(b)).intValue()] += md.outCounts.get(b).intValue();
                }
                Integer at = states.get(nx);
                if (at == null) {
                    if (order.size() >= maxStates) return "more than " + maxStates + " markings (unbounded net?)";
                    at = Integer.valueOf(order.size());
                    states.put(nx, at);
                    order.add(nx);
                }
                edges.add(new int[]{h, at.intValue(), q});
            }
        }
        int n = order.size();
        Matrix Q = new Matrix(n, n);
        for (int[] e : edges) {
            double r = modes.get(e[2]).rate;
            Q.set(e[0], e[1], Q.get(e[0], e[1]) + r);
            Q.set(e[0], e[0], Q.get(e[0], e[0]) - r);
        }
        Matrix pi = ctmc_solve(Q);
        for (int[] e : edges) {
            ModeSpec md = modes.get(e[2]);
            double flow = pi.get(e[0]) * md.rate;
            for (int a = 0; a < md.inNames.size(); a++) {
                String name = md.inNames.get(a);
                tput.put(name, Double.valueOf(tp(tput, name) + flow * md.inCounts.get(a).intValue()));
            }
        }
        return "ok";
    }

    /** The same net, built as a Network of Places and Transitions and given to SolverCTMC. */
    private static String solveWithCtmc(List<TransSpec> trans, List<String> placeNames, String startName,
                                        boolean kill, Map<String, Double> tput) {
        Network model = new Network("fj_spn_aux");
        Map<String, Place> pl = new HashMap<String, Place>();
        for (String name : placeNames) pl.put(name, new Place(model, name));
        ClosedClass jobclass = new ClosedClass(model, "Tok", 1, pl.get(startName));
        List<Node[]> arcs = new ArrayList<Node[]>();
        for (TransSpec ts : trans) {
            if (ts.modes.isEmpty()) continue;
            Transition T = new Transition(model, ts.name);
            for (int k = 0; k < ts.modes.size(); k++) {
                ModeSpec md = ts.modes.get(k);
                Mode mode = T.addMode("m" + k);
                T.setDistribution(mode, new Exp(md.rate));
                for (int a = 0; a < md.inNames.size(); a++) {
                    Place p = pl.get(md.inNames.get(a));
                    T.setEnablingConditions(mode, jobclass, p, md.inCounts.get(a).intValue());
                    T.setFiringOutcome(mode, jobclass, p, -md.inCounts.get(a).intValue());
                    arcs.add(new Node[]{p, T});
                }
                if (md.inh && kill) {
                    T.setInhibitingConditions(mode, jobclass, pl.get("Kill"), 1);
                    arcs.add(new Node[]{pl.get("Kill"), T});
                }
                for (int b = 0; b < md.outNames.size(); b++) {
                    Place p = pl.get(md.outNames.get(b));
                    T.setFiringOutcome(mode, jobclass, p, md.outCounts.get(b).intValue());
                    arcs.add(new Node[]{T, p});
                }
            }
        }
        RoutingMatrix R = model.initRoutingMatrix();
        for (Node[] a : arcs) R.set(jobclass, jobclass, a[0], a[1], 1.0);
        model.link(R);
        for (String name : placeNames) pl.get(name).setState(name.equals(startName) ? 1 : 0);

        try {
            SolverOptions options = SolverCTMC.defaultOptions();
            options.verbose = jline.VerboseLevel.SILENT;
            NetworkAvgTable avg = (NetworkAvgTable) new SolverCTMC(model, options).getAvgTable();
            List<String> names = avg.getStationNames();
            List<Double> vals = avg.getTput();
            for (int row = 0; row < names.size(); row++) {
                if (!tput.containsKey(names.get(row))) tput.put(names.get(row), vals.get(row));
            }
        } catch (RuntimeException e) {
            return String.valueOf(e.getMessage());
        }
        return "ok";
    }

    private static void addPlace(List<String> names, String name) {
        if (!names.contains(name)) names.add(name);
    }

    private static double tp(Map<String, Double> tput, String name) {
        Double v = tput.get(name);
        return (v == null) ? 0.0 : v.doubleValue();
    }
}

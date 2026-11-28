/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.lqn;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.lang.constant.ActivityPrecedenceType;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.ActivityPrecedence;
import jline.lang.layered.CacheTask;
import jline.lang.layered.Entry;
import jline.lang.layered.Host;
import jline.lang.layered.ItemEntry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.LayeredNetworkElement;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.solvers.LayeredNetworkAvgTable;
import jline.solvers.SolverOptions;
import jline.solvers.ln.LNOptions;
import jline.solvers.ln.SolverLN;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.Function;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Focused layered performance model by aggregation (FSPT), port of MATLAB
 * {@code lqn_focus}.
 *
 * <p>Reduces a {@link LayeredNetwork} to a focused model (FM) that keeps a set
 * of preserved tasks and hosts unchanged and replaces every other task by one
 * aggregate task per dependency group, following Islam, Petriu and Woodside,
 * "Focused Layered Performance Modelling by Aggregation", ACM TOMPECS 2022.</p>
 *
 * <p>The original model (OM) is solved once with SolverLN to obtain the
 * saturations S = U/m of every task and host. The preserved set is chosen by the
 * {@code sat} (SATr: forced elements plus every resource with S &gt; Smax/r),
 * {@code acc} (ACCx: forced elements plus the i most saturated resources, i grown
 * until the reference-task throughput error is below x) or {@code manual}
 * (forced elements, the most saturated resource and {@code preserve}) strategy.
 * A preserved task preserves its host and a preserved host all of its tasks.
 * Tasks using features FSPT does not aggregate (priorities, AND forks/joins,
 * second phases, asynchronous calls, forwarding, open arrivals, replication,
 * fan-in or fan-out, setup/delay-off and activity think times) are always
 * preserved.</p>
 *
 * <p>Non-preserved tasks with the same set Pi(T) of preserved tasks depending on
 * them form a group, replaced by one aggregate task with one entry and one
 * activity (eqs. 7-11). A host shared by several groups is split into shadow
 * hosts of speed s_H (1 - saturation by the other groups) (eq. 15), or preserved
 * when that capacity is not positive.</p>
 *
 * @since LINE 3.0
 */
public final class Lqn_focus {

    private Lqn_focus() {
    }

    /** Options of {@link #focus(LayeredNetwork, Options)}. */
    public static final class Options {
        /** "sat" (default), "acc" or "manual". */
        public String strategy = "sat";
        /** SAT saturation ratio threshold. */
        public double r = 3.3;
        /** ACC relative throughput error target. */
        public double x = 0.02;
        /** Task or host names forced into the focus. */
        public List<String> preserve = new ArrayList<String>();
        /** Solver returning the average table of a LayeredNetwork; null uses a silent SolverLN. */
        public Function<LayeredNetwork, LayeredNetworkAvgTable> solver = null;
        /** Solve the FM and report errors (always on for "acc"). */
        public boolean validate = true;
    }

    /** One dependency group and its aggregate task. */
    public static final class Group {
        public List<String> tasks = new ArrayList<String>();
        public List<String> pi = new ArrayList<String>();
        public String aggTask;
        public String aggEntry;
        public String aggActivity;
        public String aggHost;
        public double mult;
        public double hostMult;
        public double hostSpeed = 1.0;
        public double demand;
        public double rate;
        public List<String> callDests = new ArrayList<String>();
        public List<Double> callMeans = new ArrayList<Double>();
    }

    /** OM and FM metrics of the retained tasks, entries and hosts. */
    public static final class Retained {
        public List<String> names = new ArrayList<String>();
        public List<String> types = new ArrayList<String>();
        public List<Double> X_om = new ArrayList<Double>();
        public List<Double> X_fm = new ArrayList<Double>();
        public List<Double> R_om = new ArrayList<Double>();
        public List<Double> R_fm = new ArrayList<Double>();
        public List<Double> Q_om = new ArrayList<Double>();
        public List<Double> Q_fm = new ArrayList<Double>();
        public List<Double> U_om = new ArrayList<Double>();
        public List<Double> U_fm = new ArrayList<Double>();
    }

    /** Focused model and diagnostics, fields named as the MATLAB info struct. */
    public static final class Result {
        public LayeredNetwork fm;
        public List<String> preservedTasks = new ArrayList<String>();
        public List<String> preservedHosts = new ArrayList<String>();
        public List<String> forcedTasks = new ArrayList<String>();
        public List<String> droppedTasks = new ArrayList<String>();
        public boolean[] preservedMask;
        public List<String> taskNames;
        public double[] taskSat;
        public List<String> hostNames;
        public double[] hostSat;
        public List<Group> groups = new ArrayList<Group>();
        /** Rows {original, focused}; focused is "" when the element is dropped. */
        public List<String[]> taskMap = new ArrayList<String[]>();
        public List<String[]> entryMap = new ArrayList<String[]>();
        public List<String[]> activityMap = new ArrayList<String[]>();
        public List<String[]> hostMap = new ArrayList<String[]>();
        public double SR;
        public double[] trustedRange = new double[]{Double.NaN, Double.NaN};
        public double FT;
        public double F;
        public double err = Double.NaN;
        public double errResp = Double.NaN;
        public List<String> refTasks = new ArrayList<String>();
        public double[] errRef;
        public double[] errRespRef;
        public Retained retained = new Retained();
        public String strategy;
        public double r;
        public double x;
        /** Rows [i, nPreserved, F, err] of the ACC iterations. */
        public List<double[]> accHistory = new ArrayList<double[]>();
        public double Smax;
    }

    private static final class Inv {
        int nH, nT, nE, nA;
        List<Host> H;
        List<Task> T;
        List<Entry> E;
        List<Activity> A;
        List<String> hName = new ArrayList<String>(), tName = new ArrayList<String>(),
                eName = new ArrayList<String>(), aName = new ArrayList<String>();
        double[] hMult, hSpeed, tMult, aDem;
        int[] tHost, eTask, aTask;
        boolean[] tIsRef, forcedT, forcedH;
        List<double[]> sync = new ArrayList<double[]>(), async = new ArrayList<double[]>(),
                fwd = new ArrayList<double[]>();
        boolean[][] reach;
    }

    private static final class Om {
        double[] hQ, hU, tQ, tU, tX, eQ, eU, eR, eX, aX;
    }

    private static final class Sat {
        double[][] SHT;
        double[] SH, ST;
    }

    public static Result focus(LayeredNetwork model) {
        return focus(model, new Options());
    }

    public static Result focus(LayeredNetwork model, Options opt) {
        String strategy = opt.strategy.toLowerCase();
        if (!strategy.equals("sat") && !strategy.equals("acc") && !strategy.equals("manual")) {
            error("Unknown strategy \"" + opt.strategy + "\": use sat, acc or manual.");
        }
        if (!(opt.r > 1)) {
            error("r must be greater than 1.");
        }
        Function<LayeredNetwork, LayeredNetworkAvgTable> solver = opt.solver != null ? opt.solver : Lqn_focus::defaultSolve;
        Inv inv = inventory(model);
        Om om = solve(model, solver, inv);
        Sat sat = saturation(inv, om);
        boolean[] userT = new boolean[inv.nT];
        boolean[] userH = new boolean[inv.nH];
        for (String nm : opt.preserve) {
            int t = inv.tName.indexOf(nm), h = inv.hName.indexOf(nm);
            if (t < 0 && h < 0) {
                error("Element \"" + nm + "\" in preserve is neither a task nor a host of the model.");
            }
            if (t >= 0) userT[t] = true;
            if (h >= 0) userH[h] = true;
        }
        // candidates {kind (1 task, 2 host), index, S}, sorted by decreasing S, ties in declaration order
        List<double[]> cand = new ArrayList<double[]>();
        for (int t = 0; t < inv.nT; t++) if (sat.ST[t] > 0) cand.add(new double[]{1, t, sat.ST[t]});
        for (int h = 0; h < inv.nH; h++) if (sat.SH[h] > 0) cand.add(new double[]{2, h, sat.SH[h]});
        Collections.sort(cand, new Comparator<double[]>() {
            @Override
            public int compare(double[] a, double[] b) {
                return Double.compare(b[2], a[2]);
            }
        });
        double Smax = cand.isEmpty() ? 0.0 : cand.get(0)[2];
        boolean[] baseT = new boolean[inv.nT];
        boolean[] baseH = new boolean[inv.nH];
        for (int t = 0; t < inv.nT; t++) baseT[t] = inv.forcedT[t] || userT[t];
        for (int h = 0; h < inv.nH; h++) baseH[h] = inv.forcedH[h] || userH[h];
        Result res;
        List<double[]> history = new ArrayList<double[]>();
        if (strategy.equals("sat")) {
            int k = 0;
            while (k < cand.size() && Smax > 0 && cand.get(k)[2] > Smax / opt.r) k++;
            boolean[][] sel = select(baseT, baseH, cand, k);
            res = build(model, inv, om, sat, sel[0], sel[1], solver, opt.validate);
        } else if (strategy.equals("manual")) {
            boolean[][] sel = select(baseT, baseH, cand, Math.min(1, cand.size()));
            res = build(model, inv, om, sat, sel[0], sel[1], solver, opt.validate);
        } else {
            int nc = cand.size();
            String last = null;
            res = null;
            for (int i = 1; i <= Math.max(1, nc); i++) {
                boolean[][] sel = select(baseT, baseH, cand, Math.min(i, nc));
                closure(inv, sel[0], sel[1]);
                String key = Arrays.toString(sel[0]) + Arrays.toString(sel[1]);
                if (key.equals(last) && i < nc) continue;
                last = key;
                res = build(model, inv, om, sat, sel[0], sel[1], solver, true);
                int np = 0;
                for (boolean b : res.preservedMask) if (b) np++;
                history.add(new double[]{i, np, res.F, res.err});
                if (Math.abs(res.err) < opt.x) break;
            }
        }
        res.strategy = strategy;
        res.r = opt.r;
        res.x = opt.x;
        res.accHistory = history;
        res.Smax = Smax;
        return res;
    }

    private static boolean[][] select(boolean[] baseT, boolean[] baseH, List<double[]> cand, int k) {
        boolean[] selT = baseT.clone(), selH = baseH.clone();
        for (int i = 0; i < k; i++) {
            double[] c = cand.get(i);
            if (c[0] == 1) selT[(int) c[1]] = true;
            else selH[(int) c[1]] = true;
        }
        return new boolean[][]{selT, selH};
    }

    private static void error(String msg) {
        line_error(mfilename(new Object() {
        }), msg);
    }

    private static LayeredNetworkAvgTable defaultSolve(LayeredNetwork m) {
        SolverOptions so = new LNOptions();
        so.verbose = VerboseLevel.SILENT;
        return (LayeredNetworkAvgTable) new SolverLN(m, so).getEnsembleAvg();
    }

    private static <X> List<X> ordered(Map<Integer, X> m) {
        return new ArrayList<X>(new TreeMap<Integer, X>(m).values());
    }

    private static boolean isPrio(SchedStrategy s) {
        return s != null && (s.name().contains("PRIO") || s == SchedStrategy.HOL);
    }

    private static double mult(int m) {
        return m == Integer.MAX_VALUE ? Double.POSITIVE_INFINITY : m;
    }

    private static double distMean(Distribution d) {
        if (d == null || d instanceof Immediate) return 0.0;
        double v = d.getMean();
        return Double.isNaN(v) ? 0.0 : v;
    }

    private static boolean hasTime(Distribution d) {
        return distMean(d) > GlobalConstants.FineTol;
    }

    private static boolean unsupportedScaling(LayeredNetworkElement el) {
        return (el.linConA != null && !el.linConA.isEmpty()) || !el.linConRows.isEmpty()
                || el.lldScaling != null || el.lcdScaling != null || el.ljdScaling != null
                || !el.serverPools.isEmpty();
    }

    private static Inv inventory(LayeredNetwork model) {
        Inv inv = new Inv();
        inv.H = ordered(model.getHosts());
        inv.T = ordered(model.getTasks());
        inv.E = ordered(model.getEntries());
        inv.A = ordered(model.getActivities());
        inv.nH = inv.H.size();
        inv.nT = inv.T.size();
        inv.nE = inv.E.size();
        inv.nA = inv.A.size();
        for (Host h : inv.H) inv.hName.add(h.getName());
        for (Task t : inv.T) inv.tName.add(t.getName());
        for (Entry e : inv.E) inv.eName.add(e.getName());
        for (Activity a : inv.A) inv.aName.add(a.getName());
        List<LayeredNetworkElement> res = new ArrayList<LayeredNetworkElement>(inv.H);
        res.addAll(inv.T);
        for (LayeredNetworkElement el : res) {
            if (unsupportedScaling(el)) {
                error("Element \"" + el.getName() + "\" uses admission constraints, load-dependent scaling or "
                        + "server pools, which lqn_focus does not support.");
            }
        }
        int nH = inv.nH, nT = inv.nT, nE = inv.nE, nA = inv.nA;
        inv.hMult = new double[nH];
        inv.hSpeed = new double[nH];
        inv.forcedH = new boolean[nH];
        for (int h = 0; h < nH; h++) {
            Host ho = inv.H.get(h);
            inv.hMult[h] = mult(ho.getMultiplicity());
            inv.hSpeed[h] = ho.getSpeedFactor();
            inv.forcedH[h] = ho.getReplication() > 1 || isPrio(ho.getScheduling());
        }
        inv.tMult = new double[nT];
        inv.tHost = new int[nT];
        inv.tIsRef = new boolean[nT];
        inv.forcedT = new boolean[nT];
        for (int t = 0; t < nT; t++) {
            Task tk = inv.T.get(t);
            if (tk instanceof CacheTask) {
                error("Task \"" + tk.getName() + "\" is a cache task, which lqn_focus does not support.");
            }
            if (tk.getParent() == null) {
                error("Task \"" + tk.getName() + "\" has no host.");
            }
            inv.tMult[t] = mult(tk.getMultiplicity());
            inv.tHost[t] = inv.H.indexOf(tk.getParent());
            inv.tIsRef[t] = tk.getScheduling() == SchedStrategy.REF;
            boolean f = inv.tIsRef[t] || tk.getReplication() > 1 || tk.getPriority() != 0
                    || isPrio(tk.getScheduling()) || hasTime(tk.getSetupTime()) || hasTime(tk.getDelayOffTime())
                    || (tk.getFanInSource() != null && !tk.getFanInSource().isEmpty())
                    || (tk.getFanOutMap() != null && !tk.getFanOutMap().isEmpty());
            for (ActivityPrecedence pr : tk.getPrecedences()) {
                if (ActivityPrecedenceType.PRE_AND.equals(pr.getPreType()) || ActivityPrecedenceType.POST_AND.equals(pr.getPostType())) {
                    f = true;
                }
            }
            inv.forcedT[t] = f;
        }
        inv.eTask = new int[nE];
        for (int e = 0; e < nE; e++) {
            Entry en = inv.E.get(e);
            if (en instanceof ItemEntry) {
                error("Entry \"" + en.getName() + "\" is not a plain entry, which lqn_focus does not support.");
            }
            inv.eTask[e] = inv.T.indexOf(en.getParent());
        }
        inv.aTask = new int[nA];
        inv.aDem = new double[nA];
        for (int a = 0; a < nA; a++) {
            Activity ac = inv.A.get(a);
            int t = inv.T.indexOf(ac.getParent());
            inv.aTask[a] = t;
            inv.aDem[a] = distMean(ac.getHostDemand());
            if (ac.getSyncCallGroups() != null && !ac.getSyncCallGroups().isEmpty()) {
                error("Activity \"" + ac.getName() + "\" uses call groups, which lqn_focus does not support.");
            }
            if (ac.getPhase() > 1 || hasTime(ac.getThinkTime())) {
                inv.forcedT[t] = true;
            }
            Map<Integer, String> sd = ac.getSyncCallDests();
            for (int k = 0; k < sd.size(); k++) {
                int e2 = callDest(inv, sd.get(k));
                inv.sync.add(new double[]{a, e2, ac.getSyncCallMeans().get(k)});
            }
            Map<Integer, String> ad = ac.getAsyncCallDests();
            for (int k = 0; k < ad.size(); k++) {
                int e2 = callDest(inv, ad.get(k));
                inv.async.add(new double[]{a, e2, ac.getAsyncCallMeans().get(k)});
                inv.forcedT[t] = true;
                inv.forcedT[inv.eTask[e2]] = true;
            }
        }
        for (int e = 0; e < nE; e++) {
            Entry en = inv.E.get(e);
            if (en.getArrival() != null) {
                inv.forcedT[inv.eTask[e]] = true;
            }
            Map<Integer, String> fd = en.getForwardingDests();
            for (int k = 0; k < fd.size(); k++) {
                int e2 = callDest(inv, fd.get(k));
                inv.fwd.add(new double[]{e, e2, en.getForwardingProbs().get(k)});
                inv.forcedT[inv.eTask[e]] = true;
                inv.forcedT[inv.eTask[e2]] = true;
            }
        }
        boolean[][] R = new boolean[nT][nT];
        for (double[] c : inv.sync) R[inv.aTask[(int) c[0]]][inv.eTask[(int) c[1]]] = true;
        for (double[] c : inv.async) R[inv.aTask[(int) c[0]]][inv.eTask[(int) c[1]]] = true;
        for (double[] c : inv.fwd) R[inv.eTask[(int) c[0]]][inv.eTask[(int) c[1]]] = true;
        for (int k = 0; k < nT; k++)
            for (int i = 0; i < nT; i++)
                if (R[i][k])
                    for (int j = 0; j < nT; j++)
                        if (R[k][j]) R[i][j] = true;
        for (int t = 0; t < nT; t++) {
            if (R[t][t]) error("The task call graph has a cycle, which FSPT does not support.");
        }
        inv.reach = R;
        return inv;
    }

    private static int callDest(Inv inv, String name) {
        int e2 = inv.eName.indexOf(name);
        if (e2 < 0) error("Call destination \"" + name + "\" is not an entry of the model.");
        return e2;
    }

    private static double z(double v) {
        return Double.isNaN(v) ? 0.0 : v;
    }

    private static Om solve(LayeredNetwork model, Function<LayeredNetwork, LayeredNetworkAvgTable> solver, Inv inv) {
        LayeredNetworkAvgTable tab = solver.apply(model);
        List<Double> Q = tab.getQLen(), U = tab.getUtil(), R = tab.getRespT(), X = tab.getTput();
        LayeredNetworkStruct lsn = model.getStruct();
        Om om = new Om();
        om.hQ = new double[inv.nH];
        om.hU = new double[inv.nH];
        for (int h = 0; h < inv.nH; h++) {
            om.hQ[h] = Q.get(h);
            om.hU[h] = z(U.get(h));
        }
        om.tQ = new double[inv.nT];
        om.tU = new double[inv.nT];
        om.tX = new double[inv.nT];
        for (int t = 0; t < inv.nT; t++) {
            int i = lsn.tshift + t;
            om.tQ[t] = z(Q.get(i));
            om.tU[t] = U.get(i);
            om.tX[t] = z(X.get(i));
        }
        om.eQ = new double[inv.nE];
        om.eU = new double[inv.nE];
        om.eR = new double[inv.nE];
        om.eX = new double[inv.nE];
        for (int e = 0; e < inv.nE; e++) {
            int i = lsn.eshift + e;
            om.eQ[e] = Q.get(i);
            om.eU[e] = U.get(i);
            om.eR[e] = R.get(i);
            om.eX[e] = z(X.get(i));
        }
        om.aX = new double[inv.nA];
        for (int a = 0; a < inv.nA; a++) {
            om.aX[a] = z(X.get(lsn.ashift + a));
        }
        return om;
    }

    private static Sat saturation(Inv inv, Om om) {
        Sat s = new Sat();
        s.SHT = new double[inv.nH][inv.nT];
        s.SH = new double[inv.nH];
        s.ST = new double[inv.nT];
        for (int a = 0; a < inv.nA; a++) {
            int t = inv.aTask[a], h = inv.tHost[t];
            if (!Double.isInfinite(inv.hMult[h])) {
                s.SHT[h][t] += om.aX[a] * inv.aDem[a] / inv.hSpeed[h] / inv.hMult[h];
            }
        }
        for (int h = 0; h < inv.nH; h++)
            for (int t = 0; t < inv.nT; t++) s.SH[h] += s.SHT[h][t];
        for (int t = 0; t < inv.nT; t++) {
            if (!Double.isInfinite(inv.tMult[t]) && !inv.tIsRef[t]) s.ST[t] = om.tQ[t] / inv.tMult[t];
        }
        return s;
    }

    private static void closure(Inv inv, boolean[] PT, boolean[] PH) {
        for (int t = 0; t < inv.nT; t++) if (PT[t]) PH[inv.tHost[t]] = true;
        for (int t = 0; t < inv.nT; t++) if (PH[inv.tHost[t]]) PT[t] = true;
    }

    private static String uniqueName(Set<String> all, String base) {
        String nm = base;
        while (all.contains(nm)) nm = nm + "_";
        all.add(nm);
        return nm;
    }

    private static Result build(LayeredNetwork model, Inv inv, Om om, Sat sat, boolean[] PTin, boolean[] PHin,
                                Function<LayeredNetwork, LayeredNetworkAvgTable> solver, boolean validate) {
        double tol = GlobalConstants.CoarseTol;
        int nH = inv.nH, nT = inv.nT, nE = inv.nE, nA = inv.nA;
        boolean[] PT = PTin.clone(), PH = PHin.clone();
        int[] gid;
        int ng;
        double[][] shadow;
        List<Integer> pidx;
        while (true) {
            closure(inv, PT, PH);
            pidx = new ArrayList<Integer>();
            for (int t = 0; t < nT; t++) if (PT[t]) pidx.add(t);
            gid = new int[nT];
            List<String> keys = new ArrayList<String>();
            for (int t = 0; t < nT; t++) {
                if (PT[t]) continue;
                StringBuilder sb = new StringBuilder();
                boolean any = false;
                for (int p : pidx) {
                    sb.append(inv.reach[p][t] ? '1' : '0');
                    any |= inv.reach[p][t];
                }
                if (!any) {
                    gid[t] = -1;
                    continue;
                }
                String key = sb.toString();
                if (!keys.contains(key)) keys.add(key);
                gid[t] = keys.indexOf(key) + 1;
            }
            ng = keys.size();
            shadow = new double[ng + 1][nH];
            for (double[] row : shadow) Arrays.fill(row, 1.0);
            boolean changed = false;
            for (int h = 0; h < nH && !changed; h++) {
                if (PH[h]) continue;
                Set<Integer> gs = new java.util.TreeSet<Integer>();
                for (int t = 0; t < nT; t++) if (inv.tHost[t] == h && gid[t] > 0) gs.add(gid[t]);
                if (gs.size() < 2) continue;
                for (int g : gs) {
                    double frac = 1.0;
                    for (int t = 0; t < nT; t++) {
                        if (inv.tHost[t] == h && gid[t] > 0 && gid[t] != g) frac -= sat.SHT[h][t];
                    }
                    if (frac <= tol) {
                        PH[h] = true;
                        changed = true;
                        break;
                    }
                    shadow[g][h] = frac;
                }
            }
            if (!changed) break;
        }

        Set<String> all = new HashSet<String>();
        all.addAll(inv.hName);
        all.addAll(inv.tName);
        all.addAll(inv.eName);
        all.addAll(inv.aName);
        List<Group> grp = new ArrayList<Group>();
        for (int g = 1; g <= ng; g++) {
            Group d = new Group();
            Set<Integer> hg = new java.util.TreeSet<Integer>();
            int first = -1;
            d.mult = 0;
            for (int t = 0; t < nT; t++) {
                if (gid[t] != g) continue;
                if (first < 0) first = t;
                d.tasks.add(inv.tName.get(t));
                d.mult += inv.tMult[t];
                hg.add(inv.tHost[t]);
            }
            for (int p : pidx) if (inv.reach[p][first]) d.pi.add(inv.tName.get(p));
            d.aggTask = uniqueName(all, "AggT" + g);
            d.aggEntry = uniqueName(all, "AggE" + g);
            d.aggActivity = uniqueName(all, "AggA" + g);
            d.aggHost = uniqueName(all, "AggP" + g);
            d.hostMult = 0;
            for (int h : hg) d.hostMult += inv.hMult[h];
            if (!Double.isInfinite(d.hostMult)) {
                double s = 0;
                for (int h : hg) s += inv.hSpeed[h] * shadow[g][h] * inv.hMult[h];
                d.hostSpeed = s / d.hostMult;
            }
            grp.add(d);
        }
        String[] fmEntry = new String[nE];
        for (int e = 0; e < nE; e++) {
            int g = gid[inv.eTask[e]];
            fmEntry[e] = g == 0 ? inv.eName.get(e) : (g > 0 ? grp.get(g - 1).aggEntry : "");
        }
        for (double[] c : inv.sync) {
            int a = (int) c[0], e = (int) c[1];
            int gs = gid[inv.aTask[a]], gd = gid[inv.eTask[e]];
            if (gd > 0 && gs != gd && gs >= 0) grp.get(gd - 1).rate += om.aX[a] * c[2];
        }
        for (int g = 1; g <= ng; g++) {
            Group d = grp.get(g - 1);
            double rateA = Math.max(d.rate, GlobalConstants.Zero);
            double work = 0, time = 0;
            for (int a = 0; a < nA; a++) {
                int t = inv.aTask[a];
                if (gid[t] != g) continue;
                int h = inv.tHost[t];
                double w = om.aX[a] * inv.aDem[a];
                work += w;
                time += w / (inv.hSpeed[h] * shadow[g][h]);
            }
            d.demand = !Double.isInfinite(d.hostMult) ? work / rateA / d.hostSpeed : time / rateA;
            for (double[] c : inv.sync) {
                int a = (int) c[0], e = (int) c[1];
                if (gid[inv.aTask[a]] == g && gid[inv.eTask[e]] != g) {
                    String dn = fmEntry[e];
                    int k = d.callDests.indexOf(dn);
                    if (k < 0) {
                        d.callDests.add(dn);
                        d.callMeans.add(0.0);
                        k = d.callDests.size() - 1;
                    }
                    d.callMeans.set(k, d.callMeans.get(k) + om.aX[a] * c[2] / rateA);
                }
            }
        }

        LayeredNetwork fm = new LayeredNetwork(model.getName() + "_focus");
        Map<Integer, Processor> newH = new HashMap<Integer, Processor>();
        for (int h = 0; h < nH; h++) {
            if (!PH[h]) continue;
            Host ho = inv.H.get(h);
            Processor np = new Processor(fm, ho.getName(), ho.getMultiplicity(), ho.getScheduling(),
                    ho.getQuantum(), ho.getSpeedFactor());
            if (ho.getReplication() > 1) np.setReplication(ho.getReplication());
            newH.put(h, np);
        }
        Map<String, Entry> newE = new HashMap<String, Entry>();
        Map<Integer, Task> newT = new LinkedHashMap<Integer, Task>();
        for (int t = 0; t < nT; t++) {
            if (!PT[t]) continue;
            Task to = inv.T.get(t);
            Task nt = new Task(fm, to.getName(), to.getMultiplicity(), to.getScheduling(), to.getThinkTime());
            nt.on(newH.get(inv.tHost[t]));
            if (to.getReplication() > 1) nt.setReplication(to.getReplication());
            if (to.getPriority() != 0) nt.setPriority(to.getPriority());
            if (hasTime(to.getSetupTime())) nt.setSetupTime(to.getSetupTime());
            if (hasTime(to.getDelayOffTime())) nt.setDelayOffTime(to.getDelayOffTime());
            if (to.getFanInSource() != null && !to.getFanInSource().isEmpty()) {
                nt.setFanIn(to.getFanInSource(), to.getFanInValue());
            }
            if (to.getFanOutMap() != null) {
                for (Map.Entry<String, Integer> fo : to.getFanOutMap().entrySet()) nt.setFanOut(fo.getKey(), fo.getValue());
            }
            for (int e = 0; e < nE; e++) {
                if (inv.eTask[e] != t) continue;
                Entry eo = inv.E.get(e);
                Entry ne = new Entry(fm, eo.getName()).on(nt);
                if (eo.getArrival() != null) ne.setArrival(eo.getArrival());
                if (eo.getType() != null) ne.setType(eo.getType());
                newE.put(eo.getName(), ne);
            }
            newT.put(t, nt);
        }
        List<Task> aggT = new ArrayList<Task>();
        for (Group d : grp) {
            Processor np = !Double.isInfinite(d.hostMult)
                    ? new Processor(fm, d.aggHost, (int) d.hostMult, SchedStrategy.PS)
                    : new Processor(fm, d.aggHost, Integer.MAX_VALUE, SchedStrategy.INF);
            Task nt = !Double.isInfinite(d.mult) && d.mult < Integer.MAX_VALUE
                    ? new Task(fm, d.aggTask, (int) d.mult, SchedStrategy.FCFS)
                    : new Task(fm, d.aggTask, Integer.MAX_VALUE, SchedStrategy.INF);
            nt.on(np);
            newE.put(d.aggEntry, new Entry(fm, d.aggEntry).on(nt));
            aggT.add(nt);
        }
        for (Map.Entry<Integer, Task> me : newT.entrySet()) {
            int t = me.getKey();
            Task nt = me.getValue();
            Task to = inv.T.get(t);
            for (int e = 0; e < nE; e++) {
                if (inv.eTask[e] != t) continue;
                Entry eo = inv.E.get(e);
                Map<Integer, String> fd = eo.getForwardingDests();
                for (int k = 0; k < fd.size(); k++) {
                    newE.get(eo.getName()).forward(newE.get(fd.get(k)), eo.getForwardingProbs().get(k));
                }
            }
            for (Activity ao : to.getActivities()) {
                Activity na = new Activity(fm, ao.getName(), ao.getHostDemand()).on(nt);
                if (ao.getBoundToEntry() != null && !ao.getBoundToEntry().isEmpty()) {
                    na.boundTo(newE.get(ao.getBoundToEntry()));
                }
                if (ao.getCallOrder() != null) na.setCallOrder(ao.getCallOrder());
                if (ao.getPhase() > 1) na.setPhase(ao.getPhase());
                if (hasTime(ao.getThinkTime())) na.setThinkTime(ao.getThinkTime());
                for (int e = 0; e < nE; e++) {
                    if (inv.eTask[e] == t && inv.E.get(e).getReplyActivity().containsValue(ao.getName())) {
                        na.repliesTo(newE.get(inv.eName.get(e)));
                    }
                }
                List<String> dests = new ArrayList<String>();
                List<Double> means = new ArrayList<Double>();
                Map<Integer, String> sd = ao.getSyncCallDests();
                for (int k = 0; k < sd.size(); k++) {
                    String dn = fmEntry[inv.eName.indexOf(sd.get(k))];
                    int j = dests.indexOf(dn);
                    if (j < 0) {
                        dests.add(dn);
                        means.add(0.0);
                        j = dests.size() - 1;
                    }
                    means.set(j, means.get(j) + ao.getSyncCallMeans().get(k));
                }
                for (int j = 0; j < dests.size(); j++) na.synchCall(newE.get(dests.get(j)), means.get(j));
                Map<Integer, String> ad = ao.getAsyncCallDests();
                for (int k = 0; k < ad.size(); k++) {
                    na.asynchCall(newE.get(ad.get(k)), ao.getAsyncCallMeans().get(k));
                }
            }
            for (ActivityPrecedence pr : to.getPrecedences()) {
                nt.addPrecedence(new ActivityPrecedence(new ArrayList<String>(pr.getPreActs()),
                        new ArrayList<String>(pr.getPostActs()), pr.getPreType(), pr.getPostType(),
                        pr.getPreParams() == null ? null : pr.getPreParams().copy(),
                        pr.getPostParams() == null ? null : pr.getPostParams().copy()));
            }
        }
        for (int g = 0; g < ng; g++) {
            Group d = grp.get(g);
            Distribution dem = d.demand > GlobalConstants.FineTol ? Exp.fitMean(d.demand) : new Immediate();
            Entry ne = newE.get(d.aggEntry);
            Activity na = new Activity(fm, d.aggActivity, dem).on(aggT.get(g)).boundTo(ne).repliesTo(ne);
            for (int k = 0; k < d.callDests.size(); k++) na.synchCall(newE.get(d.callDests.get(k)), d.callMeans.get(k));
        }

        Result res = new Result();
        res.fm = fm;
        int nPT = 0, nPH = 0;
        for (int t = 0; t < nT; t++) {
            if (PT[t]) {
                res.preservedTasks.add(inv.tName.get(t));
                nPT++;
            }
            if (inv.forcedT[t]) res.forcedTasks.add(inv.tName.get(t));
            if (gid[t] == -1) res.droppedTasks.add(inv.tName.get(t));
        }
        for (int h = 0; h < nH; h++) {
            if (PH[h]) {
                res.preservedHosts.add(inv.hName.get(h));
                nPH++;
            }
        }
        res.preservedMask = new boolean[nT + nH];
        System.arraycopy(PT, 0, res.preservedMask, 0, nT);
        System.arraycopy(PH, 0, res.preservedMask, nT, nH);
        res.taskNames = new ArrayList<String>(inv.tName);
        res.taskSat = sat.ST.clone();
        res.hostNames = new ArrayList<String>(inv.hName);
        res.hostSat = sat.SH.clone();
        res.groups = grp;
        for (int t = 0; t < nT; t++) {
            res.taskMap.add(new String[]{inv.tName.get(t), mapName(gid[t], inv.tName.get(t), grp, 0)});
        }
        for (int e = 0; e < nE; e++) res.entryMap.add(new String[]{inv.eName.get(e), fmEntry[e]});
        for (int a = 0; a < nA; a++) {
            res.activityMap.add(new String[]{inv.aName.get(a), mapName(gid[inv.aTask[a]], inv.aName.get(a), grp, 2)});
        }
        for (int h = 0; h < nH; h++) {
            if (PH[h]) {
                res.hostMap.add(new String[]{inv.hName.get(h), inv.hName.get(h)});
                continue;
            }
            Set<Integer> gs = new java.util.TreeSet<Integer>();
            for (int t = 0; t < nT; t++) if (inv.tHost[t] == h && gid[t] > 0) gs.add(gid[t]);
            if (gs.isEmpty()) res.hostMap.add(new String[]{inv.hName.get(h), ""});
            for (int g : gs) res.hostMap.add(new String[]{inv.hName.get(h), grp.get(g - 1).aggHost});
        }
        double soutMax = 0, sallMax = 0;
        boolean anyOut = false;
        for (int t = 0; t < nT; t++) {
            sallMax = Math.max(sallMax, sat.ST[t]);
            if (!PT[t]) {
                soutMax = Math.max(soutMax, sat.ST[t]);
                anyOut = true;
            }
        }
        for (int h = 0; h < nH; h++) {
            sallMax = Math.max(sallMax, sat.SH[h]);
            if (!PH[h]) {
                soutMax = Math.max(soutMax, sat.SH[h]);
                anyOut = true;
            }
        }
        res.SR = (!anyOut || soutMax <= 0) ? Double.POSITIVE_INFINITY : sallMax / soutMax;
        if (res.SR > 2) res.trustedRange = new double[]{1.0 / (res.SR - 2), res.SR - 2};
        res.FT = (double) nPT / nT;
        res.F = (double) (nPT + nPH + 2 * ng) / (nT + nH);
        List<Integer> refs = new ArrayList<Integer>();
        for (int t = 0; t < nT; t++) {
            if (inv.tIsRef[t]) {
                refs.add(t);
                res.refTasks.add(inv.tName.get(t));
            }
        }
        res.errRef = new double[refs.size()];
        res.errRespRef = new double[refs.size()];
        Arrays.fill(res.errRef, Double.NaN);
        Arrays.fill(res.errRespRef, Double.NaN);
        if (validate) {
            LayeredNetworkAvgTable tab = solver.apply(fm);
            List<Double> Q = tab.getQLen(), U = tab.getUtil(), R = tab.getRespT(), X = tab.getTput();
            LayeredNetworkStruct lfm = fm.getStruct();
            List<String> nm = new ArrayList<String>(new TreeMap<Integer, String>(lfm.names).values());
            Retained ret = res.retained;
            Map<Integer, Integer> taskRow = new HashMap<Integer, Integer>();
            for (int t = 0; t < nT; t++) {
                if (!PT[t]) continue;
                int i = find(nm, inv.tName.get(t), lfm.tshift, lfm.eshift);
                taskRow.put(t, ret.names.size());
                add(ret, inv.tName.get(t), "task", om.tX[t], X.get(i), Double.NaN, Double.NaN, om.tQ[t], Q.get(i),
                        om.tU[t], U.get(i));
            }
            for (int e = 0; e < nE; e++) {
                if (!PT[inv.eTask[e]]) continue;
                int i = find(nm, inv.eName.get(e), lfm.eshift, lfm.ashift);
                add(ret, inv.eName.get(e), "entry", om.eX[e], X.get(i), om.eR[e], R.get(i), om.eQ[e], Q.get(i),
                        om.eU[e], U.get(i));
            }
            for (int h = 0; h < nH; h++) {
                if (!PH[h]) continue;
                int i = find(nm, inv.hName.get(h), 0, lfm.nhosts);
                add(ret, inv.hName.get(h), "host", Double.NaN, Double.NaN, Double.NaN, Double.NaN, om.hQ[h], Q.get(i),
                        om.hU[h], U.get(i));
            }
            int kmax = -1, kmaxR = -1;
            for (int k = 0; k < refs.size(); k++) {
                int t = refs.get(k);
                int row = taskRow.get(t);
                double xo = ret.X_om.get(row), xf = ret.X_fm.get(row);
                double zt = distMean(inv.T.get(t).getThinkTime());
                if (zt <= GlobalConstants.FineTol) zt = 0;
                res.errRef[k] = (xf - xo) / xo;
                double ro = inv.tMult[t] / xo - zt, rf = inv.tMult[t] / xf - zt;
                res.errRespRef[k] = (rf - ro) / ro;
                if (kmax < 0 || Math.abs(res.errRef[k]) > Math.abs(res.errRef[kmax])) kmax = k;
                if (kmaxR < 0 || Math.abs(res.errRespRef[k]) > Math.abs(res.errRespRef[kmaxR])) kmaxR = k;
            }
            if (kmax >= 0) {
                res.err = res.errRef[kmax];
                res.errResp = res.errRespRef[kmaxR];
            }
        }
        return res;
    }

    private static String mapName(int g, String name, List<Group> grp, int field) {
        if (g == 0) return name;
        if (g < 0) return "";
        return field == 0 ? grp.get(g - 1).aggTask : grp.get(g - 1).aggActivity;
    }

    private static int find(List<String> names, String name, int lo, int hi) {
        for (int i = lo; i < hi; i++) if (names.get(i).equals(name)) return i;
        throw new IllegalStateException("Element " + name + " not found in the focused model.");
    }

    private static void add(Retained r, String name, String type, double xo, double xf, double ro, double rf,
                            double qo, double qf, double uo, double uf) {
        r.names.add(name);
        r.types.add(type);
        r.X_om.add(xo);
        r.X_fm.add(xf);
        r.R_om.add(ro);
        r.R_fm.add(rf);
        r.Q_om.add(qo);
        r.Q_fm.add(qf);
        r.U_om.add(uo);
        r.U_fm.add(uf);
    }
}

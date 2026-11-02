/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.solvers.ln;

import jline.GlobalConstants;
import jline.api.lqn.LqnNlpExportException;
import jline.api.lqn.Lqn_export_nlp;
import jline.api.lqn.Lqn_mol;
import jline.lang.constant.SchedStrategy;
import jline.lang.layered.LayeredNetworkStruct;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.util.matrix.Matrix;

import java.util.HashMap;
import java.util.Map;

import static jline.io.InputOutput.line_debug;
import static jline.io.InputOutput.line_warning;

/**
 * The QD-AMVA analyzer of SolverLN (method 'nlp'): the whole layered model as ONE program, plus the two warm starts
 * ('nlp' and 'mol') that seed the LAYERED fixed point instead of starting it from the bare host demands.
 *
 * <p>Every other SolverLN method decomposes the model into layers and drives a fixed point between them. This one
 * writes the model's flow, composition and closure relations as linear constraints, its congestion and Little laws
 * as residuals, and roots the lot ({@link Lqn_export_nlp.Program#solve}). There are no submodels, no layer solvers
 * and no outer iteration. The laws are QD-AMVA (Casale, Perez and Wang, PERFORMANCE 2015). Features the algebraic
 * form cannot state are refused BY NAME when the program is built.</p>
 *
 * <p>Twin of python {@code solver_ln_nlp_analyzer.py} and {@code solver_ln_mol_warmstart.py}. The settings are read
 * off {@code options.config} as additional parameters: {@code lld}, {@code nlp_alpha}, {@code nlp_fork},
 * {@code nlp_warm}, {@code nlp_maxiter} for the program and {@code mol_iter_max}, {@code mol_iter_tol},
 * {@code mol_relax_factor} for the Method of Layers seed.</p>
 */
public final class SolverLNNlp {

    private SolverLNNlp() {}

    /** The analyzer's settings, read off the LN options. */
    static final class NlpOptions {
        Map<String, ?> lld;
        double alpha = 20.0;
        String fork = "refuse";
        int warm = 0;
        int maxiter = 3000;
    }

    static NlpOptions nlpOptions(SolverLN solver) {
        NlpOptions o = new NlpOptions();
        jline.solvers.SolverOptions.Config config = solver.options == null ? null : solver.options.config;
        if (config == null) {
            return o;
        }
        Object lld = config.get("lld");
        if (lld != null && !(lld instanceof Map)) {
            throw new LqnNlpExportException("config['lld'] must be a dict of {station name: expression in n}, got '"
                    + Lqn_export_nlp.pyTypeName(lld) + "'");
        }
        @SuppressWarnings("unchecked")
        Map<String, ?> lldMap = (Map<String, ?>) lld;
        o.lld = lldMap;
        o.alpha = asDouble(config.get("nlp_alpha"), 20.0);
        // 'refuse' declines an AND-fork by name; 'exp' carries it at E[max] over exponential branches
        Object fork = config.get("nlp_fork");
        o.fork = fork == null ? "refuse" : String.valueOf(fork);
        // warm sweeps before the root-find; a floor, not a cap, since solve() escalates on its own
        o.warm = asInt(config.get("nlp_warm"), 0);
        // iter_max bounds the layered FIXED POINT, which this method does not run: the descent has its own budget
        o.maxiter = asInt(config.get("nlp_maxiter"), 3000);
        return o;
    }

    static int asInt(Object v, int def) {
        if (v == null) {
            return def;
        }
        if (v instanceof Number) {
            return ((Number) v).intValue();
        }
        return Integer.parseInt(String.valueOf(v).trim());
    }

    static double asDouble(Object v, double def) {
        if (v == null) {
            return def;
        }
        if (v instanceof Number) {
            return ((Number) v).doubleValue();
        }
        return Double.parseDouble(String.valueOf(v).trim());
    }

    /** The program of the solver's (forwarding-rewritten) struct under its configured settings. */
    static Lqn_export_nlp.Program program(SolverLN solver, NlpOptions cfg) {
        return Lqn_export_nlp.build(solver.lqn, cfg.lld, cfg.alpha, cfg.fork);
    }

    /**
     * Solve a layered model as one nonlinear program and report its averages.
     *
     * @param solver the SolverLN, constructed with method 'nlp'
     * @return {QN, UN, RN, TN, AN, WN}, each a 1 x nidx row over the ABSOLUTE LQN index, as the layered path returns
     *         them before table assembly
     * @throws LqnNlpExportException when the model uses a feature the form cannot express
     */
    public static Matrix[] analyze(SolverLN solver) {
        NlpOptions cfg = nlpOptions(solver);
        Lqn_export_nlp.Program ns = program(solver, cfg);
        line_debug(solver.options.verbose, String.format("LN nlp: %d variables, %d equalities, %d inequalities, "
                + "%d residuals", ns.NVAR, ns.AEQ.length, ns.AUB.length, ns.NRES));

        Lqn_export_nlp.Result res = ns.solve(cfg.warm, cfg.maxiter);
        double[] x = new double[res.x.length];
        for (int i = 0; i < x.length; i++) {
            x[i] = Math.max(res.x[i], 0.0);
        }
        double obj = ns.objective(x);
        // a root of the square system is this method's counterpart of the layered fixed point converging
        solver.hasconverged = ns.solved(x);
        if (!solver.hasconverged) {
            line_warning("SolverLN", "method='nlp' did not reach a root of the QD-AMVA laws (objective %.3e over %d "
                    + "residuals); the reported means satisfy the linear relations but not every congestion law. "
                    + "solve() already escalated the warm start to 100 sweeps, so raise config['nlp_warm'] past that "
                    + "to start it further along.", obj, ns.NRES);
        }
        // kept for inspection, the way the layered path keeps its per-layer results
        solver.nlpSolution = x;
        solver.nlpObjective = obj;
        return mapToLqn(solver, ns, x);
    }

    /**
     * Place the program's blocks on the LQN index space. Element i of a block is absolute index shift + i.
     * A processor reports Util only; a task Tput, QLen, Util and ResidT; an entry Tput, RespT and QLen; an activity
     * Tput, RespT (host residence plus its calls), QLen, Util and ResidT (per invocation of its entry). Everything
     * else stays NaN, as the layered path leaves it, and an ignored element reports zero.
     */
    static Matrix[] mapToLqn(SolverLN solver, Lqn_export_nlp.Program ns, double[] x) {
        LayeredNetworkStruct lqn = solver.lqn;
        int n = lqn.nidx;
        Matrix QN = nanRow(n), UN = nanRow(n), RN = nanRow(n), TN = nanRow(n), AN = nanRow(n), WN = nanRow(n);
        int hshift = ns.hshift, tshift = ns.tshift, eshift = ns.eshift, ashift = ns.ashift;

        double[] Xe = ns.block(x, "Xe");
        double[] Xa = ns.block(x, "Xa");
        double[] W = ns.block(x, "W");
        double[] S = ns.block(x, "S");
        double[] R = ns.block(x, "R");

        double[] utilA = new double[ns.NA];
        for (int a = 0; a < ns.NA; a++) {
            int h = ns.TASK_HOST[ns.ACT_TASK[a]];
            double busy = ns.ACT_DEMAND[a] * Xa[a];
            // an infinite server reports the mean number busy, a finite pool the fraction of its REACHABLE servers
            utilA[a] = ns.HOST_DELAY[h] ? busy : busy / ns.HOST_MAXMULT[h];
            double resp = W[a];
            for (int c : ns.CALLS_OF_ACT[a]) {
                resp += ns.CALL_MEAN[c] * R[c];
            }
            int aidx = ashift + a;
            TN.set(aidx, Xa[a]);
            RN.set(aidx, resp);
            QN.set(aidx, Xa[a] * resp);
            UN.set(aidx, utilA[a]);
            WN.set(aidx, ns.ACT_VISITS[a] * W[a]);
        }
        for (int e = 0; e < ns.NE; e++) {
            int eidx = eshift + e;
            TN.set(eidx, Xe[e]);
            RN.set(eidx, S[e]);
            QN.set(eidx, Xe[e] * S[e]);
            double u = 0.0;
            for (int a = 0; a < ns.NA; a++) {
                if (ns.ACT_ENTRY[a] == e) {
                    u += utilA[a];
                }
            }
            UN.set(eidx, u);
        }
        for (int t = 0; t < ns.NT; t++) {
            int tidx = tshift + t;
            double tn = 0.0, qn = 0.0, un = 0.0, wn = 0.0;
            for (int e = 0; e < ns.NE; e++) {
                if (ns.ENTRY_TASK[e] == t) {
                    tn += Xe[e];
                    qn += Xe[e] * S[e];
                }
            }
            for (int a = 0; a < ns.NA; a++) {
                if (ns.ACT_TASK[a] == t) {
                    un += utilA[a];
                    wn += ns.ACT_VISITS[a] * W[a];
                }
            }
            TN.set(tidx, tn);
            QN.set(tidx, qn);
            UN.set(tidx, un);
            WN.set(tidx, wn);
        }
        for (int h = 0; h < ns.NH; h++) {
            double u = 0.0;
            for (int a : ns.ACTS_OF_HOST[h]) {
                u += utilA[a];
            }
            UN.set(hshift + h, u);
        }
        // elements outside the workload-anchored component report zero, not NaN, as the layered path zeroes them
        if (solver.ignore != null) {
            for (int idx = 0; idx < n && idx < solver.ignore.length(); idx++) {
                if (solver.ignore.get(idx) != 0) {
                    QN.set(idx, 0.0);
                    UN.set(idx, 0.0);
                    RN.set(idx, 0.0);
                    TN.set(idx, 0.0);
                    AN.set(idx, 0.0);
                    WN.set(idx, 0.0);
                }
            }
        }
        return new Matrix[]{QN, UN, RN, TN, AN, WN};
    }

    private static Matrix nanRow(int n) {
        Matrix m = new Matrix(1, n, n);
        for (int i = 0; i < n; i++) {
            m.set(i, Double.NaN);
        }
        return m;
    }

    // ------------------------------------------------------------------
    // warm starts
    // ------------------------------------------------------------------

    /**
     * Seed the layered fixed point with the QD-AMVA program's solution. Not a method but a STARTING POINT: the layers,
     * layer solvers and iteration stay the layered method's own and converge to ITS fixed point; only the path is
     * short. {@code converged()} drops {@code iter_min} from the stop test of a run seeded this way.
     *
     * @return the program's objective at its solution, for the caller to log
     */
    static double nlpWarmStart(SolverLN solver) {
        NlpOptions cfg = nlpOptions(solver);
        Lqn_export_nlp.Program ns = program(solver, cfg);
        Lqn_export_nlp.Result res = ns.solve(cfg.warm, cfg.maxiter);
        double[] x = new double[res.x.length];
        for (int i = 0; i < x.length; i++) {
            x[i] = Math.max(res.x[i], 0.0);
        }
        ensureIterate(solver);
        seedTimesNlp(solver, ns, x);
        seedThinkTimesNlp(solver, ns, x);
        // the laws the tail of post() pushes, from the program instead of an iteration. updateRoutingProbabilities
        // is NOT among them: the call frequencies it writes are right at construction and it reads a layer result
        // that does not exist yet. Iteration 1 runs it normally.
        solver.updateLayers(0);
        solver.refreshEnsembleLaws();
        solver.warmstarted = true;
        return ns.objective(x);
    }

    /** The program's service, residence and throughput, written onto the iterate. */
    private static void seedTimesNlp(SolverLN solver, Lqn_export_nlp.Program ns, double[] x) {
        LayeredNetworkStruct lqn = solver.lqn;
        double[] Xe = ns.block(x, "Xe");
        double[] Xa = ns.block(x, "Xa");
        double[] W = ns.block(x, "W");
        double[] S = ns.block(x, "S");
        double[] R = ns.block(x, "R");
        double[] y = ns.CALL_MEAN;

        // an activity's SERVICE time is its whole execution, host residence plus its calls; its RESIDENCE is the
        // host part alone, per invocation of the entry, so it carries the visits
        for (int a = 0; a < ns.NA; a++) {
            int idx = lqn.ashift + a;
            double sv = W[a];
            for (int c : ns.CALLS_OF_ACT[a]) {
                sv += y[c] * R[c];
            }
            solver.servt.set(idx, sv);
            solver.residt.set(idx, ns.ACT_VISITS[a] * W[a]);
            solver.tput.set(idx, Xa[a]);
            int h = ns.TASK_HOST[ns.ACT_TASK[a]];
            double busy = ns.ACT_DEMAND[a] * Xa[a];
            solver.util.set(idx, ns.HOST_DELAY[h] ? busy : busy / ns.HOST_MAXMULT[h]);
        }
        for (int e = 0; e < ns.NE; e++) {
            int idx = lqn.eshift + e;
            solver.servt.set(idx, S[e]);
            solver.residt.set(idx, S[e]);
            solver.tput.set(idx, Xe[e]);
        }
        for (int t = 0; t < ns.NT; t++) {
            double tn = 0.0;
            for (int e = 0; e < ns.NE; e++) {
                if (ns.ENTRY_TASK[e] == t) {
                    tn += Xe[e];
                }
            }
            solver.tput.set(lqn.tshift + t, tn);
        }
        for (int c = 0; c < ns.NC; c++) {
            solver.callservt.set(c, R[c]);
            solver.callresidt.set(c, y[c] * R[c]);
        }
        fitProcesses(solver);
    }

    /**
     * The surrogate client delays: what a starting point is MADE of, since they are the rest of a caller's cycle.
     * updateThinkTimes will not supply them here, as it reads a layer result that does not exist yet. The law is
     * that method's own, idle threads over throughput less the declared think time, with the busy threads read off
     * the program: BC(c) = X(c)*S(e) is call c's hold on its CALLEE and BR(r) the threads reference task r holds.
     */
    private static void seedThinkTimesNlp(SolverLN solver, Lqn_export_nlp.Program ns, double[] x) {
        LayeredNetworkStruct lqn = solver.lqn;
        double[] BC = ns.block(x, "BC");
        double[] BR = ns.block(x, "BR");
        for (int t = 0; t < ns.NT; t++) {
            int idx = lqn.tshift + t;
            double X = solver.tput.get(idx);
            if (X <= GlobalConstants.Zero) {
                continue;
            }
            int ri = -1;
            for (int r = 0; r < ns.REF_TASKS.length; r++) {
                if (ns.REF_TASKS[r] == t) {
                    ri = r;
                    break;
                }
            }
            double busy;
            if (ri >= 0) {
                busy = BR[ri];
            } else {
                busy = 0.0;
                for (int c : ns.CALLS_INTO_TASK[t]) {
                    busy += BC[c];
                }
            }
            double z = ns.TASK_THINK[t];
            double mult = ns.TASK_MULT[t];
            setThinkTime(solver, idx, X, busy, z, Double.isInfinite(mult), mult);
        }
    }

    /**
     * Seed the layered fixed point with the Method of Layers (Lqn_mol) solution. Lqn_mol carries the four vectors
     * the iterate is made of, servt, residt, callservt and thinkt; only the surrogate delays are re-derived, under
     * SolverLN's own law at Lqn_mol's busy-thread counts. Its scope is narrower than the program's: activity graphs,
     * second phases, asynchronous and forwarding calls and the rest are refused by Lqn_mol, by name.
     *
     * @return Lqn_mol's final residual, for the caller to log
     */
    static double molWarmStart(SolverLN solver) {
        LayeredNetworkStruct lqn = solver.lqn;
        Lqn_mol.Options mo = new Lqn_mol.Options();
        jline.solvers.SolverOptions.Config config = solver.options == null ? null : solver.options.config;
        if (config != null) {
            // built to ITS OWN tolerance: LN's iter_tol stops a different iteration and would hand over a state
            // still two digits out
            mo.iter_max = asInt(config.get("mol_iter_max"), 200);
            mo.iter_tol = asDouble(config.get("mol_iter_tol"), 1e-6);
            mo.relax_factor = asDouble(config.get("mol_relax_factor"), 0.5);
        }
        Lqn_mol.Result info = Lqn_mol.lqn_mol(lqn, mo);
        ensureIterate(solver);

        // ENTRY-ONLY IS WHAT MAKES THIS A COPY: each entry binds one activity executed once per invocation
        for (int eidx = lqn.eshift; eidx < lqn.eshift + lqn.nentries; eidx++) {
            int aidx = lqn.actsof.get(eidx).get(0);
            double xe = info.TN[eidx];
            solver.servt.set(eidx, info.servt[eidx]);
            solver.residt.set(eidx, info.servt[eidx]);
            solver.tput.set(eidx, xe);
            solver.servt.set(aidx, info.servt[eidx]);
            solver.residt.set(aidx, info.residt[eidx]);
            solver.tput.set(aidx, xe);
            solver.util.set(aidx, info.UN[eidx]);
        }
        for (int tidx = lqn.tshift; tidx < lqn.tshift + lqn.ntasks; tidx++) {
            solver.tput.set(tidx, info.TN[tidx]);
        }
        for (int c = 0; c < lqn.ncalls; c++) {
            Double ym = lqn.callproc_mean == null ? null : lqn.callproc_mean.get(c);
            double y = (ym == null || Double.isNaN(ym)) ? 0.0 : ym;
            solver.callservt.set(c, info.callservt[c]);
            solver.callresidt.set(c, y * info.callservt[c]);
        }
        fitProcesses(solver);

        // Lqn_mol keeps its own thinkt in the submodel Z convention, so SolverLN's law is applied to its busy
        // threads instead: QN at a task index is sum_e X(e) S(e), by Little's law over the task's entries
        for (int tidx = lqn.tshift; tidx < lqn.tshift + lqn.ntasks; tidx++) {
            double X = info.TN[tidx];
            if (X <= GlobalConstants.Zero) {
                continue;
            }
            double mult = molMult(lqn, tidx);
            setThinkTime(solver, tidx, X, info.QN[tidx], molThink(lqn, tidx), !isFiniteD(mult), Math.max(1.0, mult));
        }
        solver.updateLayers(0);
        solver.refreshEnsembleLaws();
        solver.warmstarted = true;
        return info.resid;
    }

    /** The multiplicity of element idx, a non-finite value meaning INF and 0 counting as 1. */
    private static double molMult(LayeredNetworkStruct lqn, int idx) {
        if (lqn.mult == null || idx >= lqn.mult.length()) {
            return 1.0;
        }
        double m = lqn.mult.get(idx);
        return m == 0.0 ? 1.0 : m;
    }

    /** The DECLARED think time of task tidx, zero when absent, non-finite or negative. */
    private static double molThink(LayeredNetworkStruct lqn, int tidx) {
        Distribution d = lqn.think == null ? null : lqn.think.get(tidx);
        if (d == null) {
            return 0.0;
        }
        double z = d.getMean();
        return (!isFiniteD(z) || z < 0.0) ? 0.0 : z;
    }

    private static boolean isFiniteD(double v) {
        return !Double.isNaN(v) && !Double.isInfinite(v);
    }

    /**
     * thinkt(idx) from SolverLN's surrogate-delay law. The POPULATION IS THE LAYER'S, not the task's multiplicity:
     * an infinite-server task holds as many threads as can reach it.
     */
    private static void setThinkTime(SolverLN solver, int idx, double X, double busy, double z, boolean infMult,
                                     double mult) {
        double njobs = Matrix.extractRows(solver.njobs, idx, idx + 1, null).elementMax();
        double val;
        if (solver.lqn.sched.get(idx) == SchedStrategy.INF || infMult) {
            val = (njobs - busy) / X - z;
        } else {
            val = njobs * Math.abs(1.0 - busy / mult) / X - z;
        }
        double tk = Math.max(GlobalConstants.Zero, Math.max(0.0, val) + solver.setupCharge(idx));
        solver.thinkt.set(idx, tk);
        if (tk + z > 0) {
            solver.thinktproc.put(idx, Exp.fitMean(tk + z));
        }
    }

    /** Refit the exponential laws the layers read from the freshly written means. */
    private static void fitProcesses(SolverLN solver) {
        LayeredNetworkStruct lqn = solver.lqn;
        for (int i = 0; i < lqn.nidx; i++) {
            if (solver.servt.get(i) > 0) {
                solver.servtproc.put(i, Exp.fitMean(solver.servt.get(i)));
            }
        }
        for (int c = 0; c < lqn.ncalls; c++) {
            if (solver.callservt.get(c) > 0) {
                solver.callservtproc.put(c, Exp.fitMean(solver.callservt.get(c)));
            }
        }
    }

    /**
     * Allocate the parts of the iterate that the first metric update would otherwise create: a seed is written
     * before any layer has been solved.
     */
    private static void ensureIterate(SolverLN solver) {
        LayeredNetworkStruct lqn = solver.lqn;
        if (solver.residt == null) {
            solver.residt = new Matrix(1, lqn.nidx, lqn.nidx);
        }
        int nc = Math.max(lqn.ncalls, 1);
        if (solver.callservt == null) {
            solver.callservt = new Matrix(1, nc, nc);
        }
        if (solver.callresidt == null) {
            solver.callresidt = new Matrix(1, nc, nc);
        }
        if (solver.thinkt == null) {
            solver.thinkt = new Matrix(1, lqn.ntasks + lqn.tshift, lqn.ntasks + lqn.tshift);
        }
        if (solver.thinktproc == null) {
            solver.thinktproc = new HashMap<Integer, Distribution>();
        }
        if (solver.servtproc == null) {
            solver.servtproc = new HashMap<Integer, Distribution>();
        }
        if (solver.callservtproc == null) {
            solver.callservtproc = new HashMap<Integer, Distribution>();
        }
    }
}

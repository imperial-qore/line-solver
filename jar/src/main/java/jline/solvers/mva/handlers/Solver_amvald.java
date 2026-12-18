/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mva.handlers;

import jline.io.LineInputException;
import jline.io.ErrorId;
import jline.GlobalConstants;
import jline.api.pfqn.ld.*;
import jline.api.sn.SnDeaggregateChainResults;
import jline.api.sn.SnGetDemandsChain;
import jline.io.InputOutput;
import jline.io.Ret;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.constant.SolverType;
import jline.solvers.Solver;
import jline.solvers.SolverOptions;
import jline.solvers.mva.MVAResult;
import jline.lang.nodes.Station;
import jline.util.SerializableFunction;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Handler for the solver_amvald function
 */
public final class Solver_amvald {

    private Solver_amvald() {
    }

    /**
     * Priority of each chain: the highest priority (lowest value) among its classes.
     * The AMVA forward pass works in chain space, so reading sn.classprio by chain index
     * paired a chain with an unrelated class whenever class switching merged classes.
     */
    static Matrix chainPriorities(NetworkStruct sn) {
        int K = sn.nchains;
        Matrix chainprio = new Matrix(1, K);
        for (int c = 0; c < K; c++) {
            double p = Double.POSITIVE_INFINITY;
            for (int r = 0; r < sn.nclasses; r++) {
                if (sn.chains.get(c, r) > 0) p = Math.min(p, sn.classprio.get(0, r));
            }
            chainprio.set(0, c, Double.isInfinite(p) ? 0.0 : p);
        }
        return chainprio;
    }

    /**
     * The priority arms (HOL, FCFSPRPRIO) carry ONE priority per chain. A chain whose
     * classes have different priorities (class switching across priority levels) would be
     * answered for its highest level alone, silently (45.4% off CTMC on the high class of a
     * two-class ClassSwitch model), so it is refused, as MATLAB
     * {@code SolverMVA.supportsPreemptivePriority} does.
     */
    static void refuseMixedPriorityChains(NetworkStruct sn) {
        int prioStation = -1;
        for (int i = 0; i < sn.nstations && prioStation < 0; i++) {
            SchedStrategy ss = sn.sched.get(sn.stations.get(i));
            if (ss == SchedStrategy.HOL || ss == SchedStrategy.FCFSPRPRIO) prioStation = i;
        }
        if (prioStation < 0) return;
        for (int c = 0; c < sn.nchains; c++) {
            double first = Double.NaN;
            for (int r = 0; r < sn.nclasses; r++) {
                if (sn.chains.get(c, r) <= 0) continue;
                double p = sn.classprio.get(0, r);
                if (Double.isNaN(first)) {
                    first = p;
                } else if (p != first) {
                    throw new jline.io.LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                            "Chain %d mixes classes of different priority (class switching across priority levels) "
                                    + "and station %d uses a priority discipline. The MVA priority arms carry one "
                                    + "priority per chain; use SolverCTMC, SolverSSA or SolverJMT.",
                            c + 1, prioStation + 1));
                }
            }
        }
    }

    public static MVAResult solver_amvald(NetworkStruct sn, SolverOptions options) {
        return solver_amvald(sn, options, false);
    }

    /**
     * The AMVA-LD fixed point. {@code relax} runs the forward step with the saturation
     * relaxation (see {@link #solver_amvald_forward}); it is set only by this method's own
     * rerun of a solve that did not converge, so a model that converges without it keeps
     * its answer bit for bit (solver_amvald.m).
     */
    private static MVAResult solver_amvald(NetworkStruct sn, SolverOptions options, boolean relax) {
        if (options == null) {
            options = new SolverOptions(SolverType.MVA);
        }
        long startTime = System.nanoTime();

        Ret.snGetDemands res = SnGetDemandsChain.snGetDemandsChain(sn);
        Matrix Lchain = res.Dchain;
        Matrix STchain = res.STchain;
        Matrix Vchain = res.Vchain;
        Matrix alpha = res.alpha;
        Matrix Nchain = res.Nchain;
        Matrix SCVchain = res.SCVchain;
        Matrix refstatchain = res.refstatchain;

        int M = sn.nstations;
        int K = sn.nchains;
        // the priority sets below are indexed by CHAIN, so a chain takes the highest priority (lowest value) of its classes
        refuseMixedPriorityChains(sn);
        final Matrix chainprio = chainPriorities(sn);
        double Nt = 0.0;
        for (int col = 0; col < Nchain.getNumCols(); col++) {
            if (Double.isFinite(Nchain.get(0, col))) Nt += Nchain.get(0, col);
        }
        double tol = options.iter_tol;
        Matrix nservers = sn.nservers;
        Matrix schedparam = sn.schedparam;
        Matrix lldscaling = sn.lldscaling;
        Map<Station, SerializableFunction<Matrix, Matrix>> cdscaling = sn.cdscaling;
        Map<Station, SerializableFunction<Matrix, Matrix>> jdscaling = sn.jdscaling;
        List<Station> stations = sn.stations;
        List jobClasses = sn.jobclasses;

        List<SchedStrategy> sched = new ArrayList<SchedStrategy>();
        for (int i = 0; i < M; i++) {
            sched.add(sn.sched.get(sn.stations.get(i)));
        }
        // A station with at least as many servers as the closed jobs that can ever reach it never
        // queues, whatever its (single-server-per-job) discipline, so the forward pass treats it
        // as the exact delay it is. The multiserver terms err there: a 6-server FCFS station
        // visited by 4 jobs read R = 1.177 against the exact S = 1.1085, enough to give each
        // layer of an LQN its own chain throughput. Load-, class- and joint-dependent stations
        // keep their own rates and are excluded. Mirrors solver_amvald.m.
        for (int k = 0; k < M; k++) {
            double c = nservers.get(k, 0);
            if (!Double.isFinite(c)) continue;
            boolean any = false, open = false;
            double nvis = 0.0;
            for (int r = 0; r < K; r++) {
                if (Vchain.get(k, r) > 0 && STchain.get(k, r) > 0) {
                    any = true;
                    if (Double.isInfinite(Nchain.get(0, r))) open = true;
                    else nvis += Nchain.get(0, r);
                }
            }
            if (!any || open || nvis > c) continue;
            SchedStrategy s = sched.get(k);
            if (s != SchedStrategy.FCFS && s != SchedStrategy.SIRO && s != SchedStrategy.LCFS && s != SchedStrategy.LCFSPR
                    && s != SchedStrategy.PS && s != SchedStrategy.HOL && s != SchedStrategy.FCFSPRIO && s != SchedStrategy.FCFSPRPRIO) {
                continue;
            }
            boolean hasLD = false;
            if (lldscaling != null && !lldscaling.isEmpty() && lldscaling.getNumRows() > k) {
                for (int j = 0; j < lldscaling.getNumCols(); j++) {
                    if (lldscaling.get(k, j) != 1.0) { hasLD = true; break; }
                }
            }
            Station st = stations.get(k);
            boolean hasCD = cdscaling != null && cdscaling.get(st) != null;
            boolean hasJD = jdscaling != null && jdscaling.get(st) != null;
            if (!hasLD && !hasCD && !hasJD) sched.set(k, SchedStrategy.INF);
        }

        // Which chains are open only because the fork-join transform made them so.
        // A chain qualifies when EVERY class in it is an MMT auxiliary class: the
        // transform gives the auxiliaries a chain of their own, and a chain mixing the
        // two would carry real exogenous traffic that must not be deflated. All-false
        // on every model the user actually wrote, and the forward pass then behaves
        // exactly as before.
        boolean[] fjauxchain = new boolean[K];
        if (sn.fjauxclass != null && sn.fjauxclass.elementMax() > 0) {
            for (int c = 0; c < K; c++) {
                boolean allAux = false;
                for (int r = 0; r < sn.chains.getNumCols() && r < sn.fjauxclass.getNumCols(); r++) {
                    if (sn.chains.get(c, r) > 0) {
                        if (sn.fjauxclass.get(0, r) > 0) {
                            allAux = true;
                        } else {
                            allAux = false;
                            break;
                        }
                    }
                }
                fjauxchain[c] = allAux;
            }
        }

        Matrix Uchain = new Matrix(M, K);
        Matrix Tchain = new Matrix(M, K);
        Matrix Rchain = new Matrix(M, K);
        Matrix Cchain_s = new Matrix(1, K);

        Matrix Qchain = (options.init_sol != null) ? options.init_sol.copy() : null;
        if (Qchain != null && !Qchain.isEmpty() && (Qchain.getNumRows() != M || Qchain.getNumCols() != K)) {
            // stale warm-start hint from a different station/chain basis
            Qchain = null;
        }
        if ((Qchain == null) || (Qchain.isEmpty())) {
            // balanced initialization to match MATLAB implementation
            Qchain = Matrix.ones(M, K);

            // Normalize by column sums and multiply by Nchain values
            for (int col = 0; col < K; col++) {
                double colSum = Qchain.sumCols(col);
                for (int row = 0; row < M; row++) {
                    Qchain.set(row, col, (Qchain.get(row, col) / colSum) * Nchain.get(col));
                }
            }

            // Set infinite values to 0 (open classes)
            Qchain.apply(GlobalConstants.Inf, 0.0, "equal");

            // For open classes, set reference station queue length to 0
            for (int r = 0; r < Nchain.getNumCols(); r++) {
                if (Double.isInfinite(Nchain.get(r))) {
                    Qchain.set((int) refstatchain.get(r), r, 0.0);
                }
            }
        }

        List<Integer> nnzclasses = new ArrayList<Integer>();
        Matrix Xchain = new Matrix(1, STchain.getNumCols());
        for (int r = 0; r < Nchain.getNumCols(); r++) {
            if (Double.isInfinite(Nchain.get(0, r))) {
                Xchain.set(0, r, 1.0 / STchain.get((int) refstatchain.get(r, 0), r));
            } else {
                Xchain.set(0, r, 1.0 / STchain.sumCols(r));
            }

            if (Nchain.get(0, r) > 0) nnzclasses.add(r);
        }

        for (int k = 0; k < M; k++) {
            for (Integer r : nnzclasses) {
                if (Double.isInfinite(nservers.get(k, 0))) {
                    Uchain.set(k, r, Vchain.get(k, r) * STchain.get(k, r) * Xchain.get(0, r));
                } else {
                    Uchain.set(k, r, (Vchain.get(k, r) * STchain.get(k, r) * Xchain.get(0, r)) / nservers.get(k, 0));
                }
            }
        }

        if (options.config.np_priority == null) options.config.np_priority = "default";
        if (options.config.multiserver == null) options.config.multiserver = "default";
        if (options.config.highvar == null) options.config.highvar = "default";

        if ("default".equals(options.method)) {
            if (Nt <= 2) options.method = "bs";
            else options.method = "lin";
        }

        // Use list JLineMatrix to represent 3-D Matrix
        List<Matrix> gamma = new ArrayList<Matrix>();
        Matrix tau = new Matrix(K, K);
        if ("default".equals(options.method) || "amva_lin".equals(options.method) || "lin".equals(options.method)
                || "amva_qdlin".equals(options.method) || "qdlin".equals(options.method)) {
            int i = 0;
            while (i < K) {
                gamma.add(new Matrix(K, M));
                i++;
            }
        } else {
            gamma.add(new Matrix(K, M));
        }

        /* Main Loop */
        double omicron = 0.5; // under-relaxation parameter
        double outer_iter = 0.0;
        int totiter = 0;
        // The Linearizer takes ONE damped sweep per population per outer pass and
        // carries each N-1_s iterate into the next pass, so the outer loop is bounded
        // by the sweep budget alone. Restarting the N-1_s solves from Q*(Nt-1)/Nt and
        // cutting them at sqrt(iter_max) sweeps built gamma from unconverged iterates
        // and made the recursion cycle (2-server PS shared by two classes of 50:
        // X 124.9 -> 87.7 -> 115 -> 124.9 at the default budget), although the
        // Linearizer map itself contracts there (spectral radius 0.225). The other
        // methods keep their nested loops. See _kb/06-solver-catalog.md (MVA section).
        boolean isLinearizer = "default".equals(options.method) || "lin".equals(options.method)
                || "qdlin".equals(options.method);
        double blockMin = isLinearizer ? 1.0 : 2.0;
        double blockCap = isLinearizer ? 1.0 : FastMath.floor(FastMath.sqrt((double) options.iter_max)) + 1.0;
        double outerCap = isLinearizer ? Double.POSITIVE_INFINITY : FastMath.sqrt((double) options.iter_max);
        Matrix[] keepQ_s = new Matrix[K]; // N-1_s iterates of the previous outer pass
        Matrix[] keepX_s = new Matrix[K];
        Matrix[] keepU_s = new Matrix[K];
        double[] subResid = new double[K]; // residual of the last N-1_s sweep, per class s
        double innerResid = Double.POSITIVE_INFINITY; // residual of the last population-N sweep
        jline.io.LineConsole.loop("running the AMVA fixed point (tolerance %s)",
                Double.toString(tol));
        Matrix QchainOuter_1 = Qchain.copy();
        Matrix XchainOuter_1 = Xchain.copy();
        Matrix UchainOuter_1 = Uchain.copy();
        // Initialized to STchain so an early wall-clock timeout (options.timeout)
        // that breaks before any forward evaluation still yields a valid result.
        Matrix STeff = STchain.copy();
        while ((outer_iter < 2 || Qchain.sub(QchainOuter_1).elementMaxAbs() > tol || maxOf(subResid) > tol
                || (isLinearizer && innerResid > tol))
                && (outer_iter < outerCap)
                && (!isLinearizer || totiter <= options.iter_max)
                && (outer_iter == 0 || !jline.util.LineTimeout.exceeded())) {
            outer_iter++;

            QchainOuter_1 = Qchain.copy();
            XchainOuter_1 = Xchain.copy();
            UchainOuter_1 = Uchain.copy();
            // baseline the tau differences below are taken against; null when no recursion runs
            Matrix Xchain_ref = ("default".equals(options.method) || "lin".equals(options.method)
                    || "qdlin".equals(options.method)) ? XchainOuter_1 : null;

            if (Double.isFinite(Nt) && Nt > 0) {
                if ("default".equals(options.method) || "lin".equals(options.method) || "qdlin".equals(options.method)) {
                    /* Iteration at population N-1_s */
                    for (int s = 0; s < K; s++) {
                        if (Double.isFinite(Nchain.get(0, s))) {
                            double iter_s = 0.0;
                            List<Integer> sList = new ArrayList<Integer>();
                            sList.add(s);
                            Matrix Nchain_s = Matrix.oner(Nchain, new ArrayList<Integer>(sList));
                            Matrix Qchain_s;
                            Matrix Xchain_s;
                            Matrix Uchain_s;
                            if (keepQ_s[s] != null) {
                                // continue from this population's iterate of the previous pass
                                Qchain_s = keepQ_s[s].copy();
                                Xchain_s = keepX_s[s].copy();
                                Uchain_s = keepU_s[s].copy();
                            } else {
                                Qchain_s = Qchain.copy();
                                Qchain_s.scaleEq((Nt - 1) / Nt, Qchain_s);
                                Xchain_s = Xchain.copy();
                                Xchain_s.scaleEq((Nt - 1) / Nt, Xchain_s);
                                Uchain_s = Uchain.copy();
                                Uchain_s.scaleEq((Nt - 1) / Nt, Uchain_s);
                            }
                            Matrix Qchain_s_1 = Qchain_s.copy();
                            Matrix Xchain_s_1 = Xchain_s.copy();
                            Matrix Uchain_s_1 = Uchain_s.copy();

                            int count_inf = 0;
                            double Nt_s = 0.0;
                            Matrix deltaclass = new Matrix(Nchain_s.getNumRows(), Nchain_s.getNumCols());
                            List<Integer> ocl = new ArrayList<Integer>();
                            List<Integer> ccl = new ArrayList<Integer>();
                            List<Integer> nnzclasses_s = new ArrayList<Integer>();
                            for (int col = 0; col < Nchain_s.getNumCols(); col++) {
                                double nchainValue = Nchain_s.get(0, col);
                                if (Double.isInfinite(nchainValue)) {
                                    count_inf++;
                                    deltaclass.set(0, col, 1.0);
                                    ocl.add(col);
                                } else {
                                    Nt_s += nchainValue;
                                    deltaclass.set(0, col, (nchainValue - 1) / nchainValue);
                                    if (nchainValue > 0) ccl.add(col);
                                }

                                if (nchainValue > 0) nnzclasses_s.add(col);
                            }
                            double delta = (count_inf == Nchain_s.getNumCols()) ? 1.0 : (Nt_s - 1) / Nt_s;

                            Map<Integer, List<Integer>> nnzclasses_eprio = new HashMap<Integer, List<Integer>>(nnzclasses_s.size());
                            Map<Integer, List<Integer>> nnzclasses_hprio = new HashMap<Integer, List<Integer>>(nnzclasses_s.size());
                            Map<Integer, List<Integer>> nnzclasses_ehprio = new HashMap<Integer, List<Integer>>(nnzclasses_s.size());
                            Map<Integer, List<Integer>> nnzclasses_lprio = new HashMap<Integer, List<Integer>>(nnzclasses_s.size());
                            for (Integer r : nnzclasses_s) {
                                double prio = chainprio.get(0, r);
                                List<Integer> eprio_list = new ArrayList<Integer>();
                                List<Integer> hprio_list = new ArrayList<Integer>();
                                List<Integer> lprio_list = new ArrayList<Integer>();
                                for (int i = 0; i < chainprio.getNumCols(); i++) {
                                    if (Double.compare(prio, chainprio.get(0, i)) == 0) eprio_list.add(i);
                                    else if (Double.compare(prio, chainprio.get(0, i)) > 0) hprio_list.add(i);
                                    else lprio_list.add(i);
                                }
                                List<Integer> eprio_common = new ArrayList<Integer>(nnzclasses_s);
                                List<Integer> hprio_common = new ArrayList<Integer>(nnzclasses_s);
                                List<Integer> lprio_common = new ArrayList<Integer>(nnzclasses_s);
                                eprio_common.retainAll(eprio_list);
                                hprio_common.retainAll(hprio_list);
                                lprio_common.retainAll(lprio_list);
                                nnzclasses_eprio.put(r, eprio_common);
                                nnzclasses_hprio.put(r, hprio_common);
                                nnzclasses_lprio.put(r, lprio_common);

                                Set<Integer> ehprio_common = new LinkedHashSet<Integer>(eprio_common);
                                ehprio_common.addAll(hprio_common);
                                nnzclasses_ehprio.put(r, new ArrayList<Integer>(ehprio_common));
                            }
                            while ((iter_s < blockMin || Qchain_s.sub(Qchain_s_1).elementMaxAbs() > tol)
                                    && (iter_s < blockCap)
                                    && (iter_s == 0 || !jline.util.LineTimeout.exceeded())) {
                                iter_s++;

                                Qchain_s_1 = Qchain_s.copy();
                                Xchain_s_1 = Xchain_s.copy();
                                Uchain_s_1 = Uchain_s.copy();

                                Pair<Matrix, Matrix> ret2 = solver_amvald_forward(gamma,
                                        tau,
                                        Xchain_ref,
                                        Qchain_s_1,
                                        Xchain_s_1,
                                        Uchain_s_1,
                                        STchain,
                                        Vchain,
                                        Nchain_s,
                                        SCVchain,
                                        Nt_s,
                                        delta,
                                        deltaclass,
                                        ocl,
                                        ccl,
                                        nnzclasses_s,
                                        nnzclasses_eprio,
                                        nnzclasses_hprio,
                                        nnzclasses_ehprio,
                                        nnzclasses_lprio,
                                        M,
                                        K,
                                        nservers,
                                        schedparam,
                                        lldscaling,
                                        cdscaling,
                                        jdscaling,
                                        sched,
                                        stations,
                                        options,
                                        fjauxchain,
                                        relax);
                                totiter++;
                                if (totiter > options.iter_max) {
                                    break;
                                }
                                Matrix Wchain_s = ret2.getLeft();
                                Matrix STeff_s = ret2.getRight();

                                for (Integer r : nnzclasses) {
                                    if (Wchain_s.sumCols(r) == 0.0) {
                                        Xchain_s.remove(0, r);
                                    } else {
                                        if (Double.isInfinite(Nchain_s.get(0, r))) {
                                            double sumValue = 0.0;
                                            for (int row = 0; row < Vchain.getNumRows(); row++) {
                                                sumValue += Vchain.get(row, r) * Wchain_s.get(row, r);
                                            }
                                            Cchain_s.set(0, r, sumValue);
                                        } else if (Nchain.get(0, r) == 0.0) {
                                            Xchain_s.remove(0, r);
                                            Cchain_s.remove(0, r);
                                        } else {
                                            double sumValue = 0.0;
                                            for (int row = 0; row < Vchain.getNumRows(); row++) {
                                                sumValue += Vchain.get(row, r) * Wchain_s.get(row, r);
                                            }
                                            Cchain_s.set(0, r, sumValue);
                                            Xchain_s.set(0, r,
                                                    omicron * Nchain_s.get(0, r) / Cchain_s.get(0, r) + (1 - omicron) * Xchain_s_1.get(0, r));
                                        }
                                    }
                                    for (int k = 0; k < M; k++) {
                                        Qchain_s.set(k, r,
                                                omicron * Xchain_s.get(0, r) * Vchain.get(k, r) * Wchain_s.get(k, r) + (1 - omicron) * Qchain_s_1.get(k, r));
                                        Uchain_s.set(k, r,
                                                omicron * Vchain.get(k, r) * STeff_s.get(k, r) * Xchain_s.get(0, r) + (1 - omicron) * Uchain_s_1.get(k, r));
                                    }
                                }
                                subResid[s] = FastMath.max(Qchain_s.sub(Qchain_s_1).elementMaxAbs(),
                                        popResid(Qchain_s, Nchain_s, Nchain, nnzclasses, Wchain_s));
                            }
                            keepQ_s[s] = Qchain_s.copy();
                            keepX_s[s] = Xchain_s.copy();
                            keepU_s[s] = Uchain_s.copy();

                            if ("default".equals(options.method) || "lin".equals(options.method)) {
                                int k = 0;
                                while (k < M) {
                                    for (Integer r : nnzclasses) {
                                        if (Double.isFinite(Nchain.get(0, r)) && Nchain_s.get(0, r) > 0) {
                                            gamma.get(r).set(s, k,
                                                    Qchain_s_1.get(k, r) / Nchain_s.get(0, r) - QchainOuter_1.get(k, r) / Nchain.get(0, r));
                                        }
                                    }
                                    k++;
                                }
                            } else {
                                int k = 0;
                                while (k < M) {
                                    gamma.get(0).set(s, k,
                                            Qchain_s_1.sumRows(k) / (Nt - 1) - QchainOuter_1.sumRows(k) / Nt);
                                    k++;
                                }
                            }

                            for (Integer r : nnzclasses) {
                                tau.set(s, r, Xchain_s_1.get(0, r) - XchainOuter_1.get(0, r));
                            }
                        }
                    }
                }
            }

            double inner_iter = 0.0;
            Matrix Qchain_inner = Qchain.copy();
            Matrix Xchain_inner = Xchain.copy();
            Matrix Uchain_inner = Uchain.copy();

            int count_inf = 0;
            double Nt_inner = 0.0;
            Matrix deltaclass = new Matrix(Nchain.getNumRows(), Nchain.getNumCols());
            List<Integer> ocl = new ArrayList<Integer>();
            List<Integer> ccl = new ArrayList<Integer>();
            List<Integer> nnzclasses_inner = new ArrayList<Integer>();
            for (int col = 0; col < Nchain.getNumCols(); col++) {
                double nchainValue = Nchain.get(0, col);
                if (Double.isInfinite(nchainValue)) {
                    count_inf++;
                    deltaclass.set(0, col, 1.0);
                    ocl.add(col);
                } else {
                    Nt_inner += nchainValue;
                    deltaclass.set(0, col, (nchainValue - 1) / nchainValue);
                    if (nchainValue > 0) ccl.add(col);
                }

                if (nchainValue > 0) nnzclasses_inner.add(col);
            }
            double delta = (count_inf == Nchain.getNumCols()) ? 1.0 : (Nt_inner - 1) / Nt_inner;

            Map<Integer, List<Integer>> nnzclasses_eprio = new HashMap<Integer, List<Integer>>(nnzclasses_inner.size());
            Map<Integer, List<Integer>> nnzclasses_hprio = new HashMap<Integer, List<Integer>>(nnzclasses_inner.size());
            Map<Integer, List<Integer>> nnzclasses_ehprio = new HashMap<Integer, List<Integer>>(nnzclasses_inner.size());
            Map<Integer, List<Integer>> nnzclasses_lprio = new HashMap<Integer, List<Integer>>(nnzclasses_inner.size());
            for (Integer r : nnzclasses_inner) {
                double prio = chainprio.get(0, r);
                List<Integer> eprio_list = new ArrayList<Integer>();
                List<Integer> hprio_list = new ArrayList<Integer>();
                List<Integer> lprio_list = new ArrayList<Integer>();
                for (int i = 0; i < chainprio.getNumCols(); i++) {
                    if (Double.compare(prio, chainprio.get(0, i)) == 0) eprio_list.add(i);
                    else if (Double.compare(prio, chainprio.get(0, i)) > 0) hprio_list.add(i);
                    else lprio_list.add(i);
                }
                List<Integer> eprio_common = new ArrayList<Integer>(nnzclasses_inner);
                List<Integer> hprio_common = new ArrayList<Integer>(nnzclasses_inner);
                List<Integer> lprio_common = new ArrayList<Integer>(nnzclasses_inner);
                eprio_common.retainAll(eprio_list);
                hprio_common.retainAll(hprio_list);
                lprio_common.retainAll(lprio_list);
                nnzclasses_eprio.put(r, eprio_common);
                nnzclasses_hprio.put(r, hprio_common);
                nnzclasses_lprio.put(r, lprio_common);

                Set<Integer> ehprio_common = new LinkedHashSet<Integer>(eprio_common);
                ehprio_common.addAll(hprio_common);
                nnzclasses_ehprio.put(r, new ArrayList<Integer>(ehprio_common));
            }
            while ((inner_iter < blockMin || Qchain_inner.sub(Qchain).elementMaxAbs() > tol)
                    && (inner_iter < blockCap)
                    && (inner_iter == 0 || !jline.util.LineTimeout.exceeded())) {
                inner_iter++;

                Qchain_inner = Qchain.copy();
                Xchain_inner = Xchain.copy();
                Uchain_inner = Uchain.copy();

                Pair<Matrix, Matrix> ret2 = solver_amvald_forward(gamma,
                        tau,
                        Xchain_ref,
                        Qchain_inner,
                        Xchain_inner,
                        Uchain_inner,
                        STchain,
                        Vchain,
                        Nchain,
                        SCVchain,
                        Nt_inner,
                        delta,
                        deltaclass,
                        ocl,
                        ccl,
                        nnzclasses_inner,
                        nnzclasses_eprio,
                        nnzclasses_hprio,
                        nnzclasses_ehprio,
                        nnzclasses_lprio,
                        M,
                        K,
                        nservers,
                        schedparam,
                        lldscaling,
                        cdscaling,
                        jdscaling,
                        sched,
                        stations,
                        options,
                        fjauxchain,
                        relax);
                totiter++;
                if (jline.io.LineConsole.ownsLog()) {
                    jline.io.LineConsole.iter(totiter,
                            "AMVA sweep %d: queue-length residual %.3e",
                            totiter, Qchain_inner.sub(Qchain).elementMaxAbs());
                }
                if (totiter > options.iter_max) {
                    break;
                }
                Matrix Wchain = ret2.getLeft();
                STeff = ret2.getRight();

                for (Integer r : nnzclasses) {
                    if (Wchain.sumCols(r) == 0.0) {
                        Xchain.remove(0, r);
                    } else {
                        if (Double.isInfinite(Nchain.get(0, r))) {
                            double sumValue = 0.0;
                            for (int i = 0; i < Vchain.getNumRows(); i++) sumValue += Vchain.get(i, r) * Wchain.get(i, r);
                            Cchain_s.set(0, r, sumValue);
                        } else if (Nchain.get(0, r) == 0.0) {
                            Xchain.remove(0, r);
                            Cchain_s.remove(0, r);
                        } else {
                            double sumValue = 0.0;
                            for (int i = 0; i < Vchain.getNumRows(); i++) sumValue += Vchain.get(i, r) * Wchain.get(i, r);
                            Cchain_s.set(0, r, sumValue);
                            Xchain.set(0, r,
                                    omicron * Nchain.get(0, r) / Cchain_s.get(0, r) + (1 - omicron) * Xchain_inner.get(0, r));
                        }
                    }
                    // Xchain(0,r) is fixed for the whole sweep below and Vchain(k,r) is
                    // read three times per station; each read is a binary search in a CSC
                    // column. Reading them once changes neither the values nor the order
                    // the products are evaluated in.
                    double xchain_r = Xchain.get(0, r);
                    for (int k = 0; k < M; k++) {
                        double vchain_kr = Vchain.get(k, r);
                        Qchain.set(k, r,
                                omicron * xchain_r * vchain_kr * Wchain.get(k, r) + (1 - omicron) * Qchain_inner.get(k, r));
                        Tchain.set(k, r, xchain_r * vchain_kr);
                        Uchain.set(k, r,
                                omicron * vchain_kr * STeff.get(k, r) * xchain_r + (1 - omicron) * Uchain_inner.get(k, r));
                    }
                }
                innerResid = Qchain.sub(Qchain_inner).elementMaxAbs();
                if (isLinearizer) {
                    // A single damped sweep can leave Q unmoved while X is still far
                    // from N/C: with omicron = 0.5 and Q warm-started at its fixed point
                    // but X at its 1/sum(ST) seed, the second sweep repeats the first
                    // one's Q exactly, so a Q-only test stops on a population that is
                    // not conserved (lqn_basic P2 layer: sum(Q) = 19 for N = 25 after
                    // 4 sweeps). Q unmoved AND sum_k Q(k,r) = N(r) imply
                    // X(r) = N(r)/C(r). See solver_amvald.m.
                    innerResid = FastMath.max(innerResid, popResid(Qchain, Nchain, Nchain, nnzclasses, Wchain));
                }
            }
        }

        for (int k = 0; k < M; k++) {
            for (int r = 0; r < K; r++) {
                if (Vchain.get(k, r) * STeff.get(k, r) > 0) {
                    SchedStrategy schedK = sn.sched.get(sn.stations.get(k));
                    if (schedK == SchedStrategy.FCFS || schedK == SchedStrategy.SIRO || schedK == SchedStrategy.PS
                            || schedK == SchedStrategy.LCFSPR || schedK == SchedStrategy.DPS || schedK == SchedStrategy.HOL
                            || schedK == SchedStrategy.FCFSPRIO) {
                        if (Uchain.sumRows(k) > 1) {
                            double sum_vchain_steff_xchain_k = 0.0;
                            int i = 0;
                            while (i < Vchain.getNumCols()) {
                                sum_vchain_steff_xchain_k += Vchain.get(k, i) * STeff.get(k, i) * Xchain.get(0, i);
                                i++;
                            }
                            Uchain.set(k, r,
                                    (Math.min(Uchain.sumRows(k), 1.0) * Vchain.get(k, r) * STeff.get(k, r) * Xchain.get(0, r)) / sum_vchain_steff_xchain_k);
                        }
                    }
                }
            }
        }

        for (int k = 0; k < M; k++) {
            for (int r = 0; r < K; r++) {
                if (Qchain.get(k, r) < GlobalConstants.Zero) {
                    Rchain.set(k, r, 0.0);
                } else {
                    Rchain.set(k, r, Qchain.get(k, r) / Tchain.get(k, r));
                }
            }
        }
        Xchain.apply(Double.POSITIVE_INFINITY, 0.0, "equal");
        Xchain.apply(Double.NaN, 0.0, "equal");
        Uchain.apply(Double.POSITIVE_INFINITY, 0.0, "equal");
        Uchain.apply(Double.NaN, 0.0, "equal");
        Rchain.apply(Double.POSITIVE_INFINITY, 0.0, "equal");
        Rchain.apply(Double.NaN, 0.0, "equal");

        for (int col = 0; col < K; col++) {
            if (Nchain.get(0, col) == 0.0) {
                Xchain.remove(0, col);
                for (int row = 0; row < M; row++) {
                    Uchain.remove(row, col);
                    Rchain.remove(row, col);
                    Tchain.remove(row, col);
                }
            }
        }

        Ret.snDeaggregateChainResults ret;
        if ((sn.lldscaling == null || sn.lldscaling.isEmpty()) && (sn.cdscaling == null || sn.cdscaling.size() == 0) && (sn.jdscaling == null || sn.jdscaling.size() == 0)) {
            ret = SnDeaggregateChainResults.snDeaggregateChainResults(sn, Lchain, null, STchain, Vchain, alpha, null, null, Rchain, Tchain, null, Xchain);
        } else {
            ret = SnDeaggregateChainResults.snDeaggregateChainResults(sn, Lchain, null, STchain, Vchain, alpha, null, Uchain, Rchain, Tchain, null, Xchain);
        }

        // see _kb/06-solver-catalog.md for rationale
        if (sn.cdscaling != null && sn.cdscaling.size() > 0) {
            boolean allFinite = true;
            for (int k = 0; k < sn.nclasses; k++) {
                if (Double.isInfinite(sn.njobs.get(k))) { allFinite = false; break; }
            }
            if (allFinite) {
                int Kcls = sn.nclasses; // ret.U and rates are class-indexed; K counts chains
                for (int ist = 0; ist < M; ist++) {
                    Station stat = sn.stations.get(ist);
                    SerializableFunction<Matrix, Matrix> beta = sn.cdscaling.get(stat);
                    if (beta == null) continue;
                    Matrix peakVec = sn.cdscalingpeak != null ? sn.cdscalingpeak.get(stat) : null;
                    for (int k = 0; k < Kcls; k++) {
                        double rate = sn.rates.get(ist, k);
                        double bmax = (peakVec != null) ? peakVec.get(0, k) : 1.0;
                        if (Double.isFinite(rate) && rate > 0 && bmax > 0) {
                            ret.U.set(ist, k, ret.T.get(ist, k) / rate / bmax);
                        } else {
                            ret.U.set(ist, k, 0.0);
                        }
                    }
                }
            }
        }

        // joint-dependence utilization normalization: U = T*S/peak using the
        // declared sn.jdscalingpeak, mirroring the class-dependence block.
        if (sn.jdscaling != null && sn.jdscaling.size() > 0) {
            boolean allFinite = true;
            for (int k = 0; k < sn.nclasses; k++) {
                if (Double.isInfinite(sn.njobs.get(k))) { allFinite = false; break; }
            }
            if (allFinite) {
                int Kcls = sn.nclasses;
                for (int ist = 0; ist < M; ist++) {
                    Station stat = sn.stations.get(ist);
                    SerializableFunction<Matrix, Matrix> eta = sn.jdscaling.get(stat);
                    if (eta == null) continue;
                    Matrix peakVec = sn.jdscalingpeak != null ? sn.jdscalingpeak.get(stat) : null;
                    for (int k = 0; k < Kcls; k++) {
                        double rate = sn.rates.get(ist, k);
                        double bmax = (peakVec != null) ? peakVec.get(0, k) : 1.0;
                        if (Double.isFinite(rate) && rate > 0 && bmax > 0) {
                            ret.U.set(ist, k, ret.T.get(ist, k) / rate / bmax);
                        } else {
                            ret.U.set(ist, k, 0.0);
                        }
                    }
                }
            }
        }

        List<Integer> ccl = new ArrayList<Integer>();
        for (int i = 0; i < Nchain.getNumCols(); i++) {
            if (Double.isFinite(Nchain.get(0, i))) ccl.add(i);
        }
        Matrix Nclosed = new Matrix(1, ccl.size());
        Matrix Xclosed = new Matrix(1, ccl.size());
        for (int i = 0; i < ccl.size(); i++) {
            Nclosed.set(0, i, Nchain.get(0, ccl.get(i)));
            Xclosed.set(0, i, Xchain.get(0, ccl.get(i)));
        }
        double lG = 0.0;
        for (int i = 0; i < ccl.size(); i++) {
            if (Xclosed.get(0, i) > options.tol) lG += -Nclosed.get(0, i) * FastMath.log(Xclosed.get(0, i));
        }

        long endTime = System.nanoTime();
        long runTime = endTime - startTime;

        MVAResult result = new MVAResult();
        result.method = options.method;
        result.QN = ret.Q;
        result.RN = ret.R;
        result.XN = ret.X;
        result.UN = ret.U;
        result.TN = ret.T;
        result.CN = ret.C;
        result.runtime = runTime / 1000000000.0;
        result.logNormConstAggr = lG;
        // see _kb/06-solver-catalog.md for rationale
        result.iter = totiter;
        // see _kb/06-solver-catalog.md for rationale
        // Residuals decide convergence: the population-N sweep, the outer delta and
        // every N-1_s sweep must all meet tol (solver_amvald.m)
        result.converged = Boolean.valueOf(innerResid <= tol && Qchain.sub(QchainOuter_1).elementMaxAbs() <= tol
                && maxOf(subResid) <= tol);
        if (result.converged.booleanValue()) {
            jline.io.LineConsole.step("AMVA converged after %d sweeps, residual %.3e within tolerance %s",
                    totiter, Qchain.sub(QchainOuter_1).elementMaxAbs(), Double.toString(tol));
        } else {
            jline.io.LineConsole.step("AMVA stopped after %d sweeps with residual %.3e above tolerance %s",
                    totiter, Qchain.sub(QchainOuter_1).elementMaxAbs(), Double.toString(tol));
        }

        // Saturation rerun (solver_amvald.m). In deep saturation a finite FCFS/SIRO/LCFSPR
        // multiserver station under the default/seidmann rule makes the plain iteration cycle
        // (Bk = U^(c-1) is too steep for the 0.5 under-relaxation): Delay Z=2 + FCFS c=24 S=10
        // N=72 ('qd') is a period-3 cycle and the answer depends on iter_max. Such a solve is
        // rerun from the same starting point with the fixed-point-preserving W relaxation of
        // the forward step switched on, and its answer replaces this one only if it converged.
        // A solve that converged here never reaches the rerun, so its answer is unchanged bit
        // for bit. Only the forward step's own stations count (sched: a pool that never queues
        // was re-marked INF above).
        // A solve that carries fork-join auxiliary chains (the open classes the MMT
        // transform adds) is NOT rerun: there an unstable auxiliary flow is a
        // divergence, not a cycle, and the relaxation's shrinking steps let the stop
        // test accept it. On lqn_bpmn (LN over MVA) the reruns reported converged
        // layers with QLen up to 1e21 and the whole LN came back non-finite, while
        // the same model without them converges in 92 outer iterations.
        boolean anyFjAux = false;
        for (int r = 0; r < fjauxchain.length; r++) if (fjauxchain[r]) { anyFjAux = true; break; }
        if (!relax && !anyFjAux && !result.converged.booleanValue()
                && ("default".equals(options.config.multiserver) || "seidmann".equals(options.config.multiserver))) {
            boolean anyClosed = false;
            for (int r = 0; r < K; r++) {
                double nr = Nchain.get(0, r);
                if (Double.isFinite(nr) && nr > 0) { anyClosed = true; break; }
            }
            boolean relaxable = false;
            for (int k = 0; k < M && anyClosed; k++) {
                double nsK = nservers.get(k, 0);
                SchedStrategy sk = sched.get(k);
                if (Double.isFinite(nsK) && nsK > 1
                        && (sk == SchedStrategy.FCFS || sk == SchedStrategy.SIRO || sk == SchedStrategy.LCFSPR)) {
                    relaxable = true;
                    break;
                }
            }
            if (relaxable && !jline.util.LineTimeout.exceeded()) {
                jline.io.LineConsole.step("AMVA did not converge with a saturated multiserver station; "
                        + "rerunning with the saturation relaxation");
                MVAResult damped = solver_amvald(sn, options, true);
                if (damped.converged != null && damped.converged.booleanValue()) {
                    damped.iter = damped.iter + totiter;
                    damped.runtime = damped.runtime + result.runtime;
                    return damped;
                }
                result.iter = totiter + damped.iter;
            }
        }
        return result;
    }

    /**
     * Column-wise mean of the per-chain correction {@code g}, as an M x 1 column.
     *
     * <p>MATLAB seeds the correction as the SCALAR {@code g = 0} and accumulates
     * one row per closed chain, so with no closed chains {@code mean(g,1)} is
     * {@code 0} and the correction vanishes. Here {@code g} is allocated with one
     * row per closed chain, which is a 0 x M matrix in that case, and averaging
     * zero rows would yield NaN (0/0) rather than zero. That NaN propagates
     * through msterm into STeff and Wchain, and is only caught by the terminal
     * non-finite sanitisation, surfacing as an all-zero result.
     */
    private static Matrix meanColOrZeros(Matrix g, int M) {
        if (g.getNumRows() == 0) {
            return new Matrix(M, 1);
        }
        return g.meanCol().transpose();
    }

    public static Pair<Matrix, Matrix> solver_amvald_forward(List<Matrix> gamma,
                                                             Matrix tau,
                                                             Matrix Xchain_ref_in,
                                                             Matrix Qchain_in,
                                                             Matrix Xchain_in,
                                                             Matrix Uchain_in,
                                                             Matrix STchain_in,
                                                             Matrix Vchain_in,
                                                             Matrix Nchain_in,
                                                             Matrix SCVchain_in,
                                                             double Nt,
                                                             double delta,
                                                             Matrix deltaclass,
                                                             List<Integer> ocl,
                                                             List<Integer> ccl,
                                                             List<Integer> nnzclasses,
                                                             Map<Integer, List<Integer>> nnzclasses_eprio,
                                                             Map<Integer, List<Integer>> nnzclasses_hprio,
                                                             Map<Integer, List<Integer>> nnzclasses_ehprio,
                                                             Map<Integer, List<Integer>> nnzclasses_lprio,
                                                             int M,
                                                             int K,
                                                             Matrix nservers,
                                                             Matrix schedparam,
                                                             Matrix lldscaling_in,
                                                             Map<Station, SerializableFunction<Matrix, Matrix>> cdscaling,
                                                             Map<Station, SerializableFunction<Matrix, Matrix>> jdscaling,
                                                             List<SchedStrategy> sched,
                                                             List<Station> stations,
                                                             SolverOptions options,
                                                             boolean[] fjauxchain) {
        return solver_amvald_forward(gamma, tau, Xchain_ref_in, Qchain_in, Xchain_in, Uchain_in, STchain_in,
                Vchain_in, Nchain_in, SCVchain_in, Nt, delta, deltaclass, ocl, ccl, nnzclasses, nnzclasses_eprio,
                nnzclasses_hprio, nnzclasses_ehprio, nnzclasses_lprio, M, K, nservers, schedparam, lldscaling_in,
                cdscaling, jdscaling, sched, stations, options, fjauxchain, false);
    }

    /**
     * Forward step with the optional saturation relaxation: when {@code relax} is true, at
     * every finite FCFS/SIRO/LCFSPR multiserver station under the default/seidmann rule whose
     * previous-iterate load is at least 0.75, the closed-chain waiting time is moved from the
     * Q_in/(X_in V) of the previous iterate towards the new value by
     * theta = 1/(1 + (c-1) min(U,1)^(c-1)). Fixed points (Q = X V W) do not move.
     */
    public static Pair<Matrix, Matrix> solver_amvald_forward(List<Matrix> gamma,
                                                             Matrix tau,
                                                             Matrix Xchain_ref_in,
                                                             Matrix Qchain_in,
                                                             Matrix Xchain_in,
                                                             Matrix Uchain_in,
                                                             Matrix STchain_in,
                                                             Matrix Vchain_in,
                                                             Matrix Nchain_in,
                                                             Matrix SCVchain_in,
                                                             double Nt,
                                                             double delta,
                                                             Matrix deltaclass,
                                                             List<Integer> ocl,
                                                             List<Integer> ccl,
                                                             List<Integer> nnzclasses,
                                                             Map<Integer, List<Integer>> nnzclasses_eprio,
                                                             Map<Integer, List<Integer>> nnzclasses_hprio,
                                                             Map<Integer, List<Integer>> nnzclasses_ehprio,
                                                             Map<Integer, List<Integer>> nnzclasses_lprio,
                                                             int M,
                                                             int K,
                                                             Matrix nservers,
                                                             Matrix schedparam,
                                                             Matrix lldscaling_in,
                                                             Map<Station, SerializableFunction<Matrix, Matrix>> cdscaling,
                                                             Map<Station, SerializableFunction<Matrix, Matrix>> jdscaling,
                                                             List<SchedStrategy> sched,
                                                             List<Station> stations,
                                                             SolverOptions options,
                                                             boolean[] fjauxchain,
                                                             boolean relax) {
        Matrix lldscaling;

        // Throughput vector the tau differences were taken against: Xchain_ref + tau(r,:)
        // is an arrival-instant throughput from one and the same sweep. Adding tau to the
        // moving inner iterate instead mixes two sweeps and can exceed the service capacity.
        Matrix Xchain_ref = (Xchain_ref_in == null) ? Xchain_in : Xchain_ref_in;

        if (gamma.size() == 0) {
            gamma = new ArrayList<Matrix>();
            gamma.add(new Matrix(K, M));
        }

        /* Evaluate lld and cd correction factors */
        Matrix totArvlQlenSeenByOpen = new Matrix(K, M);
        Matrix interpTotArvlQlen = new Matrix(M, 1);
        Matrix totArvlQlenSeenByClosed = new Matrix(M, K);
        Matrix stationaryQlen = new Matrix(M, K);
        Matrix selfArvlQlenSeenByClosed = new Matrix(M, K);
        for (int k = 0; k < M; k++) {
            double sum_qchain_k_nnz = 0.0;
            for (Integer r : nnzclasses) sum_qchain_k_nnz += Qchain_in.get(k, r);
            // delta = (Nt-1)/Nt is the arrival theorem's CLOSED-population correction, so it
            // may deflate only the closed classes' share. An open class has no such correction
            // (deltaclass is 1 for it, and delta itself is 1 when every chain is open), and
            // deflating its queue length is what makes a mixed model with Nt = 1 read delta = 0
            // -- the multiserver term then evaluates at n = 1 and a c-server station serves the
            // open traffic as if it had ONE server, diverging once the open demand exceeds it.
            double sum_qchain_k_closed = 0.0;
            for (Integer r : ccl) sum_qchain_k_closed += Qchain_in.get(k, r);
            // An MMT AUXILIARY chain is the exception and counts as CLOSED here: it is open
            // only as a modelling device, its arrivals being the sibling tasks of a job drawn
            // from the finite population, so the correction does apply to it. Only the
            // EXOGENOUS open chains are open in the sense the arrival theorem means.
            double sum_qchain_k_open = 0.0;
            double sum_qchain_k_openaux = 0.0;
            for (Integer r : ocl) {
                if (fjauxchain != null && r < fjauxchain.length && fjauxchain[r]) {
                    sum_qchain_k_openaux += Qchain_in.get(k, r);
                } else {
                    sum_qchain_k_open += Qchain_in.get(k, r);
                }
            }

            interpTotArvlQlen.set(k, 0, delta * (sum_qchain_k_closed + sum_qchain_k_openaux) + sum_qchain_k_open);
            for (Integer r : nnzclasses) {
                selfArvlQlenSeenByClosed.set(k, r, deltaclass.get(r) * Qchain_in.get(k, r));
                if (sched.get(k) == SchedStrategy.HOL || sched.get(k) == SchedStrategy.FCFSPRIO) {
                    double sum_qchain_k_ehprio = 0.0;
                    for (Integer i : nnzclasses_ehprio.get(r)) sum_qchain_k_ehprio += Qchain_in.get(k, i);
                    totArvlQlenSeenByOpen.set(r, k, sum_qchain_k_ehprio);
                    totArvlQlenSeenByClosed.set(k, r,
                            deltaclass.get(r) * Qchain_in.get(k, r) + sum_qchain_k_ehprio - Qchain_in.get(k, r));
                } else {
                    totArvlQlenSeenByOpen.set(r, k, sum_qchain_k_nnz);
                    totArvlQlenSeenByClosed.set(k, r,
                            deltaclass.get(r) * Qchain_in.get(k, r) + sum_qchain_k_nnz - Qchain_in.get(k, r));
                }
                stationaryQlen.set(k, r, Qchain_in.get(k, r));
            }
        }

        if (lldscaling_in == null || lldscaling_in.isEmpty()) {
            lldscaling = new Matrix(M, 1);
            lldscaling.fill(1.0);
        } else {
            lldscaling = lldscaling_in.copy();
        }
        boolean isLin = "lin".equals(options.method) || "amva_lin".equals(options.method)
                || "qdlin".equals(options.method) || "amva_qdlin".equals(options.method);

        Matrix lldterm;
        if (isLin && !nnzclasses.isEmpty() && !ccl.isEmpty()) {
            lldterm = new Matrix(M, K);
            lldterm.fill(1.0);
            for (Integer r : nnzclasses) {
                // Linearizer fraction correction seen by an arriving class-r job,
                // evaluated at every station: entry k uses gamma(r,k,:).
                Matrix arg = new Matrix(M, 1);
                for (int k = 0; k < M; k++) {
                    double gcorr = 0.0;
                    for (Integer c : ccl) gcorr += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                    gcorr -= gamma.get(r).get(r, k);
                    arg.set(k, 0, 1.0 + interpTotArvlQlen.get(k, 0) + gcorr);
                }
                Matrix.extract(Pfqn_lldfun.pfqn_lldfun(arg, lldscaling, null), 0, M, 0, 1, lldterm, 0, r);
            }
        } else {
            // see _kb/06-solver-catalog.md for rationale
            lldterm = Pfqn_lldfun.pfqn_lldfun(interpTotArvlQlen.elementIncrease(1.0), lldscaling, null);
        }

        Matrix cdterm = new Matrix(M, K);
        cdterm.fill(1.0);
        for (Integer r : nnzclasses) {
            if (!(cdscaling == null || cdscaling.size() == 0)) {
                List<SerializableFunction<Matrix, Matrix>> cdscalingList = new ArrayList<SerializableFunction<Matrix, Matrix>>();
                for (int i = 0; i < M; i++) {
                    cdscalingList.add(cdscaling != null ? cdscaling.get(stations.get(i)) : null);
                }
                // qd-amva class-dependence term beta_{i,r}
                if (Double.isFinite(Nchain_in.get(0, r))) {
                    Matrix nvec = selfArvlQlenSeenByClosed.elementIncrease(1.0);
                    if (isLin) {
                        // self-fraction correction per station: entry k uses gamma(r,k,r)
                        double Nr = Nchain_in.get(0, r);
                        for (int k = 0; k < M; k++) {
                            double gself = (Nr - 1.0) * gamma.get(r).get(r, k);
                            for (int c = 0; c < K; c++) nvec.set(k, c, nvec.get(k, c) + gself);
                        }
                    }
                    Matrix.extract(Pfqn_cdfun.pfqn_cdfun(nvec, cdscalingList, M, r), 0, M, 0, 1, cdterm, 0, r);
                } else {
                    // gamma is zero for open classes, so the correction vanishes
                    Matrix.extract(Pfqn_cdfun.pfqn_cdfun(stationaryQlen.elementIncrease(1.0), cdscalingList, M, r),
                            0, M, 0, 1, cdterm, 0, r);
                }
            }
        }

        // joint-dependence term eta_i (non-product-form). It is NOT evaluated like
        // cdterm, and cannot be: beta_{k,r} reads only its OWN marginal, so the
        // phantom +1 cdterm puts on the non-arriving classes is inert there, while
        // eta reads the WHOLE occupancy row and every coordinate of the evaluation
        // point matters. The arrival theorem gives the arriving class-r job ONE
        // extra job of its own class and leaves the others at their full mean, so
        // the point is eta_k(Q_{k,1}, ..., 1 + delta_r Q_{k,r}, ..., Q_{k,R}), with
        // only coordinate r shifted, as in MATLAB and python. Do not increment every
        // coordinate: the tagged job would count itself once per class and force
        // full support on a support-rank eta, making the closure worse than the
        // class-dependent one that joint dependence exists to beat. Only cd and jd
        // are mutually exclusive per station, so at most one of cdterm/jdterm
        // differs from 1 at any station.
        // See _kb/06-solver-catalog.md (joint-dependence section).
        Matrix jdterm = new Matrix(M, K);
        jdterm.fill(1.0);
        if (!(jdscaling == null || jdscaling.size() == 0)) {
            List<SerializableFunction<Matrix, Matrix>> jdscalingList = new ArrayList<SerializableFunction<Matrix, Matrix>>();
            for (int i = 0; i < M; i++) {
                jdscalingList.add(jdscaling.get(stations.get(i)));
            }
            for (Integer r : nnzclasses) {
                // every class s != r stays at its full mean Q_{k,s}
                Matrix nvec = stationaryQlen.copy();
                if (Double.isFinite(Nchain_in.get(0, r))) {
                    double Nr = Nchain_in.get(0, r);
                    for (int k = 0; k < M; k++) {
                        double v = 1.0 + selfArvlQlenSeenByClosed.get(k, r);
                        if (isLin) {
                            // Linearizer self-fraction correction, on the tagged class only
                            v = v + (Nr - 1.0) * gamma.get(r).get(r, k);
                        }
                        nvec.set(k, r, v);
                    }
                } else {
                    for (int k = 0; k < M; k++) {
                        nvec.set(k, r, 1.0 + stationaryQlen.get(k, r));
                    }
                }
                Matrix.extract(Pfqn_jdfun.pfqn_jdfun(nvec, jdscalingList, M, r), 0, M, 0, 1, jdterm, 0, r);
            }
        }

        Matrix msterm = new Matrix(0, 0);
        if ("softmin".equals(options.config.multiserver)) {
            if ("default".equals(options.method) || "amva_lin".equals(options.method) || "lin".equals(options.method)
                    || "amva_qdlin".equals(options.method) || "qdlin".equals(options.method)) {
                Matrix g = new Matrix(ccl.size(), M);
                for (Integer r : ccl) {
                    double param = ((Nt - 1.0) / Nt) * Nchain_in.get(0, r);
                    Matrix gamma_r = gamma.get(r);
                    int i = 0;
                    while (i < ccl.size()) {
                        int idx = ccl.get(i);
                        int j = 0;
                        while (j < M) {
                            g.set(i, j, g.get(i, j) + param * gamma_r.get(idx, j));
                            j++;
                        }
                        i++;
                    }
                }
                Matrix input = interpTotArvlQlen.add(1.0, meanColOrZeros(g, M));
                msterm = Pfqn_lldfun.pfqn_lldfun(input.elementIncrease(1.0), new Matrix(0, 0), nservers);
            } else {
                Matrix g = new Matrix(ccl.size(), M);
                int i = 0;
                while (i < ccl.size()) {
                    int idx = ccl.get(i);
                    int j = 0;
                    while (j < M) {
                        g.set(i, j, g.get(i, j) + (Nt - 1.0) * gamma.get(0).get(idx, j));
                        j++;
                    }
                    i++;
                }
                // see _kb/06-solver-catalog.md for rationale
                Matrix input = interpTotArvlQlen.add(1.0, meanColOrZeros(g, M));
                msterm = Pfqn_lldfun.pfqn_lldfun(input.elementIncrease(1.0), new Matrix(0, 0), nservers);
            }
        } else if ("seidmann".equals(options.config.multiserver)) {
            nservers.divide(1.0, msterm, false);
            msterm.apply(0.0, 1.0, "equal");
        } else if ("default".equals(options.config.multiserver) || "rolia".equals(options.config.multiserver)) {
            if ("default".equals(options.method) || "amva_lin".equals(options.method) || "lin".equals(options.method)
                    || "amva_qdlin".equals(options.method) || "qdlin".equals(options.method)) {
                Matrix g = new Matrix(ccl.size(), M);
                for (Integer r : ccl) {
                    double param = ((Nt - 1.0) / Nt) * Nchain_in.get(0, r);
                    Matrix gamma_r = gamma.get(r);
                    int i = 0;
                    while (i < ccl.size()) {
                        int idx = ccl.get(i);
                        int j = 0;
                        while (j < M) {
                            g.set(i, j, g.get(i, j) + param * gamma_r.get(idx, j));
                            j++;
                        }
                        i++;
                    }
                }
                Matrix input = interpTotArvlQlen.add(1.0, meanColOrZeros(g, M));
                msterm = Pfqn_lldfun.pfqn_lldfun(input.elementIncrease(1.0), new Matrix(0, 0), nservers);
            } else {
                Matrix g = new Matrix(1, M);
                for (Integer r : ccl) {
                    int j = 0;
                    while (j < M) {
                        g.set(0, j, g.get(0, j) + (Nt - 1.0) * gamma.get(0).get(r, j));
                        j++;
                    }
                }
                msterm = Pfqn_lldfun.pfqn_lldfun(interpTotArvlQlen.elementIncrease(1 + g.meanRow().value()), new Matrix(0, 0), nservers);
            }
            int i = 0;
            while (i < M) {
                SchedStrategy schedStrategy = sched.get(i);
                if (schedStrategy == SchedStrategy.FCFS || schedStrategy == SchedStrategy.SIRO || schedStrategy == SchedStrategy.LCFSPR) {
                    msterm.set(i, 0, 1.0 / nservers.get(i, 0));
                }
                i++;
            }
        } else if ("suri".equals(options.config.multiserver)) {
            msterm = new Matrix(M, 1);
            msterm.fill(1.0); // No demand scaling; multiserver handled via suriFactor in Wchain
        } else {
            throw new LineInputException(ErrorId.input("Option"), "Unrecognized multiserver approximation method");
        }
        // a finite pool solver_amvald re-marked INF (servers >= jobs) serves each job at full rate
        for (int i = 0; i < M; i++) {
            if (sched.get(i) == SchedStrategy.INF) msterm.set(i, 0, 1.0);
        }

        // Compute Suri correction factor per station
        Matrix suriFactor = new Matrix(M, 1);
        suriFactor.fill(1.0);
        if ("suri".equals(options.config.multiserver)) {
            double suriAlpha = 4.464;
            double suriBeta = 0.676;
            for (int k = 0; k < M; k++) {
                double c = nservers.get(k, 0);
                if (c > 1 && Double.isFinite(c)) {
                    double rhoK = Math.min(Uchain_in.sumRows(k) / c, 1.0 - options.tol);
                    if (rhoK > 0) {
                        suriFactor.set(k, 0, Math.pow(rhoK, suriAlpha * (Math.pow(c, suriBeta) - 1.0)) / c);
                    } else {
                        suriFactor.set(k, 0, 1.0 / c);
                    }
                } else if (Double.isInfinite(c) || c == 0.0) {
                    suriFactor.set(k, 0, 0.0);
                }
            }
        }

        Matrix Wchain = new Matrix(M, K);
        Matrix STeff = new Matrix(STchain_in.getNumRows(), STchain_in.getNumCols());
        lldterm = lldterm.repmat(1, K);
        for (Integer r : nnzclasses) {
            for (int k = 0; k < M; k++) {
                STeff.set(k, r, STchain_in.get(k, r) * lldterm.get(k, r) * msterm.get(k, 0) * cdterm.get(k, r) * jdterm.get(k, r));
            }
        }

        /* if amva.qli or amva.fli, update now totArvlQlenSeenByClosed with STeff */
        if ("amva_qli".equals(options.method) || "qli".equals(options.method)) {
            List<Integer> infset = new ArrayList<Integer>();
            int i = 0;
            while (i < M) {
                if (sched.get(i) == SchedStrategy.INF) infset.add(i);
                i++;
            }

            int k = 0;
            while (k < M) {
                if (sched.get(k) == SchedStrategy.HOL || sched.get(k) == SchedStrategy.FCFSPRIO) {
                    for (Integer r : nnzclasses) {
                        double sum_Qchain_k_r_ephrio = 0.0;
                        for (Integer ii : nnzclasses_ehprio.get(r)) sum_Qchain_k_r_ephrio += Qchain_in.get(k, ii);

                        if (Math.abs(Nchain_in.get(0, r) - 1) < 1e-20) {
                            totArvlQlenSeenByClosed.set(k, r, sum_Qchain_k_r_ephrio - Qchain_in.get(k, r));
                        } else {
                            double qlinum = STeff.get(k, r) * (1 + sum_Qchain_k_r_ephrio - Qchain_in.get(k, r));
                            double qliden = 0.0;
                            for (Integer ii : infset) qliden += STeff.get(ii, r);
                            int m = 0;
                            while (m < M) {
                                double sum_Qchain_m_r_ephrio = 0.0;
                                for (Integer ii : nnzclasses_ehprio.get(r)) sum_Qchain_m_r_ephrio += Qchain_in.get(m, ii);
                                qliden += STeff.get(m, r) * (1 + sum_Qchain_m_r_ephrio - Qchain_in.get(m, r));
                                m++;
                            }
                            totArvlQlenSeenByClosed.set(k, r,
                                    sum_Qchain_k_r_ephrio - (1 / (Nchain_in.get(0, r) - 1)) * (Qchain_in.get(k, r) - qlinum / qliden));
                        }
                    }
                } else {
                    for (Integer r : nnzclasses) {
                        double sum_Qchain_k_r_nnzclasses = 0.0;
                        for (Integer ii : nnzclasses) sum_Qchain_k_r_nnzclasses += Qchain_in.get(k, ii);

                        if (Math.abs(Nchain_in.get(0, r) - 1) < 1e-20) {
                            totArvlQlenSeenByClosed.set(k, r, sum_Qchain_k_r_nnzclasses - Qchain_in.get(k, r));
                        } else {
                            double qlinum = STeff.get(k, r) * (1 + sum_Qchain_k_r_nnzclasses - Qchain_in.get(k, r));
                            double qliden = 0.0;
                            for (Integer ii : infset) qliden += STeff.get(ii, r);
                            int m = 0;
                            while (m < M) {
                                double sum_Qchain_m_r_nnzclasses = 0.0;
                                for (Integer ii : nnzclasses) sum_Qchain_m_r_nnzclasses += Qchain_in.get(m, ii);
                                qliden += STeff.get(m, r) * (1 + sum_Qchain_m_r_nnzclasses - Qchain_in.get(m, r));
                                m++;
                            }
                            totArvlQlenSeenByClosed.set(k, r,
                                    sum_Qchain_k_r_nnzclasses - (1 / (Nchain_in.get(0, r) - 1)) * (Qchain_in.get(k, r) - qlinum / qliden));
                        }
                    }
                }
                k++;
            }
        } else if ("amva_fli".equals(options.method) || "fli".equals(options.method)) {
            List<Integer> infset = new ArrayList<Integer>();
            int i = 0;
            while (i < M) {
                if (sched.get(i) == SchedStrategy.INF) infset.add(i);
                i++;
            }

            int k = 0;
            while (k < M) {
                if (sched.get(k) == SchedStrategy.HOL || sched.get(k) == SchedStrategy.FCFSPRIO) {
                    for (Integer r : nnzclasses) {
                        double sum_Qchain_k_r_ephrio = 0.0;
                        for (Integer ii : nnzclasses_ehprio.get(r)) sum_Qchain_k_r_ephrio += Qchain_in.get(k, ii);

                        if (Math.abs(Nchain_in.get(0, r) - 1) < 1e-20) {
                            totArvlQlenSeenByClosed.set(k, r, sum_Qchain_k_r_ephrio - Qchain_in.get(k, r));
                        } else {
                            double qlinum = STeff.get(k, r) * (1 + sum_Qchain_k_r_ephrio - Qchain_in.get(k, r));
                            double qliden = 0.0;
                            for (Integer ii : infset) qliden += STeff.get(ii, r);
                            int m = 0;
                            while (m < M) {
                                double sum_Qchain_m_r_ephrio = 0.0;
                                for (Integer ii : nnzclasses_ehprio.get(r)) sum_Qchain_m_r_ephrio += Qchain_in.get(m, ii);
                                qliden += STeff.get(m, r) * (1 + sum_Qchain_m_r_ephrio - Qchain_in.get(m, r));
                                m++;
                            }
                            totArvlQlenSeenByClosed.set(k, r,
                                    sum_Qchain_k_r_ephrio - (2 / Nchain_in.get(0, r)) * Qchain_in.get(k, r) + qlinum / qliden);
                        }
                    }
                } else {
                    for (Integer r : nnzclasses) {
                        double sum_Qchain_k_r_nnzclasses = 0.0;
                        for (Integer ii : nnzclasses) sum_Qchain_k_r_nnzclasses += Qchain_in.get(k, ii);

                        if (Math.abs(Nchain_in.get(0, r) - 1) < 1e-20) {
                            totArvlQlenSeenByClosed.set(k, r, sum_Qchain_k_r_nnzclasses - Qchain_in.get(k, r));
                        } else {
                            double qlinum = STeff.get(k, r) * (1 + sum_Qchain_k_r_nnzclasses - Qchain_in.get(k, r));
                            double qliden = 0.0;
                            for (Integer ii : infset) qliden += STeff.get(ii, r);
                            int m = 0;
                            while (m < M) {
                                double sum_Qchain_m_r_nnzclasses = 0.0;
                                for (Integer ii : nnzclasses) sum_Qchain_m_r_nnzclasses += Qchain_in.get(m, ii);
                                qliden += STeff.get(m, r) * (1 + sum_Qchain_m_r_nnzclasses - Qchain_in.get(m, r));
                                m++;
                            }
                            totArvlQlenSeenByClosed.set(k, r,
                                    sum_Qchain_k_r_nnzclasses - (2 / Nchain_in.get(0, r)) * Qchain_in.get(k, r) + qlinum / qliden);
                        }
                    }
                }
                k++;
            }
        }

        /* Interlocked flow (Franks 1999, Eq. 4.7)
         * A request cannot queue behind work that its own submission caused, so the
         * arrival-instant queue drops the interlocked share of every other chain. The own-class
         * term is never removed. The matrix is empty for every model but the layers of
         * SolverLN, where it comes from the interlock path tables. */
        if (options.config.interlock_chain != null && !options.config.interlock_chain.isEmpty()) {
            Matrix ILchain = options.config.interlock_chain;
            if (ILchain.getNumRows() != K || ILchain.getNumCols() != K) {
                throw new RuntimeException(String.format(
                        "solver_amvald: the interlock matrix is %dx%d but the model has %d chains.",
                        ILchain.getNumRows(), ILchain.getNumCols(), K));
            }
            for (int k = 0; k < M; k++) {
                for (Integer r : nnzclasses) {
                    double ilqlen = 0.0;
                    for (Integer sIl : nnzclasses) {
                        if (!sIl.equals(r)) {
                            ilqlen += ILchain.get(r, sIl) * Qchain_in.get(k, sIl);
                        }
                    }
                    if (ilqlen > 0) {
                        totArvlQlenSeenByClosed.set(k, r, Math.max(selfArvlQlenSeenByClosed.get(k, r),
                                totArvlQlenSeenByClosed.get(k, r) - ilqlen));
                    }
                }
            }
        }

        /* Compute response time */
        for (Integer r : nnzclasses) {
            List<Integer> sd = new ArrayList<Integer>(nnzclasses);
            // Work of EQUAL OR HIGHER priority queued ahead of the arriving job. The
            // 1/prioScaling inflation covers only the higher-priority work that OVERTAKES the
            // job while it waits; the backlog already queued at the arrival instant is a
            // separate Cobham term; see _kb/06-solver-catalog.md
            List<Integer> sdprio = new ArrayList<Integer>(nnzclasses_ehprio.get(r));
            sd.remove((Integer) r);
            sdprio.remove((Integer) r);

            for (int k = 0; k < M; k++) {
                SchedStrategy schedK = sched.get(k);
                if (schedK == SchedStrategy.INF) {
                    Wchain.set(k, r, STeff.get(k, r));
                } else if (schedK == SchedStrategy.PS) {
                    String method = options.method;
                    boolean isPSDefaultMethod = "def".equals(method) || "amva".equals(method) || "amva_qd".equals(method)
                            || "amva_qdamva".equals(method) || "qd".equals(method) || "qdamva".equals(method)
                            || "lin".equals(method) || "qdlin".equals(method);
                    if (isPSDefaultMethod) {
                        if ("seidmann".equals(options.config.multiserver)) {
                            double multiServerTerm = STeff.get(k, r) * (nservers.get(k, 0) - 1);
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k)));
                            } else {
                                if ("default".equals(method) || "amva_lin".equals(method) || "lin".equals(method)
                                        || "amva_qdlin".equals(method) || "qdlin".equals(method)) {
                                    double tmp = 0.0;
                                    for (Integer c : ccl) tmp += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                                    Wchain.set(k, r,
                                            multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + tmp - gamma.get(r).get(r, k)));
                                } else {
                                    Wchain.set(k, r,
                                            multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)));
                                }
                            }
                        } else if ("suri".equals(options.config.multiserver)) {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k) * suriFactor.get(k, 0)));
                            } else {
                                if ("default".equals(method) || "amva_lin".equals(method) || "lin".equals(method)
                                        || "amva_qdlin".equals(method) || "qdlin".equals(method)) {
                                    double tmp = 0.0;
                                    for (Integer c : ccl) tmp += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                                    Wchain.set(k, r,
                                            STeff.get(k, r) * (1 + (totArvlQlenSeenByClosed.get(k, r) + tmp - gamma.get(r).get(r, k)) * suriFactor.get(k, 0)));
                                } else {
                                    Wchain.set(k, r,
                                            STeff.get(k, r) * (1 + (totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)) * suriFactor.get(k, 0)));
                                }
                            }
                        } else {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k)));
                            } else {
                                if ("default".equals(method) || "amva_lin".equals(method) || "lin".equals(method)
                                        || "amva_qdlin".equals(method) || "qdlin".equals(method)) {
                                    double tmp = 0.0;
                                    for (Integer c : ccl) tmp += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                                    Wchain.set(k, r,
                                            Wchain.get(k, r) + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + tmp - gamma.get(r).get(r, k)));
                                } else {
                                    Wchain.set(k, r,
                                            STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)));
                                }
                            }
                        }
                    } else {
                        if ("seidmann".equals(options.config.multiserver)) {
                            double multiServerTerm = STeff.get(k, r) * (nservers.get(k, 0) - 1);
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k)));
                            } else {
                                if ("default".equals(method) || "amva_lin".equals(method) || "lin".equals(method)
                                        || "amva_qdlin".equals(method) || "qdlin".equals(method)) {
                                    double tmp = 0.0;
                                    for (Integer c : ccl) tmp += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                                    Wchain.set(k, r,
                                            multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + tmp - gamma.get(r).get(r, k)));
                                } else {
                                    Wchain.set(k, r,
                                            multiServerTerm + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)));
                                }
                            }
                        } else if ("suri".equals(options.config.multiserver)) {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k) * suriFactor.get(k, 0)));
                            } else {
                                Wchain.set(k, r,
                                        STeff.get(k, r) * (1 + (totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)) * suriFactor.get(k, 0)));
                            }
                        } else {
                            double currentWchain = Wchain.get(k, r);
                            if (ocl.contains(r)) {
                                Wchain.set(k, r, currentWchain + STeff.get(k, r) * (1 + totArvlQlenSeenByOpen.get(r, k)));
                            } else {
                                if ("default".equals(method) || "amva_lin".equals(method) || "lin".equals(method)
                                        || "amva_qdlin".equals(method) || "qdlin".equals(method)) {
                                    double tmp = 0.0;
                                    for (Integer c : ccl) tmp += Nchain_in.get(0, c) * gamma.get(c).get(r, k);
                                    Wchain.set(k, r,
                                            currentWchain + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + tmp - gamma.get(r).get(r, k)));
                                } else {
                                    Wchain.set(k, r,
                                            currentWchain + STeff.get(k, r) * (1 + totArvlQlenSeenByClosed.get(k, r) + (Nt - 1) * gamma.get(0).get(r, k)));
                                }
                            }
                        }
                    }
                } else if (schedK == SchedStrategy.DPS) {
                    double wDpsBase = 0.0;
                    if (nservers.get(k, 0) > 1) {
                        // see _kb/06-solver-catalog.md for rationale
                        wDpsBase = STeff.get(k, r) * (nservers.get(k, 0) - 1);
                    }

                    Wchain.set(k, r, wDpsBase + STeff.get(k, r) * (1 + selfArvlQlenSeenByClosed.get(k, r)));
                    for (Integer s : sd) {
                        if (schedparam.get(k, s) == schedparam.get(k, r)) {
                            Wchain.set(k, r, Wchain.get(k, r) + STeff.get(k, r) * stationaryQlen.get(k, s));
                        } else if (schedparam.get(k, s) / schedparam.get(k, r) <= Double.POSITIVE_INFINITY) {
                            Wchain.set(k, r, Wchain.get(k, r) + STeff.get(k, r) * stationaryQlen.get(k, s) * schedparam.get(k, s) / schedparam.get(k, r));
                        }
                    }
                } else if (schedK == SchedStrategy.FCFS || schedK == SchedStrategy.SIRO || schedK == SchedStrategy.LCFSPR) {
                    if (STeff.get(k, r) <= 0) continue;

                    Matrix Uchain_r = new Matrix(Uchain_in.getNumRows(), Uchain_in.getNumCols());
                    int ii = 0;
                    while (ii < Uchain_in.getNumRows()) {
                        int j = 0;
                        while (j < Uchain_in.getNumCols()) {
                            Uchain_r.set(ii, j,
                                    (Uchain_in.get(ii, j) / Xchain_in.get(0, j)) * (Xchain_ref.get(0, j) + tau.get(r, j)));
                            j++;
                        }
                        ii++;
                    }

                    Matrix Bk = new Matrix(1, K);
                    if (nservers.get(k, 0) > 1) {
                        Matrix deltaclass_r = new Matrix(Xchain_in.getNumRows(), Xchain_in.getNumCols());
                        deltaclass_r.fill(1.0);
                        deltaclass_r.set(0, r, deltaclass.get(0, r));
                        Matrix BK_tmp = new Matrix(1, K);
                        int i2 = 0;
                        while (i2 < K) {
                            BK_tmp.set(0, i2,
                                    deltaclass_r.get(0, i2) * Xchain_in.get(0, i2) * Vchain_in.get(k, i2) * STeff.get(k, i2));
                            i2++;
                        }
                        // all-servers-busy is a station property, so Bk reads the TOTAL utilization for every class;
                        // a per-class rho_s^(c-1) vanishes with K classes and lets the station exceed its capacity
                        double Utot = BK_tmp.elementSum();
                        // NOT Rolia's U^c (MOL as in Franks-Woodside MASCOTS'04 eq. 5): steeper at U=1, the fixed point
                        // stops converging on a saturated station (see _kb/06-solver-catalog.md, Bk bullet)
                        if (Utot < 0.75) {
                            Bk.fill(Utot);
                        } else {
                            // Bk is P(all servers busy): a transient Utot > 1 must not be raised to c-1
                            // (it diverged a saturated station, see _kb/06-solver-catalog.md)
                            Bk.fill(FastMath.pow(Math.min(Utot, 1.0), nservers.get(k, 0) - 1));
                        }
                    } else {
                        Bk.fill(1.0);
                    }


                    if (nservers.get(k, 0) == 1.0 && (((lldscaling != null) && !lldscaling.isEmpty())
                            || ((cdscaling != null) && (cdscaling.size() != 0))
                            || ((jdscaling != null) && (jdscaling.size() != 0)))) {
                        if ("hvmva".equals(options.config.highvar)) {
                            double sum_uchain_r = 0.0;
                            double weightedSum = 0.0;
                            for (Integer s : ccl) {
                                sum_uchain_r += Uchain_r.get(k, s);
                                weightedSum += STeff.get(k, s) * Uchain_r.get(k, s) * (1.0 + SCVchain_in.get(k, s)) / 2.0;
                            }
                            Wchain.set(k, r, weightedSum + STeff.get(k, r) * (1 - sum_uchain_r));
                        } else {
                            Wchain.set(k, r, STeff.get(k, r));
                        }

                        double steff_mult_stationaryQlen = 0.0;
                        for (Integer s : sd) steff_mult_stationaryQlen += STeff.get(k, s) * stationaryQlen.get(k, s);

                        if (ocl.contains(r)) {
                            Wchain.set(k, r,
                                    Wchain.get(k, r) + (STeff.get(k, r) * stationaryQlen.get(k, r) + steff_mult_stationaryQlen));
                        } else {
                            Wchain.set(k, r,
                                    Wchain.get(k, r) + (STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) + steff_mult_stationaryQlen));
                        }
                    } else {
                        double steff_mult_stationarQlen_mult_Bk = 0.0;
                        for (Integer s : sd) steff_mult_stationarQlen_mult_Bk += STeff.get(k, s) * stationaryQlen.get(k, s) * Bk.get(0, s);

                        if ("softmin".equals(options.config.multiserver)) {
                            // own service is the full S = STeff/msterm; of the nB jobs found, softmin(n,c)-1 hold other
                            // servers, so only (nB+1-softmin)/nB of the backlog queues. With one class this is S(1+nB)/softmin
                            double selfQ = ocl.contains(r) ? stationaryQlen.get(k, r) : selfArvlQlenSeenByClosed.get(k, r);
                            double nB = selfQ;
                            double Wq = STeff.get(k, r) * selfQ;
                            for (Integer s : sd) {
                                nB += stationaryQlen.get(k, s);
                                Wq += STeff.get(k, s) * stationaryQlen.get(k, s);
                            }
                            double Wsm = STeff.get(k, r) / msterm.get(k, 0);
                            if (nB > 0) {
                                Wsm += Wq * Math.max(0.0, nB + 1.0 - 1.0 / msterm.get(k, 0)) / nB;
                            }
                            Wchain.set(k, r, Wsm);
                        } else if ("suri".equals(options.config.multiserver)) {
                            if (ocl.contains(r)) {
                                double L_m = deltaclass.get(0, r) * stationaryQlen.get(k, r);
                                for (Integer s : sd) L_m += stationaryQlen.get(k, s);
                                Wchain.set(k, r, STeff.get(k, r) + STeff.get(k, r) * L_m * suriFactor.get(k, 0));
                            } else {
                                double L_m = selfArvlQlenSeenByClosed.get(k, r);
                                for (Integer s : sd) L_m += stationaryQlen.get(k, s);
                                Wchain.set(k, r, STeff.get(k, r) + STeff.get(k, r) * L_m * suriFactor.get(k, 0));
                            }
                        } else {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r,
                                        STeff.get(k, r) * (nservers.get(k, 0) - 1) + STeff.get(k, r)
                                                + (STeff.get(k, r) * deltaclass.get(0, r) * stationaryQlen.get(k, r) * Bk.get(0, r) + steff_mult_stationarQlen_mult_Bk));
                            } else {
                                Wchain.set(k, r,
                                        STeff.get(k, r) * (nservers.get(k, 0) - 1) + STeff.get(k, r)
                                                + (STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) * Bk.get(0, r) + steff_mult_stationarQlen_mult_Bk));
                            }
                        }
                    }
                } else if (schedK == SchedStrategy.FCFSPRPRIO) {
                    // Preemptive-resume priority (PRIOMVA). Chandy-Lakshmi [ChaL83]
                    // applied where it was derived: a job in service IS preempted by a
                    // higher-priority arrival. Two terms separate this arm from the HOL
                    // arm below.
                    //  (a) no non-preemptive residual -- the lower-priority job found in
                    //      service is preempted, so it delays nobody;
                    //  (b) the tagged job's OWN service is interrupted too, so it is
                    //      scaled by 1/(1-sigma_{k-1}) as well as the queued work.
                    // Together: E[T_k] = E[S_k]/(1-sigma_{k-1}) + <queued>/(1-sigma_{k-1}).
                    // Port of solver_amvald_forward.m (FCFSPRPRIO arm).
                    if (STeff.get(k, r) <= 0) continue;

                    if (nservers.get(k, 0) > 1 && !Double.isInfinite(nservers.get(k, 0))) {
                        throw new RuntimeException(String.format(
                                "Station %d uses FCFSPRPRIO with %d servers. The preemptive-resume "
                                        + "priority arm (priomva) is implemented for single-server stations "
                                        + "only; use SolverCTMC or SolverSSA for multiserver PRS.",
                                k, (int) nservers.get(k, 0)));
                    }

                    // higher-priority utilization seen at the arrival instant
                    double UHigherPrioPr = 0.0;
                    for (Integer h : nnzclasses_hprio.get(r)) {
                        UHigherPrioPr += Vchain_in.get(k, h) * STeff.get(k, h) * (Xchain_ref.get(0, h) + tau.get(r, h));
                    }
                    double prioScalingPr = FastMath.min(Math.max(options.tol, 1 - UHigherPrioPr), 1 - options.tol);

                    // work of EQUAL OR HIGHER priority already queued ahead
                    double queuedAhead = STeff.get(k, r)
                            * (ocl.contains(r) ? stationaryQlen.get(k, r) : selfArvlQlenSeenByClosed.get(k, r));
                    for (Integer s : nnzclasses_ehprio.get(r)) {
                        if (s.intValue() == r) continue;
                        queuedAhead += STeff.get(k, s) * stationaryQlen.get(k, s);
                    }

                    Wchain.set(k, r, (STeff.get(k, r) + queuedAhead) / prioScalingPr);
                } else if (schedK == SchedStrategy.HOL || schedK == SchedStrategy.FCFSPRIO) {
                    if (STeff.get(k, r) <= 0) continue;

                    Matrix Uchain_r = new Matrix(Uchain_in.getNumRows(), Uchain_in.getNumCols());
                    int ii = 0;
                    while (ii < Uchain_in.getNumRows()) {
                        int j = 0;
                        while (j < Uchain_in.getNumCols()) {
                            Uchain_r.set(ii, j,
                                    (Uchain_in.get(ii, j) / Xchain_in.get(0, j)) * (Xchain_ref.get(0, j) + tau.get(r, j)));
                            j++;
                        }
                        ii++;
                    }

                    // softmin and suri leave STeff above S/c, so the priority utilization and residual use the per-server time
                    double[] STps = new double[K];
                    boolean perServer = nservers.get(k, 0) > 1 && Double.isFinite(nservers.get(k, 0))
                            && ("softmin".equals(options.config.multiserver) || "suri".equals(options.config.multiserver));
                    for (int h = 0; h < K; h++) {
                        STps[h] = perServer ? STeff.get(k, h) / msterm.get(k, 0) / nservers.get(k, 0) : STeff.get(k, h);
                    }

                    // Higher-priority work that OVERTAKES the job while it waits. It is disjoint
                    // from the sdprio backlog: no higher-priority job is left at the station at
                    // the instant the tagged job enters service.
                    double prioScaling = 0.0;
                    // Chandy-Lakshmi [ChaL83], in the arrival-instant utilization form of
                    // Eager-Lipscomb [EagL88]; "shadow" below is Sevcik [Sev77].
                    if ("default".equals(options.config.np_priority) || "cl".equals(options.config.np_priority)) {
                        double UHigherPrio = 0.0;
                        for (Integer h : nnzclasses_hprio.get(r)) {
                            UHigherPrio += Vchain_in.get(k, h) * STps[h] * (Xchain_ref.get(0, h) + tau.get(r, h));
                        }
                        prioScaling = FastMath.min(Math.max(options.tol, 1 - UHigherPrio), 1 - options.tol);
                    } else if ("shadow".equals(options.config.np_priority)) {
                        double UHigherPrio = 0.0;
                        for (Integer h : nnzclasses_hprio.get(r)) {
                            UHigherPrio += Vchain_in.get(k, h) * STps[h] * Xchain_ref.get(0, h);
                        }
                        prioScaling = FastMath.min(Math.max(options.tol, 1 - UHigherPrio), 1 - options.tol);
                    }

                    Matrix Bk = new Matrix(1, K);
                    if (nservers.get(k, 0) > 1) {
                        // all-servers-busy is a station property: Bk reads the TOTAL utilization, the same for every class.
                        // default/seidmann use the FCFS factor itself (arrival discount on r only, power c-1, STeff already
                        // per server), so a station whose classes all tie in priority reproduces FCFS exactly
                        boolean softmin = "softmin".equals(options.config.multiserver);
                        double Utot = 0.0;
                        for (int i2 = 0; i2 < K; i2++) {
                            double dr = (softmin || i2 == r) ? deltaclass.get(0, i2) : 1.0;
                            Utot += dr * Xchain_in.get(0, i2) * Vchain_in.get(k, i2) * STeff.get(k, i2);
                        }
                        double ns = nservers.get(k, 0);
                        if (Utot < 0.75) {
                            if (softmin || "default".equals(options.config.multiserver) || "seidmann".equals(options.config.multiserver)) {
                                Bk.fill(Utot);
                            } else if ("suri".equals(options.config.multiserver)) {
                                Bk.fill(1.0);
                            }
                        } else {
                            if (softmin) {
                                Bk.fill(FastMath.pow(Math.min(Utot, 1.0), ns));
                            } else if ("default".equals(options.config.multiserver) || "seidmann".equals(options.config.multiserver)) {
                                Bk.fill(FastMath.pow(Math.min(Utot, 1.0), ns - 1));
                            } else if ("suri".equals(options.config.multiserver)) {
                                Bk.fill(1.0);
                            }
                        }
                    } else {
                        Bk.fill(1.0);
                    }

                    // Non-preemptive residual: the job found in service may have strictly lower
                    // priority and is not preempted, so it is in neither of the sums above
                    double npResidual = 0.0;
                    if (!"hvmva".equals(options.config.highvar)) { // hvmva already spans every class
                        for (Integer l : nnzclasses_lprio.get(r)) {
                            npResidual += Vchain_in.get(k, l) * STps[l] * (Xchain_ref.get(0, l) + tau.get(r, l))
                                    * STps[l] * Bk.get(0, l);
                        }
                    }
                    double sdprioQlen = 0.0;      // equal-priority backlog, unweighted
                    double sdprioQlenBk = 0.0;    // equal-priority backlog, multiserver weighted
                    for (Integer sp : sdprio) {
                        sdprioQlen += STeff.get(k, sp) * stationaryQlen.get(k, sp);
                        sdprioQlenBk += STeff.get(k, sp) * stationaryQlen.get(k, sp) * Bk.get(0, sp);
                    }

                    if (nservers.get(k, 0) == 1.0 && (((lldscaling != null) && !lldscaling.isEmpty())
                            || ((cdscaling != null) && (cdscaling.size() != 0))
                            || ((jdscaling != null) && (jdscaling.size() != 0)))) {
                        if ("hvmva".equals(options.config.highvar)) {
                            double sum_uchain_r = 0.0;
                            for (Integer s : ccl) sum_uchain_r += Uchain_r.get(k, s);
                            Wchain.set(k, r, STeff.get(k, r) * (1 - sum_uchain_r));
                            for (Integer s : ccl) {
                                double UHigherPrio_s = 0.0;
                                for (Integer h : nnzclasses_hprio.get(s)) {
                                    UHigherPrio_s += Vchain_in.get(k, h) * STeff.get(k, h) * (Xchain_ref.get(0, h) + tau.get(r, h));
                                }
                                double prioScaling_s = FastMath.min(Math.max(options.tol, 1 - UHigherPrio_s), 1 - options.tol);
                                Wchain.set(k, r,
                                        Wchain.get(k, r) + (STeff.get(k, s) / prioScaling_s) * Uchain_r.get(k, s) * (1 + SCVchain_in.get(k, s)) / 2);
                            }
                        } else {
                            Wchain.set(k, r, STeff.get(k, r));
                        }

                        if (ocl.contains(r)) {
                            Wchain.set(k, r,
                                    Wchain.get(k, r) + (STeff.get(k, r) * stationaryQlen.get(k, r) + sdprioQlen + npResidual) / prioScaling);
                        } else {
                            Wchain.set(k, r,
                                    Wchain.get(k, r) + (STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) + sdprioQlen + npResidual) / prioScaling);
                        }
                    } else {
                        if ("softmin".equals(options.config.multiserver)) {
                            // own service is the full S (STeff/msterm): only the backlog sees softmin(n, c), discounted by Bk
                            if (ocl.contains(r)) {
                                Wchain.set(k, r,
                                        STps[r] * nservers.get(k, 0)
                                                + (STeff.get(k, r) * stationaryQlen.get(k, r) * Bk.get(0, r) + sdprioQlenBk + npResidual) / prioScaling);
                            } else {
                                Wchain.set(k, r,
                                        STps[r] * nservers.get(k, 0)
                                                + (STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) * Bk.get(0, r) + sdprioQlenBk + npResidual) / prioScaling);
                            }
                        } else if ("seidmann".equals(options.config.multiserver) || "default".equals(options.config.multiserver)) {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r,
                                        (STeff.get(k, r) * (nservers.get(k, 0) - 1)) + STeff.get(k, r)
                                                + (STeff.get(k, r) * stationaryQlen.get(k, r) * Bk.get(0, r) + sdprioQlenBk + npResidual) / prioScaling);
                            } else {
                                Wchain.set(k, r,
                                        (STeff.get(k, r) * (nservers.get(k, 0) - 1)) + STeff.get(k, r)
                                                + (STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) * Bk.get(0, r) + sdprioQlenBk + npResidual) / prioScaling);
                            }
                        } else if ("suri".equals(options.config.multiserver)) {
                            if (ocl.contains(r)) {
                                Wchain.set(k, r,
                                        STeff.get(k, r) + ((STeff.get(k, r) * stationaryQlen.get(k, r) + sdprioQlen) * suriFactor.get(k, 0) + npResidual) / prioScaling);
                            } else {
                                Wchain.set(k, r,
                                        STeff.get(k, r) + ((STeff.get(k, r) * selfArvlQlenSeenByClosed.get(k, r) + sdprioQlen) * suriFactor.get(k, 0) + npResidual) / prioScaling);
                            }
                        }
                    }
                }
            }
        }
        // Fixed-point-preserving relaxation at a loaded FCFS multiserver station, only on
        // solver_amvald's rerun of a non-converged solve (relax; solver_amvald_forward.m):
        // near saturation Bk = min(U,1)^(c-1) makes W so steep in the throughput that the
        // loop's 0.5 under-relaxation cycles, so W moves from the Q_in/(X_in V) of the
        // previous iterate towards the new value by theta = 1/(1 + (c-1) min(U,1)^(c-1)).
        // Every fixed point has Q = X V W, so the fixed points do not move; only the path
        // to them does.
        if (relax && ("default".equals(options.config.multiserver) || "seidmann".equals(options.config.multiserver))) {
            for (int k = 0; k < M; k++) {
                double nsK = nservers.get(k, 0);
                if (Double.isInfinite(nsK) || Double.isNaN(nsK) || !(nsK > 1)) continue;
                SchedStrategy schedRelax = sched.get(k);
                if (schedRelax != SchedStrategy.FCFS && schedRelax != SchedStrategy.SIRO && schedRelax != SchedStrategy.LCFSPR) continue;
                double Uk = 0.0;
                for (Integer s : nnzclasses) Uk += Xchain_in.get(0, s) * Vchain_in.get(k, s) * STeff.get(k, s);
                if (Uk >= 0.75) {
                    double theta = 1.0 / (1.0 + (nsK - 1) * FastMath.pow(Math.min(Uk, 1.0), nsK - 1));
                    for (Integer r : ccl) {
                        double xr = Xchain_in.get(0, r);
                        double vr = Vchain_in.get(k, r);
                        if (xr > 0 && vr > 0) {
                            double Wprev = Qchain_in.get(k, r) / (xr * vr);
                            Wchain.set(k, r, Wprev + theta * (Wchain.get(k, r) - Wprev));
                        }
                    }
                }
            }
        }
        return new Pair<Matrix, Matrix>(Wchain, STeff);
    }

    /**
     * Population residual max_r |sum_k Q(k,r) - Npop(r)| over the closed chains (Npop is N, or
     * N-1_s inside the Linearizer recursion), solver_amvald.m's amvald_pop_resid. It vanishes at
     * every fixed point of the damped update. A chain whose residence times all vanish has its X
     * forced to 0 by the sweep and is left to the queue-length test.
     */
    private static double popResid(Matrix Q, Matrix Npop, Matrix Nchain, List<Integer> nnzclasses, Matrix W) {
        double res = 0.0;
        for (Integer r : nnzclasses) {
            if (!Double.isInfinite(Nchain.get(0, r)) && W.sumCols(r) > 0.0) {
                double q = 0.0;
                for (int k = 0; k < Q.getNumRows(); k++) {
                    q += Q.get(k, r);
                }
                res = FastMath.max(res, FastMath.abs(q - Npop.get(0, r)));
            }
        }
        return res;
    }

    /** Largest entry of a residual vector; 0 for an empty one. */
    private static double maxOf(double[] v) {
        double m = 0.0;
        for (int i = 0; i < v.length; i++) {
            if (v[i] > m) {
                m = v[i];
            }
        }
        return m;
    }
}

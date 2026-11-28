/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.mam.handlers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

import jline.api.mam.LdqbdCensor;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.lang.NetworkStruct;
import jline.solvers.SolverOptions;
import jline.solvers.ctmc.SolverCTMC;
import jline.solvers.ctmc.analyzers.Solver_ctmc_analyzer;
import jline.solvers.mam.MAMResult;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixEntry;

/**
 * The 'censor' method of SolverMAM: the network CTMC read as a system of
 * connected level-dependent QBDs and solved by the successive censoring
 * algorithm of Baer, Al Hanbali, Boucherie and van Ommeren (Ann. Oper. Res.
 * 310:389-410, 2022), {@link LdqbdCensor}.
 *
 * <p>THE CHAIN. The generator and state space are those SolverCTMC builds
 * (Solver_ctmc, so open classes are truncated at options.cutoff exactly as
 * there), and the metrics are SolverCTMC's own extraction: only the stationary
 * solve is replaced, through the {@link Solver_ctmc_analyzer.StationarySolver}
 * argument of Solver_ctmc_analyzer.
 *
 * <p>THE LEVEL is the total job count at one station, the LEVEL STATION:
 * options.config.censor_level (a station name, or a 1-based station index as in
 * MATLAB) or, by default, each station in decreasing order of the range of its
 * job count until one works. The PHASE of a state is its local state at the
 * level station.
 *
 * <p>THE SETS are the classes of a partition keyed by the local states of a
 * subset of the other stateful nodes. Every subset is a candidate, down to the
 * empty key, a single set, which is plain linear level reduction and applies
 * whenever every transition moves the level station by at most one job. Among
 * the candidates that admit an order (below) the one with the least estimated
 * work is solved. Inside a set the levels present are renumbered by rank.
 *
 * <p>THE ORDER. Censoring a set k adds, between the remaining states i and j,
 * the paths i -> k -> ... -> k -> j, and this fill depends on WHICH sets have
 * been censored, not on the order. A set must be block tridiagonal by level when
 * censored (and the last one when solved), so an elimination that breaks any
 * remaining set is never part of a valid order. The order is built greedily on
 * the sparsity pattern: at each step a set is censored whose fill keeps every
 * remaining set block tridiagonal, the one with the least fill.
 *
 * <p>A reducible chain is solved on its recurrent class when it has exactly
 * one; with several the answer depends on the initial state and the method
 * refuses.
 *
 * <p>Port of MATLAB {@code solver_mam_censor.m}: the candidate enumeration, the
 * pruning and the tie-breaking follow it step for step, so the same partition
 * and order are chosen. One deliberate difference: the per-station job counts
 * are read from the aggregated state space by STATION index ({@code ist*K}),
 * which is how Ctmc_ssg lays it out; the MATLAB file reads it by stateful
 * index, which agrees whenever no non-station stateful node precedes a station.
 */
public final class Solver_mam_censor {

    /** Partitions into more sets than this are not ordered (the greedy order is quadratic in the sets). */
    private static final int MAXSETS = 64;

    /** Default of options.config.censor_states_max: the level blocks are dense. */
    public static final int CENSOR_STATES_MAX = 10000;

    /** options.config.censor_states_max, or the default 10000. */
    public static int censorStatesMax(SolverOptions options) {
        Object v = (options == null || options.config == null) ? null : options.config.get("censor_states_max");
        return (v instanceof Number) ? ((Number) v).intValue() : CENSOR_STATES_MAX;
    }

    /**
     * Screen for the censor method before its chain is built: the reason it is
     * refused, or null. Refuses when the worst-case CTMC state space
     * ({@link jline.solvers.ctmc.MemoryGuard#stateSpaceLogSize}, the estimate
     * SolverCTMC.isStateSpaceTractable uses, after snNonmarkovToPh and at the
     * cutoff the analyzer installs) is above censor_states_max. The estimate is
     * never below the generated chain, which censorSolve checks against the same
     * cap. Mirrors MATLAB mam_censor_applicable.
     */
    public static String applicable(NetworkStruct sn, SolverOptions options) {
        int statesMax = censorStatesMax(options);
        double logN;
        try {
            NetworkStruct snp = jline.api.sn.SnNonmarkovToPh.snNonmarkovToPh(sn, options, false);
            logN = jline.solvers.ctmc.MemoryGuard.stateSpaceLogSize(snp, options);
        } catch (Exception e) {
            // an estimator failure is not a refusal: the analyzer checks the
            // chain it generates and reports the real error
            return null;
        }
        // a state count is an integer: half a state of slack keeps round-off in
        // the log-size from refusing a chain of exactly statesMax states
        if (logN > Math.log(statesMax + 0.5)) {
            return String.format("The censor method solves chains of at most "
                    + "options.config.censor_states_max = %d states, and the worst-case state space "
                    + "of this model is about %.3g states. Raise the cap, lower options.cutoff, or use "
                    + "SolverCTMC.", statesMax, Math.exp(logN));
        }
        return null;
    }

    private Solver_mam_censor() {
    }

    public static MAMResult solver_mam_censor(NetworkStruct sn, SolverOptions callerOptions) {
        // An open model with an infinite cutoff (the SolverMAM default) takes
        // SolverCTMC's own fallback (SolverCTMC.runAnalyzer), which this path
        // bypasses by calling Solver_ctmc_analyzer directly: the untruncated chain
        // cannot be generated. The caller's options are left untouched.
        final SolverOptions options = callerOptions.copy();
        // SolverCTMC's chain, so SolverCTMC's generator settings (SolverOptions
        // case CTMC): MAMOptions leaves hide_immediate false, which keeps the
        // vanishing states of an immediate node (a Router) in the chain, with
        // their Immediate-rate exits, and the solve then drifts from SolverCTMC
        // by ~4e-7. MATLAB solver_ctmc and python default it to true as well.
        options.config.hide_immediate = true;
        options.config.state_space_gen = "full";
        if (sn.njobs.hasInfinite()) {
            Matrix cut = options.getCutoffMatrix(sn.nstations, sn.nclasses);
            boolean anyInf = false;
            for (int i = 0; i < cut.getNumRows() && !anyInf; i++) {
                for (int j = 0; j < cut.getNumCols(); j++) {
                    if (Double.isInfinite(cut.get(i, j))) {
                        anyInf = true;
                        break;
                    }
                }
            }
            if (anyInf) {
                double autoCutoff = Math.ceil(Math.pow(6000, 1.0 / (sn.nstations * sn.nclasses)));
                options.cutoff(autoCutoff);
                InputOutput.line_warning("Solver_mam_censor", String.format(
                        "The model has open chains and no finite cutoff, setting cutoff=%d.", (int) autoCutoff));
            }
        }
        Solver_ctmc_analyzer.StationarySolver stat = new Solver_ctmc_analyzer.StationarySolver() {
            @Override
            public Matrix solve(Matrix InfGen, Matrix StateSpace, Matrix StateSpaceAggr, NetworkStruct snx) {
                return censorSolve(InfGen, StateSpace, StateSpaceAggr, snx, options);
            }
        };
        SolverCTMC.AnalyzerResult ar = Solver_ctmc_analyzer.solver_ctmc_analyzer(sn, options, stat);
        MAMResult result = new MAMResult();
        result.QN = ar.QN;
        result.UN = ar.UN;
        result.RN = ar.RN;
        result.TN = ar.TN;
        result.CN = ar.CN;
        result.XN = ar.XN;
        result.iter = 1;
        result.method = "censor";
        return result;
    }

    /** The best partition found so far by the search in {@link #censorSolve}. */
    private static final class Best {
        double cost = Double.POSITIVE_INFINITY;
        int L = -1;
        int[] keyNodes;
        int[] setid;   // 0-based set of each state
        int[] lvl;     // 0-based level rank of each state inside its set
        int S;
        int[] ord;     // 0-based sets in censoring order
    }

    /** Stationary vector (1 x n) of the generator Q by successive censoring. */
    static Matrix censorSolve(Matrix Q, Matrix SS, Matrix SSa, NetworkStruct sn, SolverOptions options) {
        int n = Q.getNumRows();

        // SIZE: the level blocks are dense, so the method stops at
        // options.config.censor_states_max states of the generated chain, the
        // same bound in every codebase (MATLAB mam_censor_solve).
        int statesMax = censorStatesMax(options);
        if (n > statesMax) {
            throw new LineUnsupportedException(ErrorId.unsupported("StateSpace"), String.format(
                    "the censor method solves chains of at most options.config.censor_states_max = %d "
                            + "states, and this one has %d. Raise the cap, lower options.cutoff, or use "
                            + "SolverCTMC.", statesMax, n));
        }

        // recurrent class: the bottom strongly connected components of the positive off-diagonal graph
        List<List<Integer>> outPos = new ArrayList<List<Integer>>(n);
        for (int i = 0; i < n; i++) {
            outPos.add(new ArrayList<Integer>());
        }
        Iterator<MatrixEntry> it = Q.nonZeroIterator();
        while (it.hasNext()) {
            MatrixEntry e = it.next();
            if (e.row != e.col && e.value > 0) {
                outPos.get(e.row).add(e.col);
            }
        }
        int[] comp = tarjan(outPos, n);
        int ncomp = 0;
        for (int i = 0; i < n; i++) {
            ncomp = Math.max(ncomp, comp[i] + 1);
        }
        boolean[] leaves = new boolean[ncomp];
        for (int i = 0; i < n; i++) {
            for (int j : outPos.get(i)) {
                if (comp[j] != comp[i]) {
                    leaves[comp[i]] = true;
                }
            }
        }
        int nrecurrent = 0;
        int recComp = -1;
        for (int c = 0; c < ncomp; c++) {
            if (!leaves[c]) {
                nrecurrent++;
                recComp = c;
            }
        }
        if (nrecurrent != 1) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"), String.format(
                    "the censor method needs a chain with one recurrent class; this one has %d, so its "
                            + "stationary distribution depends on the initial state", nrecurrent));
        }
        int nr = 0;
        for (int i = 0; i < n; i++) {
            if (comp[i] == recComp) {
                nr++;
            }
        }
        int[] keep = new int[nr];
        int[] newIdx = new int[n];
        Arrays.fill(newIdx, -1);
        {
            int p = 0;
            for (int i = 0; i < n; i++) {
                if (comp[i] == recComp) {
                    keep[p] = i;
                    newIdx[i] = p;
                    p++;
                }
            }
        }

        // job count of each station in each kept state; SSa holds per-class counts by station
        int K = sn.nclasses;
        int M = sn.nstations;
        double[][] cnt = new double[nr][M];
        for (int ist = 0; ist < M; ist++) {
            for (int s = 0; s < nr; s++) {
                double v = 0.0;
                for (int k = 0; k < K; k++) {
                    v += SSa.get(keep[s], ist * K + k);
                }
                cnt[s][ist] = v;
            }
        }
        // column span of each stateful node in a StateSpace row
        int nsf = sn.nstateful;
        int[] w = new int[nsf];
        int[] sfShift = new int[nsf];
        for (int isf = 0; isf < nsf; isf++) {
            w[isf] = sn.space.get(sn.stateful.get(isf)).getNumCols();
            if (isf > 0) {
                sfShift[isf] = sfShift[isf - 1] + w[isf - 1];
            }
        }

        // candidate level stations
        int[] cand;
        Object spec = options.config == null ? null : options.config.get("censor_level");
        if (spec != null && !isEmptySpec(spec)) {
            cand = new int[]{censorLevelStation(sn, spec)};
        } else {
            final double[] rng = new double[M];
            for (int ist = 0; ist < M; ist++) {
                double mx = Double.NEGATIVE_INFINITY;
                double mn = Double.POSITIVE_INFINITY;
                for (int s = 0; s < nr; s++) {
                    mx = Math.max(mx, cnt[s][ist]);
                    mn = Math.min(mn, cnt[s][ist]);
                }
                rng[ist] = mx - mn;
                // a Source holds Inf jobs in every state: no level, range 0 (Inf-Inf is NaN)
                if (Double.isNaN(rng[ist]) || Double.isInfinite(rng[ist])) {
                    rng[ist] = 0.0;
                }
            }
            // stable descending sort, as MATLAB sort(...,'descend') keeps ties in index order
            Integer[] order = new Integer[M];
            for (int ist = 0; ist < M; ist++) {
                order[ist] = Integer.valueOf(ist);
            }
            Arrays.sort(order, new Comparator<Integer>() {
                @Override
                public int compare(Integer a, Integer b) {
                    return Double.compare(rng[b.intValue()], rng[a.intValue()]);
                }
            });
            List<Integer> kept = new ArrayList<Integer>();
            for (int t = 0; t < M; t++) {
                if (rng[order[t].intValue()] > 0) {
                    kept.add(order[t]);
                }
            }
            if (kept.isEmpty()) {
                cand = new int[]{0};
            } else {
                cand = new int[kept.size()];
                for (int t = 0; t < cand.length; t++) {
                    cand[t] = kept.get(t).intValue();
                }
            }
        }

        // off-diagonal nonzero pattern of the restricted generator
        List<int[]> edges = new ArrayList<int[]>();
        it = Q.nonZeroIterator();
        while (it.hasNext()) {
            MatrixEntry e = it.next();
            if (e.row != e.col && e.value != 0) {
                int a = newIdx[e.row];
                int b = newIdx[e.col];
                if (a >= 0 && b >= 0) {
                    edges.add(new int[]{a, b});
                }
            }
        }
        Pattern P = new Pattern(nr);
        for (int[] e : edges) {
            P.add(e[0], e[1]);
        }

        // Every feasible (level station, key) pair is a candidate partition. The one
        // with the least estimated work is solved: the block LU of each set costs
        // sum_l p_l^3, and the update of the remaining sets n_k*|cols|*(max p + |rows|).
        // The factor term alone is a lower bound, so a candidate whose bound already
        // reaches the best cost is not ordered at all.
        Best best = new Best();
        int ncand = 0;
        for (int L : cand) {
            double[] lev = new double[nr];
            for (int s = 0; s < nr; s++) {
                lev[s] = cnt[s][L];
            }
            // a single set needs every transition to move the level by at most one
            boolean levelOk = true;
            for (int[] e : edges) {
                if (Math.abs(lev[e[0]] - lev[e[1]]) > 1) {
                    levelOk = false;
                    break;
                }
            }
            if (!levelOk) {
                continue;
            }
            int lsf = (int) sn.stationToStateful.get(L);
            int[] others = new int[nsf - 1];
            {
                int p = 0;
                for (int isf = 0; isf < nsf; isf++) {
                    if (isf != lsf) {
                        others[p++] = isf;
                    }
                }
            }
            for (int sz = 0; sz <= others.length; sz++) {
                for (int[] keyNodes : combinations(others, sz)) {
                    int ncols = 0;
                    for (int isf : keyNodes) {
                        ncols += w[isf];
                    }
                    int[] cols = new int[ncols];
                    {
                        int p = 0;
                        for (int isf : keyNodes) {
                            for (int c = 0; c < w[isf]; c++) {
                                cols[p++] = sfShift[isf] + c;
                            }
                        }
                    }
                    int[] setid = new int[nr];
                    int S;
                    if (ncols == 0) {
                        S = 1;
                    } else {
                        S = uniqueRowsRank(SS, keep, cols, setid);
                    }
                    if (S > MAXSETS || (S > 1 && S == nr)) {
                        continue;
                    }
                    int[] lvl = new int[nr];
                    int[][] pcnt = new int[S][];
                    for (int s = 0; s < S; s++) {
                        List<Integer> ix = new ArrayList<Integer>();
                        for (int i = 0; i < nr; i++) {
                            if (setid[i] == s) {
                                ix.add(Integer.valueOf(i));
                            }
                        }
                        double[] vals = new double[ix.size()];
                        for (int t = 0; t < vals.length; t++) {
                            vals[t] = lev[ix.get(t).intValue()];
                        }
                        double[] distinct = distinctSorted(vals);
                        pcnt[s] = new int[distinct.length];
                        for (int t = 0; t < vals.length; t++) {
                            int r = Arrays.binarySearch(distinct, vals[t]);
                            lvl[ix.get(t).intValue()] = r;
                            pcnt[s][r]++;
                        }
                    }
                    double bound = 0.0;
                    for (int s = 0; s < S; s++) {
                        bound += sumCubes(pcnt[s]);
                    }
                    if (bound >= best.cost) {
                        continue;
                    }
                    OrderResult or = censorOrder(P.copy(), setid, lvl, S, pcnt);
                    ncand++;
                    if (or.ord != null && or.cost < best.cost) {
                        best.cost = or.cost;
                        best.L = L;
                        best.keyNodes = keyNodes;
                        best.setid = setid;
                        best.lvl = lvl;
                        best.S = S;
                        best.ord = or.ord;
                    }
                }
            }
        }
        if (Double.isInfinite(best.cost)) {
            throw new LineUnsupportedException(ErrorId.unsupported("Structure"),
                    "the censor method found no level station whose job count changes by at most one job "
                            + "per transition; the chain is not a system of connected LDQBDs in any station's "
                            + "queue length");
        }

        // permute to (set, level, phase) and solve
        final int S = best.S;
        final int[] setid = best.setid;
        final int[] lvl = best.lvl;
        int[] perm = new int[nr];
        int[] posOf = new int[nr];
        List<int[]> phases = new ArrayList<int[]>(S);
        int pos = 0;
        for (int j = 0; j < S; j++) {
            int sj = best.ord[j];
            List<Integer> ix = new ArrayList<Integer>();
            int maxLvl = -1;
            for (int i = 0; i < nr; i++) {
                if (setid[i] == sj) {
                    ix.add(Integer.valueOf(i));
                    maxLvl = Math.max(maxLvl, lvl[i]);
                }
            }
            // sortrows([lvl(ix), ix]): by level rank, then by state index
            java.util.Collections.sort(ix, new Comparator<Integer>() {
                @Override
                public int compare(Integer a, Integer b) {
                    int c = Integer.compare(lvl[a.intValue()], lvl[b.intValue()]);
                    return c != 0 ? c : Integer.compare(a.intValue(), b.intValue());
                }
            });
            int[] ph = new int[maxLvl + 1];
            for (Integer i : ix) {
                perm[pos] = i.intValue();
                posOf[i.intValue()] = pos;
                pos++;
                ph[lvl[i.intValue()]]++;
            }
            phases.add(ph);
        }
        Matrix Qp = new Matrix(nr, nr, Q.getNonZeroLength());
        it = Q.nonZeroIterator();
        while (it.hasNext()) {
            MatrixEntry e = it.next();
            int a = newIdx[e.row];
            int b = newIdx[e.col];
            if (a >= 0 && b >= 0) {
                Qp.set(posOf[a], posOf[b], e.value);
            }
        }
        Matrix piPerm = LdqbdCensor.ldqbdCensor(Qp, phases).getPi();
        Matrix pi = new Matrix(1, n);
        for (int t = 0; t < nr; t++) {
            pi.set(0, keep[perm[t]], piPerm.get(t));
        }
        InputOutput.line_debug(options.verbose, String.format(
                "censor: level station %d, key on %d stateful node(s), %d set(s), %d states, "
                        + "%d candidate partition(s) ordered",
                best.L + 1, best.keyNodes.length, S, nr, ncand));
        return pi;
    }

    /** Outcome of {@link #censorOrder}: a null order (and infinite cost) when there is none. */
    private static final class OrderResult {
        int[] ord;
        double cost;

        OrderResult(int[] ord, double cost) {
            this.ord = ord;
            this.cost = cost;
        }
    }

    /** Greedy structural elimination order and its estimated work; a null order if none. Mutates P. */
    private static OrderResult censorOrder(Pattern P, int[] setid, int[] lvl, int S, int[][] pcnt) {
        int nr = setid.length;
        boolean[] alive = new boolean[nr];
        Arrays.fill(alive, true);
        // every set must start block tridiagonal by level
        for (int r = 0; r < nr; r++) {
            for (int c : P.out.get(r)) {
                if (setid[r] == setid[c] && Math.abs(lvl[r] - lvl[c]) > 1) {
                    return new OrderResult(null, Double.POSITIVE_INFINITY);
                }
            }
        }
        // states of each set, ascending
        List<List<Integer>> members = new ArrayList<List<Integer>>(S);
        for (int s = 0; s < S; s++) {
            members.add(new ArrayList<Integer>());
        }
        for (int i = 0; i < nr; i++) {
            members.get(setid[i]).add(Integer.valueOf(i));
        }
        double cost = 0.0;
        List<Integer> remaining = new ArrayList<Integer>();
        for (int s = 0; s < S; s++) {
            remaining.add(Integer.valueOf(s));
        }
        int[] ord = new int[S];
        for (int step = 0; step < S - 1; step++) {
            int bestK = -1;
            double bestFill = Double.POSITIVE_INFINITY;
            List<int[]> bestF = null;
            double bestWork = 0.0;
            for (Integer kObj : remaining) {
                int k = kObj.intValue();
                List<Integer> kix = members.get(k);
                Fill fill = censorFill(P, kix, setid, k);
                boolean breaks = false;
                for (int[] f : fill.pairs) {
                    if (setid[f[0]] == setid[f[1]] && Math.abs(lvl[f[0]] - lvl[f[1]]) > 1) {
                        breaks = true;
                        break;
                    }
                }
                if (breaks) {
                    continue;
                }
                int nf = 0;
                for (int[] f : fill.pairs) {
                    if (!P.has(f[0], f[1])) {
                        nf++;
                    }
                }
                if (nf < bestFill) {
                    bestK = k;
                    bestFill = nf;
                    bestF = fill.pairs;
                    // rows of P(B, kix) with any entry: the states outside k with an edge into k
                    Set<Integer> rowsIn = new HashSet<Integer>();
                    for (Integer u : kix) {
                        for (int a : P.in.get(u.intValue())) {
                            if (alive[a] && setid[a] != k) {
                                rowsIn.add(Integer.valueOf(a));
                            }
                        }
                    }
                    bestWork = sumCubes(pcnt[k]) + (double) kix.size() * fill.ncols
                            * (maxOf(pcnt[k]) + rowsIn.size());
                }
            }
            if (bestK < 0) {
                return new OrderResult(null, Double.POSITIVE_INFINITY);
            }
            cost += bestWork;
            for (int[] f : bestF) {
                P.add(f[0], f[1]);
            }
            for (Integer u : members.get(bestK)) {
                P.clearRowCol(u.intValue());
                alive[u.intValue()] = false;
            }
            ord[step] = bestK;
            remaining.remove(Integer.valueOf(bestK));
        }
        int last = remaining.get(0).intValue();
        ord[S - 1] = last;
        cost += sumCubes(pcnt[last]);
        return new OrderResult(ord, cost);
    }

    /** Pattern of P_Bk * (paths inside k) * P_kB as (row, col) state pairs, and the number of columns of B it touches. */
    private static final class Fill {
        List<int[]> pairs = new ArrayList<int[]>();
        int ncols;
    }

    /**
     * The fill of censoring set k, where B is the alive states outside k. The rows
     * and columns of censored states are cleared from P, so every neighbour found
     * through P is alive and only the states of k itself need excluding.
     */
    private static Fill censorFill(Pattern P, List<Integer> kix, int[] setid, int k) {
        Fill fill = new Fill();
        // cols = columns of P(kix, B) with any entry, the states of B with an edge from k
        java.util.TreeSet<Integer> cols = new java.util.TreeSet<Integer>();
        for (Integer u : kix) {
            for (int b : P.out.get(u.intValue())) {
                if (setid[b] != k) {
                    cols.add(Integer.valueOf(b));
                }
            }
        }
        fill.ncols = cols.size();
        if (cols.isEmpty()) {
            return fill;
        }
        // F as a set of pairs, to count each (row, col) once
        Set<Long> seen = new HashSet<Long>();
        int nr = setid.length;
        for (Integer bObj : cols) {
            int b = bObj.intValue();
            // X(:, b) at the fixpoint: the states of k that reach, inside k, one with an edge to b
            Set<Integer> reach = new HashSet<Integer>();
            List<Integer> stack = new ArrayList<Integer>();
            for (int u : P.in.get(b)) {
                if (setid[u] == k && reach.add(Integer.valueOf(u))) {
                    stack.add(Integer.valueOf(u));
                }
            }
            while (!stack.isEmpty()) {
                int v = stack.remove(stack.size() - 1).intValue();
                for (int u : P.in.get(v)) {
                    if (setid[u] == k && reach.add(Integer.valueOf(u))) {
                        stack.add(Integer.valueOf(u));
                    }
                }
            }
            // F(:, b) = P(B, kix) * X(:, b) > 0
            for (Integer u : reach) {
                for (int a : P.in.get(u.intValue())) {
                    if (setid[a] != k) {
                        long key = (long) a * nr + b;
                        if (seen.add(Long.valueOf(key))) {
                            fill.pairs.add(new int[]{a, b});
                        }
                    }
                }
            }
        }
        return fill;
    }

    /** A boolean sparsity pattern kept by rows and by columns. */
    private static final class Pattern {
        final List<Set<Integer>> out;
        final List<Set<Integer>> in;

        Pattern(int n) {
            out = new ArrayList<Set<Integer>>(n);
            in = new ArrayList<Set<Integer>>(n);
            for (int i = 0; i < n; i++) {
                out.add(new HashSet<Integer>());
                in.add(new HashSet<Integer>());
            }
        }

        void add(int r, int c) {
            out.get(r).add(Integer.valueOf(c));
            in.get(c).add(Integer.valueOf(r));
        }

        boolean has(int r, int c) {
            return out.get(r).contains(Integer.valueOf(c));
        }

        void clearRowCol(int u) {
            for (Integer c : out.get(u)) {
                if (c.intValue() != u) {
                    in.get(c.intValue()).remove(Integer.valueOf(u));
                }
            }
            for (Integer r : in.get(u)) {
                if (r.intValue() != u) {
                    out.get(r.intValue()).remove(Integer.valueOf(u));
                }
            }
            out.get(u).clear();
            in.get(u).clear();
        }

        Pattern copy() {
            int n = out.size();
            Pattern p = new Pattern(n);
            for (int i = 0; i < n; i++) {
                p.out.get(i).addAll(out.get(i));
                p.in.get(i).addAll(in.get(i));
            }
            return p;
        }
    }

    /**
     * 0-based rank of each kept state's key row (the columns cols of SS) among the
     * distinct key rows in ascending lexicographic order, as the third output of
     * MATLAB unique(..., 'rows'). Writes setid and returns the number of distinct rows.
     */
    private static int uniqueRowsRank(Matrix SS, int[] keep, int[] cols, int[] setid) {
        int nr = keep.length;
        final double[][] key = new double[nr][cols.length];
        for (int s = 0; s < nr; s++) {
            for (int c = 0; c < cols.length; c++) {
                key[s][c] = SS.get(keep[s], cols[c]);
            }
        }
        Integer[] idx = new Integer[nr];
        for (int s = 0; s < nr; s++) {
            idx[s] = Integer.valueOf(s);
        }
        final Comparator<double[]> lex = new Comparator<double[]>() {
            @Override
            public int compare(double[] a, double[] b) {
                for (int c = 0; c < a.length; c++) {
                    if (a[c] < b[c]) {
                        return -1;
                    }
                    if (a[c] > b[c]) {
                        return 1;
                    }
                }
                return 0;
            }
        };
        Arrays.sort(idx, new Comparator<Integer>() {
            @Override
            public int compare(Integer a, Integer b) {
                return lex.compare(key[a.intValue()], key[b.intValue()]);
            }
        });
        int rank = -1;
        double[] prev = null;
        for (int t = 0; t < nr; t++) {
            double[] cur = key[idx[t].intValue()];
            if (prev == null || lex.compare(prev, cur) != 0) {
                rank++;
                prev = cur;
            }
            setid[idx[t].intValue()] = rank;
        }
        return rank + 1;
    }

    /** The distinct values of v in ascending order. */
    private static double[] distinctSorted(double[] v) {
        double[] s = v.clone();
        Arrays.sort(s);
        int m = 0;
        for (int i = 0; i < s.length; i++) {
            if (i == 0 || s[i] != s[m - 1]) {
                s[m++] = s[i];
            }
        }
        return Arrays.copyOf(s, m);
    }

    /** All k-subsets of v in lexicographic order, as MATLAB nchoosek(v, k) lists them for ascending v. */
    private static List<int[]> combinations(int[] v, int k) {
        List<int[]> out = new ArrayList<int[]>();
        int n = v.length;
        if (k == 0) {
            out.add(new int[0]);
            return out;
        }
        if (k > n) {
            return out;
        }
        int[] ix = new int[k];
        for (int i = 0; i < k; i++) {
            ix[i] = i;
        }
        while (true) {
            int[] c = new int[k];
            for (int i = 0; i < k; i++) {
                c[i] = v[ix[i]];
            }
            out.add(c);
            int i = k - 1;
            while (i >= 0 && ix[i] == n - k + i) {
                i--;
            }
            if (i < 0) {
                break;
            }
            ix[i]++;
            for (int j = i + 1; j < k; j++) {
                ix[j] = ix[j - 1] + 1;
            }
        }
        return out;
    }

    private static double sumCubes(int[] p) {
        double s = 0.0;
        for (int x : p) {
            s += (double) x * x * x;
        }
        return s;
    }

    private static int maxOf(int[] p) {
        int m = Integer.MIN_VALUE;
        for (int x : p) {
            m = Math.max(m, x);
        }
        return m;
    }

    /** True for an empty string, which MATLAB's isempty treats as an unset censor_level. */
    private static boolean isEmptySpec(Object spec) {
        return spec instanceof String && ((String) spec).isEmpty();
    }

    /**
     * The 0-based level station named by options.config.censor_level: a station
     * name, or a 1-based station index as in MATLAB.
     */
    private static int censorLevelStation(NetworkStruct sn, Object spec) {
        if (spec instanceof String) {
            String name = (String) spec;
            for (int ist = 0; ist < sn.nstations; ist++) {
                int node = (int) sn.stationToNode.get(ist);
                if (name.equals(sn.nodenames.get(node))) {
                    return ist;
                }
            }
            throw new LineInputException(ErrorId.input("Argument"),
                    "options.config.censor_level names no station: " + name);
        }
        if (spec instanceof Number) {
            double v = ((Number) spec).doubleValue();
            if (v >= 1 && v <= sn.nstations && v == Math.rint(v)) {
                return (int) v - 1;
            }
        }
        throw new LineInputException(ErrorId.input("Argument"),
                "options.config.censor_level must be a station name or index");
    }

    /**
     * Strongly connected components of the directed graph with adjacency lists adj,
     * by Tarjan's algorithm with an explicit stack (state spaces routinely hold paths
     * far longer than the call stack allows). Returns the component of each node.
     */
    private static int[] tarjan(List<List<Integer>> adj, int n) {
        int[] index = new int[n];
        int[] low = new int[n];
        int[] comp = new int[n];
        boolean[] onStack = new boolean[n];
        Arrays.fill(index, -1);
        int[] stack = new int[n];
        int sp = 0;
        int[] callNode = new int[n];
        int[] callEdge = new int[n];
        int counter = 0;
        int ncomp = 0;
        for (int root = 0; root < n; root++) {
            if (index[root] >= 0) {
                continue;
            }
            int csp = 0;
            callNode[csp] = root;
            callEdge[csp] = 0;
            csp++;
            index[root] = low[root] = counter++;
            stack[sp++] = root;
            onStack[root] = true;
            while (csp > 0) {
                int v = callNode[csp - 1];
                List<Integer> nb = adj.get(v);
                if (callEdge[csp - 1] < nb.size()) {
                    int u = nb.get(callEdge[csp - 1]).intValue();
                    callEdge[csp - 1]++;
                    if (index[u] < 0) {
                        index[u] = low[u] = counter++;
                        stack[sp++] = u;
                        onStack[u] = true;
                        callNode[csp] = u;
                        callEdge[csp] = 0;
                        csp++;
                    } else if (onStack[u]) {
                        low[v] = Math.min(low[v], index[u]);
                    }
                } else {
                    if (low[v] == index[v]) {
                        int x;
                        do {
                            x = stack[--sp];
                            onStack[x] = false;
                            comp[x] = ncomp;
                        } while (x != v);
                        ncomp++;
                    }
                    csp--;
                    if (csp > 0) {
                        int parent = callNode[csp - 1];
                        low[parent] = Math.min(low[parent], low[v]);
                    }
                }
            }
        }
        return comp;
    }
}

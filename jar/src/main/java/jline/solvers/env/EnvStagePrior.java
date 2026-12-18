/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers.env;

import jline.io.ErrorId;
import jline.io.LineInternalException;
import jline.lang.NetworkStruct;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Mean-preserving entry prior of a discrete (CTMC) stage under the SolverENV mean-field coupling. Twin of MATLAB
 * SolverENV.dependentRoundingPrior / SolverENV.mixTran_ (owner decision 2026-12-06): a discrete stage cannot start
 * from the fractional entry marginal the coupling hands it, so it starts from a prior over lattice states whose mean IS
 * that marginal, and its transient is the prior mixture of the transients from those states (a CTMC transient is
 * linear in its initial law).
 */
final class EnvStagePrior {

    /** The lattice states (station x class) of the prior. */
    final List<Matrix> states;
    /** Their probabilities, summing to one. */
    final double[] probs;

    private EnvStagePrior(List<Matrix> states, double[] probs) {
        this.states = states;
        this.probs = probs;
    }

    /**
     * SYSTEMATIC DEPENDENT ROUNDING of the station x class marginal Q (Madow, Ann. Math. Stat. 20, 1949; the
     * systematic member of the dependent-rounding family of Srinivasan, FOCS 2001). Within each chain the cells are
     * laid out station-major, class-minor, as roundMarginalPreservingChains lays them out; their fractional parts f
     * are cumulated into S_k, and cell k is rounded up iff an integer lies in (S_{k-1}-U, S_k-U] for ONE uniform U
     * shared by all chains. The prior is the exact law of the resulting state, enumerated over the intervals between
     * the breakpoints frac(S_k): nothing is sampled and nothing needs a seed. E[n(i,r)] = Q(i,r) for every cell, and a
     * closed chain holds exactly its population in every state.
     */
    static EnvStagePrior dependentRounding(Matrix Qin, NetworkStruct sn) {
        int M = Qin.getNumRows();
        int K = Qin.getNumCols();
        double[][] F = new double[M][K];
        double[][] f = new double[M][K];
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                double q = Math.max(Qin.get(i, k), 0.0);
                F[i][k] = Math.floor(q);
                f[i][k] = q - F[i][k];
            }
        }
        int nch = sn.nchains;
        int[][] cellRow = new int[nch][];
        int[][] cellCol = new int[nch][];
        double[][] cums = new double[nch][];
        long[] targets = new long[nch];
        boolean[] closed = new boolean[nch];
        List<Double> bps = new ArrayList<Double>();
        bps.add(0.0);
        bps.add(1.0);
        for (int c = 0; c < nch; c++) {
            List<Integer> cls = new ArrayList<Integer>();
            double N = 0.0;
            for (int k = 0; k < K && k < sn.chains.getNumCols(); k++) {
                if (sn.chains.get(c, k) > 0) {
                    cls.add(k);
                    N += sn.njobs.get(0, k);
                }
            }
            if (cls.isEmpty()) {
                continue;
            }
            int n = M * cls.size();
            int[] rows = new int[n];
            int[] cols = new int[n];
            double[] fc = new double[n];
            double floorSum = 0.0;
            double qSum = 0.0;
            int idx = 0;
            for (int i = 0; i < M; i++) {
                for (int k : cls) {
                    rows[idx] = i;
                    cols[idx] = k;
                    fc[idx] = f[i][k];
                    floorSum += F[i][k];
                    qSum += F[i][k] + f[i][k];
                    idx++;
                }
            }
            if (!Double.isInfinite(N)) {
                // The entry marginal is a mixture of transient means, so its chain total carries the integrator's
                // drift; the fractional parts are rescaled onto the integer residual the chain must hold.
                closed[c] = true;
                targets[c] = Math.round(N - floorSum);
                double s = 0.0;
                for (double v : fc) {
                    s += v;
                }
                if (targets[c] < 0 || targets[c] > n || (s <= 0 && targets[c] > 0)) {
                    throw new LineInternalException(ErrorId.internal("Invariant"), String.format(
                            "SolverENV: the entry marginal of chain %d holds %g jobs and cannot be placed on a "
                                    + "lattice state of population %g.", c + 1, qSum, N));
                }
                if (s > 0) {
                    for (int j = 0; j < n; j++) {
                        fc[j] = Math.min(fc[j] * (targets[c] / s), 1.0);
                    }
                }
            }
            double[] S = new double[n];
            double acc = 0.0;
            for (int j = 0; j < n; j++) {
                acc += fc[j];
                S[j] = acc;
                bps.add(S[j] - Math.floor(S[j]));
            }
            cellRow[c] = rows;
            cellCol[c] = cols;
            cums[c] = S;
        }
        double[] b = new double[bps.size()];
        for (int j = 0; j < b.length; j++) {
            b[j] = Math.min(Math.max(bps.get(j), 0.0), 1.0);
        }
        Arrays.sort(b);
        List<Matrix> states = new ArrayList<Matrix>();
        List<Double> probs = new ArrayList<Double>();
        for (int m = 0; m < b.length - 1; m++) {
            double len = b[m + 1] - b[m];
            if (len <= 1e-9) {
                continue; // a repeated breakpoint, or one split by rounding noise
            }
            double U = 0.5 * (b[m] + b[m + 1]);
            Matrix state = new Matrix(M, K);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    state.set(i, k, F[i][k]);
                }
            }
            for (int c = 0; c < nch; c++) {
                if (cums[c] == null) {
                    continue;
                }
                double[] S = cums[c];
                long ups = 0;
                for (int j = 0; j < S.length; j++) {
                    double prev = (j == 0) ? 0.0 : S[j - 1];
                    double up = Math.ceil(S[j] - U) - Math.ceil(prev - U);
                    if (up != 0.0) {
                        state.set(cellRow[c][j], cellCol[c][j], state.get(cellRow[c][j], cellCol[c][j]) + up);
                    }
                    ups += Math.round(up);
                }
                if (closed[c] && ups != targets[c]) {
                    throw new LineInternalException(ErrorId.internal("Invariant"), String.format(
                            "SolverENV: dependent rounding lost the population of chain %d.", c + 1));
                }
            }
            states.add(state);
            probs.add(len);
        }
        double tot = 0.0;
        for (double p : probs) {
            tot += p;
        }
        double[] pr = new double[probs.size()];
        for (int j = 0; j < pr.length; j++) {
            pr[j] = probs.get(j) / tot;
        }
        return new EnvStagePrior(states, pr);
    }

    /**
     * Prior-weighted mixture of stage transients on the union of their time grids (MATLAB SolverENV.mixTran_). The
     * result is a copy of the first part with t, QNt, UNt and TNt replaced; a cell some part carries no trajectory for
     * is left as the first part had it.
     */
    static SolverResult mix(List<SolverResult> parts, double[] probs) {
        SolverResult out = parts.get(0).deepCopy();
        for (SolverResult p : parts) {
            if (p.t == null || p.t.getNumRows() == 0) {
                return out;
            }
        }
        double[] tu = unionGrid(parts);
        Matrix tcol = new Matrix(tu.length, 1);
        for (int j = 0; j < tu.length; j++) {
            tcol.set(j, 0, tu[j]);
        }
        out.QNt = mixCells(parts, probs, tu, 0, out.QNt);
        out.UNt = mixCells(parts, probs, tu, 1, out.UNt);
        out.TNt = mixCells(parts, probs, tu, 2, out.TNt);
        out.t = tcol;
        return out;
    }

    private static double[] unionGrid(List<SolverResult> parts) {
        int n = 0;
        for (SolverResult p : parts) {
            n += p.t.getNumRows();
        }
        double[] all = new double[n];
        int idx = 0;
        for (SolverResult p : parts) {
            for (int j = 0; j < p.t.getNumRows(); j++) {
                all[idx++] = p.t.get(j, 0);
            }
        }
        Arrays.sort(all);
        int m = 0;
        for (int j = 0; j < n; j++) {
            if (m == 0 || all[j] != all[m - 1]) {
                all[m++] = all[j];
            }
        }
        return Arrays.copyOf(all, m);
    }

    private static Matrix[][] pick(SolverResult p, int which) {
        return (which == 0) ? p.QNt : (which == 1) ? p.UNt : p.TNt;
    }

    private static Matrix[][] mixCells(List<SolverResult> parts, double[] probs, double[] tu, int which,
                                       Matrix[][] base) {
        if (base == null) {
            return null;
        }
        Matrix[][] out = new Matrix[base.length][];
        for (int i = 0; i < base.length; i++) {
            out[i] = new Matrix[base[i].length];
            for (int k = 0; k < base[i].length; k++) {
                boolean ok = true;
                for (SolverResult p : parts) {
                    Matrix[][] X = pick(p, which);
                    if (X == null || X[i] == null || X[i][k] == null
                            || X[i][k].getNumRows() != p.t.getNumRows() || X[i][k].getNumRows() == 0) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) {
                    out[i][k] = base[i][k];
                    continue;
                }
                Matrix v = new Matrix(tu.length, 1);
                for (int s = 0; s < parts.size(); s++) {
                    SolverResult p = parts.get(s);
                    Matrix x = pick(p, which)[i][k];
                    for (int j = 0; j < tu.length; j++) {
                        v.set(j, 0, v.get(j, 0) + probs[s] * interpHeld(p.t, x, tu[j]));
                    }
                }
                out[i][k] = v;
            }
        }
        return out;
    }

    /** Linear interpolation of the column x on the grid t at tq; beyond either end the trajectory is held. */
    private static double interpHeld(Matrix t, Matrix x, double tq) {
        int n = t.getNumRows();
        if (n == 1 || tq <= t.get(0, 0)) {
            return x.get(0, 0);
        }
        if (tq >= t.get(n - 1, 0)) {
            return x.get(n - 1, 0);
        }
        int lo = 0;
        int hi = n - 1;
        while (hi - lo > 1) {
            int mid = (lo + hi) >>> 1;
            if (t.get(mid, 0) <= tq) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        double t0 = t.get(lo, 0);
        double t1 = t.get(hi, 0);
        if (t1 <= t0) {
            return x.get(hi, 0);
        }
        return x.get(lo, 0) + (x.get(hi, 0) - x.get(lo, 0)) * (tq - t0) / (t1 - t0);
    }
}

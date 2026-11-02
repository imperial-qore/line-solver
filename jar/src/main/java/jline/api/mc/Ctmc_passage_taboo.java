/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.UnaryOperator;

import org.apache.commons.math3.complex.Complex;

import jline.api.lti.Laplace_invert;
import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.solvers.ctmc.SolverCTMC;
import jline.util.matrix.Matrix;

/**
 * First passage into a TARGET state set B under a TABOO state set C: the passage
 * is completed by entering B and is lost for good by entering C first. F is the
 * DEFECTIVE distribution
 *
 * <pre>
 *     F(t) = Pr{ B is entered by time t, and C is not entered before B }
 *          = atom + alpha (-S)^-1 (I - exp(St)) sB,
 * </pre>
 *
 * and f its density alpha exp(St) sB. F tends to the reach probability rather
 * than to one. In temporal-logic terms this is the time-bounded until
 * Pr{ not C U&lt;=t B }.
 *
 * <p>The chain is cut into four parts: B and C, made absorbing; the states N that
 * can reach neither, also absorbing, since they can only hold the passage up
 * forever; and the transient states K, on which S = Q(K,K) is nonsingular by
 * construction. A state in both B and C counts as B.
 *
 * <p>The ultimate probabilities come from the exit-probability matrix X of the
 * stochastic complement onto B, C and N ({@link Ctmc_stochcomp}), so they are one
 * linear solve and need no time grid.
 *
 * <p>A null pi0 starts from the conditional stationary law on the complement of
 * B, as in {@link Ctmc_passage_ph}. An empty or null tset computes only the
 * probabilities. A +Inf entry of tset returns the reach probability and a
 * negative one returns zero. Indices are 0-based here and 1-based in the MATLAB
 * reference. With an empty taboo set, F equals the CDF of
 * {@link Ctmc_passage_time}.
 *
 * <p>Reference: C. Baier, B. Haverkort, H. Hermanns, J.-P. Katoen,
 * "Model-checking algorithms for continuous-time Markov chains", IEEE TSE 29(6),
 * 2003.
 */
public final class Ctmc_passage_taboo {

    private Ctmc_passage_taboo() {
    }

    public static CtmcPassageTaboo ctmc_passage_taboo(Matrix Q, Matrix pi0, int[] target, int[] taboo,
                                                      double[] tset) {
        return ctmc_passage_taboo(Q, pi0, target, taboo, tset, "expm", "euler");
    }

    /**
     * @param Q         generator, rows summing to zero
     * @param pi0       initial distribution over the state space, or null
     * @param target    0-based target state indices B, not empty
     * @param taboo     0-based taboo state indices C, or null/empty
     * @param tset      time grid, or null/empty to compute only the probabilities
     * @param method    "expm" (default) or "lt"
     * @param ltiMethod inverter of the "lt" method
     */
    public static CtmcPassageTaboo ctmc_passage_taboo(Matrix Q, Matrix pi0, int[] target, int[] taboo,
                                                      double[] tset, String method, String ltiMethod) {
        final String fn = "ctmc_passage_taboo";
        if (method == null || method.isEmpty()) {
            method = "expm";
        }
        if (ltiMethod == null || ltiMethod.isEmpty()) {
            ltiMethod = "euler";
        }
        int n = Q.getNumRows();
        if (Q.getNumCols() != n) {
            throw new RuntimeException(fn + ": the generator must be square");
        }
        int[] tgt = PassageSupport.uniqueTarget(target, n, fn);
        boolean[] isB = new boolean[n];
        for (int k : tgt) {
            isB[k] = true;
        }
        boolean[] isC = new boolean[n];
        if (taboo != null) {
            for (int k : taboo) {
                if (k < 0 || k >= n) {
                    throw new RuntimeException(fn + ": a taboo state index is outside the state space");
                }
                // A state in both sets completes the passage, so it is not taboo.
                if (!isB[k]) {
                    isC[k] = true;
                }
            }
        }
        double scale = 1.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                scale = Math.max(scale, Math.abs(Q.get(i, j)));
            }
        }
        for (int i = 0; i < n; i++) {
            double rs = 0.0;
            for (int j = 0; j < n; j++) {
                rs += Q.get(i, j);
            }
            if (Math.abs(rs) > 1e-8 * scale) {
                throw new RuntimeException(fn + ": Q is not an infinitesimal generator: "
                        + "its rows do not sum to zero. Pass it through ctmc_makeinfgen first");
            }
        }

        double[] p0 = new double[n];
        if (pi0 == null) {
            Matrix p = Ctmc_solve.ctmc_solve(Q);
            double mass = 0.0;
            for (int i = 0; i < n; i++) {
                if (!isB[i]) {
                    mass += p.get(i);
                }
            }
            if (mass <= 0.0) {
                throw new RuntimeException(fn + ": the stationary law puts no mass outside "
                        + "the target set, so there is no passage to time");
            }
            for (int i = 0; i < n; i++) {
                p0[i] = isB[i] ? 0.0 : p.get(i) / mass;
            }
        } else {
            if (pi0.length() != n) {
                throw new RuntimeException(fn + ": pi0 must be a distribution over the "
                        + "state space, one entry per state");
            }
            for (int i = 0; i < n; i++) {
                p0[i] = pi0.get(i);
            }
        }

        // States that reach B without crossing C, and states that reach B or C at all.
        List<List<Integer>> pred = predecessors(Q);
        boolean[] isBC = new boolean[n];
        for (int i = 0; i < n; i++) {
            isBC[i] = isB[i] || isC[i];
        }
        boolean[] toB = backward(pred, isB, isBC);
        boolean[] toBC = backward(pred, isBC, isBC);
        List<Integer> keepL = new ArrayList<Integer>();
        List<Integer> absB = new ArrayList<Integer>();
        List<Integer> absC = new ArrayList<Integer>();
        List<Integer> absN = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) {
            if (isB[i]) {
                absB.add(i);
            } else if (isC[i]) {
                absC.add(i);
            } else if (!toBC[i]) {
                absN.add(i);
            } else {
                keepL.add(i);
            }
        }
        int nK = keepL.size();
        int nB = absB.size();
        int nC = absC.size();
        int[] keep = new int[nK];
        for (int a = 0; a < nK; a++) {
            keep[a] = keepL.get(a);
        }
        int[] tab = new int[nC];
        for (int a = 0; a < nC; a++) {
            tab[a] = absC.get(a);
        }

        Matrix pB = new Matrix(n, 1);
        Matrix pC = new Matrix(n, 1);
        for (int i = 0; i < n; i++) {
            if (isB[i]) {
                pB.set(i, 0, 1.0);
            }
            if (isC[i]) {
                pC.set(i, 0, 1.0);
            }
        }
        Matrix S = new Matrix(nK, nK);
        if (nK > 0) {
            // Every state outside K made absorbing; X of the complement onto [B, C, N] holds the probabilities.
            Matrix Qabs = Q.copy();
            boolean[] isK = new boolean[n];
            for (int k : keep) {
                isK[k] = true;
            }
            for (int i = 0; i < n; i++) {
                if (!isK[i]) {
                    for (int j = 0; j < n; j++) {
                        if (Qabs.get(i, j) != 0.0) {
                            Qabs.set(i, j, 0.0);
                        }
                    }
                }
            }
            List<Double> absorb = new ArrayList<Double>();
            for (int k : absB) {
                absorb.add((double) k);
            }
            for (int k : absC) {
                absorb.add((double) k);
            }
            for (int k : absN) {
                absorb.add((double) k);
            }
            SolverCTMC.StochCompResult sc = Ctmc_stochcomp.ctmc_stochcomp(Qabs, absorb);
            S = sc.Q22;
            Matrix X = sc.X;
            for (int a = 0; a < nK; a++) {
                double sb = 0.0;
                for (int j = 0; j < nB; j++) {
                    sb += X.get(a, j);
                }
                double scc = 0.0;
                for (int j = 0; j < nC; j++) {
                    scc += X.get(a, nB + j);
                }
                pB.set(keep[a], 0, toB[keep[a]] ? sb : 0.0);
                pC.set(keep[a], 0, scc);
            }
        }

        Matrix alpha = new Matrix(1, nK);
        Matrix sB = new Matrix(nK, 1);
        Matrix sC = new Matrix(nK, 1);
        for (int a = 0; a < nK; a++) {
            alpha.set(0, a, p0[keep[a]]);
            double rb = 0.0;
            double rc = 0.0;
            for (int j = 0; j < n; j++) {
                if (isB[j]) {
                    rb += Q.get(keep[a], j);
                } else if (isC[j]) {
                    rc += Q.get(keep[a], j);
                }
            }
            sB.set(a, 0, rb);
            sC.set(a, 0, rc);
        }
        double atom = 0.0;
        double reach = 0.0;
        double lost = 0.0;
        for (int i = 0; i < n; i++) {
            if (isB[i]) {
                atom += p0[i];
            }
            reach += p0[i] * pB.get(i, 0);
            lost += p0[i] * pC.get(i, 0);
        }

        double[] t = (tset == null) ? new double[0] : tset;
        double[] F = new double[t.length];
        double[] f = new double[t.length];
        List<Integer> posL = new ArrayList<Integer>();
        for (int i = 0; i < t.length; i++) {
            if (Double.isInfinite(t[i]) && t[i] > 0) {
                F[i] = reach;
            } else if (!Double.isNaN(t[i]) && !Double.isInfinite(t[i]) && t[i] >= 0) {
                posL.add(i);
            }
        }
        int nt = posL.size();
        double[] tf = new double[nt];
        for (int i = 0; i < nt; i++) {
            tf[i] = t[posL.get(i)];
        }
        double[] Ff = new double[nt];
        double[] ff = new double[nt];
        Arrays.fill(Ff, atom);
        if ("expm".equalsIgnoreCase(method)) {
            if (nK > 0 && nt > 0) {
                expmCurve(S, sB, alpha, atom, tf, Ff, ff);
            }
        } else if ("lt".equalsIgnoreCase(method)) {
            if (nK > 0 && nt > 0) {
                final Matrix Sf = S;
                final Matrix sBf = sB;
                final Matrix alphaf = alpha;
                final double atomf = atom;
                UnaryOperator<Complex> L = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        return lst(alphaf, Sf, sBf, atomf, s);
                    }
                };
                UnaryOperator<Complex> Ld = new UnaryOperator<Complex>() {
                    @Override
                    public Complex apply(Complex s) {
                        return lst(alphaf, Sf, sBf, 0.0, s);
                    }
                };
                Ff = Laplace_invert.laplace_invert_cdf(L, tf, ltiMethod, 0);
                ff = Laplace_invert.laplace_invert_pdf(Ld, tf, ltiMethod, 0);
            }
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("Method"), fn + ": unknown method '" + method
                    + "', expected expm or lt");
        }
        for (int i = 0; i < nt; i++) {
            F[posL.get(i)] = Ff[i];
            f[posL.get(i)] = ff[i];
        }
        for (int i = 0; i < t.length; i++) {
            F[i] = Math.min(1.0, Math.max(0.0, F[i]));
            f[i] = Math.max(0.0, f[i]);
        }
        return new CtmcPassageTaboo(t, F, f, atom, reach, lost, pB, pC, alpha, S, sB, sC, keep, tgt, tab,
                method);
    }

    /**
     * One absorbing column for B appended to S: its mass at time t is the probability of having entered B by t
     * without leaving K elsewhere first.
     */
    private static void expmCurve(Matrix S, Matrix sB, Matrix alpha, double atom, double[] tf,
                                  double[] Ff, double[] ff) {
        int nK = S.getNumRows();
        Matrix G = new Matrix(nK + 1, nK + 1);
        for (int i = 0; i < nK; i++) {
            for (int j = 0; j < nK; j++) {
                double v = S.get(i, j);
                if (v != 0.0) {
                    G.set(i, j, v);
                }
            }
            if (sB.get(i, 0) != 0.0) {
                G.set(i, nK, sB.get(i, 0));
            }
        }
        double[] v0 = new double[nK + 1];
        for (int a = 0; a < nK; a++) {
            v0[a] = alpha.get(0, a);
        }
        boolean uniform = tf.length > 2;
        double dt = tf.length > 1 ? tf[1] - tf[0] : 0.0;
        if (uniform && !(dt > 0.0)) {
            uniform = false;
        }
        for (int i = 1; uniform && i + 1 < tf.length; i++) {
            if (Math.abs((tf[i + 1] - tf[i]) - dt) >= 1e-12 * Math.max(1.0, Math.abs(dt))) {
                uniform = false;
            }
        }
        double[] v = null;
        Matrix E = uniform ? G.scale(dt).expm() : null;
        for (int i = 0; i < tf.length; i++) {
            if (uniform && i > 0) {
                v = rowTimes(v, E);
            } else {
                v = rowTimes(v0, G.scale(tf[i]).expm());
            }
            double sf = 0.0;
            for (int a = 0; a < nK; a++) {
                sf += v[a] * sB.get(a, 0);
            }
            Ff[i] = atom + v[nK];
            ff[i] = sf;
        }
    }

    private static double[] rowTimes(double[] v, Matrix E) {
        int m = v.length;
        double[] out = new double[m];
        for (int j = 0; j < m; j++) {
            double acc = 0.0;
            for (int i = 0; i < m; i++) {
                acc += v[i] * E.get(i, j);
            }
            out[j] = acc;
        }
        return out;
    }

    /** L(s) = alpha (sI - S)^-1 sB + atom, the transform of the defective law. */
    private static Complex lst(Matrix alpha, Matrix S, Matrix sB, double atom, Complex s) {
        int nK = S.getNumRows();
        Complex[][] A = new Complex[nK][nK];
        Complex[] b = new Complex[nK];
        for (int i = 0; i < nK; i++) {
            for (int j = 0; j < nK; j++) {
                double d = (i == j) ? 1.0 : 0.0;
                A[i][j] = s.multiply(d).subtract(new Complex(S.get(i, j), 0.0));
            }
            b[i] = new Complex(sB.get(i, 0), 0.0);
        }
        Complex[] x = PassageSupport.solveComplex(A, b, "ctmc_passage_taboo");
        Complex acc = new Complex(atom, 0.0);
        for (int i = 0; i < nK; i++) {
            acc = acc.add(x[i].multiply(alpha.get(0, i)));
        }
        return acc;
    }

    /** Predecessor lists of the transition graph: pred.get(j) holds every i != j with Q(i,j) != 0. */
    static List<List<Integer>> predecessors(Matrix Q) {
        int n = Q.getNumRows();
        List<List<Integer>> pred = new ArrayList<List<Integer>>(n);
        for (int j = 0; j < n; j++) {
            pred.add(new ArrayList<Integer>());
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (i != j && Q.get(i, j) != 0.0) {
                    pred.get(j).add(i);
                }
            }
        }
        return pred;
    }

    /**
     * States with a path into FROM that enters no STOP state before its last step. A STOP state is absorbing
     * for the passage, so it is never a predecessor.
     */
    static boolean[] backward(List<List<Integer>> pred, boolean[] from, boolean[] stop) {
        int n = from.length;
        boolean[] seen = from.clone();
        List<Integer> frontier = new ArrayList<Integer>();
        for (int i = 0; i < n; i++) {
            if (from[i]) {
                frontier.add(i);
            }
        }
        while (!frontier.isEmpty()) {
            List<Integer> next = new ArrayList<Integer>();
            for (int j : frontier) {
                for (int i : pred.get(j)) {
                    if (!seen[i] && !stop[i]) {
                        seen[i] = true;
                        next.add(i);
                    }
                }
            }
            frontier = next;
        }
        return seen;
    }
}

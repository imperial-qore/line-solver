/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.pfqn.nc;

import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.List;
import java.util.function.ToDoubleFunction;

/**
 * Exact per-class sojourn-time distribution at an OPEN order-independent (OI)
 * station whose rate is that of a NESTED collaborative server pool, as a
 * phase-type law.
 *
 * <p>Port of {@code matlab/src/api/pfqn/pfqn_oi_respt.m}. A collaborative pool
 * (SnCompatRate) has a rate that depends only on which classes are present,
 * mu(n) = mu(S(supp n)) with S(A) the servers compatible with some class of A.
 * It is NESTED when any two classes have server sets that are disjoint or
 * contained one in the other. For such a station fed by Poisson traffic (in
 * isolation, or anywhere in an open product-form network, since an OI queue is
 * quasi-reversible), Gardner and Righter (2020, Thm 4.5) give, for every class i,
 * <pre>
 *   T_i ~ Exp(mu(S_i) - lambda(R(S_i)))
 *         + sum_{g : S_i strictly in S_g} Bernoulli(lambda_g / muh_g) * Exp(muh_g - lambda_g),
 * </pre>
 * muh_g = mu(S_g) - lambda(R(S_g)) + lambda_g, all terms independent, where
 * R(S) are the classes whose server set lies in S and classes with equal server
 * sets are merged into one group g (served FCFS among themselves).
 *
 * <p>Everything is read off the rate function on CLASS SETS, m(A) = mu(1_A):
 * S_j in S_i iff m({i,j}) = m({i}); S_i, S_j disjoint iff
 * m({i,j}) = m({i}) + m({j}); the structure is then CHECKED on every class
 * subset: m(A) must equal the sum of m over the most flexible classes of A.
 *
 * <p>Reference: K. Gardner, R. Righter, "Product forms for FCFS queueing models
 * with arbitrary server-job compatibilities: an overview", Queueing Systems
 * 96:3-51, 2020, Sec. 4.1 (Thm 4.5).
 */
public final class Pfqn_oi_respt {
    private Pfqn_oi_respt() {}

    /** Sojourn laws of the station, or the reason the theorem does not apply. */
    public static final class Result {
        /**
         * (R) sojourn time of class i as a renewal MAP {D0, D1}
         * (D1 = -D0*1*alpha) for every class with lambda_i &gt; 0; null otherwise,
         * and null everywhere when {@code ok} is false.
         */
        public final MatrixCell[] PH;
        /** false when the theorem does not apply. */
        public final boolean ok;
        /**
         * Reason when {@code ok} is false: {@code unstable}, {@code not support-only},
         * {@code not nested}, {@code not a pool} or {@code too many classes};
         * empty otherwise.
         */
        public final String why;

        public Result(MatrixCell[] PH, boolean ok, String why) {
            this.PH = PH;
            this.ok = ok;
            this.why = why;
        }
    }

    public static Result pfqn_oi_respt(double[] lambda, ToDoubleFunction<int[]> mu) {
        return pfqn_oi_respt(lambda, mu, Pfqn_oi_mixed.DEFAULT_TOL, Pfqn_oi_mixed.DEFAULT_TAUMAX,
                Pfqn_oi_mixed.DEFAULT_MAXSTATES);
    }

    /**
     * @param lambda    (R) class traffic offered to the station (&gt;= 0)
     * @param mu        rate mu(n) on the per-class count vector
     * @param tol       relative tolerance passed to {@link Pfqn_oi_open}
     * @param taumax    per-class cutoff search limit passed to {@link Pfqn_oi_open}
     * @param maxstates macrostate budget passed to {@link Pfqn_oi_open}
     * @return the per-class phase-type laws, or the refusal reason
     */
    public static Result pfqn_oi_respt(double[] lambda, final ToDoubleFunction<int[]> mu,
                                       double tol, int taumax, double maxstates) {
        final int R = lambda.length;
        MatrixCell[] PH = new MatrixCell[R];
        List<Integer> actL = new ArrayList<Integer>();
        for (int r = 0; r < R; r++) {
            if (lambda[r] > 0) {
                actL.add(r);
            }
        }
        if (actL.isEmpty()) {
            return new Result(PH, true, "");
        }
        if (actL.size() > 16) {
            return new Result(new MatrixCell[R], false, "too many classes");
        }
        Pfqn_oi_open.Result open = Pfqn_oi_open.pfqn_oi_open(lambda, mu, tol, taumax, maxstates);
        if (!open.stable) {
            return new Result(new MatrixCell[R], false, "unstable");
        }
        final int Ra = actL.size();
        final int[] act = new int[Ra];
        for (int i = 0; i < Ra; i++) {
            act[i] = actL.get(i);
            if (open.tau[act[i]] > 1) {
                return new Result(new MatrixCell[R], false, "not support-only");
            }
        }
        double[] mi = new double[Ra];
        for (int i = 0; i < Ra; i++) {
            mi[i] = setRate(mu, R, act, new int[]{i});
        }
        double tolS = 1e-10;
        boolean[][] D = new boolean[Ra][Ra];   // D[i][j]: S_j is contained in S_i
        for (int i = 0; i < Ra; i++) {
            D[i][i] = true;
            for (int j = i + 1; j < Ra; j++) {
                double mij = setRate(mu, R, act, new int[]{i, j});
                double sc = tolS * Math.max(1.0, mij);
                if (Math.abs(mij - mi[i]) <= sc) {
                    D[i][j] = true;
                }
                if (Math.abs(mij - mi[j]) <= sc) {
                    D[j][i] = true;
                }
                if (!D[i][j] && !D[j][i] && Math.abs(mij - mi[i] - mi[j]) > sc) {
                    return new Result(new MatrixCell[R], false, "not nested");
                }
            }
        }
        // containment must be a partial order compatible with the rates
        for (int i = 0; i < Ra; i++) {
            for (int j = 0; j < Ra; j++) {
                if (D[i][j]) {
                    for (int k = 0; k < Ra; k++) {
                        if (D[j][k] && !D[i][k]) {
                            return new Result(new MatrixCell[R], false, "not nested");
                        }
                    }
                }
            }
        }
        // subset check: m(A) = sum of m over the maximal (most flexible) classes of A
        for (int mask = 1; mask < (1 << Ra); mask++) {
            List<Integer> setL = new ArrayList<Integer>();
            for (int i = 0; i < Ra; i++) {
                if ((mask & (1 << i)) != 0) {
                    setL.add(i);
                }
            }
            int[] set = new int[setL.size()];
            for (int k = 0; k < set.length; k++) {
                set[k] = setL.get(k);
            }
            List<Integer> top = new ArrayList<Integer>();
            for (int i : set) {
                boolean dom = false;                 // some class of A strictly contains i
                for (int j : set) {
                    if (D[j][i] && !D[i][j]) {
                        dom = true;
                        break;
                    }
                }
                boolean covered = false;             // first of an equal-set group only
                for (int t : top) {
                    if (D[t][i]) {
                        covered = true;
                        break;
                    }
                }
                if (!dom && !covered) {
                    top.add(i);
                }
            }
            double v = setRate(mu, R, act, set);
            double s = 0;
            for (int t : top) {
                s += mi[t];
            }
            if (Math.abs(v - s) > tolS * Math.max(1.0, v)) {
                return new Result(new MatrixCell[R], false, "not a pool");
            }
        }
        double[] la = new double[Ra];
        for (int i = 0; i < Ra; i++) {
            la[i] = lambda[act[i]];
        }
        double[] lamR = new double[Ra];        // lambda(R(S_i)) for each class
        for (int i = 0; i < Ra; i++) {
            for (int j = 0; j < Ra; j++) {
                if (D[i][j]) {
                    lamR[i] += la[j];
                }
            }
        }
        for (int i = 0; i < Ra; i++) {
            List<Double> rates = new ArrayList<Double>();
            List<Double> probs = new ArrayList<Double>();
            boolean[] done = new boolean[Ra];
            for (int g = 0; g < Ra; g++) {
                boolean strict = D[g][i] && !D[i][g];
                if (!strict || done[g]) {
                    continue;
                }
                double lg = 0;
                for (int j = 0; j < Ra; j++) {
                    if (D[g][j] && D[j][g]) {          // classes with the same server set as g
                        done[j] = true;
                        lg += la[j];
                    }
                }
                double muh = mi[g] - lamR[g] + lg;
                rates.add(muh - lg);
                probs.add(lg / muh);
            }
            rates.add(mi[i] - lamR[i]);
            probs.add(1.0);
            PH[act[i]] = seriesPh(rates, probs);
        }
        return new Result(PH, true, "");
    }

    /** m(set): the rate with one job of each listed active class. */
    private static double setRate(ToDoubleFunction<int[]> mu, int R, int[] act, int[] set) {
        int[] n = new int[R];
        for (int i : set) {
            n[act[i]] = 1;
        }
        return mu.applyAsDouble(n);
    }

    /**
     * Independent sum of Bernoulli(probs(k)) * Exp(rates(k)), with
     * probs(end) = 1, as a phase-type law in renewal MAP form {D0, D1}.
     */
    private static MatrixCell seriesPh(List<Double> rates, List<Double> probs) {
        int k = rates.size();
        double[] alpha = reach(probs, 0);
        Matrix T = new Matrix(k, k);
        for (int l = 0; l < k - 1; l++) {
            double[] v = reach(probs, l + 1);
            for (int q = 0; q < k; q++) {
                T.set(l, q, rates.get(l) * v[q]);
            }
            T.set(l, l, -rates.get(l));
        }
        T.set(k - 1, k - 1, -rates.get(k - 1));
        Matrix D1 = new Matrix(k, k);
        for (int l = 0; l < k; l++) {
            double ex = 0;
            for (int q = 0; q < k; q++) {
                ex -= T.get(l, q);
            }
            for (int q = 0; q < k; q++) {
                D1.set(l, q, ex * alpha[q]);
            }
        }
        return new MatrixCell(T, D1);
    }

    /** Law of the next phase that is actually visited, starting at position from. */
    private static double[] reach(List<Double> probs, int from) {
        int k = probs.size();
        double[] v = new double[k];
        double rem = 1;
        for (int q = from; q < k; q++) {
            v[q] = rem * probs.get(q);
            rem = rem * (1 - probs.get(q));
        }
        return v;
    }
}

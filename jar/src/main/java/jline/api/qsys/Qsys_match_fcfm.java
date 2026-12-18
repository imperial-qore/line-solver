/*
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */

package jline.api.qsys;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * Exact analysis of the first-come-first-matched (FCFM) stochastic matching
 * model (Comte 2022). Twin of MATLAB {@code qsys_match_fcfm.m} and Python
 * {@code line_solver.api.qsys.matching.qsys_match_fcfm}.
 *
 * <p>Items of class i = 0..R-1 arrive as independent Poisson processes of rate
 * lambda[i]. G is the symmetric 0/1 compatibility graph between classes, with
 * a zero diagonal. An arriving class-i item is matched at once with the OLDEST
 * waiting item whose class is a neighbour of i in G, and both leave. When no
 * compatible item is waiting, the arrival joins the queue, or is lost when the
 * queue already holds K items (K = Inf: no limit).
 *
 * <p>The ordered queue (c_1..c_m), oldest first, has the order-independent
 * product form pi(c_1..c_m) = (1/Z) prod_p lambda[c_p] / mu(V_p), with
 * mu(A) = lambda(N(A)) and V_p = {c_1..c_p}. With K = Inf this requires NCond:
 * lambda(A) &lt; lambda(N(A)) for every non-empty independent set A.
 *
 * <p>References: Comte (2022). Stochastic non-bipartite matching models and
 * order-independent loss queues. Stochastic Models 38(1):1-36. Berezner,
 * Krzesinski (1996). Order independent loss queues. Queueing Systems 23:331-335.
 */
public final class Qsys_match_fcfm {

    private Qsys_match_fcfm() {
    }

    /** Result of {@link #qsys_match_fcfm}. Vectors are 1 x R, matrices R x R. */
    public static final class Result {
        /** Mean number of waiting items per class. */
        public Matrix Q;
        /** Mean wait per accepted arrival (0 for a class with no accepted arrival). */
        public Matrix W;
        /** Rate at which class-i items leave matched. */
        public Matrix X;
        /** Probability that a class-i arrival finds no compatible item (waits or is lost). */
        public Matrix omega;
        /** Probability that a class-i arrival is lost (0 when K = Inf). */
        public Matrix pblock;
        /** pmatch(i,j): probability that a class-i arrival waits and is later matched by a class j. */
        public Matrix pmatch;
        /** rmatch(i,j): rate of matches of the edge {i,j} (symmetric). */
        public Matrix rmatch;
        /** Probability of the empty queue. */
        public double P0;
        /** Normalizing constant. */
        public double Z;
        /** Probability that the set of waiting classes is A, indexed by the bitmask A (1 x 2^R). */
        public Matrix piSet;
        /** False when K = Inf and NCond fails. */
        public boolean stable = true;
        public String analyzer = "qsys_match_fcfm";
    }

    /** {@link #qsys_match_fcfm(Matrix, Matrix, double)} with no capacity. */
    public static Result qsys_match_fcfm(Matrix lambda, Matrix G) {
        return qsys_match_fcfm(lambda, G, Double.POSITIVE_INFINITY);
    }

    /**
     * @param lambda arrival rates (R entries, &gt;= 0)
     * @param Gm     R x R symmetric 0/1 compatibility graph, zero diagonal
     * @param Kcap   capacity on the total number of waiting items (Inf: none)
     * @return the measures of the model
     */
    public static Result qsys_match_fcfm(Matrix lambda, Matrix Gm, double Kcap) {
        int R = lambda.getNumElements();
        double[] lam = new double[R];
        for (int i = 0; i < R; i++) {
            lam[i] = lambda.get(i);
            if (!(lam[i] >= 0) || Double.isInfinite(lam[i])) {
                throw new LineInputException(ErrorId.input("Argument"), "Arrival rates must be finite and non-negative.");
            }
        }
        if (Gm.getNumRows() != R || Gm.getNumCols() != R) {
            throw new LineInputException(ErrorId.input("Argument"),
                    String.format("The compatibility graph must be a %dx%d matrix.", R, R));
        }
        boolean[][] G = new boolean[R][R];
        for (int i = 0; i < R; i++) {
            for (int j = 0; j < R; j++) {
                G[i][j] = Gm.get(i, j) != 0;
            }
        }
        for (int i = 0; i < R; i++) {
            if (G[i][i]) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "The compatibility graph must be symmetric with a zero diagonal.");
            }
            for (int j = 0; j < R; j++) {
                if (G[i][j] != G[j][i]) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "The compatibility graph must be symmetric with a zero diagonal.");
                }
            }
        }
        if (R > 24) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "qsys_match_fcfm enumerates the 2^R class sets; R > 24 classes is not supported.");
        }
        boolean infK = Double.isInfinite(Kcap) || Double.isNaN(Kcap) || Kcap >= Integer.MAX_VALUE;
        if (!infK && !(Kcap >= 0 && Kcap == Math.floor(Kcap))) {
            throw new LineInputException(ErrorId.input("Argument"), "The capacity K must be a non-negative integer or Inf.");
        }

        int nS = 1 << R;
        int[] nbmask = new int[R];
        for (int i = 0; i < R; i++) {
            for (int j = 0; j < R; j++) {
                if (G[i][j]) nbmask[i] |= 1 << j;
            }
        }
        boolean[] indep = new boolean[nS];
        double[] muA = new double[nS];
        double[] lamA = new double[nS];
        indep[0] = true;
        for (int A = 1; A < nS; A++) {
            int low = Integer.numberOfTrailingZeros(A);
            int Ar = A ^ (1 << low);
            indep[A] = indep[Ar] && (Ar & nbmask[low]) == 0;
            if (indep[A]) {
                int nbA = 0;
                for (int i = 0; i < R; i++) {
                    if (((A >> i) & 1) != 0) {
                        nbA |= nbmask[i];
                        lamA[A] += lam[i];
                    }
                }
                for (int j = 0; j < R; j++) {
                    if (((nbA >> j) & 1) != 0) muA[A] += lam[j];
                }
            }
        }
        List<Integer> sets = new ArrayList<Integer>();   // subsets precede supersets
        for (int A = 0; A < nS; A++) {
            if (indep[A]) sets.add(A);
        }

        Result res = new Result();
        double[] L = new double[R];
        double[] pblock = new double[R];
        double[] piSet = new double[nS];
        double Z;
        double[] Gs = null;
        double[] F = null;
        double[][] Gk = null;
        double[][] Fk = null;
        int K = infK ? -1 : (int) Kcap;

        if (infK) {
            double[] den = new double[nS];
            for (int A = 0; A < nS; A++) den[A] = muA[A] - lamA[A];
            for (int A = 1; A < nS; A++) {
                if (indep[A] && den[A] <= 0) {
                    res.stable = false;
                    res.Q = filled(R, Double.POSITIVE_INFINITY);
                    res.W = filled(R, Double.POSITIVE_INFINITY);
                    res.X = filled(R, Double.NaN);
                    res.omega = filled(R, Double.NaN);
                    res.pblock = new Matrix(1, R);
                    res.pmatch = new Matrix(R, R);
                    res.pmatch.fill(Double.NaN);
                    res.rmatch = new Matrix(R, R);
                    res.rmatch.fill(Double.NaN);
                    res.P0 = 0.0;
                    res.Z = Double.POSITIVE_INFINITY;
                    res.piSet = filled(nS, Double.NaN);
                    return res;
                }
            }
            Gs = new double[nS];
            double[][] H = new double[nS][R];
            Gs[0] = 1.0;
            for (int s = 1; s < sets.size(); s++) {
                int A = sets.get(s);
                double g = 0.0;
                double[] h = new double[R];
                for (int c = 0; c < R; c++) {
                    if (((A >> c) & 1) == 0) continue;
                    int Ac = A ^ (1 << c);
                    g += lam[c] * Gs[Ac];
                    for (int i = 0; i < R; i++) h[i] += lam[c] * H[Ac][i];
                }
                Gs[A] = g / den[A];
                for (int i = 0; i < R; i++) {
                    if (((A >> i) & 1) != 0) h[i] += lam[i] * (Gs[A] + Gs[A ^ (1 << i)]);
                }
                for (int i = 0; i < R; i++) H[A][i] = h[i] / den[A];
            }
            F = new double[nS];
            for (int s = sets.size() - 1; s >= 0; s--) {
                int B = sets.get(s);
                double f = 1.0;
                for (int c = 0; c < R; c++) {
                    if (((B >> c) & 1) != 0) continue;
                    int Bc = B | (1 << c);
                    if (indep[Bc]) f += lam[c] / muA[Bc] * F[Bc];
                }
                if (B > 0) f /= (1.0 - lamA[B] / muA[B]);
                F[B] = f;
            }
            Z = 0.0;
            for (int A = 0; A < nS; A++) Z += Gs[A];
            for (int A = 0; A < nS; A++) {
                for (int i = 0; i < R; i++) L[i] += H[A][i];
                piSet[A] = Gs[A] / Z;
            }
            for (int i = 0; i < R; i++) L[i] /= Z;
        } else {
            Gk = new double[nS][K + 1];
            double[][][] Hm = new double[nS][K + 1][R];
            Gk[0][0] = 1.0;
            for (int m = 1; m <= K; m++) {
                for (int s = 1; s < sets.size(); s++) {
                    int A = sets.get(s);
                    if (muA[A] <= 0) continue;
                    double g = lamA[A] * Gk[A][m - 1];
                    double[] h = new double[R];
                    for (int i = 0; i < R; i++) h[i] = lamA[A] * Hm[A][m - 1][i];
                    for (int c = 0; c < R; c++) {
                        if (((A >> c) & 1) == 0) continue;
                        int Ac = A ^ (1 << c);
                        g += lam[c] * Gk[Ac][m - 1];
                        for (int i = 0; i < R; i++) h[i] += lam[c] * Hm[Ac][m - 1][i];
                        h[c] += lam[c] * (Gk[A][m - 1] + Gk[Ac][m - 1]);
                    }
                    Gk[A][m] = g / muA[A];
                    for (int i = 0; i < R; i++) Hm[A][m][i] = h[i] / muA[A];
                }
            }
            for (int s = 1; s < sets.size(); s++) {
                int A = sets.get(s);
                if (muA[A] <= 0 && K >= Integer.bitCount(A)) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "A class with no compatible neighbour is never matched; remove it or give it a neighbour.");
                }
            }
            Z = 0.0;
            for (int A = 0; A < nS; A++) {
                for (int m = 0; m <= K; m++) {
                    Z += Gk[A][m];
                    piSet[A] += Gk[A][m];
                    for (int i = 0; i < R; i++) L[i] += Hm[A][m][i];
                }
            }
            for (int A = 0; A < nS; A++) piSet[A] /= Z;
            for (int i = 0; i < R; i++) L[i] /= Z;
            Fk = new double[nS][K + 1];
            for (int B = 0; B < nS; B++) Fk[B][0] = 1.0;
            for (int k = 1; k <= K; k++) {
                for (int s = sets.size() - 1; s >= 0; s--) {
                    int B = sets.get(s);
                    double f = 1.0;
                    if (B > 0) f += lamA[B] / muA[B] * Fk[B][k - 1];
                    for (int c = 0; c < R; c++) {
                        if (((B >> c) & 1) != 0) continue;
                        int Bc = B | (1 << c);
                        if (indep[Bc]) f += lam[c] / muA[Bc] * Fk[Bc][k - 1];
                    }
                    Fk[B][k] = f;
                }
            }
            for (int i = 0; i < R; i++) {
                for (int A : sets) {
                    if ((A & nbmask[i]) == 0) pblock[i] += Gk[A][K];
                }
                pblock[i] /= Z;
            }
        }

        double[] omega = new double[R];
        double[][] pmatch = new double[R][R];
        for (int i = 0; i < R; i++) {
            for (int A : sets) {
                if ((A & nbmask[i]) != 0) continue;
                if (infK) {
                    omega[i] += Gs[A];
                } else {
                    for (int m = 0; m <= K; m++) omega[i] += Gk[A][m];
                }
                for (int j = 0; j < R; j++) {
                    if (!G[i][j]) continue;
                    int Aj = A | (1 << j);
                    if (!indep[Aj]) continue;
                    if (infK) {
                        pmatch[i][j] += Gs[A] * lam[j] / muA[Aj] * F[Aj];
                    } else {
                        for (int m = 0; m < K; m++) {
                            pmatch[i][j] += Gk[A][m] * lam[j] / muA[Aj] * Fk[Aj][K - m - 1];
                        }
                    }
                }
            }
        }
        Matrix Qm = new Matrix(1, R);
        Matrix Wm = new Matrix(1, R);
        Matrix Xm = new Matrix(1, R);
        Matrix om = new Matrix(1, R);
        Matrix pb = new Matrix(1, R);
        Matrix pm = new Matrix(R, R);
        Matrix rm = new Matrix(R, R);
        for (int i = 0; i < R; i++) {
            omega[i] /= Z;
            for (int j = 0; j < R; j++) pmatch[i][j] /= Z;
        }
        double[] X = new double[R];
        for (int i = 0; i < R; i++) {
            for (int j = 0; j < R; j++) {
                double fij = lam[i] * pmatch[i][j];
                double fji = lam[j] * pmatch[j][i];
                rm.set(i, j, fij + fji);
                pm.set(i, j, pmatch[i][j]);
                X[i] += fij + fji;
            }
        }
        for (int i = 0; i < R; i++) {
            double acc = lam[i] * (1.0 - pblock[i]);
            Qm.set(0, i, L[i]);
            Wm.set(0, i, acc > 0 ? L[i] / acc : 0.0);
            Xm.set(0, i, X[i]);
            om.set(0, i, omega[i]);
            pb.set(0, i, pblock[i]);
        }
        Matrix ps = new Matrix(1, nS);
        for (int A = 0; A < nS; A++) ps.set(0, A, piSet[A]);
        res.Q = Qm;
        res.W = Wm;
        res.X = Xm;
        res.omega = om;
        res.pblock = pb;
        res.pmatch = pm;
        res.rmatch = rm;
        res.P0 = 1.0 / Z;
        res.Z = Z;
        res.piSet = ps;
        return res;
    }

    private static Matrix filled(int n, double v) {
        Matrix m = new Matrix(1, n);
        m.fill(v);
        return m;
    }
}

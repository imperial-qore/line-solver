/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

/**
 * Moments of order 1..nmax of the first passage time into the TARGET set B,
 * CONDITIONAL on entering B before the TABOO set C:
 *
 * <pre>
 *     E[T^k | B before C] = k! alpha (-S)^-(k+1) sB / Pr{B before C},
 * </pre>
 *
 * evaluated as (-S) y_k = k y_(k-1) from y_0 = pB, one solve per order, with S,
 * pB and the partition of {@link Ctmc_passage_taboo}.
 *
 * <p>With an empty taboo set and B entered surely, the moments equal those of
 * {@link Ctmc_passage_moments}. Indices are 0-based here and 1-based in the
 * MATLAB reference.
 */
public final class Ctmc_passage_taboo_moments {

    private Ctmc_passage_taboo_moments() {
    }

    /**
     * @param Q      generator, rows summing to zero
     * @param pi0    initial distribution over the state space, or null
     * @param target 0-based target state indices B, not empty
     * @param taboo  0-based taboo state indices C, or null/empty
     * @param nmax   highest moment order
     */
    public static PassageTabooMomentsResult ctmc_passage_taboo_moments(Matrix Q, Matrix pi0, int[] target,
                                                                       int[] taboo, int nmax) {
        if (nmax < 1) {
            nmax = 1;
        }
        CtmcPassageTaboo out = Ctmc_passage_taboo.ctmc_passage_taboo(Q, pi0, target, taboo, null);
        int n = Q.getNumRows();
        int[] keep = out.keep;
        int nK = keep.length;

        Matrix mall = new Matrix(n, nmax);
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < nmax; k++) {
                mall.set(i, k, Double.NaN);
            }
        }
        for (int i : out.target) {
            for (int k = 0; k < nmax; k++) {
                mall.set(i, k, 0.0);
            }
        }
        double[][] Y = new double[nK][nmax];
        if (nK > 0) {
            Matrix A = out.S.scale(-1.0);
            double[] y = new double[nK];
            for (int a = 0; a < nK; a++) {
                y[a] = out.pB.get(keep[a], 0);
            }
            for (int k = 1; k <= nmax; k++) {
                Matrix rhs = new Matrix(nK, 1);
                for (int a = 0; a < nK; a++) {
                    rhs.set(a, 0, k * y[a]);
                }
                Matrix sol = PassageSupport.solveReal(A, rhs, "ctmc_passage_taboo_moments");
                for (int a = 0; a < nK; a++) {
                    y[a] = sol.get(a, 0);
                    Y[a][k - 1] = y[a];
                }
            }
            for (int a = 0; a < nK; a++) {
                double p = out.pB.get(keep[a], 0);
                if (p > 0.0) {
                    for (int k = 0; k < nmax; k++) {
                        mall.set(keep[a], k, Y[a][k] / p);
                    }
                }
            }
        }

        double PB = out.atom;
        for (int a = 0; a < nK; a++) {
            PB += out.alpha.get(0, a) * out.pB.get(keep[a], 0);
        }
        double[] m = new double[nmax];
        for (int k = 0; k < nmax; k++) {
            if (PB <= 0.0) {
                m[k] = Double.NaN;
                continue;
            }
            double acc = 0.0;
            for (int a = 0; a < nK; a++) {
                acc += out.alpha.get(0, a) * Y[a][k];
            }
            m[k] = acc / PB;
        }
        return new PassageTabooMomentsResult(mall, m, out.pB);
    }
}

/**
 * Limit matrix J = lim_{t->inf} expm(Q t) of any finite CTMC
 *
 * Row i of J is the limiting distribution from state i, for chains with any number of
 * closed classes. J is the matrix of maximum out-forests of the transition digraph
 * (Agaev and Chebotarev 2000): stochastic, idempotent, Q J = J Q = 0. Built class by
 * class: each closed class C_k gets its stationary vector pi_k by GTH elimination, and
 * each transient state i gets J(i,C_k) = H(i,k) pi_k with H = (-Q_TT)^{-1} Q_{T,C} 1_k the
 * absorption probabilities. Only the off-diagonal entries of Q are read.
 *
 * Twin of MATLAB ctmc_cesaro.m. Reference: R. P. Agaev, P. Yu. Chebotarev, "The matrix of
 * maximum out forests of a digraph and its applications", Automation and Remote Control
 * 61(9):1424-1450, 2000.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.graph.DirectedGraph;
import jline.util.matrix.Matrix;

public final class Ctmc_cesaro {
    private Ctmc_cesaro() {}

    public static Matrix ctmc_cesaro(Matrix Q) {
        double[][] A = Ctmc_gth.offDiagonal(Q, "ctmc_cesaro");
        int n = A.length;
        Matrix J = new Matrix(n, n);
        if (n == 1) {
            J.set(0, 0, 1.0);
            return J;
        }
        DirectedGraph.SCCResult s = new DirectedGraph(Ctmc_gth.toMatrix(A)).stronglyconncomp();
        int K = 0;
        for (boolean b : s.recurrent) if (b) K++;
        int[] closed = new int[K];
        int kk = 0;
        for (int c = 0; c < s.recurrent.length; c++) if (s.recurrent[c]) closed[kk++] = c + 1;
        int nT = 0;
        for (int v = 0; v < n; v++) if (!s.recurrent[s.I[v] - 1]) nT++;
        int[] T = new int[nT];
        int t = 0;
        for (int v = 0; v < n; v++) if (!s.recurrent[s.I[v] - 1]) T[t++] = v;

        double[][] H = new double[nT][K];
        if (nT > 0) {
            double[][] M = new double[nT][nT];
            double[][] Rr = new double[nT][K];
            for (int a = 0; a < nT; a++) {
                double out = 0.0;
                for (int j = 0; j < n; j++) out += A[T[a]][j];
                for (int b = 0; b < nT; b++) M[a][b] = -A[T[a]][T[b]];
                M[a][a] += out;
                for (int j = 0; j < n; j++) {
                    int c = s.I[j];
                    if (!s.recurrent[c - 1]) continue;
                    for (int k = 0; k < K; k++) if (closed[k] == c) Rr[a][k] += A[T[a]][j];
                }
            }
            H = Ctmc_gth.solveDense(M, Rr);
            for (int a = 0; a < nT; a++) {
                double tot = 0.0;
                for (int k = 0; k < K; k++) {
                    if (H[a][k] < 0.0) H[a][k] = 0.0;
                    tot += H[a][k];
                }
                for (int k = 0; k < K; k++) H[a][k] /= tot;
            }
        }
        for (int k = 0; k < K; k++) {
            int[] Ck = Ctmc_gth.members(s.I, closed[k]);
            double[] pik = Ctmc_gth.gthIrreducible(Ctmc_gth.sub(A, Ck, Ck));
            if (pik == null) {
                throw new ArithmeticException("ctmc_cesaro: GTH elimination met a zero pivot on a closed class: "
                        + "the rates underflowed.");
            }
            for (int i : Ck)
                for (int j = 0; j < Ck.length; j++)
                    if (pik[j] != 0.0) J.set(i, Ck[j], pik[j]);
            for (int a = 0; a < nT; a++)
                for (int j = 0; j < Ck.length; j++) {
                    double v = H[a][k] * pik[j];
                    if (v != 0.0) J.set(T[a], Ck[j], v);
                }
        }
        return J;
    }
}

/**
 * Stochastically stable distribution of a perturbed CTMC (Wicks 2009)
 *
 * The off-diagonal rates behave as Q_eps(i,j) ~ C(i,j) eps^R(i,j) as eps -> 0+ (cost C > 0,
 * resistance R real, a zero rate being R = Inf or C = 0; diagonals ignored), and the result
 * is lim_{eps->0+} of the stationary vector of Q_eps, which must be irreducible for eps > 0.
 * Exact: no eps is ever substituted. Wicks' Algorithm 2 on (cost, resistance) pairs, written
 * for generators: shift R to minimum 0; if the zero-resistance graph G0 has one closed
 * class, return its stationary vector (GTH); else if G0 has a communicating class of two or
 * more states, drop its positive-resistance internal edges (Lemma 7.22) and censor all its
 * states but the first with the constant inverse N0 = (-Q0_ss)^{-1} (Theorem 7.31), then
 * recover the censored mass as P_k Q0_ks N0; else divide the rates out of the closed states
 * of G0 by eps^s, s their least resistance (Lemma 7.16), and keep the closed states of the
 * scaled chain's SSD. Resistances are compared with a relative tolerance of 1e-10.
 *
 * Twin of MATLAB ctmc_ssd.m. Reference: J. R. Wicks, "An algorithm to compute the
 * stochastically stable distribution of a perturbed Markov matrix", PhD thesis, Brown
 * University, 2009, Ch. 7. Wicks uses column-stochastic matrices; here rows are sources.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.graph.DirectedGraph;
import jline.util.matrix.Matrix;

public final class Ctmc_ssd {
    private Ctmc_ssd() {}

    private static final double INF = Double.POSITIVE_INFINITY;

    public static Matrix ctmc_ssd(Matrix Cm, Matrix Rm) {
        int n = Cm.getNumRows();
        if (Cm.getNumCols() != n || Rm.getNumRows() != n || Rm.getNumCols() != n) {
            throw new IllegalArgumentException("ctmc_ssd: C and R must be square matrices of the same size.");
        }
        double[][] C = new double[n][n];
        double[][] R = new double[n][n];
        double rmax = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double c = Cm.get(i, j);
                double r = Rm.get(i, j);
                if (Double.isNaN(c) || Double.isNaN(r) || c < 0.0 || Double.isInfinite(c)) {
                    throw new IllegalArgumentException("ctmc_ssd: costs must be finite and nonnegative, and "
                            + "neither C nor R may contain NaN.");
                }
                if (r == Double.NEGATIVE_INFINITY) {
                    throw new IllegalArgumentException("ctmc_ssd: a resistance of -Inf is not a valid perturbation order.");
                }
                if (i == j || c == 0.0 || Double.isInfinite(r)) {
                    C[i][j] = 0.0;
                    R[i][j] = INF;
                } else {
                    C[i][j] = c;
                    R[i][j] = r;
                    rmax = Math.max(rmax, Math.abs(r));
                }
            }
        }
        Matrix p = new Matrix(1, n);
        if (n == 1) {
            p.set(0, 0, 1.0);
            return p;
        }
        DirectedGraph.SCCResult s = new DirectedGraph(Ctmc_gth.toMatrix(finiteMask(R))).stronglyconncomp();
        int nrec = 0;
        for (boolean b : s.recurrent) if (b) nrec++;
        if (nrec != 1) {
            throw new IllegalArgumentException("ctmc_ssd: the perturbed chain has " + nrec + " closed classes "
                    + "for eps > 0, so it has no unique stationary distribution and no stochastically stable "
                    + "distribution.");
        }
        double tol = 1e-10 * Math.max(1.0, rmax);
        double[] x = recurse(C, R, tol, 4 * n + 8);
        for (int i = 0; i < n; i++) p.set(0, i, x[i]);
        return p;
    }

    private static double[][] finiteMask(double[][] R) {
        int n = R.length;
        double[][] M = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (!Double.isInfinite(R[i][j])) M[i][j] = 1.0;
        return M;
    }

    private static double[] recurse(double[][] C, double[][] R0, double tol, int depth) {
        int n = C.length;
        if (n == 1) return new double[]{1.0};
        if (depth <= 0) {
            throw new IllegalStateException("ctmc_ssd: the SSD recursion did not terminate; please report the input matrices.");
        }
        double[][] R = new double[n][];
        for (int i = 0; i < n; i++) R[i] = R0[i].clone();
        double rmin = INF;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (R[i][j] < rmin) rmin = R[i][j];
        boolean[][] Z = new boolean[n][n];
        double[][] Zm = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (Double.isInfinite(R[i][j])) continue;
                R[i][j] -= rmin;
                if (R[i][j] <= tol) {
                    R[i][j] = 0.0;
                    Z[i][j] = true;
                    Zm[i][j] = 1.0;
                }
            }
        }
        DirectedGraph.SCCResult s = new DirectedGraph(Ctmc_gth.toMatrix(Zm)).stronglyconncomp();
        int nrec = 0;
        int closed = -1;
        for (int c = 0; c < s.recurrent.length; c++) {
            if (s.recurrent[c]) {
                nrec++;
                closed = c + 1;
            }
        }
        if (nrec == 1) {
            int[] S = Ctmc_gth.members(s.I, closed);
            double[][] A = new double[S.length][S.length];
            for (int a = 0; a < S.length; a++)
                for (int b = 0; b < S.length; b++)
                    if (Z[S[a]][S[b]]) A[a][b] = C[S[a]][S[b]];
            double[] xs = Ctmc_gth.gthIrreducible(A);
            double[] p = new double[n];
            for (int a = 0; a < S.length; a++) p[S[a]] = xs[a];
            return p;
        }
        // Components are numbered by decreasing size, so component 1 is the largest.
        int[] S = Ctmc_gth.members(s.I, 1);
        if (S.length > 1) {
            double[][] Cw = new double[n][];
            for (int i = 0; i < n; i++) Cw[i] = C[i].clone();
            boolean[] inS = new boolean[n];
            for (int v : S) inS[v] = true;
            for (int a : S) {
                for (int b : S) {
                    if (a != b && !Z[a][b]) {
                        Cw[a][b] = 0.0;
                        R[a][b] = INF;
                    }
                }
            }
            int ns = S.length - 1;
            int[] sIdx = new int[ns];
            System.arraycopy(S, 1, sIdx, 0, ns);
            boolean[] inSs = new boolean[n];
            for (int v : sIdx) inSs[v] = true;
            int m = n - ns;
            int[] keep = new int[m];
            int kk = 0;
            for (int v = 0; v < n; v++) if (!inSs[v]) keep[kk++] = v;
            double[][] C0 = new double[n][n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    if (Z[i][j]) C0[i][j] = Cw[i][j];
            double[][] M = new double[ns][ns];
            for (int a = 0; a < ns; a++) {
                double out = 0.0;
                for (int j = 0; j < n; j++) out += C0[sIdx[a]][j];
                for (int b = 0; b < ns; b++) M[a][b] = -C0[sIdx[a]][sIdx[b]];
                M[a][a] += out;
            }
            double[][] I = new double[ns][ns];
            for (int a = 0; a < ns; a++) I[a][a] = 1.0;
            double[][] N0 = Ctmc_gth.solveDense(M, I);
            double[][] RN = new double[ns][ns];
            for (int a = 0; a < ns; a++) {
                for (int b = 0; b < ns; b++) {
                    if (N0[a][b] < 0.0) N0[a][b] = 0.0;
                    RN[a][b] = N0[a][b] > 0.0 ? 0.0 : INF;
                }
            }
            double[][][] ks = pmmMult(Ctmc_gth.sub(Cw, keep, sIdx), Ctmc_gth.sub(R, keep, sIdx), N0, RN, tol);
            double[][][] v = pmmMult(ks[0], ks[1], Ctmc_gth.sub(Cw, sIdx, keep), Ctmc_gth.sub(R, sIdx, keep), tol);
            double[][] Cr = Ctmc_gth.sub(Cw, keep, keep);
            double[][] Rr = Ctmc_gth.sub(R, keep, keep);
            pmmAddInPlace(Cr, Rr, v[0], v[1], tol);
            for (int a = 0; a < m; a++) {
                Cr[a][a] = 0.0;
                Rr[a][a] = INF;
            }
            double[] x = recurse(Cr, Rr, tol, depth - 1);
            double[] p = new double[n];
            for (int a = 0; a < m; a++) p[keep[a]] = x[a];
            // p_s = x * C0(keep,s) * N0
            double[] y = new double[ns];
            for (int b = 0; b < ns; b++) {
                double acc = 0.0;
                for (int a = 0; a < m; a++) acc += x[a] * C0[keep[a]][sIdx[b]];
                y[b] = acc;
            }
            for (int b = 0; b < ns; b++) {
                double acc = 0.0;
                for (int a = 0; a < ns; a++) acc += y[a] * N0[a][b];
                p[sIdx[b]] = acc;
            }
            normalize(p);
            return p;
        }
        // Every class of G0 is a single state and several are absorbing in G0.
        boolean[] closedMask = new boolean[n];
        double smin = INF;
        for (int v = 0; v < n; v++) {
            closedMask[v] = s.recurrent[s.I[v] - 1];
            if (closedMask[v]) for (int j = 0; j < n; j++) if (R[v][j] < smin) smin = R[v][j];
        }
        for (int v = 0; v < n; v++)
            if (closedMask[v])
                for (int j = 0; j < n; j++)
                    if (!Double.isInfinite(R[v][j])) R[v][j] -= smin;
        double[] x = recurse(C, R, tol, depth - 1);
        double tot = 0.0;
        for (int v = 0; v < n; v++) {
            if (!closedMask[v]) x[v] = 0.0;
            tot += x[v];
        }
        if (!(tot > 0.0)) {
            throw new IllegalStateException("ctmc_ssd: internal error, the scaled chain put no mass on the closed states.");
        }
        for (int v = 0; v < n; v++) x[v] /= tot;
        return x;
    }

    private static void normalize(double[] p) {
        double tot = 0.0;
        for (double v : p) tot += v;
        for (int i = 0; i < p.length; i++) p[i] /= tot;
    }

    /** (C,R) matrix product; returns {Cc, Rc}. Same loop order as the MATLAB pmm_mult. */
    private static double[][][] pmmMult(double[][] C1, double[][] R1, double[][] C2, double[][] R2, double tol) {
        int a = C1.length;
        int b = C2.length;
        int c = b == 0 ? 0 : C2[0].length;
        double[][] Rc = new double[a][c];
        double[][] Cc = new double[a][c];
        for (int i = 0; i < a; i++) java.util.Arrays.fill(Rc[i], INF);
        for (int t = 0; t < b; t++) {
            for (int i = 0; i < a; i++) {
                if (Double.isInfinite(R1[i][t]) || C1[i][t] <= 0.0) continue;
                for (int j = 0; j < c; j++) {
                    double rc = R1[i][t] + R2[t][j];
                    double cc = C1[i][t] * C2[t][j];
                    if (Double.isInfinite(rc) || !(cc > 0.0)) continue;
                    if (rc < Rc[i][j] - tol) {
                        Rc[i][j] = rc;
                        Cc[i][j] = cc;
                    } else if (Math.abs(rc - Rc[i][j]) <= tol) {
                        Cc[i][j] += cc;
                    }
                }
            }
        }
        return new double[][][]{Cc, Rc};
    }

    private static void pmmAddInPlace(double[][] C1, double[][] R1, double[][] C2, double[][] R2, double tol) {
        for (int i = 0; i < C1.length; i++) {
            for (int j = 0; j < C1[i].length; j++) {
                if (Double.isInfinite(R2[i][j])) continue;
                if (R2[i][j] < R1[i][j] - tol) {
                    R1[i][j] = R2[i][j];
                    C1[i][j] = C2[i][j];
                } else if (Math.abs(R2[i][j] - R1[i][j]) <= tol) {
                    C1[i][j] += C2[i][j];
                }
            }
        }
    }
}

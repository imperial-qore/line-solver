/**
 * @file M/M/1 Discriminatory Processor Sharing (DPS) queueing system analysis
 *
 * Numerically exact multiclass M/M/1-DPS solver via a truncated CTMC. Port of
 * MATLAB qsys_mm1_dps.m (truncation level doubled until the per-class mean
 * counts are stable to tol, default 1e-10, up to maxCutoff, default 2048).
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import jline.util.matrix.Matrix;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
public final class Qsys_mm1_dps {
    private Qsys_mm1_dps() {}

    /**
     * Solves the M/M/1-DPS queue exactly on a truncated state space, with the
     * MATLAB defaults tol=1e-10 and maxCutoff=2048.
     *
     * The chain lives on the per-class population vector (n_1..n_K) with
     * arrival rates lambda_k and class-k completion rate
     * mu_k * n_k * w_k / sum_j n_j * w_j. The truncation level starts from the
     * geometric tail bound and doubles until the per-class mean counts are
     * stable, so conservation of the M/M/1 total holds for equal service rates
     * by construction.
     *
     * @param lambda per-class Poisson arrival rates (1,K)
     * @param mu     per-class exponential service rates (1,K)
     * @param w      per-class DPS weights (1,K), positive
     * @return per-class mean response times (1,K) via Little's law
     */
    public static Matrix qsys_mm1_dps(Matrix lambda, Matrix mu, Matrix w) {
        return (Matrix) qsys_mm1_dps(lambda, mu, w, 1e-10, 2048).get("T");
    }

    /**
     * Solves the M/M/1-DPS queue exactly on a truncated state space.
     *
     * Port of MATLAB qsys_mm1_dps: the truncation level starts at
     * max(16, ceil(log(tol)/log(rho))) (capped at maxCutoff) and is doubled,
     * up to maxCutoff, until the per-class mean counts change by less than
     * tol. Each truncated chain is solved directly (sparse linear system).
     *
     * @param lambda    per-class Poisson arrival rates (1,K)
     * @param mu        per-class exponential service rates (1,K)
     * @param w         per-class DPS weights (1,K), positive
     * @param tol       convergence tolerance on the mean counts (default 1e-10 if NaN or &lt;=0)
     * @param maxCutoff hard bound on the truncation level (default 2048 if &lt;=0)
     * @return HashMap containing T (Matrix 1xK, per-class mean response times via
     *         Little's law) and rho (Double, total utilization sum_k lambda(k)/mu(k))
     */
    public static HashMap<String, Object> qsys_mm1_dps(Matrix lambda, Matrix mu, Matrix w,
                                                       double tol, int maxCutoff) {
        if (Double.isNaN(tol) || tol <= 0) {
            tol = 1e-10;
        }
        if (maxCutoff <= 0) {
            maxCutoff = 2048;
        }
        int K = lambda.getNumElements();
        double rho = 0.0;
        for (int k = 0; k < K; k++) {
            if (lambda.get(k) <= 0 || mu.get(k) <= 0 || w.get(k) <= 0) {
                throw new IllegalArgumentException("qsys_mm1_dps: lambda, mu, w must all be positive");
            }
            rho += lambda.get(k) / mu.get(k);
        }
        if (rho >= 1.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "qsys_mm1_dps: System is unstable: utilization rho >= 1");
        }

        int N = (int) Math.max(16, Math.ceil(Math.log(tol) / Math.log(rho)));
        N = Math.min(N, maxCutoff);
        double[] enPrev = solveTruncated(lambda, mu, w, K, N);
        while (N < maxCutoff) {
            int N2 = Math.min(2 * N, maxCutoff);
            double[] en = solveTruncated(lambda, mu, w, K, N2);
            double maxDiff = 0.0;
            for (int k = 0; k < K; k++) {
                maxDiff = Math.max(maxDiff, Math.abs(en[k] - enPrev[k]));
            }
            if (maxDiff < tol) {
                enPrev = en;
                break;
            }
            enPrev = en;
            N = N2;
            if (N2 == maxCutoff) {
                break;
            }
        }
        Matrix T = new Matrix(1, K);
        for (int k = 0; k < K; k++) {
            T.set(0, k, enPrev[k] / lambda.get(k));
        }
        HashMap<String, Object> result = new HashMap<String, Object>();
        result.put("T", T);
        result.put("rho", rho);
        return result;
    }

    /**
     * Stationary mean counts of the chain truncated at total population N.
     *
     * The linear system is the one MATLAB's solveTrunc hands to backslash
     * (pi Q = 0, pi e = 1), solved here by exact block elimination over the
     * population LEVELS instead of a generic sparse LU. A transition changes
     * the total population by exactly one, so Q is block tridiagonal in the
     * levels with a DIAGONAL centre block D_n, and with pi_{n+1} = pi_n R_n
     *
     *   R_{N-1} = A0_{N-1} (-D_N)^{-1}
     *   R_{n-1} = A0_{n-1} (-(D_n + R_n A2_{n+1}))^{-1},   0 &lt; n &lt; N
     *
     * where A0_n carries the arrivals out of level n and A2_n the departures.
     * EJML's sparse LU has no fill-reducing ordering and filled in until the
     * heap was gone at N = 184 (2026-11-10); this costs sum_n L_n^3 flops with
     * L_n the level size, and each pivot block is a nonsingular M-matrix.
     */
    private static double[] solveTruncated(Matrix lambda, Matrix mu, Matrix w, int K, int N) {
        // states by level, each level in a fixed enumeration order
        List<List<int[]>> levels = new ArrayList<List<int[]>>(N + 1);
        List<Map<Long, Integer>> index = new ArrayList<Map<Long, Integer>>(N + 1);
        for (int n = 0; n <= N; n++) {
            List<int[]> states = new ArrayList<int[]>();
            enumerateLevel(new int[K], 0, n, states);
            Map<Long, Integer> idx = new HashMap<Long, Integer>(2 * states.size());
            for (int i = 0; i < states.size(); i++) {
                idx.put(key(states.get(i), N), Integer.valueOf(i));
            }
            levels.add(states);
            index.add(idx);
        }
        // up[n][i][k]: index in level n+1 after a class-k arrival (n < N)
        // dn[n][i][k]: index in level n-1 after a class-k departure, -1 if none
        // dr[n][i][k]: that departure's rate (DPS capacity split)
        // dg[n][i]:    total outflow rate of the state, i.e. -D_n(i,i)
        int[][][] up = new int[N + 1][][];
        int[][][] dn = new int[N + 1][][];
        double[][][] dr = new double[N + 1][][];
        double[][] dg = new double[N + 1][];
        for (int n = 0; n <= N; n++) {
            List<int[]> states = levels.get(n);
            int L = states.size();
            up[n] = new int[L][K];
            dn[n] = new int[L][K];
            dr[n] = new double[L][K];
            dg[n] = new double[L];
            for (int i = 0; i < L; i++) {
                int[] st = states.get(i);
                double den = 0.0;
                for (int k = 0; k < K; k++) {
                    den += st[k] * w.get(k);
                }
                for (int k = 0; k < K; k++) {
                    if (n < N) {
                        st[k]++;
                        up[n][i][k] = index.get(n + 1).get(key(st, N)).intValue();
                        st[k]--;
                        dg[n][i] += lambda.get(k);
                    }
                    if (st[k] > 0) {
                        double r = mu.get(k) * st[k] * w.get(k) / den;
                        st[k]--;
                        dn[n][i][k] = index.get(n - 1).get(key(st, N)).intValue();
                        st[k]++;
                        dr[n][i][k] = r;
                        dg[n][i] += r;
                    } else {
                        dn[n][i][k] = -1;
                    }
                }
            }
        }
        // Backward sweep. R_n is L_n x L_{n+1} and only the latest one is kept:
        // the forward pass pi_{n+1} = pi_n R_n is folded into the same sweep by
        // carrying, for each linear functional f wanted of pi (the total mass
        // and the K class counts), the vector m_n = f_n + R_n m_{n+1}, so that
        // the answer is m_0 at the single state of level 0. Keeping every R_n
        // instead costs sum_n L_n L_{n+1} doubles, 1.9 GB at K = 2, N = 898.
        double[][] m = new double[K + 1][];
        for (int f = 0; f <= K; f++) {
            m[f] = levelFunctional(levels.get(N), f);
        }
        double[][] Rnext = null;
        for (int n = N - 1; n >= 0; n--) {
            int Ln = levels.get(n).size();
            int L1 = levels.get(n + 1).size();
            // U = -(D_{n+1} + R_{n+1} A2_{n+2})
            double[][] U = new double[L1][L1];
            for (int i = 0; i < L1; i++) {
                U[i][i] = dg[n + 1][i];
            }
            if (n + 1 < N) {
                double[][] Rn1 = Rnext;
                int L2 = levels.get(n + 2).size();
                for (int i = 0; i < L1; i++) {
                    double[] Ri = Rn1[i];
                    double[] Ui = U[i];
                    for (int c = 0; c < L2; c++) {
                        double v = Ri[c];
                        if (v == 0.0) continue;
                        for (int k = 0; k < K; k++) {
                            int j = dn[n + 2][c][k];
                            if (j >= 0) {
                                Ui[j] -= v * dr[n + 2][c][k];
                            }
                        }
                    }
                }
            }
            double[][] Uinv = invert(U);
            // R_n = A0_n U^{-1}: A0_n has one entry lambda_k per class in each row
            double[][] Rn = new double[Ln][L1];
            for (int i = 0; i < Ln; i++) {
                double[] Rni = Rn[i];
                for (int k = 0; k < K; k++) {
                    double lk = lambda.get(k);
                    double[] row = Uinv[up[n][i][k]];
                    for (int j = 0; j < L1; j++) {
                        Rni[j] += lk * row[j];
                    }
                }
            }
            for (int f = 0; f <= K; f++) {
                double[] mf = levelFunctional(levels.get(n), f);
                double[] mnext = m[f];
                for (int i = 0; i < Ln; i++) {
                    double[] Rni = Rn[i];
                    double acc = 0.0;
                    for (int j = 0; j < L1; j++) {
                        acc += Rni[j] * mnext[j];
                    }
                    mf[i] += acc;
                }
                m[f] = mf;
            }
            Rnext = Rn;
        }
        // level 0 is the single empty state, with pi_0 = 1 before normalization
        double[] en = new double[K];
        for (int k = 0; k < K; k++) {
            en[k] = m[k + 1][0] / m[0][0];
        }
        return en;
    }

    /** Values on one level of functional f: 1 for f = 0, the class-(f-1) count otherwise. */
    private static double[] levelFunctional(List<int[]> states, int f) {
        double[] v = new double[states.size()];
        for (int i = 0; i < v.length; i++) {
            v[i] = f == 0 ? 1.0 : states.get(i)[f - 1];
        }
        return v;
    }

    /** Dense inverse by Gauss-Jordan elimination with partial pivoting; A is overwritten. */
    private static double[][] invert(double[][] A) {
        int n = A.length;
        double[][] B = new double[n][n];
        for (int i = 0; i < n; i++) {
            B[i][i] = 1.0;
        }
        for (int c = 0; c < n; c++) {
            int piv = c;
            double best = Math.abs(A[c][c]);
            for (int r = c + 1; r < n; r++) {
                double v = Math.abs(A[r][c]);
                if (v > best) {
                    best = v;
                    piv = r;
                }
            }
            if (best == 0.0) {
                throw new LineNumericalException(ErrorId.numerical("Singular"),
                        "qsys_mm1_dps: singular level block in the truncated chain");
            }
            if (piv != c) {
                double[] t = A[piv]; A[piv] = A[c]; A[c] = t;
                t = B[piv]; B[piv] = B[c]; B[c] = t;
            }
            double[] Ac = A[c];
            double[] Bc = B[c];
            double d = Ac[c];
            for (int j = 0; j < n; j++) {
                Ac[j] /= d;
                Bc[j] /= d;
            }
            for (int r = 0; r < n; r++) {
                if (r == c) continue;
                double f = A[r][c];
                if (f == 0.0) continue;
                double[] Ar = A[r];
                double[] Br = B[r];
                for (int j = 0; j < n; j++) {
                    Ar[j] -= f * Ac[j];
                    Br[j] -= f * Bc[j];
                }
            }
        }
        return B;
    }

    /** All states with total population exactly `remaining`, appended to out. */
    private static void enumerateLevel(int[] cur, int pos, int remaining, List<int[]> out) {
        if (pos == cur.length - 1) {
            int[] st = cur.clone();
            st[pos] = remaining;
            out.add(st);
            return;
        }
        for (int v = 0; v <= remaining; v++) {
            cur[pos] = v;
            enumerateLevel(cur, pos + 1, remaining - v, out);
        }
        cur[pos] = 0;
    }

    private static long key(int[] s, int N) {
        long k = 0;
        for (int i = 0; i < s.length; i++) {
            k = k * (N + 1) + s[i];
        }
        return k;
    }
}

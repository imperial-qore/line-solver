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

import org.ejml.data.DMatrixSparseCSC;
import org.ejml.data.DMatrixSparseTriplet;
import org.ejml.ops.DConvertMatrixStruct;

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
     * Enumerates the states with total population &lt;= N, builds the sparse
     * linear system A = Q'; A(1,:) = 1; b = e_1 and solves pi = A \\ b, as the
     * MATLAB solveTrunc does.
     */
    private static double[] solveTruncated(Matrix lambda, Matrix mu, Matrix w, int K, int N) {
        // enumerate states with total population <= N
        List<int[]> states = new ArrayList<int[]>();
        enumerate(new int[K], 0, N, states);
        int n = states.size();
        Map<Long, Integer> index = new HashMap<Long, Integer>(2 * n);
        for (int i = 0; i < n; i++) {
            index.put(key(states.get(i), N), Integer.valueOf(i));
        }
        // A = Q' with the first row replaced by ones (normalization), b = e_1
        final int normRow = 0;
        DMatrixSparseTriplet triplet = new DMatrixSparseTriplet(n, n, (2 * K + 2) * n);
        double[] diag = new double[n];
        for (int i = 0; i < n; i++) {
            int[] s = states.get(i);
            int tot = 0;
            double den = 0.0;
            for (int k = 0; k < K; k++) {
                tot += s[k];
                den += s[k] * w.get(k);
            }
            if (tot < N) {
                // arrivals in class k (blocked at the truncation level)
                for (int k = 0; k < K; k++) {
                    s[k]++;
                    int j = index.get(key(s, N)).intValue();
                    s[k]--;
                    double r = lambda.get(k);
                    diag[i] -= r;
                    if (j != normRow) {
                        triplet.addItem(j, i, r); // A(j,i) = Q(i,j)
                    }
                }
            }
            if (tot > 0) {
                // departures in class k (DPS capacity split)
                for (int k = 0; k < K; k++) {
                    if (s[k] > 0) {
                        double r = mu.get(k) * s[k] * w.get(k) / den;
                        s[k]--;
                        int j = index.get(key(s, N)).intValue();
                        s[k]++;
                        diag[i] -= r;
                        if (j != normRow) {
                            triplet.addItem(j, i, r); // A(j,i) = Q(i,j)
                        }
                    }
                }
            }
        }
        for (int i = 0; i < n; i++) {
            if (i != normRow && diag[i] != 0.0) {
                triplet.addItem(i, i, diag[i]);
            }
            triplet.addItem(normRow, i, 1.0); // A(1,:) = 1
        }
        Matrix A = new Matrix(DConvertMatrixStruct.convert(triplet, (DMatrixSparseCSC) null));
        Matrix b = new Matrix(n, 1);
        b.set(normRow, 0, 1.0);
        // pi = A \ b: a direct sparse solve at every truncation level, as MATLAB's
        // backslash (a Krylov solve is only accurate to ~1e-8 here, which would keep
        // the doubling loop from ever meeting the tol=1e-10 stability test)
        Matrix pi = new Matrix(n, 1);
        Matrix.solve(A, b, pi);
        double[] en = new double[K];
        for (int i = 0; i < n; i++) {
            int[] s = states.get(i);
            for (int k = 0; k < K; k++) {
                en[k] += pi.get(i) * s[k];
            }
        }
        return en;
    }

    private static void enumerate(int[] cur, int pos, int remaining, List<int[]> out) {
        if (pos == cur.length - 1) {
            for (int v = 0; v <= remaining; v++) {
                int[] s = cur.clone();
                s[pos] = v;
                out.add(s);
            }
            return;
        }
        for (int v = 0; v <= remaining; v++) {
            cur[pos] = v;
            enumerate(cur, pos + 1, remaining - v, out);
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

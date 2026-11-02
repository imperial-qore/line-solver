/**
 * @file Retrieval_fpi.java
 * @brief Fixed-point (FPI) approximation of delayed-hit cache metrics.
 *
 * Port of matlab/src/api/retrieval/retrieval_fpi.m (paper eqs. theta_FPI, xi_FPI, pi_FPI, pi_0_FPI, phi_FPI).
 *
 * Start (paper): phi^[0] = 0 and pi^[0] from the cache WITHOUT delayed hits, i.e. the
 * {@link Cache_xi_fp} fixed point on gamma, so that sum_i pi_{ij} = m_j; pi_{i0}^[0] = 1 - sum_j pi_{ij}^[0].
 *
 * Iteration t -> t+1:
 *   F_{s,i}    = 1 + sum_{k!=i} phi_{s,k}                                   s = 1..r (PS stations)
 *   D_i        = 1 + lambda_i*eta_{0,i} + sum_s lambda_i*eta_{s,i}*F_{s,i}
 *   theta_{ij} = gamma_{ij}/D_i
 *   xi         : solved jointly from m_j = sum_i theta_{ij} xi_j / (1 + sum_l theta_{il} xi_l),
 *                the no-delay cache fixed point with gamma := theta ({@link Cache_xi_fp})
 *   A_i        = 1/(1 + sum_l theta_{il} xi_l)
 *   pi_{ij}    = theta_{ij} xi_j A_i
 *   pi_{i0}    = A_i/D_i
 *   phi_{0i}   = A_i lambda_i eta_{0,i}/D_i;  phi_{si} = A_i lambda_i eta_{s,i} F_{s,i}/D_i
 *
 * Every iterate is feasible (sum_i pi_{ij} = m_j). Iteration stops when the maximum relative change of
 * pi0, pij and phi falls below tol. With r = 0 (no PS station) D does not depend on phi, so one pass is
 * the fixed point and the loop stops after it.
 *
 * @since LINE 3.0
 */
package jline.api.retrieval;

import jline.api.cache.Cache_xi_fp;
import jline.io.InputOutput;
import jline.io.Ret;
import jline.util.matrix.Matrix;

public final class Retrieval_fpi {
    private Retrieval_fpi() {}

    /** Result: pmiss (1 x n), phit (h x n), pdh ((r+1) x n). */
    public static final class Result {
        public final double[] pmiss;
        public final double[][] phit;
        public final double[][] pdh;
        Result(double[] pmiss, double[][] phit, double[][] pdh) {
            this.pmiss = pmiss; this.phit = phit; this.pdh = pdh;
        }
    }

    public static Result retrieval_fpi(double[] m, double[] lambda, double[][] eta, double[][] gamma) {
        return retrieval_fpi(m, lambda, eta, gamma, 1000, 1e-6);
    }

    public static Result retrieval_fpi(double[] m, double[] lambda, double[][] eta, double[][] gamma,
                                       int maxIter, double tol) {
        int n = lambda.length;
        int h = m.length;
        int r = eta[0].length - 1;

        double[] eta0 = new double[n];
        double[][] etaPS = new double[n][r];
        for (int i = 0; i < n; i++) {
            eta0[i] = eta[i][0];
            for (int s = 0; s < r; s++) etaPS[i][s] = eta[i][s + 1];
        }

        // Start: phi^[0] = 0, pi^[0] from the cache without delayed hits (sum_i pi_ij = m_j)
        Matrix mRow = new Matrix(1, h);
        for (int j = 0; j < h; j++) mRow.set(0, j, m[j]);
        Ret.cacheXiFp c0 = Cache_xi_fp.cache_xi_fp(toMatrix(gamma, n, h), mRow, null);
        double[][] phi = new double[r + 1][n];
        double[][] pij = new double[h][n];
        double[] pi0 = new double[n];
        for (int i = 0; i < n; i++) {
            double sp = 0;
            for (int j = 0; j < h; j++) { pij[j][i] = c0.pij.get(i, j); sp += pij[j][i]; }
            pi0[i] = 1 - sp;
        }

        for (int t = 0; t < maxIter; t++) {
            // F(s,i) = 1 + sum_{k!=i} phi_{s,k}
            double[][] F = new double[r][n];
            for (int s = 0; s < r; s++) {
                double sumPhis = 0;
                for (int i = 0; i < n; i++) sumPhis += phi[s + 1][i];
                for (int i = 0; i < n; i++) F[s][i] = 1 + (sumPhis - phi[s + 1][i]);
            }
            // D_i
            double[] D = new double[n];
            for (int i = 0; i < n; i++) {
                D[i] = 1 + lambda[i] * eta0[i];
                for (int s = 0; s < r; s++) D[i] += lambda[i] * etaPS[i][s] * F[s][i];
            }
            // theta_{ij} = gamma_{ij}/D_i
            double[][] theta = new double[n][h];
            for (int i = 0; i < n; i++) for (int j = 0; j < h; j++) theta[i][j] = gamma[i][j] / D[i];
            // xi: joint solve of m_j = sum_i theta_ij xi_j / (1 + sum_l theta_il xi_l)
            Matrix xiM = Cache_xi_fp.cache_xi_fp(toMatrix(theta, n, h), mRow, null).xi;
            double[] xi = new double[h];
            for (int j = 0; j < h; j++) xi[j] = xiM.get(j);
            // A_i = 1/(1 + sum_l theta_il xi_l); pij = theta_ij xi_j A_i; pi_i0 = A_i/D_i; phi = A_i lambda_i eta F/D_i
            double[][] pijNew = new double[h][n];
            double[] pi0New = new double[n];
            double[][] phiNew = new double[r + 1][n];
            for (int i = 0; i < n; i++) {
                double denom = 1;
                for (int l = 0; l < h; l++) denom += theta[i][l] * xi[l];
                double Ai = 1.0 / denom;
                for (int j = 0; j < h; j++) pijNew[j][i] = theta[i][j] * xi[j] * Ai;
                pi0New[i] = Ai / D[i];
                phiNew[0][i] = Ai * lambda[i] * eta0[i] / D[i];
                for (int s = 0; s < r; s++) phiNew[s + 1][i] = Ai * lambda[i] * etaPS[i][s] * F[s][i] / D[i];
            }
            double delta = Math.max(reldiff1(pi0New, pi0), Math.max(reldiff2(pijNew, pij), reldiff2(phiNew, phi)));
            pij = pijNew; pi0 = pi0New; phi = phiNew;
            if (!Double.isFinite(delta)) {
                InputOutput.line_warning("retrieval_fpi", "FPI diverged (non-finite iterate) at iteration %d.", t + 1);
                break;
            }
            if (delta < tol || r == 0) break; // r == 0: D does not depend on phi, so one pass is the fixed point
            if (t == maxIter - 1) {
                InputOutput.line_warning("retrieval_fpi",
                        "FPI did not converge within %d iterations (last rel. change %.2e).", maxIter, delta);
            }
        }
        return new Result(pi0, pij, phi);
    }

    private static Matrix toMatrix(double[][] a, int rows, int cols) {
        Matrix M = new Matrix(rows, cols);
        for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) M.set(i, j, a[i][j]);
        return M;
    }

    private static double reldiff1(double[] a, double[] b) {
        double denom = 0, num = 0;
        for (int i = 0; i < a.length; i++) { denom = Math.max(denom, Math.abs(b[i])); num = Math.max(num, Math.abs(a[i] - b[i])); }
        if (denom == 0) denom = 1;
        return num / denom;
    }

    private static double reldiff2(double[][] a, double[][] b) {
        double denom = 0, num = 0;
        for (int i = 0; i < a.length; i++)
            for (int j = 0; j < a[i].length; j++) { denom = Math.max(denom, Math.abs(b[i][j])); num = Math.max(num, Math.abs(a[i][j] - b[i][j])); }
        if (denom == 0) denom = 1;
        return num / denom;
    }
}

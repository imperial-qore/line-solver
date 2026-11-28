/**
 * Shared loop of the classical stationary CTMC iterations
 *
 * Kernel of {@link Ctmc_power}, {@link Ctmc_jacobi}, {@link Ctmc_gaussseidel} and
 * {@link Ctmc_sor} (Stewart 1994, ch. 3; Haverkort 1998, sec. 15.1.3), the twin of the
 * MATLAB private stationary_sweep_iterate.m. For k = 0..maxiter it forms r = x*Q,
 * stops with flag 0 when relres = |r|_1/max|q_ii| is at most tol, stops with flag 1 at
 * k == maxiter, and otherwise applies one sweep and renormalises x to sum 1, so iter is
 * the number of sweeps that produced the returned vector. A sweep whose sum is zero or
 * non-finite stops with flag 4 and the last good iterate; a zero diagonal entry stops
 * Jacobi, Gauss-Seidel and SOR with flag 2.
 *
 * Sweeps, with Q' = D + L + U: power x += x*Q/q with q = 1.1*max|q_ii|; Jacobi
 * x_j = -sum_{i!=j} x_i q_ij / q_jj from the old x; Gauss-Seidel and SOR the same
 * update in increasing j, in place, relaxed by omega. Adaptive SOR (omega <= 0) follows
 * Carre (1961) and Young (1971): start at 1, every 10 sweeps estimate the SOR radius
 * lambda as the ratio of successive iterate differences, recover the Jacobi radius
 * mu^2 = (lambda+omega-1)^2/(lambda*omega^2) and raise omega to 2/(1+sqrt(1-mu^2)),
 * capped at 1.95; a hundredfold residual growth after a change resets omega to 1 for
 * good.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import org.ejml.data.DMatrixSparseCSC;

import jline.util.matrix.Matrix;

final class StationarySweep {
    private StationarySweep() {}

    static final int KIND_POWER = 0;
    static final int KIND_JACOBI = 1;
    static final int KIND_GAUSSSEIDEL = 2;
    static final int KIND_SOR = 3;

    static final double DEFAULT_TOL = 1e-12;
    static final int DEFAULT_MAXITER = 10000;

    private static final int ADAPT_EVERY = 10;
    private static final double OMEGA_CAP = 1.95;
    private static final double DIVERGE_FACTOR = 100.0;

    /** Raw outcome; the public wrappers copy it into their own result type. */
    static final class Outcome {
        Matrix p;
        int flag;
        double relres;
        int iter;
        double omega = Double.NaN;
    }

    static Outcome run(int kind, Matrix Q, double tol, int maxiter, double omega, Matrix p0) {
        int n = Q.getNumRows();
        if (Q.getNumCols() != n) {
            throw new IllegalArgumentException("Q must be a square infinitesimal generator");
        }
        if (tol <= 0) tol = DEFAULT_TOL;
        if (maxiter <= 0) maxiter = DEFAULT_MAXITER;
        DMatrixSparseCSC csc = Q.toDMatrixSparseCSC();
        int[] colIdx = csc.col_idx;
        int[] rows = csc.nz_rows;
        double[] vals = csc.nz_values;

        double[] x = new double[n];
        if (p0 == null || p0.getNumElements() == 0) {
            for (int i = 0; i < n; i++) x[i] = 1.0 / n;
        } else {
            double s = 0;
            for (int i = 0; i < n; i++) { x[i] = p0.get(i); s += x[i]; }
            for (int i = 0; i < n; i++) x[i] /= s;
        }
        boolean adaptive = kind == KIND_SOR && !(omega > 0);
        if (kind == KIND_SOR) {
            if (adaptive) {
                omega = 1.0;
            } else if (!(omega > 0 && omega < 2)) {
                throw new IllegalArgumentException("SOR relaxation factor omega must lie in (0,2), got " + omega);
            }
        } else if (kind == KIND_GAUSSSEIDEL) {
            omega = 1.0;
        } else {
            omega = Double.NaN;
        }

        double[] d = new double[n];
        for (int j = 0; j < n; j++) {
            for (int k = colIdx[j]; k < colIdx[j + 1]; k++) {
                if (rows[k] == j) d[j] += vals[k];
            }
        }
        double qmax = 0;
        boolean zeroDiag = false;
        for (int j = 0; j < n; j++) {
            qmax = Math.max(qmax, Math.abs(d[j]));
            if (d[j] == 0) zeroDiag = true;
        }
        Outcome out = new Outcome();
        out.omega = omega;
        out.iter = 0;
        if (qmax == 0) {
            out.p = row(x); out.flag = 0; out.relres = 0;
            return out;
        }
        double[] r = new double[n];
        if (kind != KIND_POWER && zeroDiag) {
            out.p = row(x); out.flag = 2; out.relres = residual(x, colIdx, rows, vals, r) / qmax;
            return out;
        }
        double q = 1.1 * qmax;
        boolean frozen = false;
        double dPrev = Double.NaN, dCur = Double.NaN;
        double relresRef = Double.NaN;
        double[] xn = new double[n];
        int iter = 0;
        for (int k = 0; k <= maxiter; k++) {
            double relres = residual(x, colIdx, rows, vals, r) / qmax;
            if (Double.isNaN(relresRef)) relresRef = relres;
            out.relres = relres;
            if (relres <= tol) {
                out.p = row(x); out.flag = 0; out.iter = iter; out.omega = omega;
                return out;
            }
            if (k == maxiter) break;
            if (adaptive && !frozen && relres > DIVERGE_FACTOR * relresRef) {
                omega = 1.0; frozen = true;
            }
            if (kind == KIND_POWER) {
                for (int j = 0; j < n; j++) xn[j] = x[j] + r[j] / q;
            } else if (kind == KIND_JACOBI) {
                for (int j = 0; j < n; j++) {
                    double s = 0;
                    for (int kk = colIdx[j]; kk < colIdx[j + 1]; kk++) {
                        if (rows[kk] != j) s += x[rows[kk]] * vals[kk];
                    }
                    xn[j] = -s / d[j];
                }
            } else {
                System.arraycopy(x, 0, xn, 0, n);
                for (int j = 0; j < n; j++) {
                    double s = 0;
                    for (int kk = colIdx[j]; kk < colIdx[j + 1]; kk++) {
                        if (rows[kk] != j) s += xn[rows[kk]] * vals[kk];
                    }
                    xn[j] = (1 - omega) * x[j] + omega * (-s / d[j]);
                }
            }
            double s = 0;
            boolean finite = true;
            for (int j = 0; j < n; j++) {
                if (!isFinite(xn[j])) finite = false;
                s += xn[j];
            }
            if (!finite || !isFinite(s) || s == 0) {
                out.p = row(x); out.flag = 4; out.iter = iter; out.omega = omega;
                return out;
            }
            double diff = 0;
            for (int j = 0; j < n; j++) {
                double v = xn[j] / s;
                diff += Math.abs(v - x[j]);
                x[j] = v;
            }
            dPrev = dCur;
            dCur = diff;
            iter = k + 1;
            if (adaptive && !frozen && iter % ADAPT_EVERY == 0 && dPrev > 0) {
                double lambda = dCur / dPrev;
                if (lambda > 0 && lambda < 1) {
                    double mu2 = (lambda + omega - 1) * (lambda + omega - 1) / (lambda * omega * omega);
                    if (mu2 >= 0 && mu2 < 1) {
                        double omegaNew = Math.min(2.0 / (1.0 + Math.sqrt(1.0 - mu2)), OMEGA_CAP);
                        if (omegaNew > omega) {
                            omega = omegaNew;
                            relresRef = residual(x, colIdx, rows, vals, r) / qmax;
                        }
                    }
                }
            }
        }
        out.p = row(x); out.flag = 1; out.iter = iter; out.omega = omega;
        return out;
    }

    private static boolean isFinite(double v) {
        return !Double.isNaN(v) && !Double.isInfinite(v);
    }

    /** |x*Q|_1, leaving x*Q in r. */
    private static double residual(double[] x, int[] colIdx, int[] rows, double[] vals, double[] r) {
        double nrm = 0;
        for (int j = 0; j < r.length; j++) {
            double s = 0;
            for (int k = colIdx[j]; k < colIdx[j + 1]; k++) s += x[rows[k]] * vals[k];
            r[j] = s;
            nrm += Math.abs(s);
        }
        return nrm;
    }

    private static Matrix row(double[] x) {
        Matrix p = new Matrix(1, x.length);
        for (int j = 0; j < x.length; j++) p.set(0, j, x[j]);
        return p;
    }
}

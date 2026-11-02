/**
 * @file MAMAP forward-backward multiclass fitting.
 *
 * @since LINE 3.0
 */
package jline.api.mam;

import jline.util.Pair;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * Port of m3a {@code mamap2m_fit_fb_multiclass.m}: marks a second-order acyclic MAP
 * in canonical form with m classes so that the class probabilities are matched
 * exactly and the per-class forward and backward moments as closely as the form
 * allows.
 *
 * <p>The marking probabilities q(j,c) of the three D1 entries are affine in the
 * fitted moments, q(j,c) = fF(c) q_f(j,c) + fB(c) q_b(j,c) + q_0(j,c), so the fit
 * is a strictly convex quadratic program, solved exactly by {@link M3a_qp} as
 * MATLAB solves it with its Goldfarb-Idnani QP. Degenerate forms, where only F,
 * only B or nothing can be fitted, take the reference's dedicated branches.
 */
public final class Mamap2m_fit_fb_multiclass {
    private Mamap2m_fit_fb_multiclass() {}

    /** Fitted MMAP with the forward and backward moments it realizes. */
    public static final class FitResult {
        public final MatrixCell mmap;
        public final double[] feasibleForwardMoments;
        public final double[] feasibleBackwardMoments;

        public FitResult(MatrixCell mmap, double[] fF, double[] fB) {
            this.mmap = mmap;
            this.feasibleForwardMoments = fF;
            this.feasibleBackwardMoments = fB;
        }
    }

    public static FitResult mamap2m_fit_fb_multiclass(MatrixCell map, double[] p, double[] F, double[] B) {
        return mamap2m_fit_fb_multiclass(map, p, F, B, null, null);
    }

    /**
     * @param map          second-order acyclic MAP in canonical form 1 (gamma &gt; 0) or 2 (gamma &lt; 0)
     * @param p            class probabilities
     * @param F            target first-order forward moments
     * @param B            target first-order backward moments
     * @param classWeights per-class weights (null for ones)
     * @param fbWeights    weights of the forward and backward moments (null for ones)
     */
    public static FitResult mamap2m_fit_fb_multiclass(MatrixCell map, double[] p, double[] F, double[] B,
                                                      double[] classWeights, double[] fbWeights) {
        Matrix D0 = map.get(0);
        Matrix D1 = map.get(1);
        if (D0.getNumRows() != 2) {
            throw new IllegalArgumentException("Underlying MAP must be of second-order.");
        }
        if (D0.get(1, 0) != 0.0) {
            throw new IllegalArgumentException("Underlying MAP must be acyclic");
        }
        int form;
        if (D1.get(0, 1) == 0.0) {
            form = 1;
        } else if (D1.get(0, 0) == 0.0) {
            form = 2;
        } else {
            throw new IllegalArgumentException("Underlying MAP must be in canonical acyclic form");
        }

        int k = p.length;
        double[] cw = new double[k];
        for (int c = 0; c < k; c++) cw[c] = classWeights == null ? 1.0 : classWeights[c];
        double[] fbw = fbWeights == null ? new double[]{1.0, 1.0} : fbWeights;

        double h1 = -1.0 / D0.get(0, 0);
        double h2 = -1.0 / D0.get(1, 1);
        double r1 = D0.get(0, 1) * h1;
        double r2 = D1.get(1, 1) * h2;

        double degentol = 1e-8;

        double[][] q;
        if ((form == 1 && (r1 < degentol || r2 > 1 - degentol || Math.abs(h2 - h1 * r2) < degentol
                || Math.abs(h1 - h2 + h2 * r1) < degentol))
                || (form == 2 && (r2 > 1 - degentol || Math.abs(h1 - h2 + h2 * r1) < degentol
                || Math.abs(h1 - h2 - h1 * r1 + h1 * r1 * r2) < degentol))) {
            // the MAP is degenerate: a marked Poisson process with the same mean
            double h = Map_mean.map_mean(D0, D1);
            MatrixCell mmap = new MatrixCell(2 + k);
            Matrix e0 = new Matrix(1, 1);
            e0.set(0, 0, -1.0 / h);
            Matrix e1 = new Matrix(1, 1);
            e1.set(0, 0, 1.0 / h);
            mmap.set(0, e0);
            mmap.set(1, e1);
            for (int c = 0; c < k; c++) mmap.set(2 + c, e1.scale(p[c]));
            return finish(mmap);
        } else if (form == 2 && r2 < degentol && Math.abs(1 - r1) < degentol) {
            // only the class probabilities can be fitted
            q = new double[3][k];
            for (int c = 0; c < k; c++) {
                q[0][c] = p[c];
                q[1][c] = p[c];
                q[2][c] = p[c];
            }
        } else if (form == 1 && r2 < degentol) {
            // canonical APH(2): only the backward moments can be fitted
            MatrixCell aph = new MatrixCell(2);
            aph.set(0, D0.copy());
            Matrix a1 = D1.copy();
            a1.set(1, 1, 0.0);
            aph.set(1, a1);
            aph = Map_normalize.map_normalize(aph);
            Matrix pm = new Matrix(k, 1);
            Matrix bm = new Matrix(k, 1);
            for (int c = 0; c < k; c++) {
                pm.set(c, 0, p[c]);
                bm.set(c, 0, B[c]);
            }
            Pair<MatrixCell, Matrix> res = Maph2m_fit.maph2m_fit_multiclass(aph, pm, bm, cw);
            return finish(res.getLeft());
        } else if (Math.abs(1 - r1) < degentol) {
            // non-canonical APH(2) (both forms): only the forward moments can be fitted
            double[][] qf = new double[2][k];
            double[][] q0 = new double[2][k];
            for (int c = 0; c < k; c++) {
                qf[0][c] = p[c] * (-1 / ((h1 + h2 * (r1 - 1)) * (r2 - 1) * (r1 + r2 - r1 * r2)));
                q0[0][c] = p[c] * (h2 / ((r2 - 1) * (r1 + r2 - r1 * r2) * (h1 - h2 + h2 * r1)));
                qf[1][c] = p[c] * (-1 / (r2 * (h1 + h2 * (r1 - 1)) * (r1 + r2 - r1 * r2)));
                q0[1][c] = p[c] * ((h1 + h2 * r1) / (r2 * (r1 + r2 - r1 * r2) * (h1 - h2 + h2 * r1)));
            }
            double[] fF = solveSingle(qf, q0, F, cw, fbw[0], k);
            q = new double[3][k];
            for (int c = 0; c < k; c++) {
                q[0][c] = 1.0 / k;
                q[1][c] = fF[c] * qf[0][c] + q0[0][c];
                q[2][c] = fF[c] * qf[1][c] + q0[1][c];
            }
        } else if (form == 2 && r2 < degentol) {
            double[][] qx = new double[2][k];
            double[][] q0 = new double[2][k];
            double[] fx;
            if (fbw[0] >= fbw[1]) {
                // forward moments
                for (int c = 0; c < k; c++) {
                    qx[0][c] = p[c] * (-(r1 - 2) / ((h1 + h2 * (r1 - 1)) * (r1 - 1)));
                    q0[0][c] = p[c] * (1 - (h1 + h2) / ((r1 - 1) * (h1 - h2 + h2 * r1)));
                    qx[1][c] = p[c] * (-(r1 - 2) / (h1 + h2 * (r1 - 1)));
                    q0[1][c] = p[c] * ((h2 * (r1 - 2)) / (h1 - h2 + h2 * r1));
                }
                fx = solveSingle(qx, q0, F, cw, fbw[0], k);
            } else {
                // backward moments
                for (int c = 0; c < k; c++) {
                    qx[0][c] = p[c] * (-(r1 - 2) / ((h2 + h1 * (r1 - 1)) * (r1 - 1)));
                    q0[0][c] = p[c] * (1 - (h1 + h2) / ((r1 - 1) * (h2 - h1 + h1 * r1)));
                    qx[1][c] = p[c] * (-(r1 - 2) / (h2 + h1 * (r1 - 1)));
                    q0[1][c] = p[c] * ((h1 * (r1 - 2)) / (h2 - h1 + h1 * r1));
                }
                fx = solveSingle(qx, q0, B, cw, fbw[1], k);
            }
            q = new double[3][k];
            for (int c = 0; c < k; c++) {
                for (int j = 0; j < 2; j++) q[j][c] = fx[c] * qx[j][c] + q0[j][c];
                q[2][c] = 1.0 / k;
            }
        } else {
            // general case: forward and backward moments together
            double[][] qf = new double[3][k];
            double[][] qb = new double[3][k];
            double[][] q0 = new double[3][k];
            for (int c = 0; c < k; c++) {
                double pc = p[c];
                if (form == 1) {
                    double w = r1 * r2 - r2 + 1;
                    qf[0][c] = 0;
                    qb[0][c] = -(pc * w) / ((h2 - h1 * r2) * (r1 - 1) * (r2 - 1));
                    q0[0][c] = (pc * (h1 + h2 - h1 * r2) * w) / ((h2 - h1 * r2) * (r1 - 1) * (r2 - 1));
                    qf[1][c] = -(pc * w) / (r1 * (h1 + h2 * (r1 - 1)) * (r2 - 1));
                    qb[1][c] = -(pc * w) / (r1 * (h2 - h1 * r2) * (r2 - 1));
                    q0[1][c] = (pc * w) / ((r1 - 1) * (r2 - 1)) + (h1 * pc * w) / (r1 * (h2 - h1 * r2) * (r2 - 1))
                            - (h1 * pc * w) / (r1 * (h1 + h2 * (r1 - 1)) * (r1 - 1) * (r2 - 1));
                    qf[2][c] = -(pc * w) / (r1 * r2 * (h1 - h2 + h2 * r1));
                    qb[2][c] = 0;
                    q0[2][c] = (pc * (h1 + h2 * r1) * w) / (r1 * r2 * (h1 - h2 + h2 * r1));
                } else {
                    double w = r1 + r2 - r1 * r2 - 2;
                    double g = h1 - h2 - h1 * r1 + h1 * r1 * r2;
                    qf[0][c] = 0;
                    qb[0][c] = -(pc * w) / ((r1 - 1) * (r2 - 1) * g);
                    q0[0][c] = (pc * (h2 + h1 * r1 - h1 * r1 * r2) * w) / ((r1 - 1) * (r2 - 1) * g);
                    qf[1][c] = (pc * w) / ((r2 - 1) * (h1 - h2 + h2 * r1));
                    qb[1][c] = 0;
                    q0[1][c] = -(h2 * pc * w) / ((r2 - 1) * (h1 - h2 + h2 * r1));
                    qf[2][c] = (pc * w) / (r2 * (h1 + h2 * (r1 - 1)));
                    qb[2][c] = (pc * w) / (r2 * g);
                    q0[2][c] = (h1 * pc * w) / (r2 * (h1 + h2 * (r1 - 1)) * (r1 - 1)) - (h1 * pc * w) / (r2 * g)
                            - (pc * w) / (r2 * (r1 - 1));
                }
            }
            double[][] A = new double[6 * k][2 * k];
            double[] b = new double[6 * k];
            for (int c = 0; c < k; c++) {
                for (int j = 0; j < 3; j++) {
                    int row = c * 6 + j * 2;
                    int col = c * 2;
                    A[row][col] = qf[j][c];
                    A[row][col + 1] = qb[j][c];
                    b[row] = 1 - q0[j][c];
                    A[row + 1][col] = -qf[j][c];
                    A[row + 1][col + 1] = -qb[j][c];
                    b[row + 1] = q0[j][c];
                }
            }
            double[][] Aeq = new double[3][2 * k];
            double[] beq = {1.0, 1.0, 1.0};
            for (int c = 0; c < k; c++) {
                for (int j = 0; j < 3; j++) {
                    Aeq[j][c * 2] = qf[j][c];
                    Aeq[j][c * 2 + 1] = qb[j][c];
                    beq[j] -= q0[j][c];
                }
            }
            double[][] H = new double[2 * k][2 * k];
            double[] h = new double[2 * k];
            for (int c = 0; c < k; c++) {
                int base = c * 2;
                double fw = cw[c] * fbw[0];
                double bw = cw[c] * fbw[1];
                H[base][base] = 2 / (F[c] * F[c]) * fw;
                H[base + 1][base + 1] = 2 / (B[c] * B[c]) * bw;
                h[base] = -2 / F[c] * fw;
                h[base + 1] = -2 / B[c] * bw;
            }
            double[] x = solve(H, h, A, b, Aeq, beq);
            q = new double[3][k];
            for (int c = 0; c < k; c++) {
                for (int j = 0; j < 3; j++) {
                    q[j][c] = x[c * 2] * qf[j][c] + x[c * 2 + 1] * qb[j][c] + q0[j][c];
                }
            }
        }

        MatrixCell mmap = new MatrixCell(2 + k);
        mmap.set(0, D0.copy());
        mmap.set(1, D1.copy());
        for (int c = 0; c < k; c++) {
            Matrix Dc = new Matrix(2, 2);
            if (form == 1) {
                // D1 .* [q(1,c) 0; q(2,c) q(3,c)]
                Dc.set(0, 0, D1.get(0, 0) * q[0][c]);
                Dc.set(0, 1, D1.get(0, 1) * 0.0);
            } else {
                // D1 .* [0 q(1,c); q(2,c) q(3,c)]
                Dc.set(0, 0, D1.get(0, 0) * 0.0);
                Dc.set(0, 1, D1.get(0, 1) * q[0][c]);
            }
            Dc.set(1, 0, D1.get(1, 0) * q[1][c]);
            Dc.set(1, 1, D1.get(1, 1) * q[2][c]);
            mmap.set(2 + c, Dc);
        }
        return finish(mmap);
    }

    /** One fitted moment per class: q(j,c) = x(c) qx(j,c) + q0(j,c) for j = 1,2. */
    private static double[] solveSingle(double[][] qx, double[][] q0, double[] target, double[] cw,
                                        double weight, int k) {
        double[][] A = new double[4 * k][k];
        double[] b = new double[4 * k];
        for (int c = 0; c < k; c++) {
            for (int j = 0; j < 2; j++) {
                int row = c * 4 + j * 2;
                A[row][c] = qx[j][c];
                b[row] = 1 - q0[j][c];
                A[row + 1][c] = -qx[j][c];
                b[row + 1] = q0[j][c];
            }
        }
        double[][] Aeq = new double[2][k];
        double[] beq = {1.0, 1.0};
        for (int c = 0; c < k; c++) {
            for (int j = 0; j < 2; j++) {
                Aeq[j][c] = qx[j][c];
                beq[j] -= q0[j][c];
            }
        }
        double[][] H = new double[k][k];
        double[] h = new double[k];
        for (int c = 0; c < k; c++) {
            double w = cw[c] * weight;
            H[c][c] = 2 / (target[c] * target[c]) * w;
            h[c] = -2 / target[c] * w;
        }
        return solve(H, h, A, b, Aeq, beq);
    }

    private static double[] solve(double[][] H, double[] h, double[][] A, double[] b, double[][] Aeq,
                                  double[] beq) {
        int n = h.length;
        double[] lb = new double[n];
        double[] ub = new double[n];
        java.util.Arrays.fill(lb, 1e-6);
        java.util.Arrays.fill(ub, 1e6);
        QPResult r = M3a_qp.qp(H, h, A, b, Aeq, beq, lb, ub);
        if (!r.success) {
            throw new RuntimeException("Quadratic programming solver failed");
        }
        return r.solution;
    }

    /** The reference returns the moments of the assembled MMAP, not the QP iterate. */
    private static FitResult finish(MatrixCell mmap) {
        Matrix one = new Matrix(1, 1);
        one.set(0, 0, 1.0);
        double[] fF = Mmap_forward_moment.mmap_forward_moment(mmap, one).toArray1D();
        double[] fB = Mmap_backward_moment.mmap_backward_moment(mmap, one).toArray1D();
        return new FitResult(mmap, fF, fB);
    }
}

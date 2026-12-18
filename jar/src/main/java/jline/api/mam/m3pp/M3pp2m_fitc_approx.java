/**
 * @file M3PP(2,m) approximate count-based fitting with optimization
 *
 * @since LINE 3.0
 */
package jline.api.mam.m3pp;

import jline.api.mam.*;
import jline.api.mam.Mmpp2_fitc_approx;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;


import jline.io.ErrorId;
import jline.io.LineNumericalException;
public final class M3pp2m_fitc_approx {

    private M3pp2m_fitc_approx() {}

    public static Matrix[] m3pp2m_fitc_approx(double a, double bt1, double bt2, double binf,
                                              double m3t2, double t1, double t2,
                                              double[] ai, double[] dvt3, double t3) {
        double sumAi = 0.0;
        for (double v : ai) sumAi += v;
        if (Math.abs(a - sumAi) > 1e-8) {
            throw new IllegalArgumentException("Inconsistent per-class arrival rates.");
        }

        int m = ai.length;
        Matrix[] mmppFit = Mmpp2_fitc_approx.mmpp2_fitc_approx(a, bt1, bt2, binf, m3t2, t1, t2);

        if (mmppFit[0].getNumRows() == 1) {
            Matrix D0 = mmppFit[0];
            Matrix D1 = mmppFit[1];
            Matrix[] fit = new Matrix[2 + m];
            fit[0] = D0;
            fit[1] = D1;
            for (int i = 0; i < m; i++) {
                fit[2 + i] = D1.scale(ai[i] / a);
            }
            return fit;
        }

        if (m == 1) {
            return new Matrix[]{mmppFit[0], mmppFit[1], mmppFit[1]};
        }

        double l1 = mmppFit[1].get(0, 0);
        double l2 = mmppFit[1].get(1, 1);
        double r1 = mmppFit[0].get(0, 1);
        double r2 = mmppFit[0].get(1, 0);
        double t = t3;

        double sinhTerm = Math.sinh((r1 * t) / 2 + (r2 * t) / 2);
        double expTerm = Math.exp(-(r1 * t) / 2 - (r2 * t) / 2);
        double sinhExp = sinhTerm * expTerm;

        double q1i_ai = (Math.pow(r1, 4) * t / 2 + Math.pow(r2, 4) * t / 2 - l1 * Math.pow(r2, 3) * t +
                l2 * Math.pow(r2, 3) * t + 2 * r1 * Math.pow(r2, 3) * t + 2 * Math.pow(r1, 3) * r2 * t +
                3 * Math.pow(r1, 2) * Math.pow(r2, 2) * t + 2 * l1 * Math.pow(r2, 2) * sinhExp -
                2 * l2 * Math.pow(r2, 2) * sinhExp - 2 * l1 * r1 * Math.pow(r2, 2) * t -
                l1 * Math.pow(r1, 2) * r2 * t + 2 * l2 * r1 * Math.pow(r2, 2) * t +
                l2 * Math.pow(r1, 2) * r2 * t + 2 * l1 * r1 * r2 * sinhExp -
                2 * l2 * r1 * r2 * sinhExp) /
                (l1 * r2 * (r1 + r2) * (2 * l1 * sinhExp - 2 * l2 * sinhExp -
                        l1 * r1 * t - l1 * r2 * t + l2 * r1 * t + l2 * r2 * t));

        double q1i_dvi = -(Math.pow(r1, 4) + 4 * Math.pow(r1, 3) * r2 + 6 * Math.pow(r1, 2) * Math.pow(r2, 2) +
                4 * r1 * Math.pow(r2, 3) + Math.pow(r2, 4)) /
                (4 * l1 * r2 * (r1 + r2) * (2 * l1 * sinhExp - 2 * l2 * sinhExp -
                        l1 * r1 * t - l1 * r2 * t + l2 * r1 * t + l2 * r2 * t));

        double q1i_const = -(l1 * Math.pow(r2, 4) * t + l2 * Math.pow(r1, 4) * t + 3 * l1 * r1 * Math.pow(r2, 3) * t +
                l1 * Math.pow(r1, 3) * r2 * t + l2 * r1 * Math.pow(r2, 3) * t + 3 * l2 * Math.pow(r1, 3) * r2 * t +
                3 * l1 * Math.pow(r1, 2) * Math.pow(r2, 2) * t + 2 * Math.pow(l1, 2) * r1 * Math.pow(r2, 2) * t +
                2 * Math.pow(l1, 2) * Math.pow(r1, 2) * r2 * t + 3 * l2 * Math.pow(r1, 2) * Math.pow(r2, 2) * t +
                2 * Math.pow(l2, 2) * r1 * Math.pow(r2, 2) * t + 2 * Math.pow(l2, 2) * Math.pow(r1, 2) * r2 * t -
                4 * Math.pow(l1, 2) * r1 * r2 * sinhExp - 4 * Math.pow(l2, 2) * r1 * r2 * sinhExp -
                4 * l1 * l2 * r1 * Math.pow(r2, 2) * t - 4 * l1 * l2 * Math.pow(r1, 2) * r2 * t +
                8 * l1 * l2 * r1 * r2 * sinhExp) /
                (4 * l1 * r2 * (r1 + r2) * (2 * l1 * sinhExp - 2 * l2 * sinhExp -
                        l1 * r1 * t - l1 * r2 * t + l2 * r1 * t + l2 * r2 * t));

        double denom2 = (r1 + r2) * (Math.pow(l2, 2) * Math.pow(r1, 2) * t - 2 * Math.pow(l2, 2) * r1 * sinhExp -
                l1 * l2 * Math.pow(r1, 2) * t + Math.pow(l2, 2) * r1 * r2 * t +
                2 * l1 * l2 * r1 * sinhExp - l1 * l2 * r1 * r2 * t);

        double q2i_ai = -(Math.pow(r1, 4) * t / 2 + Math.pow(r2, 4) * t / 2 + l1 * Math.pow(r1, 3) * t -
                l2 * Math.pow(r1, 3) * t + 2 * r1 * Math.pow(r2, 3) * t + 2 * Math.pow(r1, 3) * r2 * t +
                3 * Math.pow(r1, 2) * Math.pow(r2, 2) * t - 2 * l1 * Math.pow(r1, 2) * sinhExp +
                2 * l2 * Math.pow(r1, 2) * sinhExp + l1 * r1 * Math.pow(r2, 2) * t +
                2 * l1 * Math.pow(r1, 2) * r2 * t - l2 * r1 * Math.pow(r2, 2) * t -
                2 * l2 * Math.pow(r1, 2) * r2 * t - 2 * l1 * r1 * r2 * sinhExp +
                2 * l2 * r1 * r2 * sinhExp) / denom2;

        double q2i_dvi = (Math.pow(r1, 4) + 4 * Math.pow(r1, 3) * r2 + 6 * Math.pow(r1, 2) * Math.pow(r2, 2) +
                4 * r1 * Math.pow(r2, 3) + Math.pow(r2, 4)) / (4 * denom2);

        double q2i_const = (l1 * Math.pow(r2, 4) * t + l2 * Math.pow(r1, 4) * t + 3 * l1 * r1 * Math.pow(r2, 3) * t +
                l1 * Math.pow(r1, 3) * r2 * t + l2 * r1 * Math.pow(r2, 3) * t + 3 * l2 * Math.pow(r1, 3) * r2 * t +
                3 * l1 * Math.pow(r1, 2) * Math.pow(r2, 2) * t + 2 * Math.pow(l1, 2) * r1 * Math.pow(r2, 2) * t +
                2 * Math.pow(l1, 2) * Math.pow(r1, 2) * r2 * t + 3 * l2 * Math.pow(r1, 2) * Math.pow(r2, 2) * t +
                2 * Math.pow(l2, 2) * r1 * Math.pow(r2, 2) * t + 2 * Math.pow(l2, 2) * Math.pow(r1, 2) * r2 * t -
                4 * Math.pow(l1, 2) * r1 * r2 * sinhExp - 4 * Math.pow(l2, 2) * r1 * r2 * sinhExp -
                4 * l1 * l2 * r1 * Math.pow(r2, 2) * t - 4 * l1 * l2 * Math.pow(r1, 2) * r2 * t +
                8 * l1 * l2 * r1 * r2 * sinhExp) / (4 * denom2);

        int n = m;
        double[][] H = new double[n][n];
        for (int i = 0; i < n; i++) H[i][i] = 2.0 / (dvt3[i] * dvt3[i]);
        double[] h = new double[n];
        for (int i = 0; i < n; i++) h[i] = -2.0 / dvt3[i];

        // q(j,i) >= 0 as Ai x <= bi; q(j,i) <= 1 follows from the equalities
        double[][] A = new double[2 * m][n];
        double[] b = new double[2 * m];
        for (int i = 0; i < m; i++) {
            A[2 * i][i] = -q1i_dvi;
            b[2 * i] = q1i_const + q1i_ai * ai[i];
            A[2 * i + 1][i] = -q2i_dvi;
            b[2 * i + 1] = q2i_const + q2i_ai * ai[i];
        }
        // Every equality row is q_k * ones(1,m), so the two rows state the same constraint
        // sum(dv) = beq(k)/q_k, each with its own rounding in beq(k). As in MATLAB
        // m3pp2m_fitc_approx.m (keq), keep only the row with the larger |q_k|, the one a
        // pivoting QP would use; passing both leaves a dependent row whose consistency
        // hinges on round-off.
        boolean firstRow = Math.abs(q1i_dvi) >= Math.abs(q2i_dvi);
        double qk = firstRow ? q1i_dvi : q2i_dvi;
        double[][] Aeq = new double[1][n];
        for (int i = 0; i < n; i++) {
            Aeq[0][i] = qk;
        }
        double[] beq = new double[]{firstRow ? 1.0 - m * q1i_const - q1i_ai * a : 1.0 - m * q2i_const - q2i_ai * a};

        // the variance differences are free (they are routinely negative), as in the MATLAB reference
        QPResult qp = M3a_qp.qp(H, h, A, b, Aeq, beq, null, null);
        if (!qp.success) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"),
                    "Fitting M3PP(2,m): the per-class quadratic program is infeasible");
        }
        double[] optimalDv = qp.solution;

        double[][] q = new double[2][m];
        for (int i = 0; i < m; i++) {
            double Ai = ai[i];
            double Dvi = optimalDv[i];
            q[0][i] = q1i_ai * Ai + q1i_dvi * Dvi + q1i_const;
            q[1][i] = q2i_ai * Ai + q2i_dvi * Dvi + q2i_const;
        }

        Matrix D0 = mmppFit[0];
        Matrix D1 = mmppFit[1];
        Matrix[] fit = new Matrix[2 + m];
        fit[0] = D0;
        fit[1] = D1;
        for (int i = 0; i < m; i++) {
            Matrix diag = new Matrix(2, 2);
            diag.set(0, 0, q[0][i]);
            diag.set(1, 1, q[1][i]);
            fit[2 + i] = D1.elementMult(diag);
        }
        if (!Mmap_isfeasible.mmap_isfeasible(new MatrixCell(fit))) {
            throw new LineNumericalException(ErrorId.numerical("Infeasible"), "Infeasible fitted M3PP");
        }
        return fit;
    }
}

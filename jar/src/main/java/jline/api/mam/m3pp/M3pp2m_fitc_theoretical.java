/**
 * @file M3PP theoretical counting process fitting
 *
 * @since LINE 3.0
 */
package jline.api.mam.m3pp;

import jline.util.Pair;

import jline.api.mam.Map_count_mean;
import jline.api.mam.Map_count_moment;
import jline.api.mam.Map_count_var;
import jline.api.mam.Mmap_count_mcov;
import jline.api.mam.Mmap_count_mean;
import jline.api.mam.Mmap_count_var;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
public final class M3pp2m_fitc_theoretical {
    private M3pp2m_fitc_theoretical() {}

    /**
     * Fits the theoretical characteristics of a MMAP(n,m) with a M3PP(2,m).
     */
    public static Matrix[] m3pp2m_fitc_theoretical(MatrixCell mmap, String method, double t, double tinf) {
        int m = mmap.size() - 2;

        if ("approx_cov".equals(method) && m > 2) {
            throw new LineUnsupportedException(ErrorId.unsupported("MultiClass"), "Approximate covariance fitting only supported for two classes.");
        }

        double t1 = t;
        double t2 = t;
        double t3 = t;

        MatrixCell aggregateMap = new MatrixCell(2);
        aggregateMap.set(0, mmap.get(0));
        aggregateMap.set(1, mmap.get(1));

        double countMean = Map_count_mean.map_count_mean(aggregateMap, t1);
        double a = countMean / t1;

        double countVar1 = Map_count_var.map_count_var(aggregateMap, t1);
        double countVar2 = Map_count_var.map_count_var(aggregateMap, t2);
        double countVarInf = Map_count_var.map_count_var(aggregateMap, tinf);

        double bt1 = countVar1 / (a * t1);
        double bt2 = countVar2 / (a * t2);
        double binf = countVarInf / (a * tinf);

        double mt2 = Map_count_moment.map_count_moment(aggregateMap, t2, 3);
        double m1t2 = Map_count_mean.map_count_mean(aggregateMap, t2);
        double m2t2 = Map_count_var.map_count_var(aggregateMap, t2) + m1t2 * m1t2;
        double m3t2 = mt2 - 3.0 * m2t2 * m1t2 + 2.0 * m1t2 * m1t2 * m1t2;

        // {D0, D1_i} is not a MAP (D0+D1_i is no generator), so per-class moments come from the MMAP itself
        Matrix aiM = Mmap_count_mean.mmap_count_mean(mmap, 1.0);
        double[] ai = new double[m];
        for (int i = 0; i < m; i++) {
            ai[i] = aiM.get(i);
        }

        String lower = method.toLowerCase();
        if ("exact_delta".equals(lower)) {
            double[] dvt3 = computeVarianceDifferenceTheoretical(mmap, m, t3);
            return M3pp2m_fitc.m3pp2m_fitc(a, bt1, bt2, binf, m3t2, t1, t2, ai, dvt3, t3);
        } else if ("approx_delta".equals(lower)) {
            double[] dvt3 = computeVarianceDifferenceTheoretical(mmap, m, t3);
            return M3pp2m_fitc_approx.m3pp2m_fitc_approx(a, bt1, bt2, binf, m3t2, t1, t2, ai, dvt3, t3);
        } else if ("approx_cov".equals(lower)) {
            Pair<double[], Double> covRes = computeCovarianceTheoretical(mmap, m, t3);
            double[] vi = covRes.getFirst();
            double s = covRes.getSecond();
            return M3pp22_fitc_approx_cov.m3pp22_fitc_approx_cov(a, bt1, bt2, binf, m3t2, t1, t2, ai, s, t3);
        } else if ("approx_ag".equals(lower)) {
            double[] gt3 = computeVarianceCovarianceTheoretical(mmap, m, t3);
            return M3pp2m_fitc_approx_ag.m3pp2m_fitc_approx_ag(a, bt1, bt2, binf, m3t2, t1, t2, ai, gt3, t3);
        } else {
            throw new IllegalArgumentException("Invalid method '" + method + "'");
        }
    }

    public static Matrix[] m3pp2m_fitc_theoretical(MatrixCell mmap, String method, double t) {
        return m3pp2m_fitc_theoretical(mmap, method, t, 1e4);
    }

    public static Matrix[] m3pp2m_fitc_theoretical(MatrixCell mmap, String method) {
        return m3pp2m_fitc_theoretical(mmap, method, 1.0, 1e4);
    }

    public static Matrix[] m3pp2m_fitc_theoretical(MatrixCell mmap) {
        return m3pp2m_fitc_theoretical(mmap, "approx_delta", 1.0, 1e4);
    }

    /**
     * Computes per-class variance difference for delta fitting methods.
     */
    private static double[] computeVarianceDifferenceTheoretical(MatrixCell mmap, int m, double t) {
        double[] dvt = new double[m];
        for (int i = 0; i < m; i++) {
            Matrix vt = Mmap_count_var.mmap_count_var(classVersusRest(mmap, i), t);
            dvt[i] = vt.get(0) - vt.get(1);
        }
        return dvt;
    }

    private static Pair<double[], Double> computeCovarianceTheoretical(MatrixCell mmap, int m, double t) {
        MatrixCell aggregateMap = new MatrixCell(2);
        aggregateMap.set(0, mmap.get(0));
        aggregateMap.set(1, mmap.get(1));
        double totalVar = Map_count_var.map_count_var(aggregateMap, t);

        Matrix viM = Mmap_count_var.mmap_count_var(mmap, t);
        double[] vi = new double[m];
        double sumVi = 0.0;
        for (int i = 0; i < m; i++) {
            vi[i] = viM.get(i);
            sumVi += vi[i];
        }
        double s = 0.5 * (totalVar - sumVi);
        return new Pair<double[], Double>(vi, s);
    }

    private static double[] computeVarianceCovarianceTheoretical(MatrixCell mmap, int m, double t) {
        double[] gt = new double[m];
        for (int i = 0; i < m; i++) {
            MatrixCell mmap2 = classVersusRest(mmap, i);
            Matrix v2 = Mmap_count_var.mmap_count_var(mmap2, t);
            Matrix s2 = Mmap_count_mcov.mmap_count_mcov(mmap2, t);
            gt[i] = v2.get(0) + s2.get(0, 1);
        }
        return gt;
    }

    /** Two-class MMAP {D0, D1, D1_i, D1 - D1_i}: class i against the merge of all others. */
    private static MatrixCell classVersusRest(MatrixCell mmap, int i) {
        MatrixCell mmap2 = new MatrixCell(4);
        mmap2.set(0, mmap.get(0));
        mmap2.set(1, mmap.get(1));
        mmap2.set(2, mmap.get(2 + i));
        mmap2.set(3, mmap.get(1).sub(mmap.get(2 + i)));
        return mmap2;
    }
}

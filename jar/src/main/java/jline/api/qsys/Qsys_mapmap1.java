/**
 * @file MAP/MAP/1 queueing system analysis
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.HashMap;
import java.util.Map;

import jline.api.mc.Ctmc_solve;
import jline.lib.butools.queues.MAPMAP1;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Qsys_mapmap1 {
    private Qsys_mapmap1() {}

    public static QsysMapPhResult qsys_mapmap1(Matrix C0, Matrix C1, Matrix D0, Matrix D1) {
        return qsys_mapmap1(C0, C1, D0, D1, 3, 100, 3);
    }

    /**
     * Analyzes a MAP/MAP/1 FCFS queue with BUTools MAPMAP1, which solves the QBD
     * over (number in system, arrival phase, service phase) and so honours the
     * serial correlation of the service MAP. Until 2026-11 the service MAP was
     * collapsed to its stationary marginal PH and the queue solved as MAP/PH/1,
     * which dropped that correlation.
     */
    public static QsysMapPhResult qsys_mapmap1(Matrix C0, Matrix C1, Matrix D0, Matrix D1,
                                               int numQLMoms, int numQLProbs, int numSTMoms) {
        Map<String, Object> measures = new HashMap<String, Object>();
        if (numQLMoms > 0) measures.put("ncMoms", numQLMoms);
        if (numQLProbs > 0) measures.put("ncDistr", numQLProbs);
        if (numSTMoms > 0) measures.put("stMoms", numSTMoms);
        Map<String, Object> result = MAPMAP1.mapmap1(C0, C1, D0, D1, measures);

        Matrix thetaArr = Ctmc_solve.ctmc_solve(C0.add(C1));
        double lambda = thetaArr.mult(C1).elementSum();

        Matrix thetaSvc = Ctmc_solve.ctmc_solve(D0.add(D1));
        double mu = thetaSvc.mult(D1).elementSum();
        double rho = lambda / mu;

        Matrix ncMoms = rowOf((double[]) result.get("ncMoms"));
        Matrix stMoms = rowOf((double[]) result.get("stMoms"));
        Matrix ncDistr = rowOf((double[]) result.get("ncDistr"));
        double meanQL = ncMoms == null ? 0.0 : ncMoms.get(0, 0);
        double meanST = stMoms == null ? 0.0 : stMoms.get(0, 0);

        // mean service time of the service MAP, 1 / mu
        double meanWT = Math.max(0.0, meanST - 1.0 / mu);

        return new QsysMapPhResult(meanQL, meanWT, meanST, rho, ncDistr, ncMoms, stMoms, "BUTools:MAPMAP1");
    }

    private static Matrix rowOf(double[] v) {
        if (v == null) {
            return null;
        }
        Matrix m = new Matrix(1, v.length);
        for (int i = 0; i < v.length; i++) {
            m.set(0, i, v[i]);
        }
        return m;
    }

    /**
     * Simplified MAP/MAP/1 analysis using MatrixCell inputs.
     */
    public static QsysMapPhResult qsys_mapmap1(MatrixCell arrival, MatrixCell service) {
        if (arrival.size() < 2) {
            throw new IllegalArgumentException("Arrival MAP must have at least 2 matrices [D0, D1]");
        }
        if (service.size() < 2) {
            throw new IllegalArgumentException("Service MAP must have at least 2 matrices [D0, D1]");
        }
        return qsys_mapmap1(arrival.get(0), arrival.get(1), service.get(0), service.get(1));
    }
}

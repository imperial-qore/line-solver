/**
 * @file MAP/G/1 queueing system analysis
 *
 * Implements analysis of MAP/G/1 queues using BUTools MMAPPH1FCFS solver.
 * The general service time is fitted to a Phase-Type distribution using moment matching.
 *
 * @since LINE 3.1.0
 */
package jline.api.qsys;

import java.util.HashMap;
import java.util.Map;

import jline.api.mc.Ctmc_solve;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.processes.APH;
import jline.lib.butools.APHFrom3Moments;
import jline.lib.butools.MMAPPH1FCFS;
import jline.lib.butools.ph.PH2From3Moments;
import jline.lib.butools.ph.PH2From3Moments.PH2Representation;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class Qsys_mapg1 {
    private Qsys_mapg1() {}

    public static QsysMapPhResult qsys_mapg1(Matrix D0, Matrix D1, double[] serviceMoments) {
        return qsys_mapg1(D0, D1, serviceMoments, 3, 100, 3);
    }

    public static QsysMapPhResult qsys_mapg1(Matrix D0, Matrix D1, double[] serviceMoments, int numQLMoms) {
        return qsys_mapg1(D0, D1, serviceMoments, numQLMoms, 100, 3);
    }

    public static QsysMapPhResult qsys_mapg1(Matrix D0, Matrix D1, double[] serviceMoments,
                                             int numQLMoms, int numQLProbs) {
        return qsys_mapg1(D0, D1, serviceMoments, numQLMoms, numQLProbs, 3);
    }

    /**
     * Analyzes a MAP/G/1 queue.
     */
    public static QsysMapPhResult qsys_mapg1(Matrix D0, Matrix D1, double[] serviceMoments,
                                             int numQLMoms, int numQLProbs, int numSTMoms) {
        if (serviceMoments == null || serviceMoments.length < 1) {
            throw new IllegalArgumentException("At least 1 service moment is required");
        }

        // Admissibility of the moments, and the deterministic case (MATLAB
        // qsys_mapg1.m): cv2 within DET_TOL of zero is deterministic service and
        // goes to qsys_mapd1; cv2 < 0 or m1*m3 < m2^2 is LINE:input:Argument.
        double m1 = serviceMoments[0];
        if (serviceMoments.length >= 2) {
            double m2 = serviceMoments[1];
            double cv2 = m2 / (m1 * m1) - 1.0;
            if (cv2 < -DET_TOL) {
                throw new LineInputException(ErrorId.input("Argument"),
                        "qsys_mapg1: the second service moment " + m2 + " is below m1^2 = " + (m1 * m1)
                                + " (cv2 = " + cv2 + " < 0): no distribution has these moments");
            }
            boolean isDet = Math.abs(cv2) <= DET_TOL;
            if (serviceMoments.length >= 3) {
                double m3 = serviceMoments[2];
                if (isDet) {
                    if (Math.abs(m3 / (m1 * m1 * m1) - 1.0) > DET_TOL) {
                        throw new LineInputException(ErrorId.input("Argument"),
                                "qsys_mapg1: m2 = m1^2 makes the service deterministic, so m3 must be m1^3 = "
                                        + (m1 * m1 * m1) + ", not " + m3);
                    }
                } else if (m1 * m3 - m2 * m2 < -DET_TOL * m2 * m2) {
                    throw new LineInputException(ErrorId.input("Argument"),
                            "qsys_mapg1: the third service moment " + m3 + " is below m2^2/m1 = " + (m2 * m2 / m1)
                                    + ": no distribution on [0, inf) has these moments");
                }
            }
            if (isDet) {
                return mapg1Deterministic(D0, D1, m1, numQLMoms, numQLProbs, numSTMoms);
            }
        }

        // Fit service distribution to PH using moment matching
        Matrix[] phPair = fitServiceToPH(serviceMoments);
        Matrix sigma = phPair[0];
        Matrix S = phPair[1];

        // Build arrival MMAP structure for BUTools (single class)
        MatrixCell D = new MatrixCell(2);
        D.set(0, D0);
        D.set(1, D1);

        // Service parameters as maps (single class indexed by 0)
        Map<Integer, Matrix> sigmaMap = new HashMap<Integer, Matrix>();
        sigmaMap.put(0, sigma);
        Map<Integer, Matrix> sMap = new HashMap<Integer, Matrix>();
        sMap.put(0, S);

        Map<String, Map<Integer, Matrix>> result = MMAPPH1FCFS.MMAPPH1FCFS(
                D, sigmaMap, sMap,
                numQLMoms, numQLProbs, numSTMoms,
                null, false, false, null, null);

        // Compute utilization from arrival and service rates. Every branch of
        // fitServiceToPH preserves m1 (APHFrom3Moments clamps m2 and m3 only),
        // so the input mean is the fitted law's mean.
        Matrix theta = Ctmc_solve.ctmc_solve(D0.add(D1));
        double lambda = theta.mult(D1).elementSum();

        double meanService = serviceMoments[0];
        double mu = 1.0 / meanService;
        double rho = lambda / mu;

        Map<Integer, Matrix> ncMomsCell = result.get("ncMoms");
        Matrix ncMoms = ncMomsCell == null ? null : ncMomsCell.get(0);
        double meanQL = ncMoms == null ? 0.0 : ncMoms.get(0, 0);

        Map<Integer, Matrix> stMomsCell = result.get("stNoms");
        Matrix stMoms = stMomsCell == null ? null : stMomsCell.get(0);
        double meanST = stMoms == null ? 0.0 : stMoms.get(0, 0);

        double meanWT = Math.max(0.0, meanST - meanService);

        Map<Integer, Matrix> ncDistrCell = result.get("ncDistr");
        Matrix ncDistr = ncDistrCell == null ? null : ncDistrCell.get(0);

        return new QsysMapPhResult(meanQL, meanWT, meanST, rho, ncDistr, ncMoms, stMoms,
                "BUTools:MMAPPH1FCFS");
    }

    /**
     * "cv2 = 0" within this tolerance: cv2 is scale-free, and [m1, m1^2] written
     * in floating point leaves it a few ulps off zero ([0.1, 0.01] gives
     * cv2 = -2.2e-16).
     */
    private static final double DET_TOL = 1e-12;

    /**
     * The cv2 = 0 case: qsys_mapd1 in qsys_mapg1's result layout (MATLAB
     * mapg1Deterministic). Queue-length moments are those of the whole
     * distribution qsys_mapd1 returns; queueLengthDist keeps its first
     * numQLProbs entries (zero-padded); sojournTimeMoments has length numSTMoms,
     * the exact mean followed by NaN, as MAP/D/1 has no closed form for the
     * higher sojourn moments under a non-Poisson arrival.
     */
    private static QsysMapPhResult mapg1Deterministic(Matrix D0, Matrix D1, double s,
                                                      int numQLMoms, int numQLProbs, int numSTMoms) {
        QsysMapDcResult r = Qsys_mapd1.qsys_mapd1(D0, D1, s);
        Matrix ql = r.getQueueLengthDist();
        int nq = ql.getNumElements();
        // a quantity not requested is null, as MMAPPH1FCFS leaves it
        Matrix qlMoms = numQLMoms >= 1 ? new Matrix(1, numQLMoms) : null;
        for (int k = 1; k <= numQLMoms; k++) {
            double acc = 0.0;
            for (int i = 0; i < nq; i++) {
                acc += Math.pow(i, k) * ql.get(i);
            }
            qlMoms.set(0, k - 1, acc);
        }
        Matrix dist = numQLProbs >= 1 ? new Matrix(1, numQLProbs) : null;
        for (int i = 0; i < Math.min(numQLProbs, nq); i++) {
            dist.set(0, i, ql.get(i));
        }
        Matrix stMoms = null;
        if (numSTMoms >= 1) {
            stMoms = new Matrix(1, numSTMoms);
            stMoms.set(0, 0, r.getMeanSojournTime());
            for (int k = 1; k < numSTMoms; k++) {
                stMoms.set(0, k, Double.NaN);
            }
        }
        return new QsysMapPhResult(r.getMeanQueueLength(), r.getMeanWaitingTime(), r.getMeanSojournTime(),
                r.getUtilization(), dist, qlMoms, stMoms, r.getAnalyzer());
    }

    /**
     * Fits a general service time distribution to a Phase-Type representation.
     *
     * @return Two-element array {alpha, A}
     */
    private static Matrix[] fitServiceToPH(double[] moments) {
        double m1 = moments[0];

        if (moments.length >= 3) {
            try {
                APH aph = APHFrom3Moments.APHFrom3Moments(moments);
                Matrix alpha = aph.getInitProb();
                Matrix T = (Matrix) aph.getParam(3).getValue();
                return new Matrix[] { alpha, T };
            } catch (Exception e) {
                try {
                    PH2Representation ph2 = PH2From3Moments.ph2From3Moments(moments);
                    return new Matrix[] { ph2.alpha, ph2.A };
                } catch (Exception e2) {
                    return createExponentialPH(m1);
                }
            }
        } else if (moments.length >= 2) {
            double m2 = moments[1];
            double cv2 = m2 / (m1 * m1) - 1.0;

            // cv2 <= 0 never reaches here: qsys_mapg1 refuses cv2 < 0 and sends
            // cv2 = 0 to qsys_mapd1
            if (cv2 < 1.0) {
                return createErlangMixturePH(m1, cv2);
            } else if (cv2 == 1.0) {
                return createExponentialPH(m1);
            } else {
                return createHyperexp2PH(m1, cv2);
            }
        } else {
            return createExponentialPH(m1);
        }
    }

    private static Matrix[] createExponentialPH(double mean) {
        Matrix alpha = new Matrix(1, 1);
        alpha.set(0, 0, 1.0);
        Matrix A = new Matrix(1, 1);
        A.set(0, 0, -1.0 / mean);
        return new Matrix[] { alpha, A };
    }

    /**
     * Moment-exact PH for 0 &lt; cv2 &lt; 1 (Tijms 2003, Sec. 2.4): with
     * k = ceil(1/cv2), Erlang(k-1, a) with probability p and Erlang(k, a)
     * otherwise, p = (k cv2 - sqrt(k(1+cv2) - k^2 cv2)) / (1+cv2),
     * a = (k-p)/mean. As a PH on k phases in series a job enters phase 2
     * with probability p. Same fit as MATLAB createErlangMixturePH.
     */
    private static Matrix[] createErlangMixturePH(double mean, double cv2) {
        int k = (int) Math.ceil(1.0 / cv2);
        double p = (k * cv2 - Math.sqrt(k * (1.0 + cv2) - (double) k * k * cv2)) / (1.0 + cv2);
        p = Math.min(Math.max(p, 0.0), 1.0);
        double a = (k - p) / mean;
        Matrix alpha = new Matrix(1, k);
        alpha.set(0, 0, 1.0 - p);
        alpha.set(0, 1, p);
        Matrix A = new Matrix(k, k);
        for (int i = 0; i < k; i++) {
            A.set(i, i, -a);
            if (i < k - 1) {
                A.set(i, i + 1, a);
            }
        }
        return new Matrix[] { alpha, A };
    }

    private static Matrix[] createHyperexp2PH(double mean, double cv2) {
        double p = 0.5 * (1.0 + Math.sqrt((cv2 - 1.0) / (cv2 + 1.0)));
        double lambda1 = 2.0 * p / mean;
        double lambda2 = 2.0 * (1.0 - p) / mean;

        Matrix alpha = new Matrix(1, 2);
        alpha.set(0, 0, p);
        alpha.set(0, 1, 1.0 - p);

        Matrix A = new Matrix(2, 2);
        A.set(0, 0, -lambda1);
        A.set(1, 1, -lambda2);

        return new Matrix[] { alpha, A };
    }

    /**
     * Analyzes a MAP/G/1 queue with service time specified as mean and CV.
     */
    public static QsysMapPhResult qsys_mapg1(Matrix D0, Matrix D1, double meanService, double cvService) {
        double m1 = meanService;
        double m2 = m1 * m1 * (1.0 + cvService * cvService);
        return qsys_mapg1(D0, D1, new double[] { m1, m2 });
    }

    /**
     * Analyzes a MAP/G/1 queue using MatrixCell input for arrival.
     */
    public static QsysMapPhResult qsys_mapg1(MatrixCell arrival, double[] serviceMoments) {
        if (arrival.size() < 2) {
            throw new IllegalArgumentException("Arrival MAP must have at least 2 matrices [D0, D1]");
        }
        return qsys_mapg1(arrival.get(0), arrival.get(1), serviceMoments);
    }
}

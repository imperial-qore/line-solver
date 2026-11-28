/**
 * @file M/G/1 queueing system analysis with PSJF scheduling
 *
 * @since LINE 3.0
 */
package jline.api.qsys;


import jline.io.Ret;
import jline.util.matrix.Matrix;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
public final class Qsys_mg1_psjf {
    private Qsys_mg1_psjf() {}

    /**
     * Analyzes an M/G/1 queueing system with PSJF (Preemptive Shortest Job First) scheduling.
     */
    public static Ret.qsys_prio qsys_mg1_psjf(Matrix lambda, Matrix mu, Matrix cs) {
        double[] lambdaArr = lambda.toArray1D();
        double[] muArr = mu.toArray1D();
        double[] csArr = cs.toArray1D();

        if (lambdaArr.length != muArr.length || lambdaArr.length != csArr.length) {
            throw new IllegalArgumentException("lambda, mu, and cs must have the same length");
        }

        int K = lambdaArr.length;

        for (int i = 0; i < K; i++) {
            if (lambdaArr[i] <= 0.0) throw new IllegalArgumentException("lambda[" + i + "] must be positive");
            if (muArr[i] <= 0.0) throw new IllegalArgumentException("mu[" + i + "] must be positive");
            if (csArr[i] < 0.0) throw new IllegalArgumentException("cs[" + i + "] must be non-negative");
        }

        boolean allExp = true;
        for (int i = 0; i < K; i++) {
            if (Math.abs(csArr[i] - 1.0) >= 1e-6) {
                allExp = false;
                break;
            }
        }
        if (allExp) {
            // see _kb/03-api-layer.md for rationale
            double rhoCheck = 0.0;
            for (int i = 0; i < K; i++) {
                rhoCheck += lambdaArr[i] / muArr[i];
            }
            if (rhoCheck >= 1.0) {
                throw new LineNumericalException(ErrorId.numerical("Instability"), "System is unstable: utilization rho = " + rhoCheck + " >= 1");
            }
            double[] W = new double[K];
            for (int k = 0; k < K; k++) {
                double muK = muArr[k];
                double xMax = 20.0 / muK;
                int nIntervals = 4000; // even
                double h = xMax / nIntervals;
                double acc = 0.0;
                for (int s = 0; s <= nIntervals; s++) {
                    double x = s * h;
                    double t = psjfResponseExp(x, lambdaArr, muArr);
                    double fx = muK * Math.exp(-muK * x);
                    double wgt = (s == 0 || s == nIntervals) ? 1.0 : (s % 2 == 1 ? 4.0 : 2.0);
                    acc += wgt * t * fx;
                }
                W[k] = acc * h / 3.0;
            }
            double Qexp = 0.0;
            for (int i = 0; i < K; i++) {
                Qexp += lambdaArr[i] * W[i];
            }
            return new Ret.qsys_prio(new Matrix(W), Qexp / (1.0 + Qexp));
        }

        double rhoTotal = 0.0;
        for (int i = 0; i < K; i++) {
            rhoTotal += lambdaArr[i] / muArr[i];
        }
        if (rhoTotal >= 1.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "System is unstable: utilization rho = " + rhoTotal + " >= 1");
        }

        // General service: exact over the two-moment fit of each class size
        // law (MATLAB qsys_mg1_psjf_general -> private/qsys_mg1_sizequad). The
        // former branch ranked whole classes by their MEAN size, which is not
        // PSJF once a class has size variability.
        double[] WArr = QsysSizeQuad.solve(lambdaArr, muArr, csArr, "psjf");

        double Q = 0.0;
        for (int i = 0; i < K; i++) {
            Q += lambdaArr[i] * WArr[i];
        }
        double rhohat = Q / (1.0 + Q);

        return new Ret.qsys_prio(new Matrix(WArr), rhohat);
    }

    /**
     * PSJF conditional mean response time T(x) for exponential job sizes,
     * matching MATLAB compute_psjf_response: only jobs of size at most x
     * contribute to the load and second moment seen by a size-x job.
     */
    private static double psjfResponseExp(double x, double[] lambdaArr, double[] muArr) {
        int K = lambdaArr.length;
        double rhoX = 0.0;
        double m2Scaled = 0.0;
        for (int i = 0; i < K; i++) {
            double muI = muArr[i];
            // int_0^x t f_i(t) dt
            double intT = 1.0 / muI - (1.0 / muI + x) * Math.exp(-muI * x);
            rhoX += lambdaArr[i] * intT;
            // int_0^x t^2 f_i(t) dt
            double intT2 = 2.0 / (muI * muI)
                    - (2.0 / (muI * muI) + 2.0 * x / muI + x * x) * Math.exp(-muI * x);
            m2Scaled += lambdaArr[i] * intT2;
        }
        if (rhoX >= 1.0) {
            return Double.POSITIVE_INFINITY;
        }
        return x / (1.0 - rhoX) + m2Scaled / (2.0 * (1.0 - rhoX) * (1.0 - rhoX));
    }
}

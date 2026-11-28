/**
 * @file M/G/1 queueing system analysis with SETF scheduling
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import jline.io.Ret;
import jline.util.matrix.Matrix;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
public final class Qsys_mg1_setf {
    private Qsys_mg1_setf() {}

    /**
     * Analyzes an M/G/1 queueing system with SETF (non-preemptive FB) scheduling.
     */
    public static Ret.qsys_prio qsys_mg1_setf(Matrix lambda, Matrix mu, Matrix cs) {
        double[] lambdaArr = lambda.toArray1D();
        double[] muArr = mu.toArray1D();
        double[] csArr = cs.toArray1D();

        if (!(lambdaArr.length == muArr.length && lambdaArr.length == csArr.length)) {
            throw new IllegalArgumentException("lambda, mu, and cs must have the same length");
        }

        int K = lambdaArr.length;

        for (int i = 0; i < K; i++) {
            if (!(lambdaArr[i] > 0.0)) {
                throw new IllegalArgumentException("lambda[" + i + "] must be positive");
            }
            if (!(muArr[i] > 0.0)) {
                throw new IllegalArgumentException("mu[" + i + "] must be positive");
            }
            if (!(csArr[i] >= 0.0)) {
                throw new IllegalArgumentException("cs[" + i + "] must be non-negative");
            }
        }

        double[] rhoI = new double[K];
        double rhoTotal = 0.0;
        for (int i = 0; i < K; i++) {
            rhoI[i] = lambdaArr[i] / muArr[i];
            rhoTotal += rhoI[i];
        }

        if (!(rhoTotal < 1.0)) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "System is unstable: utilization rho = " + rhoTotal + " >= 1");
        }

        double lambdaTotal = 0.0;
        for (int i = 0; i < K; i++) {
            lambdaTotal += lambdaArr[i];
        }
        // SETF never interrupts service, so every waiting job has attained
        // service 0 and the ranking reduces to the FCFS tie break: SETF is
        // FCFS, and the Pollaczek-Khinchine form is exact for any size law.
        // The former body added a residual penalty to the FB response of a
        // single mean-size job and read 1.6033 on M/M/1 (lambda=1, mu=2)
        // against the exact 1.0.
        double EX2 = 0.0;
        for (int i = 0; i < K; i++) {
            EX2 += (lambdaArr[i] / lambdaTotal) * (1.0 + csArr[i] * csArr[i]) / (muArr[i] * muArr[i]);
        }
        double[] W = new double[K];
        for (int k = 0; k < K; k++) {
            W[k] = lambdaTotal * EX2 / (2.0 * (1.0 - rhoTotal)) + 1.0 / muArr[k];
        }

        double Q = 0.0;
        for (int i = 0; i < K; i++) {
            Q += lambdaArr[i] * W[i];
        }
        double rhohat = Q / (1.0 + Q);

        return new Ret.qsys_prio(new Matrix(W), rhohat);
    }
}

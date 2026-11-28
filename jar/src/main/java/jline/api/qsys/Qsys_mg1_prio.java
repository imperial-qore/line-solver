/**
 * @file M/G/1 queueing system analysis with non-preemptive priorities
 *
 * @since LINE 3.0
 */
package jline.api.qsys;

import jline.io.Ret;
import jline.util.matrix.Matrix;

import jline.io.ErrorId;
import jline.io.LineNumericalException;
import jline.io.LineException;

import java.util.LinkedHashMap;
import java.util.Map;
public final class Qsys_mg1_prio {
    private Qsys_mg1_prio() {}

    /**
     * Analyzes an M/G/1 queueing system with non-preemptive (Head-of-Line) priorities.
     */
    public static Ret.qsys_prio qsys_mg1_prio(Matrix lambda, Matrix mu, Matrix cs) {
        double[] lambdaArr = lambda.toArray1D();
        double[] muArr = mu.toArray1D();
        double[] csArr = cs.toArray1D();

        if (lambdaArr.length != muArr.length || lambdaArr.length != csArr.length) {
            throw new IllegalArgumentException(
                "lambda, mu, and cs must have the same length: got "
                + lambdaArr.length + ", " + muArr.length + ", " + csArr.length);
        }

        int K = lambdaArr.length;

        for (int i = 0; i < K; i++) {
            if (lambdaArr[i] <= 0.0) throw new IllegalArgumentException("lambda[" + i + "] must be positive, got " + lambdaArr[i]);
            if (muArr[i] <= 0.0) throw new IllegalArgumentException("mu[" + i + "] must be positive, got " + muArr[i]);
            if (csArr[i] <= 0.0) throw new IllegalArgumentException("cs[" + i + "] must be positive, got " + csArr[i]);
        }

        double[] rho_i = new double[K];
        double rho = 0.0;
        for (int i = 0; i < K; i++) {
            rho_i[i] = lambdaArr[i] / muArr[i];
            rho += rho_i[i];
        }

        if (rho >= 1.0) {
            throw new LineNumericalException(ErrorId.numerical("Instability"), "System is unstable: utilization rho = " + rho + " >= 1");
        }

        double B_0 = 0.0;
        for (int i = 0; i < K; i++) {
            B_0 += lambdaArr[i] * (1.0 + csArr[i] * csArr[i]) / (muArr[i] * muArr[i]);
        }
        B_0 /= 2.0;

        double[] W_q_arr = new double[K];
        for (int k = 0; k < K; k++) {
            double rho_prev = 0.0;
            for (int i = 0; i < k; i++) {
                rho_prev += rho_i[i];
            }
            double rho_curr = rho_prev + rho_i[k];
            W_q_arr[k] = B_0 / ((1.0 - rho_prev) * (1.0 - rho_curr));
        }

        double[] W_arr = new double[K];
        for (int i = 0; i < K; i++) {
            W_arr[i] = W_q_arr[i] + 1.0 / muArr[i];
        }

        double Q = 0.0;
        for (int i = 0; i < K; i++) {
            Q += lambdaArr[i] * W_arr[i];
        }
        double rhohat = Q / (1.0 + Q);

        return new Ret.qsys_prio(new Matrix(W_arr), rhohat);
    }

    /**
     * Full M/G/1 HOL priority measures (the MATLAB third output res of
     * qsys_mg1_prio): per-class means and, with the third service moments
     * ES3, the per-class sojourn-time variances. Class 1 has the highest
     * priority.
     *
     * @param ES3 third moments of the service times, one per class, or null
     * @return the res struct, with the MATLAB field names (column vectors)
     */
    public static Map<String, Object> qsys_mg1_prio(Matrix lambda, Matrix mu, Matrix cs, Matrix ES3) {
        double[] W = qsys_mg1_prio(lambda, mu, cs).W.toArray1D();
        double[] lam = lambda.toArray1D();
        double[] m = mu.toArray1D();
        double[] c = cs.toArray1D();
        int K = lam.length;
        double[] Wq = new double[K], Qk = new double[K], rho_i = new double[K];
        double rho = 0;
        for (int k = 0; k < K; k++) {
            Wq[k] = W[k] - 1.0 / m[k];
            Qk[k] = lam[k] * W[k];
            rho_i[k] = lam[k] / m[k];
            rho += rho_i[k];
        }
        Map<String, Object> res = new LinkedHashMap<String, Object>();
        res.put("meanSojournTime", new Matrix(W));
        res.put("meanWaitingTime", new Matrix(Wq));
        res.put("meanQueueLength", new Matrix(Qk));
        res.put("utilization", rho);
        if (ES3 != null && ES3.getNumElements() > 0) {
            double[] es3 = ES3.toArray1D();
            if (es3.length != K) {
                throw new LineException("ES3 must have one entry per class");
            }
            double[] ES2 = new double[K];
            double lES2 = 0, lES3 = 0;
            double[] sig = new double[K + 1], M2 = new double[K + 1];
            for (int k = 0; k < K; k++) {
                ES2[k] = (1 + c[k] * c[k]) / (m[k] * m[k]);
                lES2 += lam[k] * ES2[k];
                lES3 += lam[k] * es3[k];
                sig[k + 1] = sig[k] + rho_i[k];
                M2[k + 1] = M2[k] + lam[k] * ES2[k];
            }
            double[] V = new double[K];
            for (int k = 0; k < K; k++) {
                double a = 1 - sig[k], b = 1 - sig[k + 1];
                V[k] = (ES2[k] - 1 / (m[k] * m[k])) + lES3 / (3 * a * a * b)
                        + lES2 * (2 * M2[k + 1] - lES2) / (4 * a * a * b * b) + lES2 * M2[k] / (2 * a * a * a * b);
            }
            res.put("varSojournTime", new Matrix(V));
        }
        res.put("analyzer", "exact:M/G/1-prio-hol");
        return res;
    }
}

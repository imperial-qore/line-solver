/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.QRDecomposition;
import org.apache.commons.math3.linear.RealVector;
import org.apache.commons.math3.util.FastMath;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineNumericalException;
import jline.lang.processes.Distribution;

import static jline.api.qsys.QsysNumerics.*;
import static jline.io.InputOutput.line_warning;

/**
 * Exact M/G/1/K/K finite-source queue (Takacs 1962): K sources with Exp(alpha)
 * operating times and one FCFS server with a general service law. The idle
 * probability P0 is Takacs' closed form in the LST values B*(k alpha); the
 * queue-length distribution comes from the chain embedded at departures,
 * whose transition probabilities are alternating sums of the same LST values.
 *
 * <p>Java twin of {@code matlab/src/api/qsys/qsys_mg1kk.m}.
 */
public final class Qsys_mg1kk {

    private Qsys_mg1kk() {}

    /** Service law given as a Distribution. */
    public static Map<String, Object> qsys_mg1kk(double alpha, int K, Distribution svc) {
        if (svc == null) {
            throw new LineException("svc must be a Distribution or an LST function handle");
        }
        return solve(alpha, K, svc::evalLST, svc.getMean(), false);
    }

    /** Service law given by its LST and mean ES. */
    public static Map<String, Object> qsys_mg1kk(double alpha, int K, DoubleUnaryOperator lst, double ES) {
        return qsys_mg1kk(alpha, K, lst, ES, false);
    }

    /**
     * Service law given by its LST and mean ES; with {@code meansOnly} the
     * departure-epoch chain is skipped. The means are the Takacs sum and never
     * read it, so a caller wanting only them (the MVA finite-source analyzer)
     * pays O(K) rather than O(K^3) and gets no accuracy warning;
     * queueLengthDist, arrivalDist and varQueueLength are then NaN, as when
     * the chain is withdrawn.
     */
    public static Map<String, Object> qsys_mg1kk(double alpha, int K, DoubleUnaryOperator lst, double ES,
                                                 boolean meansOnly) {
        if (lst == null) {
            throw new LineException("svc must be a Distribution or an LST function handle");
        }
        if (!(ES > 0)) {
            throw new LineException("with an LST handle the mean service time ES must be given");
        }
        return solve(alpha, K, lst, ES, meansOnly);
    }

    private static Map<String, Object> solve(double alpha, int K, DoubleUnaryOperator lst, double ES,
                                             boolean meansOnly) {
        if (!(alpha > 0) || Double.isInfinite(alpha)) {
            throw new LineException("alpha must be a positive real scalar");
        }
        if (K < 1) {
            throw new LineException("K must be a positive integer");
        }
        double[] Bs = new double[K + 1];
        for (int k = 0; k <= K; k++) {
            Bs[k] = lst.applyAsDouble(k * alpha);
        }
        double[] cK = binomRow(K - 1);
        double Bn = 1, S = 1;
        for (int nn = 1; nn <= K - 1; nn++) {
            Bn = Bn * (1 - Bs[nn]) / Bs[nn];
            S = S + cK[nn] * Bn;
        }
        double P0 = 1 / (1 + K * alpha * ES * S);
        double X = (1 - P0) / ES;
        double ET = K / X - 1 / alpha;
        double EW = ET - ES;

        Map<String, Object> result = new LinkedHashMap<String, Object>();
        result.put("meanQueueLength", X * ET);
        result.put("varQueueLength", Double.NaN);
        result.put("meanQueueLengthQ", X * EW);
        result.put("meanWaitingTime", EW);
        result.put("meanSojournTime", ET);
        result.put("throughput", X);
        result.put("utilization", 1 - P0);
        result.put("meanOperating", K - X * ET);
        double[] nanDist = new double[K + 1];
        double[] nanArr = new double[K];
        java.util.Arrays.fill(nanDist, Double.NaN);
        java.util.Arrays.fill(nanArr, Double.NaN);
        result.put("queueLengthDist", row(nanDist));
        result.put("arrivalDist", row(nanArr));
        result.put("analyzer", String.format("exact:M/G/1/%d/%d", K, K));
        if (meansOnly) {
            return result;
        }

        // binomial rows 0..K-1, once: the chain reads them O(K^3) times
        double[][] Cb = new double[K][];
        for (int n = 0; n < K; n++) {
            Cb[n] = binomRow(n);
        }
        double[][] P = new double[K][K];
        for (int j = 0; j <= K - 1; j++) {
            int nop, base;
            if (j == 0) {
                nop = K - 1;
                base = 0;
            } else {
                nop = K - j;
                base = j - 1;
            }
            for (int i = 0; i <= nop; i++) {
                double acc = 0;
                for (int l = 0; l <= i; l++) {
                    acc += ((l % 2 == 0) ? 1 : -1) * Cb[i][l] * Bs[nop - i + l];
                }
                P[j][base + i] += Cb[nop][i] * acc;
            }
        }
        for (int j = 0; j < K; j++) {
            double rs = 0;
            for (int i = 0; i < K; i++) {
                P[j][i] = FastMath.max(P[j][i], 0);
                rs += P[j][i];
            }
            for (int i = 0; i < K; i++) {
                P[j][i] /= rs;
            }
        }
        double[][] A = new double[K + 1][K];
        for (int r = 0; r < K; r++) {
            for (int s = 0; s < K; s++) {
                A[r][s] = P[s][r] - (r == s ? 1 : 0);
            }
        }
        for (int s = 0; s < K; s++) {
            A[K][s] = 1;
        }
        double[] b = new double[K + 1];
        b[K] = 1;
        RealVector piv = new QRDecomposition(new Array2DRowRealMatrix(A, false)).getSolver()
                .solve(new ArrayRealVector(b, false));
        double[] Pi = piv.toArray();
        double[] pn = new double[K + 1];
        double sum = 0;
        for (int n = 0; n < K; n++) {
            pn[n] = X * Pi[n] / ((K - n) * alpha);
            sum += pn[n];
        }
        pn[K] = 1 - sum;
        if (FastMath.abs(pn[0] - P0) > 1e-6 * FastMath.max(P0, 1e-12) || pn[K] < -1e-9) {
            // the means above are the Takacs sum of positive terms and do not
            // read the chain, so only the distribution is withdrawn
            line_warning("Qsys_mg1kk", String.format(
                    "the embedded-chain distribution disagrees with the Takacs P_0 (%g vs %g): the "
                            + "alternating arrival sums lost accuracy at K=%d; queueLengthDist, arrivalDist "
                            + "and varQueueLength are returned as NaN, the means are unaffected.", pn[0], P0, K));
            java.util.Arrays.fill(pn, Double.NaN);
            java.util.Arrays.fill(Pi, Double.NaN);
        } else {
            pn[K] = FastMath.max(pn[K], 0);
        }
        double m1 = 0, m2 = 0;
        for (int n = 0; n <= K; n++) {
            m1 += n * pn[n];
            m2 += (double) n * n * pn[n];
        }
        result.put("varQueueLength", m2 - m1 * m1);
        result.put("queueLengthDist", row(pn));
        result.put("arrivalDist", row(Pi));
        return result;
    }
}

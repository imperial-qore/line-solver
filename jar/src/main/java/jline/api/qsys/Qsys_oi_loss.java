/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.qsys;

import java.util.Arrays;
import java.util.function.ToDoubleFunction;

/**
 * Exact steady state of an order-independent (OI) LOSS queue.
 *
 * <p>Port of {@code matlab/src/api/qsys/qsys_oi_loss.m}. Poisson arrivals of R
 * classes at rates lambda, a permutation-invariant total service rate mu(n) of
 * the per-class count vector, at most K jobs in total and at most Kr[r] of
 * class r; an arrival that would breach a limit is lost.
 *
 * <p>Truncating an OI queue destroys quasi-reversibility but not the product
 * form of the truncated chain: the stationary law is the unrestricted OI law
 * renormalized over the admissible set A = {n : sum(n) &lt;= K, n &lt;= Kr}
 * (Berezner, Kriel, Krzesinski 1995, Sec. 6, total limit; Berezner and
 * Krzesinski 1996, per-type limits). With g(n) = Phi(n) prod_r lambda_r^{n_r},
 * <pre>
 *   g(0) = 1,  g(n) = (1/mu(n)) sum_{r: n_r&gt;0} lambda_r g(n - e_r),  n in A,
 * </pre>
 * and by PASTA the class-r blocking probability is
 * B_r = P(sum(n) = K or n_r = Kr[r]). The queue is exact only IN ISOLATION: a
 * loss OI queue is not quasi-reversible, so it does not compose into a
 * product-form network.
 */
public final class Qsys_oi_loss {
    private Qsys_oi_loss() {}

    /** Steady-state measures of the OI loss queue. */
    public static final class Result {
        /** (R) mean number of class-r jobs. */
        public final double[] Q;
        /** (R) mean number of class-r jobs in service. */
        public final double[] Usir;
        /** (R) blocking (loss) probability seen by a class-r arrival. */
        public final double[] B;
        /** (R) admitted throughput lambda_r (1 - B_r). */
        public final double[] Xadm;
        /** probability of the empty station. */
        public final double P0;

        public Result(double[] Q, double[] Usir, double[] B, double[] Xadm, double P0) {
            this.Q = Q;
            this.Usir = Usir;
            this.B = B;
            this.Xadm = Xadm;
            this.P0 = P0;
        }
    }

    /** Total limit only (no per-class limits). */
    public static Result qsys_oi_loss(double[] lambda, ToDoubleFunction<int[]> mu, double K) {
        return qsys_oi_loss(lambda, mu, K, null);
    }

    /**
     * @param lambda (R) arrival rates (&gt;= 0)
     * @param mu     total rate mu(n) on the per-class count vector
     * @param K      total limit (infinite for none)
     * @param Kr     (R) per-class limits (infinite for none); null for none.
     *               At least one limit must make A finite for every class with
     *               lambda_r &gt; 0.
     * @return the loss-queue measures
     */
    public static Result qsys_oi_loss(double[] lambda, ToDoubleFunction<int[]> mu, double K, double[] Kr) {
        if (mu == null) {
            throw new IllegalArgumentException("qsys_oi_loss: mu must be a rate function mu(n) on the per-class count vector.");
        }
        int R = lambda.length;
        if (Kr == null) {
            Kr = new double[R];
            Arrays.fill(Kr, Double.POSITIVE_INFINITY);
        }
        if (Kr.length != R) {
            throw new IllegalArgumentException("qsys_oi_loss: Kr must have one entry per class.");
        }
        int[] dims = new int[R];
        int[] strides = new int[R];
        int ngrid = 1;
        for (int r = 0; r < R; r++) {
            if (!Double.isFinite(lambda[r]) || lambda[r] < 0) {
                throw new IllegalArgumentException("qsys_oi_loss: lambda must be finite and nonnegative.");
            }
            double ext = Math.min(Kr[r], K);
            if (lambda[r] <= 0) {
                ext = 0;
            }
            if (!Double.isFinite(ext)) {
                throw new IllegalArgumentException("qsys_oi_loss: the admissible set is infinite: give a finite total "
                        + "limit K or a finite limit for every class with traffic.");
            }
            dims[r] = (int) Math.round(ext) + 1;
            strides[r] = ngrid;
            ngrid *= dims[r];
        }
        final int[][] counts = new int[ngrid][R];
        final int[] tot = new int[ngrid];
        Integer[] ord = new Integer[ngrid];
        for (int k = 0; k < ngrid; k++) {
            int s = 0;
            for (int r = 0; r < R; r++) {
                counts[k][r] = (k / strides[r]) % dims[r];
                s += counts[k][r];
            }
            tot[k] = s;
            ord[k] = k;
        }
        Arrays.sort(ord, new java.util.Comparator<Integer>() {
            @Override
            public int compare(Integer x, Integer y) {
                return Integer.compare(tot[x], tot[y]);
            }
        });
        double[] g = new double[ngrid];
        double[][] xi = new double[ngrid][R];
        double[] muv = new double[ngrid];
        g[0] = 1.0;
        for (int kk = 1; kk < ngrid; kk++) {
            int k = ord[kk];
            if (tot[k] > K) {
                continue;
            }
            int[] n = counts[k];
            muv[k] = mu.applyAsDouble(n.clone());
            if (!(muv[k] > 0) || !Double.isFinite(muv[k])) {
                throw new IllegalArgumentException(String.format("qsys_oi_loss: mu(n) must be positive and finite on "
                        + "every admissible nonempty state (got %g at n = %s).", muv[k], Arrays.toString(n)));
            }
            double s = 0;
            for (int r = 0; r < R; r++) {
                if (n[r] > 0) s += lambda[r] * g[k - strides[r]];
            }
            g[k] = s / muv[k];
            for (int j = 0; j < R; j++) {
                double t = 0;
                for (int r = 0; r < R; r++) {
                    if (n[r] > 0) t += lambda[r] * xi[k - strides[r]][j];
                }
                if (n[j] > 0) {
                    int kj = k - strides[j];
                    if (muv[k] - muv[kj] > 1e-12 * Math.max(1, muv[k])) {
                        t += lambda[j] * g[kj];
                    }
                }
                xi[k][j] = t / muv[k];
            }
        }
        double Gt = 0;
        for (int k = 0; k < ngrid; k++) Gt += g[k];
        double[] Q = new double[R];
        double[] Usir = new double[R];
        double[] B = new double[R];
        double[] Xadm = new double[R];
        for (int k = 0; k < ngrid; k++) {
            double p = g[k] / Gt;
            boolean adm = tot[k] <= K;
            for (int r = 0; r < R; r++) {
                Q[r] += counts[k][r] * p;
                Usir[r] += xi[k][r];
                if (adm && (tot[k] >= K || counts[k][r] >= Kr[r])) {
                    B[r] += p;
                }
            }
        }
        for (int r = 0; r < R; r++) {
            Usir[r] /= Gt;
            Xadm[r] = lambda[r] * (1 - B[r]);
        }
        return new Result(Q, Usir, B, Xadm, g[0] / Gt);
    }
}

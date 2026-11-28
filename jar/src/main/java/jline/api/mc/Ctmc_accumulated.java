/**
 * Accumulated state occupancy of a CTMC over [0,t] by uniformisation
 *
 * Computes L(t) = \int_0^t pi0*exp(Q*s) ds, so that L(t)*r is the expected reward
 * E[\int_0^t r(X(s)) ds] accumulated by a rate-reward vector r and L(t)*r/t its time
 * average (the interval availability for an up-state indicator); sum(L(t)) = t
 * (Reibman and Trivedi 1989; Haverkort 1998, sec. 15.2.4). Twin of MATLAB
 * ctmc_accumulated.m.
 *
 * Several nondecreasing time points are marched one interval at a time through
 * L(t1+t2) = L(t1) + \int_0^t2 pi(t1)*exp(Q*s) ds. On each interval of length h,
 * with q = 1.1*max|q_ii| and P = I + Q/q as in {@link Ctmc_uniformization},
 * \int_0^h v*exp(Q*s) ds = (1/q) sum_j (1 - W_j(qh)) v*P^j, truncated at the first K
 * where both the Poisson tail 1-W_K and the relative integral mass left out,
 * (qh - sum_{j<=K}(1-W_j))/(qh), are at most tol. An interval with qh > 500 is split
 * into equal segments, as in {@link Ctmc_timeaverage}, and each segment endpoint is
 * rescaled to the mass of its starting vector so truncation loss does not compound.
 *
 * @since LINE 3.0
 */
package jline.api.mc;

import jline.util.matrix.Matrix;

public final class Ctmc_accumulated {
    private Ctmc_accumulated() {}

    private static final double MAX_QT_PER_SEGMENT = 500.0;

    /** Outcome: L and piT have one row per time point; kmax is the deepest truncation. */
    public static final class Result {
        public final Matrix L;
        public final Matrix piT;
        public final int kmax;

        Result(Matrix L, Matrix piT, int kmax) {
            this.L = L;
            this.piT = piT;
            this.kmax = kmax;
        }
    }

    public static Result ctmc_accumulated(Matrix pi0, Matrix Q, double[] t) {
        return ctmc_accumulated(pi0, Q, t, 1e-12, -1);
    }

    public static Result ctmc_accumulated(Matrix pi0, Matrix Q, double t) {
        return ctmc_accumulated(pi0, Q, new double[]{t}, 1e-12, -1);
    }

    /**
     * @param pi0     initial distribution (n entries)
     * @param Q       infinitesimal generator
     * @param t       nonempty, finite, nonnegative, nondecreasing time points
     * @param tol     truncation tolerance (<= 0 selects 1e-12)
     * @param maxiter cap on the truncation depth per segment (<= 0 for the
     *                max(100, ceil(qh+10*sqrt(qh)+20)) rule of Ctmc_uniformization)
     */
    public static Result ctmc_accumulated(Matrix pi0, Matrix Q, double[] t, double tol, int maxiter) {
        if (tol <= 0) tol = 1e-12;
        int n = Q.getNumRows();
        if (t == null || t.length == 0) {
            throw new IllegalArgumentException("t must be a nonempty vector of finite, nonnegative, nondecreasing time points");
        }
        for (int k = 0; k < t.length; k++) {
            if (Double.isNaN(t[k]) || Double.isInfinite(t[k]) || t[k] < 0 || (k > 0 && t[k] < t[k - 1])) {
                throw new IllegalArgumentException("t must be a nonempty vector of finite, nonnegative, nondecreasing time points");
            }
        }
        if (pi0.getNumElements() != n) {
            throw new IllegalArgumentException("pi0 has " + pi0.getNumElements() + " entries but Q has " + n + " states");
        }
        double qmax = 0;
        for (int i = 0; i < n; i++) qmax = Math.max(qmax, Math.abs(Q.get(i, i)));
        double q = 1.1 * qmax;
        Matrix Ps = null;
        if (q > 0) {
            Ps = Matrix.eye(n).add(1.0 / q, Q);
        }
        double[] v = new double[n];
        for (int i = 0; i < n; i++) v[i] = pi0.get(i);
        double[] acc = new double[n];
        Matrix L = new Matrix(t.length, n);
        Matrix piT = new Matrix(t.length, n);
        int[] kmax = new int[]{0};
        double tprev = 0;
        for (int k = 0; k < t.length; k++) {
            double h = t[k] - tprev;
            double[] dL = new double[n];
            v = interval(v, Ps, q, h, tol, maxiter, dL, kmax);
            for (int i = 0; i < n; i++) {
                acc[i] += dL[i];
                L.set(k, i, acc[i]);
                piT.set(k, i, v[i]);
            }
            tprev = t[k];
        }
        return new Result(L, piT, kmax[0]);
    }

    /** Adds \int_0^h v*exp(Q*s) ds into Lh and returns v*exp(Q*h). */
    private static double[] interval(double[] v, Matrix Ps, double q, double h, double tol, int maxiter,
                                     double[] Lh, int[] kmax) {
        int n = v.length;
        if (h == 0) return v.clone();
        if (q == 0) {
            for (int i = 0; i < n; i++) Lh[i] += h * v[i];
            return v.clone();
        }
        double qt = q * h;
        if (qt > MAX_QT_PER_SEGMENT) {
            int nSeg = (int) Math.ceil(qt / MAX_QT_PER_SEGMENT);
            double hs = h / nSeg;
            double[] cur = v;
            for (int seg = 0; seg < nSeg; seg++) {
                cur = interval(cur, Ps, q, hs, tol, maxiter, Lh, kmax);
            }
            return cur;
        }
        int cap = maxiter > 0 ? maxiter : (int) Math.max(100, Math.ceil(qt + 10 * Math.sqrt(qt) + 20));
        double w = Math.exp(-qt);
        double tail = -Math.expm1(-qt);
        double S = tail;
        int K = 0;
        while (K < cap && !(tail <= tol && (qt - S) <= tol * qt)) {
            K++;
            w = w * qt / K;
            tail = Math.max(tail - w, 0.0);
            S += tail;
        }
        kmax[0] = Math.max(kmax[0], K);
        w = Math.exp(-qt);
        tail = -Math.expm1(-qt);
        Matrix P = new Matrix(1, n);
        for (int i = 0; i < n; i++) P.set(0, i, v[i]);
        double[] vEnd = new double[n];
        double[] Lsum = new double[n];
        for (int i = 0; i < n; i++) {
            vEnd[i] = w * v[i];
            Lsum[i] = tail * v[i];
        }
        for (int j = 1; j <= K; j++) {
            P = P.mult(Ps);
            w = w * qt / j;
            tail = Math.max(tail - w, 0.0);
            for (int i = 0; i < n; i++) {
                double pj = P.get(0, i);
                vEnd[i] += w * pj;
                Lsum[i] += tail * pj;
            }
        }
        // The truncated series loses at most tol of the mass of v; restoring it keeps
        // that loss from compounding over the segments of a long horizon
        double sv = 0, se = 0;
        for (int i = 0; i < n; i++) { sv += v[i]; se += vEnd[i]; }
        if (se != 0 && sv != 0) {
            double c = sv / se;
            for (int i = 0; i < n; i++) vEnd[i] *= c;
        }
        for (int i = 0; i < n; i++) Lh[i] += Lsum[i] / q;
        return vEnd;
    }
}

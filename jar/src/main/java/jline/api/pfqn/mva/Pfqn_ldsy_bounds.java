/**
 * @file Shanthikumar-Yao (1988) throughput bounds for queue-dependent rates
 *
 * J. G. Shanthikumar, D. D. Yao, "Throughput Bounds for Closed Queueing
 * Networks with Queue-Dependent Service Rates", Perform. Eval. 9 (1988)
 * 69-78. Ported at parity from MATLAB pfqn_ldsy_bounds.m.
 *
 * @since LINE 3.0
 */
package jline.api.pfqn.mva;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.matrix.Matrix;
import org.apache.commons.math3.util.FastMath;

public final class Pfqn_ldsy_bounds {
    private Pfqn_ldsy_bounds() {}

    /** Every individual bound of {@link #pfqn_ldsy_bounds}, NaN when inapplicable. */
    public static final class Result {
        /** Largest applicable lower bound. */
        public double Xlo;
        /** Smallest applicable upper bound. */
        public double Xhi;
        /** Thm 3.1 lower bound (minimum-rate fixed-rate network). */
        public double thm31_lo = Double.NaN;
        /** Thm 3.1 upper bound (maximum-rate fixed-rate network). */
        public double thm31_hi = Double.NaN;
        /** Thm 3.2 lower bound (nondecreasing rates, population reduction). */
        public double thm32_lo = Double.NaN;
        /** Thm 3.3 lower bound (linear envelope). */
        public double thm33_lo = Double.NaN;
        /** Thm 3.3 upper bound (linear envelope). */
        public double thm33_hi = Double.NaN;
        /** Thm 4.2 lower bound (multiserver disaggregation). */
        public double thm42_lo = Double.NaN;
        /** Uncapped balanced-load bound UB(Kopt) of Sec. 4.2, as the paper reports it. */
        public double sec42_bjb = Double.NaN;
        /** Sec. 4.2 upper bound, capped by the bottleneck. */
        public double sec42_hi = Double.NaN;
        /** Common replication factor K chosen by the Sec. 4.2 scan. */
        public double Kopt = Double.NaN;
    }

    /**
     * Shanthikumar-Yao bounds. Station i at population n has demand
     * L(i)/mu(i,n). A station whose scaling is mu(i,1)*n for every n &lt;= N is an
     * infinite server on the reachable range and is moved into Z exactly. Then
     * Thm 3.1 (both sides), Thm 3.2 (lower, nondecreasing rates), Thm 3.3 (both
     * sides, closed form), Thm 4.2 (lower, c-server stations) and Sec. 4.2
     * (upper, K-replication with the stop-when-it-stops-improving scan).
     *
     * @param L  base demands (M x 1)
     * @param N  population (&gt;= 1)
     * @param Z  total think time of the infinite-server stations (&gt;= 0)
     * @param mu rate scaling (M x Nmu), the pfqn_mvald convention; columns beyond
     *           Nmu repeat the last one. Null means ones.
     * @return every bound, with Xlo/Xhi the tightest applicable pair
     */
    public static Result pfqn_ldsy_bounds(Matrix L, int N, double Z, Matrix mu) {
        int M = L.getNumElements();
        if (N < 1) {
            throw new LineInputException(ErrorId.input("Invalid"), "pfqn_ldsy_bounds needs N >= 1.");
        }
        double[][] m = new double[M][N];
        if (mu == null || mu.isEmpty()) {
            for (int i = 0; i < M; i++) {
                for (int n = 0; n < N; n++) m[i][n] = 1.0;
            }
        } else {
            if (mu.getNumRows() != M) {
                throw new LineInputException(ErrorId.input("Invalid"),
                        "pfqn_ldsy_bounds: mu must have one row per station.");
            }
            int w = mu.getNumCols();
            for (int i = 0; i < M; i++) {
                for (int n = 0; n < N; n++) m[i][n] = mu.get(i, Math.min(n, w - 1));
            }
        }
        for (int i = 0; i < M; i++) {
            for (int n = 0; n < N; n++) {
                if (Double.isNaN(m[i][n]) || Double.isInfinite(m[i][n]) || m[i][n] <= 0) {
                    throw new LineInputException(ErrorId.input("Invalid"),
                            "pfqn_ldsy_bounds: rate scalings must be finite and positive.");
                }
            }
        }
        final double tol = 1e-12;
        // keep stations with positive demand; an infinite server on 1..N is a delay
        int Ms = 0;
        double[] Lk = new double[M];
        double[][] mk = new double[M][];
        for (int i = 0; i < M; i++) {
            if (!(L.get(i) > 0)) continue;
            boolean isinf = true;
            for (int n = 0; n < N; n++) {
                double lin = m[i][0] * (n + 1);
                if (!(FastMath.abs(m[i][n] - lin) <= tol * lin)) {
                    isinf = false;
                    break;
                }
            }
            if (isinf) {
                Z += L.get(i) / m[i][0];
            } else {
                Lk[Ms] = L.get(i);
                mk[Ms] = m[i];
                Ms++;
            }
        }
        Result info = new Result();
        if (Ms == 0) {
            if (Z <= 0) {
                throw new LineInputException(ErrorId.input("Invalid"),
                        "pfqn_ldsy_bounds needs a station with positive demand or a positive think time.");
            }
            double X = N / Z;
            info.thm31_lo = X;
            info.thm31_hi = X;
            info.thm33_lo = X;
            info.thm33_hi = X;
            info.Xlo = X;
            info.Xhi = X;
            return info;
        }
        double[] muL = new double[Ms];
        double[] muU = new double[Ms];
        boolean[] isld = new boolean[Ms];
        boolean anyld = false;
        for (int i = 0; i < Ms; i++) {
            double lo = Double.POSITIVE_INFINITY;
            double hi = Double.NEGATIVE_INFINITY;
            for (int n = 0; n < N; n++) {
                lo = Math.min(lo, mk[i][n]);
                hi = Math.max(hi, mk[i][n]);
            }
            muL[i] = lo;
            muU[i] = hi;
            isld[i] = (hi - lo) > tol * hi;
            anyld |= isld[i];
        }
        double lowBest;
        double highBest;

        // Theorem 3.1
        double[] D = new double[Ms];
        for (int i = 0; i < Ms; i++) D[i] = Lk[i] / muL[i];
        info.thm31_lo = mvaX(D, N, Z);
        for (int i = 0; i < Ms; i++) D[i] = Lk[i] / muU[i];
        info.thm31_hi = mvaX(D, N, Z);
        lowBest = info.thm31_lo;
        highBest = info.thm31_hi;

        // Theorem 3.2 (nondecreasing rates)
        boolean nondecr = true;
        if (N > 1) {
            for (int i = 0; i < Ms && nondecr; i++) {
                for (int n = 1; n < N; n++) {
                    if (!(mk[i][n] - mk[i][n - 1] >= -tol * mk[i][n])) {
                        nondecr = false;
                        break;
                    }
                }
            }
        }
        if (nondecr) {
            int A = 0;
            for (int i = 0; i < Ms; i++) {
                for (int n = 0; n < N; n++) {
                    if (mk[i][n] >= muU[i] * (1 - tol)) {
                        A += n;
                        break;
                    }
                }
            }
            if (A < N) {
                for (int i = 0; i < Ms; i++) D[i] = Lk[i] / muU[i];
                info.thm32_lo = mvaX(D, N - A, Z);
                lowBest = Math.max(lowBest, info.thm32_lo);
            }
        }

        // Theorem 3.3 (closed form)
        double sHi = 0.0;
        double sLo = 0.0;
        for (int i = 0; i < Ms; i++) {
            double rmax = Double.NEGATIVE_INFINITY;
            double rmin = Double.POSITIVE_INFINITY;
            for (int n = 0; n < N; n++) {
                double ratio = N * mk[i][n] / (n + 1);
                rmax = Math.max(rmax, ratio);
                rmin = Math.min(rmin, ratio);
            }
            sHi += Lk[i] / rmax;
            sLo += Lk[i] / rmin;
        }
        info.thm33_hi = 1.0 / (sHi + Z / N);
        info.thm33_lo = 1.0 / (sLo + Z / N);
        lowBest = Math.max(lowBest, info.thm33_lo);
        highBest = Math.min(highBest, info.thm33_hi);

        // Theorem 4.2 (c-server stations)
        boolean[] isms = new boolean[Ms];
        int[] cvec = new int[Ms];
        boolean anyms = false;
        for (int i = 0; i < Ms; i++) {
            int c = (int) FastMath.round(mk[i][N - 1] / mk[i][0]);
            if (c > 1 && c < N) {
                boolean ok = true;
                for (int n = 0; n < N; n++) {
                    double cap = Math.min(n + 1, c);
                    if (!(FastMath.abs(mk[i][n] / mk[i][0] - cap) <= tol * cap)) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    isms[i] = true;
                    cvec[i] = c;
                    anyms = true;
                }
            }
        }
        if (anyms) {
            double[] Dq = new double[Ms];
            for (int i = 0; i < Ms; i++) Dq[i] = Lk[i] / muL[i];   // Thm 3.1 step at the other LD stations
            double Zq = Z;
            for (int i = 0; i < Ms; i++) {
                if (isms[i]) {
                    double m1 = mk[i][0];
                    int c = cvec[i];
                    Dq[i] = Lk[i] / (c * m1);
                    Zq += Lk[i] * (c - 1) / (c * m1);
                }
            }
            info.thm42_lo = mvaX(Dq, N, Zq);
            lowBest = Math.max(lowBest, info.thm42_lo);
        }

        // Section 4.2 upper bound over a common K, scanned from K = 1 until the
        // balanced-load bound UB(K) ceases to improve; every scanned K is valid
        // and further capped by the bottleneck of its network.
        if (anyld) {
            double prevUb = Double.POSITIVE_INFINITY;
            int Kopt = 1;
            double best = Double.POSITIVE_INFINITY;
            for (int K = 1; K <= N; K++) {
                double[] uc = sec42(Lk, mk, isld, Ms, K, N);
                best = Math.min(best, Math.min(uc[0], uc[1]));
                if (uc[0] >= prevUb) {
                    break;
                }
                prevUb = uc[0];
                Kopt = K;
            }
            info.sec42_bjb = prevUb;
            info.sec42_hi = best;
            info.Kopt = Kopt;
            highBest = Math.min(highBest, best);
        }
        info.Xlo = lowBest;
        info.Xhi = highBest;
        return info;
    }

    /** Fixed-rate network (mu = ones). */
    public static Result pfqn_ldsy_bounds(Matrix L, int N, double Z) {
        return pfqn_ldsy_bounds(L, N, Z, null);
    }

    /**
     * Exact throughput of a single-class closed network of fixed-rate single
     * servers with demands D and think time Z (Reiser-Lavenberg MVA).
     */
    private static double mvaX(double[] D, int N, double Z) {
        double[] Q = new double[D.length];
        double X = 0.0;
        double[] R = new double[D.length];
        for (int n = 1; n <= N; n++) {
            double s = 0.0;
            for (int i = 0; i < D.length; i++) {
                R[i] = D[i] * (1 + Q[i]);
                s += R[i];
            }
            X = n / (Z + s);
            for (int i = 0; i < D.length; i++) Q[i] = X * R[i];
        }
        return X;
    }

    /**
     * Section 4.2: every load-dependent station becomes K single servers of rate
     * max_n (n+K-1) mu(n)/n. Returns {UB(K), 1/Dmax}.
     */
    private static double[] sec42(double[] L, double[][] mu, boolean[] isld, int Ms, int K, int N) {
        int nfix = 0;
        int nld = 0;
        double sumFix = 0.0;
        double sumLd = 0.0;
        double Dmax = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < Ms; i++) {
            if (!isld[i]) {
                // a station whose rate is constant on 1..N serves at that rate, not at 1
                double Dfix = L[i] / mu[i][0];
                nfix++;
                sumFix += Dfix;
                Dmax = Math.max(Dmax, Dfix);
            } else {
                nld++;
                double muStar = Double.NEGATIVE_INFINITY;
                for (int n = 0; n < N; n++) {
                    double nn = n + 1;
                    muStar = Math.max(muStar, (nn + K - 1) * mu[i][n] / nn);
                }
                double Dk = L[i] / muStar;
                sumLd += Dk;
                Dmax = Math.max(Dmax, Dk);
            }
        }
        double Mtot = nfix + (double) K * nld;
        double Dtot = sumFix + K * sumLd;
        double ub = N / (Dtot + (N - 1) * Dtot / Mtot);
        return new double[]{ub, 1.0 / Dmax};
    }
}

/**
 * @file Loss Network Analysis via Monte Carlo Importance-Sampling Summation
 *
 * @since LINE 3.0
 */
package jline.api.lossn;

import java.util.Random;

import org.apache.commons.math3.special.Erf;
import org.apache.commons.math3.util.FastMath;

import jline.io.Ret;
import jline.util.Maths;
import jline.util.matrix.Matrix;

/**
 * Monte Carlo importance-sampling summation for loss networks, after
 * Ross and Wang, "Monte Carlo Summation Applied to Product-Form Loss
 * Networks", Probability in the Engineering and Informational Sciences,
 * 6 (1992), 323-348.
 *
 * Estimates the product-form normalization constant g(C) and per-class
 * blocking probabilities with confidence intervals. Unlike the Erlang
 * fixed point, no link-independence assumption is made and the estimator
 * is consistent.
 */
public final class Lossn_mci {
    private Lossn_mci() {}

    /**
     * Options of {@link #lossn_mci(Matrix, Matrix, Matrix, Options)}, mirroring
     * the fields of the MATLAB options struct.
     */
    public static final class Options {
        /** Number of Monte Carlo samples (default 1e5). */
        public int samples = 100000;
        /** Importance-sampling parameters (1xR), or null for the Section 3.4 heuristic. */
        public Matrix gamma = null;
        /** RNG seed; a negative value draws a nondeterministic seed. */
        public long seed = -1L;
        /** Confidence-interval significance level (default 0.05). */
        public double alpha = 0.05;
        /** Revenue per call and unit time (1xR); when set, adds the revenue sensitivity. */
        public Matrix revenue = null;

        public Options copy() {
            Options o = new Options();
            o.samples = samples;
            o.gamma = gamma;
            o.seed = seed;
            o.alpha = alpha;
            o.revenue = revenue;
            return o;
        }
    }

    /**
     * Monte Carlo importance-sampling summation for loss networks.
     *
     * <p>Besides the class blocking and its confidence intervals, the result
     * always carries linkLossPoint (JxR), the blocking of route r on link j
     * alone, E(j,r) = 1 - g(C - A(j,r) e_j)/g(C), from the same samples. With
     * options.revenue set (revenue w_k per route-k call and unit time) it also
     * carries the revenue rate W, the revenue sensitivity dW/dnu with
     * delta-method confidence intervals (Ross 1995, Sec. 6.3:
     * dW/dnu_l = Cov(X_l, r(X))/nu_l with r(n) = sum_k w_k n_k), and the route
     * and link implied costs W(C) - W(C - A e_k) and W(C) - W(C - A(j,k) e_j).</p>
     *
     * @param nuVec   Offered load per class (1xR).
     * @param Amat    Circuit requirement of link j for class r (JxR).
     * @param cVec    Link capacity (Jx1).
     * @param options Sampling options; null for the defaults.
     */
    public static Ret.lossnMCI lossn_mci(Matrix nuVec, Matrix Amat, Matrix cVec, Options options) {
        Options o = (options == null) ? new Options() : options;
        return lossn_mci(nuVec, Amat, cVec, o.samples, o.gamma, o.seed, o.alpha, o.revenue);
    }

    /**
     * Monte Carlo importance-sampling summation for loss networks.
     *
     * @param nuVec   Offered load per class (1xR).
     * @param Amat    Circuit requirement of link j for class r (JxR).
     * @param cVec    Link capacity (Jx1).
     * @param samples Number of Monte Carlo samples.
     * @param gammaVec Importance-sampling parameters (1xR), or null for the
     *                 Section 3.4 heuristic.
     * @param seed    RNG seed; use a negative value for a nondeterministic seed.
     * @param alpha   Confidence-interval significance level (e.g. 0.05).
     */
    public static Ret.lossnMCI lossn_mci(Matrix nuVec, Matrix Amat, Matrix cVec,
                                         int samples, Matrix gammaVec, long seed, double alpha) {
        return lossn_mci(nuVec, Amat, cVec, samples, gammaVec, seed, alpha, null);
    }

    /**
     * Monte Carlo importance-sampling summation for loss networks, with the
     * revenue sensitivity when a revenue vector is given.
     *
     * @param nuVec   Offered load per class (1xR).
     * @param Amat    Circuit requirement of link j for class r (JxR).
     * @param cVec    Link capacity (Jx1).
     * @param samples Number of Monte Carlo samples.
     * @param gammaVec Importance-sampling parameters (1xR), or null for the
     *                 Section 3.4 heuristic.
     * @param seed    RNG seed; use a negative value for a nondeterministic seed.
     * @param alpha   Confidence-interval significance level (e.g. 0.05).
     * @param revenueVec Revenue per call and unit time (1xR), or null.
     */
    public static Ret.lossnMCI lossn_mci(Matrix nuVec, Matrix Amat, Matrix cVec,
                                         int samples, Matrix gammaVec, long seed, double alpha,
                                         Matrix revenueVec) {
        double[] nu = nuVec.toArray1D();
        double[][] A = Amat.toArray2D();
        double[] C = cVec.toArray1D();
        int R = nu.length;
        int J = C.length;
        if (A.length != J || A[0].length != R) {
            throw new RuntimeException("A must be J x R (" + J + " x " + R + ")");
        }
        int S = samples;
        Random rng = (seed < 0) ? new Random() : new Random(seed);

        // Per-class maximum feasible occupancy N_r = min_j floor(C_j/A_jr)
        int[] N = new int[R];
        for (int k = 0; k < R; k++) {
            double best = Double.POSITIVE_INFINITY;
            boolean any = false;
            for (int j = 0; j < J; j++) {
                if (A[j][k] > 0) {
                    any = true;
                    best = FastMath.min(best, FastMath.floor(C[j] / A[j][k]));
                }
            }
            N[k] = any ? (int) best : 0;
        }

        // Importance-sampling parameters gamma (Section 3.4 heuristic)
        double[] gamma = new double[R];
        if (gammaVec != null) {
            gamma = gammaVec.toArray1D();
        } else {
            double delta = 0.0;
            for (int j = 0; j < J; j++) {
                double load = 0.0;
                for (int k = 0; k < R; k++) {
                    load += A[j][k] * nu[k];
                }
                delta = FastMath.max(delta, load / C[j]);
            }
            double base = FastMath.max(1.0 - 0.15 * (1.0 - delta), 1e-6);
            for (int k = 0; k < R; k++) {
                double bk = 0.0;
                for (int j = 0; j < J; j++) {
                    bk = FastMath.max(bk, A[j][k]);
                }
                gamma[k] = nu[k] * FastMath.pow(base, bk);
            }
        }
        for (int k = 0; k < R; k++) {
            gamma[k] = FastMath.max(gamma[k], 1e-300);
        }

        // Normalization constant c of the importance distribution (log space)
        // and per-class sampling CDFs.
        double log_c = 0.0;
        double[][] cdf = new double[R][];
        for (int k = 0; k < R; k++) {
            double[] logpmf = new double[N[k] + 1];
            for (int l = 0; l <= N[k]; l++) {
                logpmf[l] = l * FastMath.log(gamma[k]) - Maths.factln(l);
            }
            double lse = logsumexp(logpmf);
            log_c += lse;
            double[] ck = new double[N[k] + 1];
            double acc = 0.0;
            for (int l = 0; l <= N[k]; l++) {
                acc += FastMath.exp(logpmf[l] - lse);
                ck[l] = acc;
            }
            ck[N[k]] = 1.0;
            cdf[k] = ck;
        }

        double[] logratio = new double[R];
        for (int k = 0; k < R; k++) {
            logratio[k] = FastMath.log(nu[k]) - FastMath.log(gamma[k]);
        }

        // see _kb/03-api-layer.md for rationale (lossn/ section)
        int[][] V = new int[S][R];
        double[] logAlpha = new double[S];
        boolean[] inOmega = new boolean[S];
        boolean[][] inOmegaK = new boolean[S][R];
        double[][] AVs = new double[S][];   // A*n of every sample, kept for the link indicators
        double maxLaO = Double.NEGATIVE_INFINITY;
        boolean anyOmega = false;

        for (int s = 0; s < S; s++) {
            double la = 0.0;
            for (int k = 0; k < R; k++) {
                double u = rng.nextDouble();
                double[] ck = cdf[k];
                int v = 0;
                while (v < ck.length && u > ck[v]) {
                    v++;
                }
                if (v >= ck.length) {
                    v = ck.length - 1;
                }
                V[s][k] = v;
                la += v * logratio[k];
            }
            logAlpha[s] = la;
            // Feasibility: A*n <= C and A*n <= C - A_.k
            boolean feas = true;
            double[] AV = new double[J];
            for (int j = 0; j < J; j++) {
                double val = 0.0;
                for (int k = 0; k < R; k++) {
                    val += A[j][k] * V[s][k];
                }
                AV[j] = val;
                if (val > C[j]) {
                    feas = false;
                }
            }
            inOmega[s] = feas;
            AVs[s] = AV;
            for (int k = 0; k < R; k++) {
                boolean feasK = true;
                for (int j = 0; j < J; j++) {
                    if (AV[j] > C[j] - A[j][k]) {
                        feasK = false;
                        break;
                    }
                }
                inOmegaK[s][k] = feasK;
            }
            if (feas) {
                anyOmega = true;
                if (la > maxLaO) {
                    maxLaO = la;
                }
            }
        }

        // Normalization constant estimate g(C) = (c/S) sum alpha 1(Omega)
        double lG;
        if (!anyOmega) {
            lG = Double.NEGATIVE_INFINITY;
        } else {
            double acc = 0.0;
            for (int s = 0; s < S; s++) {
                if (inOmega[s]) {
                    acc += FastMath.exp(logAlpha[s] - maxLaO);
                }
            }
            lG = log_c + maxLaO + FastMath.log(acc) - FastMath.log(S);
        }

        // Ratio estimators with shifted weights for stability
        double M = anyOmega ? maxLaO : 0.0;
        double[] w = new double[S];
        double[] Z = new double[S];
        double sumZ = 0.0;
        for (int s = 0; s < S; s++) {
            w[s] = FastMath.exp(logAlpha[s] - M);
            Z[s] = inOmega[s] ? w[s] : 0.0;
            sumZ += Z[s];
        }
        double meanZ = sumZ / S;
        double varZ = sampleVar(Z, meanZ, S);

        double crit = FastMath.sqrt(2.0) * Erf.erfInv(1.0 - alpha);
        double[] accept = new double[R];
        double[] loss = new double[R];
        double[] qLen = new double[R];
        double[][] accCI = new double[R][2];
        double[][] lossCI = new double[R][2];

        for (int k = 0; k < R; k++) {
            double sumY = 0.0;
            double[] Y = new double[S];
            for (int s = 0; s < S; s++) {
                Y[s] = inOmegaK[s][k] ? w[s] : 0.0;
                sumY += Y[s];
            }
            double meanY = sumY / S;
            double phi;
            double half;
            if (meanZ <= 0) {
                phi = Double.NaN;
                half = Double.NaN;
            } else {
                phi = meanY / meanZ;
                double varY = sampleVar(Y, meanY, S);
                double cov = 0.0;
                for (int s = 0; s < S; s++) {
                    cov += (Y[s] - meanY) * (Z[s] - meanZ);
                }
                cov /= (S - 1);
                double sig2 = (varY - 2 * phi * cov + phi * phi * varZ) / (S * meanZ * meanZ);
                sig2 = FastMath.max(sig2, 0.0);
                half = crit * FastMath.sqrt(sig2);
            }
            accept[k] = phi;
            loss[k] = 1.0 - phi;
            qLen[k] = nu[k] * phi;
            accCI[k][0] = phi - half;
            accCI[k][1] = phi + half;
            lossCI[k][0] = 1.0 - (phi + half);
            lossCI[k][1] = 1.0 - (phi - half);
        }

        Ret.lossnMCI ret = new Ret.lossnMCI(new Matrix(qLen), new Matrix(loss), lG,
                new Matrix(accCI), new Matrix(lossCI), S);
        ret.level = 1.0 - alpha;

        // Per-link blocking from the same samples: link j alone blocks a route-r
        // call when fewer than A(j,r) of its units are free,
        // E(j,r) = 1 - g(C - A(j,r) e_j)/g(C). Omega(C - a e_j) is a subset of
        // Omega(C), so its indicator is the in-Omega samples with room on link j.
        double[][] avals = new double[J][];
        boolean[][][] linkInd = new boolean[J][][];   // linkInd[j][m]: indicator for the m-th distinct A(j,:) > 0
        double[][] linkLoss = new double[J][R];
        for (int j = 0; j < J; j++) {
            avals[j] = distinctPositive(A[j]);
            linkInd[j] = new boolean[avals[j].length][];
            for (int m = 0; m < avals[j].length; m++) {
                boolean[] ind = new boolean[S];
                double sumWI = 0.0;
                for (int s = 0; s < S; s++) {
                    ind[s] = inOmega[s] && (AVs[s][j] <= C[j] - avals[j][m]);
                    if (ind[s]) {
                        sumWI += w[s];
                    }
                }
                linkInd[j][m] = ind;
                double val;
                if (meanZ <= 0) {
                    val = Double.NaN;
                } else {
                    val = FastMath.min(1.0, FastMath.max(0.0, 1.0 - (sumWI / S) / meanZ));
                }
                for (int r = 0; r < R; r++) {
                    if (A[j][r] == avals[j][m]) {
                        linkLoss[j][r] = val;
                    }
                }
            }
        }
        ret.linkLossPoint = new Matrix(linkLoss);

        // Revenue sensitivity (Ross 1995, Sec. 6.3): with revenue rate
        // W = sum_k w_k E[X_k], the product form gives dW/dnu_l = Cov(X_l, r(X))/nu_l,
        // r(n) = sum_k w_k n_k. Each moment is a ratio estimator over the same
        // weighted samples; the interval is the delta method over the four means.
        if (revenueVec != null && revenueVec.getNumElements() > 0) {
            double[] wrev = revenueVec.toArray1D();
            if (wrev.length != R) {
                throw new jline.io.LineException(String.format(
                        "lossn_mci: options.revenue must have %d entries.", R));
            }
            double[] rv = new double[S];   // revenue rate of each sample
            double[] Mv = new double[S];
            double sumM = 0.0;
            for (int s = 0; s < S; s++) {
                double acc = 0.0;
                for (int k = 0; k < R; k++) {
                    acc += V[s][k] * wrev[k];
                }
                rv[s] = acc;
                Mv[s] = Z[s] * rv[s];
                sumM += Mv[s];
            }
            double mM = sumM / S;
            double Wpt = mM / meanZ;
            double[] dW = new double[R];
            double[][] dWCI = new double[R][2];
            double[] Av = new double[S];
            double[] Bv = new double[S];
            for (int l = 0; l < R; l++) {
                double sumA = 0.0;
                double sumB = 0.0;
                for (int s = 0; s < S; s++) {
                    Bv[s] = Z[s] * V[s][l];
                    Av[s] = Bv[s] * rv[s];
                    sumA += Av[s];
                    sumB += Bv[s];
                }
                double mA = sumA / S;
                double mB = sumB / S;
                if (meanZ <= 0 || nu[l] <= 0) {
                    dW[l] = Double.NaN;
                    dWCI[l][0] = Double.NaN;
                    dWCI[l][1] = Double.NaN;
                    continue;
                }
                dW[l] = (mA / meanZ - (mB / meanZ) * (mM / meanZ)) / nu[l];
                double[] grad = new double[]{1.0 / meanZ, -mM / (meanZ * meanZ), -mB / (meanZ * meanZ),
                        -mA / (meanZ * meanZ) + 2 * mB * mM / (meanZ * meanZ * meanZ)};
                for (int g = 0; g < 4; g++) {
                    grad[g] /= nu[l];
                }
                double[][] cols = new double[][]{Av, Bv, Mv, Z};
                double[] means = new double[]{mA, mB, mM, meanZ};
                double quad = 0.0;
                for (int g1 = 0; g1 < 4; g1++) {
                    for (int g2 = 0; g2 < 4; g2++) {
                        double cv = 0.0;
                        for (int s = 0; s < S; s++) {
                            cv += (cols[g1][s] - means[g1]) * (cols[g2][s] - means[g2]);
                        }
                        cv /= (S - 1);
                        quad += grad[g1] * cv * grad[g2];
                    }
                }
                double half = crit * FastMath.sqrt(FastMath.max(quad, 0.0) / S);
                dWCI[l][0] = dW[l] - half;
                dWCI[l][1] = dW[l] + half;
            }
            // Implied costs: revenue lost by removing a call's units, W(C) - W(C - a)
            double[] cRoute = new double[R];
            for (int k = 0; k < R; k++) {
                double den = 0.0;
                double num = 0.0;
                for (int s = 0; s < S; s++) {
                    if (inOmegaK[s][k]) {
                        den += w[s];
                        num += w[s] * rv[s];
                    }
                }
                cRoute[k] = (den > 0) ? Wpt - num / den : Double.NaN;
            }
            double[][] cLink = new double[J][R];
            for (int j = 0; j < J; j++) {
                for (int m = 0; m < avals[j].length; m++) {
                    boolean[] ind = linkInd[j][m];
                    double den = 0.0;
                    double num = 0.0;
                    for (int s = 0; s < S; s++) {
                        if (ind[s]) {
                            den += w[s];
                            num += w[s] * rv[s];
                        }
                    }
                    double val = (den > 0) ? Wpt - num / den : Double.NaN;
                    for (int r = 0; r < R; r++) {
                        if (A[j][r] == avals[j][m]) {
                            cLink[j][r] = val;
                        }
                    }
                }
            }
            ret.revenue = Wpt;
            ret.revsens = rowVector(dW);
            ret.revsensCI = new Matrix(dWCI);
            ret.impliedCost = rowVector(cRoute);
            ret.linkImpliedCost = new Matrix(cLink);
        }
        return ret;
    }

    /** Distinct positive entries of x, ascending (MATLAB unique(x(x &gt; 0))). */
    static double[] distinctPositive(double[] x) {
        java.util.TreeSet<Double> set = new java.util.TreeSet<Double>();
        for (int i = 0; i < x.length; i++) {
            if (x[i] > 0) {
                set.add(Double.valueOf(x[i]));
            }
        }
        double[] out = new double[set.size()];
        int i = 0;
        for (Double d : set) {
            out[i++] = d.doubleValue();
        }
        return out;
    }

    private static Matrix rowVector(double[] x) {
        Matrix m = new Matrix(1, x.length);
        for (int i = 0; i < x.length; i++) {
            m.set(0, i, x[i]);
        }
        return m;
    }

    private static double logsumexp(double[] x) {
        double m = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < x.length; i++) {
            if (x[i] > m) {
                m = x[i];
            }
        }
        if (Double.isInfinite(m)) {
            return m;
        }
        double s = 0.0;
        for (int i = 0; i < x.length; i++) {
            s += FastMath.exp(x[i] - m);
        }
        return m + FastMath.log(s);
    }

    private static double sampleVar(double[] x, double mean, int S) {
        double acc = 0.0;
        for (int s = 0; s < S; s++) {
            double d = x[s] - mean;
            acc += d * d;
        }
        return acc / (S - 1);
    }
}

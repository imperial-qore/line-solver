/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.trace;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.util.Pair;

/**
 * Single trace variance computation.
 *
 * <p>Computes sample variance and related statistics for empirical trace data.
 *
 * @since LINE 3.0
 */
public final class Trace_var {
    private Trace_var() {}

    /**
     * Computes the variance of the trace data as trace_var.m (MATLAB var):
     * the unbiased sample variance with denominator n-1. The variance of a
     * single sample is 0 and of an empty trace NaN, as var. This returned the
     * POPULATION variance (denominator n) until 2026-12-07.
     */
    public static double trace_var(double[] trace) {
        int n = trace.length;
        if (n == 0) return Double.NaN;
        if (n == 1) return 0.0;
        double mean = 0.0;
        for (int i = 0; i < n; i++) mean += trace[i];
        mean /= n;
        double s2 = 0.0;
        for (int i = 0; i < n; i++) {
            double d = trace[i] - mean;
            s2 += d * d;
        }
        return s2 / (n - 1);
    }

    /**
     * Computes the squared coefficient of variation for trace S.
     */
    public static double trace_scv(double[] S) {
        double mean = Trace_mean.trace_mean(S);
        return trace_var(S) / (mean * mean);
    }

    /**
     * Computes the autocorrelation function for trace S at the specified lags.
     */
    public static double[] trace_acf(double[] S, int[] lags) {
        int maxLag = 1;
        for (int l : lags) {
            if (l > maxLag) maxLag = l;
        }

        if (maxLag > S.length - 2) {
            List<Integer> filtered = new ArrayList<Integer>();
            for (int l : lags) {
                if (l <= S.length - 2 && l > 0) filtered.add(l);
            }
            if (filtered.isEmpty()) return new double[0];
            int[] flt = new int[filtered.size()];
            for (int i = 0; i < flt.length; i++) flt[i] = filtered.get(i);
            return trace_acf(S, flt);
        }

        double mean = Trace_mean.trace_mean(S);
        double[] centered = new double[S.length];
        for (int i = 0; i < S.length; i++) centered[i] = S[i] - mean;

        double[] autocov = autocov(centered);
        double[] rho = new double[lags.length];
        for (int i = 0; i < lags.length; i++) {
            rho[i] = autocov[lags[i]] / autocov[0];
        }
        return rho;
    }

    public static double[] trace_acf(double[] S) {
        return trace_acf(S, new int[]{1});
    }

    /**
     * Sample autocovariance of a centred trace, lags 0 .. M-2, as
     * kpctoolbox autocov.m computes it: lag p is divided by M-1-p, so the
     * lag-0 term is the unbiased (n-1) variance.
     */
    private static double[] autocov(double[] X) {
        int M = X.length;
        double[] acv = new double[M - 1];
        for (int p = 0; p < M - 1; p++) {
            double sum = 0.0;
            for (int i = 0; i < M - p; i++) {
                sum += X[i] * X[i + p];
            }
            acv[p] = sum / (M - 1 - p);
        }
        return acv;
    }

    /**
     * Estimates the auto-correlation decay rate of a trace.
     *
     * <p>Port of kpctoolbox trace_gamma.m: rho(k) = RHO0 * GAMMA^k, with
     * RHO0 = (1 - 1/scv)/2 from the population scv, is fitted on the lags
     * 1..min(limit, n-2) by MATLAB's nlinfit with RobustWgtFun 'fair' (tune
     * 1.4, MaxIter 1e5) from GAMMA = 0.99, reproduced step by step: a
     * preliminary unweighted Levenberg-Marquardt fit gives the leverages,
     * then the fair weights 1/(1+|u|) are recomputed from the leverage-adjusted
     * residuals scaled by 1.4 * MAD/0.6745 until GAMMA stops changing. When a
     * trial point makes the model or its Jacobian non-finite (nlinfit's
     * FunValCheck error), the unweighted fit on [-1, 1] is used instead, as
     * trace_gamma.m falls back to lsqcurvefit. RESIDUALS is the sum of the
     * squared deviations of the acf from the fitted model. This searched the
     * ten grid points 0.990..0.999 until 2026-12-11 and so could never report
     * a rate outside that window.
     *
     * @return [GAMMA, RHO0, RESIDUALS]
     */
    public static double[] trace_gamma(double[] T, int limit) {
        double M1 = Trace_mean.trace_mean(T);
        double M2 = 0.0;
        for (double v : T) M2 += v * v;
        M2 /= T.length;

        // trace_acf returns lags up to n-2 only (autocov has lags 0..n-2), so the
        // fit uses the lags 1..min(limit, n-2) whose acf exists
        int maxLag = Math.max(0, Math.min(limit, T.length - 2));
        int[] lag = new int[maxLag];
        for (int i = 0; i < maxLag; i++) lag[i] = i + 1;
        double[] rho = trace_acf(T, lag);

        double VAR = M2 - M1 * M1;
        double SCV = VAR / (M1 * M1);
        double RHO0 = 0.5 * (1.0 - 1.0 / SCV);

        if (lag.length == 0) return new double[]{0.99, RHO0, 0.0};
        double gamma;
        try {
            gamma = gammaNlinfitFair(lag, rho, RHO0, 0.99);
        } catch (ArithmeticException nonFinite) {
            gamma = gammaBoxedFit(lag, rho, RHO0, 0.99);
        }
        double residuals = 0.0;
        for (int i = 0; i < lag.length; i++) {
            double e = rho[i] - RHO0 * gammaPow(gamma, lag[i]);
            residuals += e * e;
        }
        return new double[]{gamma, RHO0, residuals};
    }

    /** nlinfit's DerivStep, eps^(1/3). */
    private static final double GAMMA_FDSTEP = 6.055454452393343e-06;
    /** sqrt(eps) = 2^-26. */
    private static final double GAMMA_SQRTEPS = 1.4901161193847656e-08;
    private static final double GAMMA_EPS = 2.220446049250313e-16;

    /** b^k for an integer lag k >= 0, by binary exponentiation. */
    private static double gammaPow(double b, int k) {
        double r = 1.0;
        double base = b;
        int e = k;
        while (e > 0) {
            if ((e & 1) != 0) r *= base;
            e >>= 1;
            if (e > 0) base *= base;
        }
        return r;
    }

    /** sw .* (y - rho0 * b.^k) into r; returns r'r. */
    private static double gammaResiduals(int[] k, double[] y, double rho0, double b, double[] sw,
                                         double[] f, double[] r) {
        double sse = 0.0;
        for (int i = 0; i < y.length; i++) {
            f[i] = rho0 * gammaPow(b, k[i]);
            r[i] = sw[i] * (y[i] - f[i]);
        }
        for (int i = 0; i < y.length; i++) sse += r[i] * r[i];
        return sse;
    }

    /** nlinfit's FunValCheck: a non-finite sum with a non-finite entry is an error. */
    private static void gammaCheck(double[] v, double sum) {
        if (Double.isNaN(sum) || Double.isInfinite(sum)) {
            for (double x : v) {
                if (Double.isNaN(x) || Double.isInfinite(x)) {
                    throw new ArithmeticException("trace_gamma: the model returns Inf or NaN");
                }
            }
        }
    }

    /**
     * nlinfit's LMfit on y = rho0*b^k with weights w (initial lambda 0.01,
     * TolX = TolFun = 1e-8, forward-difference Jacobian). Returns
     * {b, iterations}; the Jacobian of the last iteration is left in J.
     */
    private static double[] gammaLmfit(int[] k, double[] y, double rho0, double b, double[] w,
                                       int maxiter, double[] J) {
        int n = y.length;
        double[] sw = new double[n];
        for (int i = 0; i < n; i++) sw[i] = Math.sqrt(w[i]);
        double[] f = new double[n];
        double[] fp = new double[n];
        double[] r = new double[n];
        double lam = 0.01;
        double sse = gammaResiduals(k, y, rho0, b, sw, f, r);
        int it = 0;
        while (it < maxiter) {
            it++;
            double bold = b;
            double sseold = sse;
            double d = GAMMA_FDSTEP * b;
            if (d == 0.0) d = GAMMA_FDSTEP * (Math.abs(b) + (b == 0.0 ? 1.0 : 0.0));
            double bd = b + d;
            for (int i = 0; i < n; i++) fp[i] = rho0 * gammaPow(bd, k[i]);
            for (int i = 0; i < n; i++) J[i] = sw[i] * ((fp[i] - f[i]) / d);
            double jtj = 0.0;
            for (int i = 0; i < n; i++) jtj += J[i] * J[i];
            gammaCheck(J, jtj);
            double jr = 0.0;
            for (int i = 0; i < n; i++) jr += J[i] * r[i];
            double step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
            b = bold + step;
            sse = gammaResiduals(k, y, rho0, b, sw, f, r);
            gammaCheck(r, sse);
            boolean stall = false;
            if (sse < sseold) {
                lam = Math.max(0.1 * lam, GAMMA_EPS);
            } else {
                // the retries reuse J'r at bold, as MATLAB's rplus does
                while (sse > sseold) {
                    lam = 10.0 * lam;
                    if (lam > 1e16) {
                        stall = true;
                        break;
                    }
                    step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
                    b = bold + step;
                    sse = gammaResiduals(k, y, rho0, b, sw, f, r);
                    gammaCheck(r, sse);
                }
            }
            if (Math.abs(step) < 1e-8 * (GAMMA_SQRTEPS + Math.abs(b))) {
                break;
            } else if (Math.abs(sse - sseold) <= 1e-8 * sse) {
                break;
            } else if (stall) {
                break;
            }
        }
        return new double[]{b, it};
    }

    /** nlinfit(k, y, @(g,k) rho0*g.^k, beta0) with RobustWgtFun 'fair'. */
    private static double gammaNlinfitFair(int[] k, double[] y, double rho0, double beta0) {
        int n = y.length;
        int maxiter = 100000;
        double[] ones = new double[n];
        Arrays.fill(ones, 1.0);
        double[] J = new double[n];
        // preliminary unweighted fit: only its Jacobian (the leverages) is used
        gammaLmfit(k, y, rho0, beta0, ones, maxiter, J);
        double jj = 0.0;
        for (int i = 0; i < n; i++) jj += J[i] * J[i];
        double[] adj = new double[n];
        for (int i = 0; i < n; i++) {
            double h = jj > 0.0 ? Math.min(0.9999, J[i] * J[i] / jj) : 0.0;
            adj[i] = 1.0 / Math.sqrt(1.0 - h);
        }
        double tiny = 0.0;
        if (n > 1) {
            double mu = 0.0;
            for (double v : y) mu += v;
            mu /= n;
            double ss = 0.0;
            for (double v : y) ss += (v - mu) * (v - mu);
            tiny = 1e-6 * Math.sqrt(ss / (n - 1));
        }
        if (tiny == 0.0) tiny = 1.0;
        double b = beta0;
        double[] radj = new double[n];
        for (int i = 0; i < n; i++) radj[i] = (y[i] - rho0 * gammaPow(b, k[i])) * adj[i];
        double[] w = new double[n];
        double[] a = new double[n];
        while (maxiter > 0) {
            double b0 = b;
            for (int i = 0; i < n; i++) a[i] = Math.abs(radj[i]);
            Arrays.sort(a);
            double med;
            if (n % 2 == 1) {
                med = a[n / 2];
            } else {
                double lo = a[n / 2 - 1];
                double hi = a[n / 2];
                med = lo + (hi - lo) / 2.0;
            }
            double s = med / 0.6745;
            double den = Math.max(s, tiny) * 1.4;
            for (int i = 0; i < n; i++) w[i] = 1.0 / (1.0 + Math.abs(radj[i] / den));
            double[] out = gammaLmfit(k, y, rho0, b0, w, maxiter, J);
            b = out[0];
            maxiter -= (int) out[1];
            for (int i = 0; i < n; i++) radj[i] = (y[i] - rho0 * gammaPow(b, k[i])) * adj[i];
            if (Math.abs(b - b0) < GAMMA_SQRTEPS * Math.max(Math.abs(b), Math.abs(b0))) break;
        }
        return b;
    }

    /**
     * The lsqcurvefit fallback of trace_gamma.m: the unweighted fit of
     * rho0*b^k on [-1, 1] from beta0, by Levenberg-Marquardt steps projected
     * onto the box, run to the local minimum (relative step or change in the
     * sum of squares below 1e-14, at most 400 iterations). Inside the box
     * |b^k| <= 1, so no trial point overflows. lsqcurvefit's trust-region
     * iteration is not reproduced: where this fallback is taken the sum of
     * squares is flat in gamma, and on five 1200-1500 sample MMPP traces the
     * two minimisers differ by 1e-4 to 1.3e-2 in gamma at sums of squares
     * equal to 1e-9 relative.
     */
    private static double gammaBoxedFit(int[] k, double[] y, double rho0, double beta0) {
        int n = y.length;
        double[] sw = new double[n];
        Arrays.fill(sw, 1.0);
        double[] f = new double[n];
        double[] fp = new double[n];
        double[] r = new double[n];
        double[] rold = new double[n];
        double[] J = new double[n];
        double lam = 0.01;
        double b = beta0;
        double sse = gammaResiduals(k, y, rho0, b, sw, f, r);
        int it = 0;
        while (it < 400) {
            it++;
            double bold = b;
            double sseold = sse;
            System.arraycopy(r, 0, rold, 0, n);
            double d = GAMMA_FDSTEP * b;
            if (d == 0.0) d = GAMMA_FDSTEP * (Math.abs(b) + (b == 0.0 ? 1.0 : 0.0));
            if (bold + d > 1.0) d = -d;
            double bd = b + d;
            for (int i = 0; i < n; i++) fp[i] = rho0 * gammaPow(bd, k[i]);
            for (int i = 0; i < n; i++) J[i] = (fp[i] - f[i]) / d;
            double jtj = 0.0;
            for (int i = 0; i < n; i++) jtj += J[i] * J[i];
            double jr = 0.0;
            for (int i = 0; i < n; i++) jr += J[i] * rold[i];
            boolean stall = false;
            double step;
            while (true) {
                step = jtj > 0.0 ? jr / (jtj * (1.0 + lam)) : 0.0;
                b = Math.min(1.0, Math.max(-1.0, bold + step));
                step = b - bold;
                sse = gammaResiduals(k, y, rho0, b, sw, f, r);
                if (sse <= sseold) break;
                lam = 10.0 * lam;
                if (lam > 1e16) {
                    stall = true;
                    b = bold;
                    step = 0.0;
                    sse = gammaResiduals(k, y, rho0, b, sw, f, r);
                    break;
                }
            }
            if (sse < sseold) lam = Math.max(0.1 * lam, GAMMA_EPS);
            if (Math.abs(step) < 1e-14 * (GAMMA_SQRTEPS + Math.abs(b))) {
                break;
            } else if (Math.abs(sse - sseold) <= 1e-14 * sse) {
                break;
            } else if (stall) {
                break;
            }
        }
        return b;
    }

    public static double[] trace_gamma(double[] T) {
        return trace_gamma(T, 1000);
    }

    /**
     * Computes the counting process of S.
     */
    public static int[] trace_iat2counts(double[] S, double scale) {
        // kpctoolbox trace_iat2counts.m: entry i counts the arrivals in the
        // "scale" time units after arrival i, i.e. MATLAB compares CS(cur+1)
        // with CS(i), CS = cumsum(S). Mtrace_count.mtrace_iat2counts is the
        // 1-based transcription of that loop (truncation at the first window
        // that reaches the end of the trace included).
        return Mtrace_count.mtrace_iat2counts(S, scale);
    }

    /**
     * Computes the Index of Dispersion for Intervals of a trace.
     */
    public static Pair<double[], int[]> trace_idi(double[] S, int[] kset, String option, int n) {
        ArrayList<Double> IDIk = new ArrayList<Double>();
        ArrayList<Integer> support = new ArrayList<Integer>();

        for (int k : kset) {
            if (option == null) {
                int supportVal = S.length - k - 1;
                support.add(supportVal);
                // one entry per window the loop fills (S.length - k until
                // 2026-12-05, which left a spurious trailing zero)
                double[] Sk = new double[Math.max(0, S.length - k - 1)];
                for (int t = 0; t < S.length - k - 1; t++) {
                    double sum = 0.0;
                    for (int j = t; j < t + k; j++) sum += S[j];
                    Sk[t] = sum;
                }
                double variance = trace_var(Sk);
                double mean = Trace_mean.trace_mean(Sk);
                IDIk.add(k * variance / (mean * mean));
            } else if (option.equals("aggregate")) {
                int keff = k / n;
                int supportVal = S.length / keff;
                support.add(supportVal);
                double[] Sk = new double[Math.max(0, S.length - keff - 1)];  // as many as the loop fills (MATLAB zeros(1,<=0) is empty)
                for (int t = 0; t < S.length - keff - 1; t++) {
                    double sum = 0.0;
                    for (int j = t; j < t + keff; j++) sum += S[j];
                    Sk[t] = sum;
                }
                double variance = trace_var(Sk);
                double mean = Trace_mean.trace_mean(Sk);
                IDIk.add(k * variance / (mean * mean));
            }
        }

        double[] idiArr = new double[IDIk.size()];
        for (int i = 0; i < idiArr.length; i++) idiArr[i] = IDIk.get(i);
        int[] supArr = new int[support.size()];
        for (int i = 0; i < supArr.length; i++) supArr[i] = support.get(i);
        return new Pair<double[], int[]>(idiArr, supArr);
    }

    public static Pair<double[], int[]> trace_idi(double[] S, int[] kset) {
        return trace_idi(S, kset, null, 1);
    }

    /**
     * Computes the Index of Dispersion for Counts.
     */
    public static double trace_idc(double[] S) {
        int[] kset = new int[]{Math.min(1000, (int) Math.ceil(S.length / 30.0))};
        Pair<double[], int[]> result = trace_idi(S, kset);
        return result.getLeft()[0];
    }

    /**
     * Computes the probability mass function of discrete data.
     */
    public static Pair<double[], int[]> trace_pmf(int[] X) {
        java.util.TreeSet<Integer> set = new java.util.TreeSet<Integer>();
        for (int v : X) set.add(v);
        int[] uniqueValues = new int[set.size()];
        int idx = 0;
        for (Integer v : set) uniqueValues[idx++] = v;

        double[] pmf = new double[uniqueValues.length];
        for (int i = 0; i < uniqueValues.length; i++) {
            int count = 0;
            for (int v : X) if (v == uniqueValues[i]) count++;
            pmf[i] = (double) count / X.length;
        }
        return new Pair<double[], int[]>(pmf, uniqueValues);
    }

    /**
     * Shuffles the trace data randomly.
     */
    public static double[] trace_shuffle(double[] S) {
        double[] result = S.clone();
        Random random = new Random();
        for (int i = result.length - 1; i >= 0; i--) {
            int j = random.nextInt(i + 1);
            double temp = result[i];
            result[i] = result[j];
            result[j] = temp;
        }
        return result;
    }

    /**
     * Computes the bicovariance of the trace.
     */
    public static Pair<double[], int[][]> trace_bicov(double[] S, int[] GRID) {
        ArrayList<int[]> BiCovLags = new ArrayList<int[]>();
        ArrayList<Double> BiCov = new ArrayList<Double>();

        for (int i : GRID) {
            for (int j : GRID) {
                BiCovLags.add(new int[]{1, i, j});
            }
        }

        for (int[] lags : BiCovLags) {
            double jointMoment = trace_joint(S, lags, new int[]{1, 1, 1});
            BiCov.add(jointMoment);
        }

        double[] bcov = new double[BiCov.size()];
        for (int i = 0; i < bcov.length; i++) bcov[i] = BiCov.get(i);
        int[][] lagsArr = BiCovLags.toArray(new int[0][]);
        return new Pair<double[], int[][]>(bcov, lagsArr);
    }

    /**
     * Computes the counts in each bin with specified timescale, as kpctoolbox
     * trace_iat2bins.m: CS = cumsum(S) (no leading 0), bins = ceil((CS(n)-CS(1))/scale).
     * The first epoch CS(1) always falls in bin 1; bin i (1-based) then takes the
     * epochs CS(2..n) at or before i*scale that no earlier bin took. The loop runs
     * to bins+1, so C may carry a (bins+1)-th count holding the epochs after
     * bins*scale; it keeps length bins, with trailing zeros, when the epochs run
     * out first.
     *
     * @return C, the counts per bin, and bC, the 1-BASED bin of each of the n
     *         epochs, as MATLAB returns them
     */
    public static Pair<int[], int[]> trace_iat2bins(double[] S, double scale) {
        int n = S.length;
        if (n == 0) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "trace_iat2bins: the trace must not be empty");
        }
        if (!(scale > 0.0)) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "trace_iat2bins: the bin width must be positive");
        }
        double[] CS = new double[n];
        double acc = 0.0;
        for (int i = 0; i < n; i++) {
            acc += S[i];
            CS[i] = acc;
        }
        int bins = (int) Math.ceil((CS[n - 1] - CS[0]) / scale);
        int[] C = new int[bins + 1];
        int len = bins;
        ArrayList<Integer> bC = new ArrayList<Integer>();

        // cur and last are MATLAB's 1-based positions in CS, so CS(cur+1) is CS[cur]
        int cur = 1;
        int last = 0;
        for (int i = 1; i <= bins + 1; i++) {
            if (cur == n) {
                break;
            }
            while (CS[cur] <= i * scale) {
                cur++;
                if (cur == n) {
                    break;
                }
            }
            C[i - 1] = cur - last;
            if (i > len) {
                len = i;
            }
            for (int j = 0; j < cur - last; j++) {
                bC.add(i);
            }
            last = cur;
        }
        int[] Cout = Arrays.copyOf(C, len);
        int[] bcArr = new int[bC.size()];
        for (int i = 0; i < bcArr.length; i++) bcArr[i] = bC.get(i);
        return new Pair<int[], int[]>(Cout, bcArr);
    }

    /**
     * Computes joint moments E[X^{k_1}_{i} X^{k_2}_{i+j} ...] for a trace.
     */
    public static double trace_joint(double[] S, int[] lag, int[] order) {
        // kpctoolbox trace_joint.m: lag = sort(cumsum(lag)); lag = lag - lag(1).
        // The lags are INCREMENTS, so trace_bicov's [1,i,j] is the triple
        // (X_t, X_{t+i}, X_{t+i+j}).
        int K = lag.length;
        int[] cumLag = new int[K];
        int acc = 0;
        for (int i = 0; i < K; i++) {
            acc += lag[i];
            cumLag[i] = acc;
        }
        Arrays.sort(cumLag);
        int baseLag = cumLag[0];
        for (int i = 0; i < K; i++) cumLag[i] -= baseLag;

        int maxLag = cumLag[K - 1];
        int validLength = S.length - maxLag;
        if (validLength <= 0) return Double.NaN; // MATLAB: mean of an empty vector

        double sum = 0.0;
        for (int t = 0; t < validLength; t++) {
            double product = 1.0;
            for (int j = 0; j < order.length; j++) {
                product *= Math.pow(S[t + cumLag[j]], order[j]);
            }
            sum += product;
        }
        return sum / validLength;
    }

    /**
     * Computes comprehensive summary statistics for a trace.
     *
     * @return [MEAN,SCV,MAD,SKEW,KURT,Q25,Q50,Q75,P95,MIN,MAX,IQR,ACF1-4,IDC_SCV_RATIO]
     */
    public static double[] trace_summary(double[] m) {
        double mean = Trace_mean.trace_mean(m);
        double scv = trace_scv(m);
        double[] sortedM = m.clone();
        Arrays.sort(sortedM);

        double q25 = percentile(sortedM, 25.0);
        double q50 = percentile(sortedM, 50.0);
        double q75 = percentile(sortedM, 75.0);
        double p95 = percentile(sortedM, 95.0);
        double min = sortedM[0];
        double max = sortedM[sortedM.length - 1];
        double iqr = q75 - q25;

        double[] absDevs = new double[m.length];
        for (int i = 0; i < m.length; i++) absDevs[i] = Math.abs(m[i] - q50);
        Arrays.sort(absDevs);
        // MATLAB mad(m,1): the median of the absolute deviations about the median
        double mad = percentile(absDevs, 50.0);

        // skewness(m) and kurtosis(m) use the POPULATION second moment
        double m2 = 0.0;
        for (double value : m) m2 += (value - mean) * (value - mean);
        m2 /= m.length;
        double std = Math.sqrt(m2);
        double skew = 0.0;
        double kurt = 0.0;
        for (double value : m) {
            double z = (value - mean) / std;
            skew += z * z * z;
            kurt += z * z * z * z;
        }
        skew /= m.length;
        // MATLAB kurtosis(m): m4/m2^2 with population moments, NOT the excess
        // kurtosis (no -3; ruled 2026-12-05).
        kurt = kurt / m.length;

        double[] acf = trace_acf(m, new int[]{1, 2, 3, 4});

        double idc = trace_idc(m);
        double idcScvRatio = idc / scv;

        return new double[]{mean, scv, mad, skew, kurt, q25, q50, q75, p95, min, max, iqr,
                acf[0], acf[1], acf[2], acf[3], idcScvRatio};
    }

    /**
     * MATLAB prctile on sorted data: the i-th smallest value (1-based) is the
     * 100*(i-0.5)/n percentile, percentiles in between are interpolated
     * linearly and those outside [100*0.5/n, 100*(n-0.5)/n] take the extreme
     * values. At p = 50 this is the median for odd and even n alike.
     */
    private static double percentile(double[] sortedData, double p) {
        int n = sortedData.length;
        double r = (p / 100.0) * n + 0.5;
        if (r <= 1.0) return sortedData[0];
        if (r >= n) return sortedData[n - 1];
        int lower = (int) Math.floor(r);
        double weight = r - lower;
        return sortedData[lower - 1] * (1 - weight) + sortedData[lower] * weight;
    }
}

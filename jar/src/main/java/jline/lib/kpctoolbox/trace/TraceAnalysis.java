/**
 * Trace analysis functions for the KPC-Toolbox.
 *
 * Ported from MATLAB: matlab/lib/kpctoolbox/trace/
 *
 * The canonical JAR implementation of these functions is jline.api.trace
 * (Trace_var, TraceSkew, Mtrace_count). Since 2026-12-05 this class
 * delegates to it wherever the canonical version follows MATLAB
 * (trace_joint, trace_bicov, trace_gamma, trace_iat2counts and the order
 * statistics and moments of trace_summary, and since 2026-12-07 trace_var and
 * trace_scv, the canonical variance having moved to MATLAB's n-1).
 */
package jline.lib.kpctoolbox.trace;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.TreeSet;

import jline.api.trace.Trace_var;
import jline.util.Pair;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.stat.StatUtils;
import org.apache.commons.math3.transform.DftNormalization;
import org.apache.commons.math3.transform.FastFourierTransformer;
import org.apache.commons.math3.transform.TransformType;
import org.apache.commons.math3.util.FastMath;

public final class TraceAnalysis {
    private TraceAnalysis() {}

    public static double trace_mean(double[] S) {
        return StatUtils.mean(S);
    }

    public static double trace_var(double[] S) {
        return Trace_var.trace_var(S);
    }

    public static double trace_scv(double[] S) {
        return Trace_var.trace_scv(S);
    }

    public static double[] autocov(double[] X) {
        int M = X.length;
        if (M < 2) {
            throw new IllegalArgumentException("Trace too short");
        }
        double mean = StatUtils.mean(X);

        int padLen = nextPowerOf2(2 * M);
        double[] xPad = new double[padLen];
        for (int i = 0; i < M; i++) {
            xPad[i] = X[i] - mean;
        }

        FastFourierTransformer fft = new FastFourierTransformer(DftNormalization.STANDARD);
        Complex[] xHat = fft.transform(xPad, TransformType.FORWARD);

        Complex[] product = new Complex[padLen];
        for (int i = 0; i < padLen; i++) {
            double re = xHat[i].getReal();
            double im = xHat[i].getImaginary();
            product[i] = new Complex(re * re + im * im, 0.0);
        }

        Complex[] result = fft.transform(product, TransformType.INVERSE);

        // kpctoolbox autocov.m divides lag p by M-1-p (its lag-0 term is
        // MATLAB's var), as Trace_var's autocov does; this divided by M-p
        // until 2026-12-05, so trace_acf (and KPCFit) differed from MATLAB by
        // (M-1)/M * (M-p)/(M-1-p) at lag p.
        double[] acv = new double[M - 1];
        for (int i = 0; i < M - 1; i++) {
            acv[i] = result[i].getReal() / (M - 1 - i);
        }
        return acv;
    }

    private static int nextPowerOf2(int n) {
        int power = 1;
        while (power < n) power *= 2;
        return power;
    }

    public static double[] trace_acf(double[] S, int[] lags) {
        if (lags.length == 0) return new double[0];

        int n = S.length;
        int maxLag = Integer.MIN_VALUE;
        for (int l : lags) if (l > maxLag) maxLag = l;
        if (maxLag == Integer.MIN_VALUE) maxLag = 1;

        if (maxLag > n - 2) {
            List<Integer> validLags = new ArrayList<Integer>();
            for (int l : lags) if (l <= n - 2) validLags.add(l);
            if (validLags.isEmpty()) return new double[0];
            int[] arr = new int[validLags.size()];
            for (int i = 0; i < arr.length; i++) arr[i] = validLags.get(i);
            return trace_acf(S, arr);
        }

        double[] acv = autocov(S);
        double[] rho = new double[lags.length];
        double variance = acv[0];
        if (variance == 0.0) return new double[lags.length];

        for (int idx = 0; idx < lags.length; idx++) {
            int lag = lags[idx];
            if (lag > 0 && lag < acv.length) {
                rho[idx] = acv[lag] / variance;
            } else if (lag == 0) {
                rho[idx] = 1.0;
            }
        }
        return rho;
    }

    public static double trace_acf(double[] S) {
        return trace_acf(S, new int[]{1})[0];
    }

    public static double trace_skew(double[] S) {
        List<Double> filtered = new ArrayList<Double>();
        for (double v : S) if (!Double.isNaN(v)) filtered.add(v);
        int n = filtered.size();
        if (n < 3) return Double.NaN;

        double[] arr = new double[n];
        for (int i = 0; i < n; i++) arr[i] = filtered.get(i);
        double mean = StatUtils.mean(arr);
        double s2 = 0.0, m3 = 0.0;
        for (double x : arr) {
            double res = x - mean;
            s2 += res * res;
            m3 += res * res * res;
        }
        s2 /= n;
        m3 /= n;
        double correction = FastMath.sqrt((n - 1.0) / n) * n / (n - 2.0);
        return m3 * correction / FastMath.pow(s2, 1.5);
    }

    /**
     * Joint moment E[X_t^{k_1} X_{t+l_1}^{k_2} ...], delegated to
     * Trace_var.trace_joint: a window longer than the trace gives NaN, the
     * mean of an empty vector in trace_joint.m (this used to throw).
     */
    public static double trace_joint(double[] S, int[] lags, int[] orders) {
        if (lags.length != orders.length) {
            throw new IllegalArgumentException("lags and orders must have same length");
        }
        return Trace_var.trace_joint(S, lags, orders);
    }

    /** Bicovariance on the [1,i,j] grid, delegated to Trace_var.trace_bicov. */
    public static Pair<double[], int[][]> trace_bicov(double[] S, int[] grid) {
        return Trace_var.trace_bicov(S, grid);
    }

    public static double[] trace_idi(double[] S, int[] kset) {
        double[] idiValues = new double[kset.length];
        for (int idx = 0; idx < kset.length; idx++) {
            int k = kset[idx];
            if (k >= S.length) {
                idiValues[idx] = Double.NaN;
                continue;
            }
            // trace_idi.m fills length(S)-k-1 windows (ruled 2026-12-05);
            // this used S.length-k. No window gives NaN (var of an empty
            // vector), one window gives 0 (var of a scalar).
            int numSums = S.length - k - 1;
            if (numSums <= 0) {
                idiValues[idx] = Double.NaN;
                continue;
            }
            double[] Sk = new double[numSums];
            for (int t = 0; t < numSums; t++) {
                double sum = 0.0;
                for (int i = 0; i < k; i++) sum += S[t + i];
                Sk[t] = sum;
            }
            double meanSk = StatUtils.mean(Sk);
            double varSk = StatUtils.variance(Sk);
            if (meanSk != 0.0) {
                idiValues[idx] = k * varSk / (meanSk * meanSk);
            } else {
                idiValues[idx] = Double.NaN;
            }
        }
        return idiValues;
    }

    public static double trace_idi(double[] S) {
        int k = Math.min(1000, (int) Math.ceil(S.length / 30.0));
        if (k <= 0) return Double.NaN;
        return trace_idi(S, new int[]{k})[0];
    }

    public static double trace_idc(double[] S) {
        return trace_idi(S);
    }

    public static double trace_gamma(double[] T) {
        return trace_gamma(T, 1000);
    }

    /**
     * Autocorrelation decay rate GAMMA, delegated to Trace_var.trace_gamma
     * (the robust nlinfit fit of rho0*gamma^k, as trace_gamma.m). This used a log-ratio average
     * of its own, clamped to [0,1] and 0.5 when no lag qualified, which
     * agreed with neither trace_gamma.m nor the canonical JAR function.
     */
    public static double trace_gamma(double[] T, int limit) {
        return Trace_var.trace_gamma(T, limit)[0];
    }

    public static double[] trace_shuffle(double[] S) {
        double[] result = S.clone();
        Random random = new Random();
        for (int i = result.length - 1; i >= 1; i--) {
            int j = random.nextInt(i + 1);
            double temp = result[i];
            result[i] = result[j];
            result[j] = temp;
        }
        return result;
    }

    /** Counting process of S, delegated to Trace_var.trace_iat2counts. */
    public static int[] trace_iat2counts(double[] S, double scale) {
        return Trace_var.trace_iat2counts(S, scale);
    }

    /**
     * Counts per bin and 1-based bin membership of S, delegated to
     * Trace_var.trace_iat2bins (kpctoolbox trace_iat2bins.m, including the
     * (bins+1)-th count; LINE:input:Argument for an empty trace or scale <= 0).
     */
    public static Pair<int[], int[]> trace_iat2bins(double[] S, double scale) {
        return Trace_var.trace_iat2bins(S, scale);
    }

    public static Pair<double[], double[]> trace_pmf(double[] X) {
        double[] sorted = X.clone();
        Arrays.sort(sorted);
        TreeSet<Double> uniqueSet = new TreeSet<Double>();
        for (double v : sorted) uniqueSet.add(v);
        Double[] unique = uniqueSet.toArray(new Double[0]);
        double n = X.length;
        double[] pmf = new double[unique.length];
        double[] uniqueArr = new double[unique.length];
        for (int idx = 0; idx < unique.length; idx++) {
            double value = unique[idx];
            int c = 0;
            for (double v : X) if (v == value) c++;
            pmf[idx] = c / n;
            uniqueArr[idx] = value;
        }
        return new Pair<double[], double[]>(pmf, uniqueArr);
    }

    /**
     * Summary statistics for a trace.
     */
    public static class TraceSummary {
        public final double mean;
        public final double scv;
        public final double mad;
        public final double skewness;
        public final double kurtosis;
        public final double[] quartiles;
        public final double percentile95;
        public final double min;
        public final double max;
        public final double iqr;
        public final double[] acf;
        public final double idc;
        public final int length;

        public TraceSummary(double mean, double scv, double mad, double skewness, double kurtosis,
                            double[] quartiles, double percentile95, double min, double max,
                            double iqr, double[] acf, double idc, int length) {
            this.mean = mean;
            this.scv = scv;
            this.mad = mad;
            this.skewness = skewness;
            this.kurtosis = kurtosis;
            this.quartiles = quartiles;
            this.percentile95 = percentile95;
            this.min = min;
            this.max = max;
            this.iqr = iqr;
            this.acf = acf;
            this.idc = idc;
            this.length = length;
        }

        @Override
        public boolean equals(Object other) {
            if (this == other) return true;
            if (other == null || getClass() != other.getClass()) return false;
            TraceSummary o = (TraceSummary) other;
            return Double.compare(mean, o.mean) == 0 && Double.compare(scv, o.scv) == 0;
        }

        @Override
        public int hashCode() {
            int result = Double.valueOf(mean).hashCode();
            result = 31 * result + Double.valueOf(scv).hashCode();
            return result;
        }
    }

    /**
     * Summary of trace_summary.m. The order statistics (prctile's rule), MAD
     * (mad(m,1)), skewness (skewness(m), biased) and kurtosis (kurtosis(m),
     * m4/m2^2) come from Trace_var.trace_summary, which follows MATLAB; this
     * used commons-math's Percentile estimator and its bias-corrected
     * Skewness and excess Kurtosis before 2026-12-05. SCV and IDC use the
     * n-1 variance of trace_scv.m and trace_idi.m, the ACF lags 1..10 as
     * MATLAB. Like the canonical function it needs at least six samples.
     */
    public static TraceSummary trace_summary(double[] m) {
        // [MEAN,SCV,MAD,SKEW,KURT,Q25,Q50,Q75,P95,MIN,MAX,IQR,ACF1-4,IDC/SCV]
        double[] c = Trace_var.trace_summary(m);
        double mean = trace_mean(m);
        double scv = trace_scv(m);

        int[] lags = new int[10];
        for (int i = 0; i < 10; i++) lags[i] = i + 1;
        double[] acf = trace_acf(m, lags);
        double idc = trace_idc(m);

        return new TraceSummary(mean, scv, c[2], c[3], c[4],
                new double[]{c[5], c[6], c[7]}, c[8], c[9], c[10],
                c[11], acf, idc, m.length);
    }

    public static double[] mtrace_mean(List<double[]> traces) {
        double[] result = new double[traces.size()];
        for (int i = 0; i < traces.size(); i++) {
            result[i] = trace_mean(traces.get(i));
        }
        return result;
    }
}

/**
 * @file Multi-class trace count statistics
 *
 * @since LINE 3.0
 */
package jline.api.trace;

import java.util.Arrays;
import java.util.TreeSet;

import jline.util.matrix.Matrix;
import jline.io.ErrorId;
import jline.io.LineInputException;

public final class Mtrace_count {
    private Mtrace_count() {}

    /**
     * Per-class count process of a marked trace at resolution t, as in the MATLAB
     * reference (m3a/mtrace/mtrace_count.m): the windows start at the first arrival
     * epoch T(1), there are ceil(sum(T(2:end))/t) of them, window i is the interval
     * (T(1)+(i-1)t, T(1)+it], and column c counts the events whose label is the
     * c-th distinct label in increasing order.
     *
     * @param T inter-arrival times
     * @param A class labels
     * @param t window length (the resolution)
     * @return matrix N(periods x C) of events per window and class
     */
    public static Matrix mtrace_count(double[] T, int[] A, double t) {
        if (T.length != A.length) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "mtrace_count: inter-arrival times and class labels must have same length");
        }
        if (!(t > 0)) {
            throw new LineInputException(ErrorId.input("Argument"), "mtrace_count: the resolution must be positive");
        }
        int n = T.length;
        double time = 0.0;
        for (int i = 1; i < n; i++) time += T[i];
        int periods = (int) Math.ceil(time / t);
        int[] C = distinctLabels(A);

        double[] Tcum = new double[n];
        double acc = 0.0;
        for (int k = 0; k < n; k++) {
            acc += T[k];
            Tcum[k] = acc;
        }

        Matrix N = new Matrix(periods, C.length);
        for (int i = 1; i <= periods; i++) {
            double tstart = T[0] + (i - 1) * t;
            double tend = T[0] + i * t;
            for (int c = 0; c < C.length; c++) {
                int count = 0;
                for (int k = 0; k < n; k++) {
                    if (Tcum[k] > tstart && Tcum[k] <= tend && A[k] == C[c]) count++;
                }
                N.set(i - 1, c, count);
            }
        }
        return N;
    }

    /**
     * Windowed count statistics of a marked trace: for each distinct class label
     * (increasing), the number of its events in each of the max(1, floor(total/w))
     * consecutive windows [k w, (k+1) w) from time zero, with their mean, variance,
     * index of dispersion and skewness. An event in the trailing partial window is
     * not counted. This is NOT the MATLAB mtrace_count (see {@link #mtrace_count}),
     * and mirrors the C++ mtrace_count_stats.
     *
     * @param classLabel the label whose statistics are returned, or -1 for all labels
     */
    public static CountStatistics mtrace_count_stats(double[] interArrivalTimes, int[] classLabels,
                                                     double windowSize, int classLabel) {
        if (interArrivalTimes.length != classLabels.length) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "mtrace_count_stats: inter-arrival times and class labels must have same length");
        }
        if (!(windowSize > 0)) {
            throw new LineInputException(ErrorId.input("Argument"), "mtrace_count_stats: the window must be positive");
        }

        double totalTime = 0.0;
        for (double t : interArrivalTimes) totalTime += t;
        int numWindows = Math.max(1, (int) (totalTime / windowSize));

        int[] labels = classLabel >= 0 ? new int[]{classLabel} : distinctLabels(classLabels);
        SingleClassCountStats[] countStats = new SingleClassCountStats[labels.length];
        for (int i = 0; i < labels.length; i++) {
            int[] counts = generateCountProcess(interArrivalTimes, classLabels, windowSize, numWindows, labels[i]);
            countStats[i] = computeCountProcessStatistics(counts, windowSize);
        }

        return new CountStatistics(windowSize, numWindows, countStats, totalTime);
    }

    public static CountStatistics mtrace_count_stats(double[] interArrivalTimes, int[] classLabels, double windowSize) {
        return mtrace_count_stats(interArrivalTimes, classLabels, windowSize, -1);
    }

    private static int[] distinctLabels(int[] A) {
        TreeSet<Integer> uniq = new TreeSet<Integer>();
        for (int v : A) uniq.add(v);
        int[] C = new int[uniq.size()];
        int j = 0;
        for (Integer v : uniq) C[j++] = v.intValue();
        return C;
    }

    private static int[] generateCountProcess(double[] interArrivalTimes, int[] classLabels,
                                              double windowSize, int numWindows, int targetClass) {
        int[] counts = new int[numWindows];

        // A count process: an event of the target class at epoch t adds ONE to the window that
        // holds t, [k*w, (k+1)*w). Epochs past the last complete window (the trailing partial
        // window) are not counted, not folded into the last complete one.
        double currentTime = 0.0;

        for (int i = 0; i < interArrivalTimes.length; i++) {
            currentTime += interArrivalTimes[i];
            int window = (int) (currentTime / windowSize);
            if (classLabels[i] == targetClass && window < numWindows) {
                counts[window]++;
            }
        }

        return counts;
    }

    private static SingleClassCountStats computeCountProcessStatistics(int[] counts, double windowSize) {
        if (counts.length == 0) {
            return new SingleClassCountStats(0.0, 0.0, 0.0, 0.0, counts);
        }

        double sum = 0.0;
        for (int c : counts) sum += c;
        double mean = sum / counts.length;

        double variance;
        if (counts.length > 1) {
            double sqSum = 0.0;
            for (int c : counts) sqSum += (c - mean) * (c - mean);
            variance = sqSum / counts.length;
        } else {
            variance = 0.0;
        }

        double idc = (mean > 0) ? variance / mean : 0.0;

        double skewness;
        if (variance > 0 && counts.length > 2) {
            double thirdSum = 0.0;
            for (int c : counts) thirdSum += Math.pow(c - mean, 3.0);
            double thirdMoment = thirdSum / counts.length;
            skewness = thirdMoment / Math.pow(variance, 1.5);
        } else {
            skewness = 0.0;
        }

        return new SingleClassCountStats(mean, variance, idc, skewness, counts);
    }

    /**
     * Compute multi-scale count statistics
     */
    public static CountStatistics[] mtrace_count_multiscale(double[] interArrivalTimes,
                                                            int[] classLabels, double[] windowSizes) {
        CountStatistics[] result = new CountStatistics[windowSizes.length];
        for (int i = 0; i < windowSizes.length; i++) {
            result[i] = mtrace_count_stats(interArrivalTimes, classLabels, windowSizes[i]);
        }
        return result;
    }

    /**
     * Class-blind counting process of a trace, as in the MATLAB reference
     * (kpctoolbox/trace/trace_iat2counts.m): entry i is the number of arrivals in
     * the "timeScale" units of time that follow arrival i. The result is truncated
     * at the first window that reaches the end of the trace. For the per-class
     * version see {@link Mtrace_iat2counts#mtrace_iat2counts}.
     */
    public static int[] mtrace_iat2counts(double[] interArrivalTimes, double timeScale) {
        int n = interArrivalTimes.length;
        // CS[k] = sum of the first k inter-arrival times (MATLAB CS(k), 1-based)
        double[] CS = new double[n + 1];
        for (int k = 1; k <= n; k++) {
            CS[k] = CS[k - 1] + interArrivalTimes[k - 1];
        }
        int[] C = new int[Math.max(0, n - 1)];
        for (int i = 1; i <= n - 1; i++) {
            int cur = i;
            while (CS[cur + 1] - CS[i] <= timeScale) {
                cur++;
                if (cur == n) {
                    C[i - 1] = cur - i;
                    return Arrays.copyOf(C, i);
                }
            }
            C[i - 1] = cur - i;
        }
        return C;
    }
}

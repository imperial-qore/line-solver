/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.gen;

import jline.opt.solver.de.NumpyRandomState;

import java.util.Arrays;
import java.util.Comparator;

/**
 * MATLAB-faithful random draws for the model generators.
 *
 * <p>One process-wide MT19937 stream plays the role of MATLAB's global generator: after
 * {@link #rng(long)} it yields the stream MATLAB yields after {@code rng(seed)}, so a generator
 * seeded alike builds the same model in MATLAB, Python and the JAR. {@code rand} is
 * numpy's {@code random_sample}, {@code randi([lo,hi])} is {@code lo-1+ceil((hi-lo+1)*rand)}
 * (a degenerate range still consumes a draw) and {@code randperm(n)} is the stable sort order
 * of {@code rand(1,n)}. Checked against MATLAB R2026a on 2026-10-13.</p>
 */
public final class MatlabRandom {

    private static NumpyRandomState stream = new NumpyRandomState(System.nanoTime() & 0xffffffffL);

    private MatlabRandom() {
    }

    /** Reseeds the shared stream, as MATLAB {@code rng(seed)}. */
    public static synchronized void rng(long seed) {
        stream = new NumpyRandomState(seed);
    }

    /** One MATLAB {@code rand} draw. */
    public static synchronized double rand() {
        return stream.randomSample();
    }

    /** MATLAB {@code randi([lo, hi])}. */
    public static int randi(int lo, int hi) {
        return lo - 1 + (int) Math.ceil((hi - lo + 1) * rand());
    }

    /** MATLAB {@code randperm(n)}, returned 0-based. */
    public static int[] randperm(int n) {
        final double[] u = new double[n];
        Integer[] idx = new Integer[n];
        for (int i = 0; i < n; i++) {
            u[i] = rand();
            idx[i] = i;
        }
        Arrays.sort(idx, Comparator.comparingDouble(i -> u[i])); // stable, as MATLAB sort
        int[] perm = new int[n];
        for (int i = 0; i < n; i++) {
            perm[i] = idx[i];
        }
        return perm;
    }

    /**
     * One column of Roger Stafford's {@code randfixedsum(n,1,s,a,b)}, transcribed from
     * {@code matlab/lib/thirdparty/randfixedsum.m} with its draw order: {@code rand(n-1,1)} twice,
     * then {@code rand(n,1)} for the permutation.
     */
    public static double[] randfixedsum(int n, double s, double a, double b) {
        s = (s - n * a) / (b - a);
        int k = Math.max(Math.min((int) Math.floor(s), n - 1), 0);
        s = Math.max(Math.min(s, k + 1), k);
        double[] s1 = new double[n];
        double[] s2 = new double[n];
        for (int i = 0; i < n; i++) {
            s1[i] = s - (k - i);
            s2[i] = (k + n - i) - s;
        }
        double tiny = Double.MIN_VALUE;
        double[][] w = new double[n][n + 1];
        w[0][1] = Double.MAX_VALUE;
        double[][] t = new double[Math.max(n - 1, 0)][n];
        for (int i = 2; i <= n; i++) {
            for (int c = 0; c < i; c++) {
                double tmp1 = w[i - 2][c + 1] * s1[c] / i;
                double tmp2 = w[i - 2][c] * s2[n - i + c] / i;
                w[i - 1][c + 1] = tmp1 + tmp2;
                double tmp3 = w[i - 1][c + 1] + tiny;
                boolean tmp4 = s2[n - i + c] > s1[c];
                t[i - 2][c] = tmp4 ? tmp2 / tmp3 : 1 - tmp1 / tmp3;
            }
        }
        double[] rt = new double[n - 1];
        double[] rs = new double[n - 1];
        for (int i = 0; i < n - 1; i++) {
            rt[i] = rand();
        }
        for (int i = 0; i < n - 1; i++) {
            rs[i] = rand();
        }
        double[] x = new double[n];
        int j = k + 1;
        double sm = 0.0;
        double pr = 1.0;
        for (int i = n - 1; i >= 1; i--) {
            double e = rt[n - i - 1] <= t[i - 1][j - 1] ? 1.0 : 0.0;
            double sx = Math.pow(rs[n - i - 1], 1.0 / i);
            sm = sm + (1 - sx) * pr * s / (i + 1);
            pr = sx * pr;
            x[n - i - 1] = sm + pr * e;
            s = s - e;
            j = j - (int) e;
        }
        x[n - 1] = sm + pr * s;
        int[] p = randperm(n);
        double[] out = new double[n];
        for (int i = 0; i < n; i++) {
            out[i] = (b - a) * x[p[i]] + a;
        }
        return out;
    }
}

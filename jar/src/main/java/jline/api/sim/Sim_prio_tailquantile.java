/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sim;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import static jline.io.InputOutput.line_warning;

/**
 * Tail quantile of the steady-state sojourn time per class in a non-preemptive
 * priority M/M/1 queue, by regenerative simulation with importance sampling.
 *
 * <p>K classes, Poisson arrivals of rate lambda[k], exponential service of rate
 * mu[k], one server, NON-PREEMPTIVE priority with class 1 (index 0) highest and
 * FCFS within a class. For a level p close to 1 the p-quantile Q_k(p) of the
 * response time of each class is estimated with Algorithm 1 of Guang et al.:
 * <ol>
 * <li>m2 plain regenerative cycles estimate E[alpha_k], the mean number of
 * class-k jobs per cycle;</li>
 * <li>the adaptive cross-entropy method learns exponential importance rates,
 * raising a level gamma_t (the (1-rho) sample quantile of the per-cycle
 * maximum class-k response time) until it passes Q_k(p) (Remark 1 test) or a
 * given gammaMax; without gammaMax the CE cycles stay under the importance
 * rates for their whole length while those are stable (sum lambda~/mu~ &lt; 0.95)
 * and the switching level below is the eq. (8) pilot quantile of the last CE
 * batch;</li>
 * <li>m1 cycles are sampled under a SWITCHING change of measure: importance
 * rates until the arrival of the first class-k job whose lower bound R' (own
 * service, queued class &lt;= k work and the residual service) exceeds
 * gammaMax, original rates after it; each class-k job carries the likelihood
 * ratio at its enter-service epoch;</li>
 * <li>Q^ = R_(n_p), n_p = min{n : sum_{i&gt;=n} L_(i) &lt;= (1-p)(m1/m2) sum alpha_k}
 * (eq. 8), with a batching interval over r batches (Section 4) whose half-width
 * uses the Student-t quantile with r - 1 degrees of freedom: Section 4 prints the
 * normal 1.96, the r -> infinity limit, which covers only 92% at r = 10.</li>
 * </ol>
 *
 * <p>The random numbers come from one MRG32k3a stream in L'Ecuyer's
 * double-precision form, seeded and consumed exactly as in MATLAB, Python and
 * C++, so the four agree for the same seed up to last-ulp differences of log().
 *
 * <p>Port of MATLAB sim_prio_tailquantile.m.
 *
 * <p>Reference: J. Guang, G. Hong, X. Chen, X. Peng, L. Chen, B. Bai, G. Zhang,
 * "Tail quantile estimation for non-preemptive priority queues", Proc. Winter
 * Simulation Conference 2022, 85-96.
 *
 * @since LINE 3.1.0
 */
public final class Sim_prio_tailquantile {

    private Sim_prio_tailquantile() {
    }

    /** Procedure options; the defaults are the paper's except the cycle counts. */
    public static class Options {
        /** m1 = m2 when neither is set. */
        public int cycles = 10000;
        /** Importance-sampled cycles; 0 means {@link #cycles}. */
        public int m1 = 0;
        /** Plain cycles; 0 means {@link #cycles}. */
        public int m2 = 0;
        /** N, cycles per cross-entropy iteration. */
        public int ceSamples = 10000;
        /** CE elite fraction. */
        public double rho = 0.1;
        /** CE iteration cap. */
        public int maxIter = 50;
        /** Known upper bound of Q_k(p): null, one value, or one per target class. */
        public double[] gammaMax = null;
        /** "ce" or "none" (plain regenerative estimator). */
        public String importance = "ce";
        /** Importance rates [lambda~, mu~] (1 or one row per target class); needs gammaMax. */
        public double[][] isRates = null;
        /** 1-based target classes; null means all. */
        public int[] classes = null;
        /** r, batches for the interval. */
        public int batches = 10;
        /** Interval level. */
        public double confidence = 0.95;
        /** Seed in [0, 2^31). */
        public long seed = 23000;
    }

    /** Estimate for one target class. */
    public static class Result {
        /** 1-based class index. */
        public int classIndex;
        public double p;
        public double quantile;
        public double ciLower;
        public double ciUpper;
        public double halfWidth;
        /** Estimated P(R &gt; quantile). */
        public double tailProb;
        public double[] batchQuantiles;
        public double[] lambdaIS;
        public double[] muIS;
        /** Switching level used by the importance-sampled cycles. */
        public double gammaMax;
        public int ceIterations;
        public double[] ceLevels;
        /** Class-k jobs in the m1 cycles. */
        public int numSamples;
        /** Estimate of E[alpha_k]. */
        public double meanAlpha;
        public int m1;
        public int m2;
        public String importance;
    }

    /** One run with the default options. */
    public static List<Result> sim_prio_tailquantile(double[] lambda, double[] mu, double p) {
        return sim_prio_tailquantile(lambda, mu, p, new Options());
    }

    /**
     * Estimates the p-quantile of the response time of each target class.
     *
     * @param lambda arrival rates, one per class (class 0 highest priority)
     * @param mu     service rates, one per class
     * @param p      quantile level in (0,1)
     * @param opt    procedure options
     * @return one result per target class, in the order of {@code opt.classes}
     */
    public static List<Result> sim_prio_tailquantile(double[] lambda, double[] mu, double p, Options opt) {
        if (lambda == null || mu == null || lambda.length < 1 || mu.length != lambda.length) {
            throw new IllegalArgumentException("lambda and mu must be nonempty vectors of equal length.");
        }
        final int K = lambda.length;
        double util = 0;
        for (int l = 0; l < K; l++) {
            if (!(lambda[l] > 0) || Double.isInfinite(lambda[l]) || !(mu[l] > 0) || Double.isInfinite(mu[l])) {
                throw new IllegalArgumentException("The arrival and service rates must be positive and finite.");
            }
            util += lambda[l] / mu[l];
        }
        if (util >= 1) {
            throw new IllegalArgumentException("The queue must be stable, utilization " + util + " >= 1.");
        }
        if (!(p > 0 && p < 1)) {
            throw new IllegalArgumentException("p must be a scalar in (0,1).");
        }
        final int m1 = opt.m1 > 0 ? opt.m1 : opt.cycles;
        final int m2 = opt.m2 > 0 ? opt.m2 : opt.cycles;
        final int N = opt.ceSamples;
        final int r = opt.batches;
        if (r < 2) {
            throw new IllegalArgumentException("batches must be an integer >= 2.");
        }
        if (m1 < r || m2 < r) {
            throw new IllegalArgumentException("m1 and m2 must be integers no smaller than the number of batches.");
        }
        if (N < 1) {
            throw new IllegalArgumentException("ceSamples must be a positive integer.");
        }
        if (!(opt.rho > 0 && opt.rho < 1)) {
            throw new IllegalArgumentException("rho must lie in (0,1).");
        }
        if (opt.maxIter < 1) {
            throw new IllegalArgumentException("maxIter must be a positive integer.");
        }
        if (!(opt.confidence > 0 && opt.confidence < 1)) {
            throw new IllegalArgumentException("confidence must lie in (0,1).");
        }
        if (opt.seed < 0 || opt.seed >= (1L << 31)) {
            throw new IllegalArgumentException("seed must be an integer in [0, 2^31).");
        }
        int[] classes = opt.classes;
        if (classes == null) {
            classes = new int[K];
            for (int l = 0; l < K; l++) {
                classes[l] = l + 1;
            }
        }
        if (classes.length == 0) {
            throw new IllegalArgumentException("classes must be indices in 1..K.");
        }
        for (int c : classes) {
            if (c < 1 || c > K) {
                throw new IllegalArgumentException("classes must be indices in 1..K.");
            }
        }
        final int nc = classes.length;
        String importance = opt.importance == null ? "" : opt.importance.toLowerCase();
        if (!importance.equals("ce") && !importance.equals("none")) {
            throw new IllegalArgumentException("importance must be 'ce' or 'none'.");
        }
        double[] gmax = null;
        if (opt.gammaMax != null) {
            if (opt.gammaMax.length == 1) {
                gmax = new double[nc];
                Arrays.fill(gmax, opt.gammaMax[0]);
            } else {
                gmax = opt.gammaMax.clone();
            }
            if (gmax.length != nc) {
                throw new IllegalArgumentException("gammaMax must be positive, a scalar or one value per target class.");
            }
            for (double g : gmax) {
                if (!(g > 0)) {
                    throw new IllegalArgumentException("gammaMax must be positive, a scalar or one value per target class.");
                }
            }
        }
        double[][] isr = null;
        if (opt.isRates != null) {
            if (!(opt.isRates.length == 1 || opt.isRates.length == nc)) {
                throw new IllegalArgumentException("isRates must be 1 x 2K or one row of 2K rates per target class.");
            }
            for (double[] row : opt.isRates) {
                if (row.length != 2 * K) {
                    throw new IllegalArgumentException("isRates must be 1 x 2K or one row of 2K rates per target class.");
                }
                for (double v : row) {
                    if (!(v > 0) || Double.isInfinite(v)) {
                        throw new IllegalArgumentException("isRates must be positive and finite.");
                    }
                }
            }
            if (gmax == null) {
                throw new IllegalArgumentException("isRates needs gammaMax, the level at which the measure switches back.");
            }
            isr = new double[nc][];
            for (int i = 0; i < nc; i++) {
                isr[i] = opt.isRates[opt.isRates.length == 1 ? 0 : i].clone();
            }
            importance = "given";
        }
        final double z = SimDist.norminv((1 + opt.confidence) / 2);      // Remark 1 test (large-sample CLT)
        final double tcrit = SimDist.tinv((1 + opt.confidence) / 2, r - 1); // batching interval, t_{r-1}

        Mrg rng = new Mrg(opt.seed);
        // Step 1: plain cycles, shared by every target class.
        int[][] alphaAll = new int[m2][];
        Cycle cyc = new Cycle(K);
        for (int i = 0; i < m2; i++) {
            cyc.run(lambda, mu, lambda, mu, 0, Double.POSITIVE_INFINITY, false, rng);
            alphaAll[i] = cyc.nArr.clone();
        }

        List<Result> results = new ArrayList<Result>();
        for (int ci = 0; ci < nc; ci++) {
            final int kk = classes[ci];
            final int k = kk - 1;
            double[] alpha = new double[m2];
            double sumAlpha = 0;
            for (int i = 0; i < m2; i++) {
                alpha[i] = alphaAll[i][k];
                sumAlpha += alpha[i];
            }
            final double abar = sumAlpha / m2;
            if (abar <= 0) {
                throw new IllegalArgumentException("No class-" + kk + " job was seen in " + m2 + " cycles; increase m2.");
            }
            List<Double> ceLevels = new ArrayList<Double>();
            int ceIter = 0;
            double[] lamIS;
            double[] muIS;
            double gsw;
            boolean useIS;
            if (importance.equals("none")) {
                lamIS = lambda.clone();
                muIS = mu.clone();
                gsw = Double.POSITIVE_INFINITY;
                useIS = false;
            } else if (importance.equals("given")) {
                lamIS = Arrays.copyOfRange(isr[ci], 0, K);
                muIS = Arrays.copyOfRange(isr[ci], K, 2 * K);
                gsw = gmax[ci];
                useIS = true;
            } else {
                lamIS = lambda.clone();
                muIS = mu.clone();
                useIS = true;
                double gPrev = Double.POSITIVE_INFINITY;
                double[][] lastR = null;
                double[][] lastL = null;
                boolean reached = false;
                Double gTarget = gmax != null ? Double.valueOf(gmax[ci]) : null;
                for (int it = 1; it <= opt.maxIter; it++) {
                    // CE-stage switching level: with a known target, switch there;
                    // otherwise keep the whole cycle under the importance rates while
                    // they are stable, so the CE statistics see the full excursion,
                    // and fall back to the last level when they are not.
                    double loadIS = 0;
                    for (int l = 0; l < K; l++) {
                        loadIS += lamIS[l] / muIS[l];
                    }
                    double gswCE = gTarget != null ? gTarget.doubleValue()
                            : (loadIS < 0.95 ? Double.POSITIVE_INFINITY : gPrev);
                    double[] maxR = new double[N];
                    double[] T = new double[N];
                    int[][] nA = new int[N][];
                    int[][] nS = new int[N][];
                    double[][] sS = new double[N][];
                    double[][] jobsR = new double[N][];
                    double[][] jobsL = new double[N][];
                    for (int i = 0; i < N; i++) {
                        cyc.run(lambda, mu, lamIS, muIS, k, gswCE, true, rng);
                        jobsR[i] = cyc.rArray();
                        jobsL[i] = cyc.lArray();
                        for (double v : jobsR[i]) {
                            if (v > maxR[i]) {
                                maxR[i] = v;
                            }
                        }
                        T[i] = cyc.T;
                        nA[i] = cyc.nA.clone();
                        nS[i] = cyc.nS.clone();
                        sS[i] = cyc.sS.clone();
                    }
                    double[] srt = maxR.clone();
                    Arrays.sort(srt);
                    double g = srt[(int) Math.ceil((1 - opt.rho) * N) - 1];
                    if (gTarget != null) {
                        g = Math.min(g, gTarget.doubleValue());
                    }
                    double[] w = new double[N];
                    for (int i = 0; i < N; i++) {
                        double acc = 0;
                        for (int j = 0; j < jobsR[i].length; j++) {
                            if (jobsR[i][j] > g) {
                                acc += jobsL[i][j];
                            }
                        }
                        w[i] = acc;
                    }
                    double[][] upd = ceUpdate(w, T, nA, nS, sS, lamIS, muIS);
                    lamIS = upd[0];
                    muIS = upd[1];
                    ceIter = it;
                    ceLevels.add(g);
                    boolean stop;
                    if (gTarget != null) {
                        stop = g >= gTarget.doubleValue();
                    } else {
                        double sw = 0;
                        for (double v : w) {
                            sw += v;
                        }
                        double ghat = (sw / N) / abar;
                        double se = Math.sqrt(var(w) / N + ghat * ghat * var(alpha) / m2) / abar;
                        stop = ghat + z * se < 1 - p;
                    }
                    gPrev = g;
                    lastR = jobsR;
                    lastL = jobsL;
                    if (stop) {
                        reached = true;
                        break;
                    }
                }
                if (!reached) {
                    line_warning("sim_prio_tailquantile", String.format(
                            "class %d: the CE level did not pass Q(p) in %d iterations (last level %g); "
                                    + "the estimate stays unbiased but may be inefficient.", kk, opt.maxIter, gPrev));
                }
                gsw = gPrev;
                if (gTarget == null && reached) {
                    // Pilot switching level: the eq. (8) quantile of the last CE batch.
                    int tot = 0;
                    for (double[] a : lastR) {
                        tot += a.length;
                    }
                    if (tot > 0) {
                        double[] Rp = new double[tot];
                        double[] Lp = new double[tot];
                        int o = 0;
                        for (int i = 0; i < N; i++) {
                            for (int j = 0; j < lastR[i].length; j++) {
                                Rp[o] = lastR[i][j];
                                Lp[o] = lastL[i][j];
                                o++;
                            }
                        }
                        gsw = quantile(Rp, Lp, 0, tot, p, N, m2, sumAlpha)[0];
                    }
                }
            }

            // Step 3: importance-sampled cycles under the switching change of measure.
            DoubleList rAll = new DoubleList();
            DoubleList lAll = new DoubleList();
            int[] cycEnd = new int[m1 + 1];
            for (int i = 0; i < m1; i++) {
                cyc.run(lambda, mu, lamIS, muIS, k, gsw, useIS, rng);
                for (int j = 0; j < cyc.nJobs; j++) {
                    rAll.add(cyc.R[j]);
                    lAll.add(Math.exp(cyc.logL[j]));
                }
                cycEnd[i + 1] = rAll.size;
            }
            if (rAll.size == 0) {
                throw new IllegalArgumentException("No class-" + kk + " job was seen in " + m1
                        + " importance-sampled cycles; increase m1.");
            }
            double[] Rv = rAll.toArray();
            double[] Lv = lAll.toArray();
            double[] qt = quantile(Rv, Lv, 0, Rv.length, p, m1, m2, sumAlpha);
            double q = qt[0];
            double[] qb = new double[r];
            for (int b = 0; b < r; b++) {
                int i1 = (int) ((long) b * m1 / r);
                int i2 = (int) ((long) (b + 1) * m1 / r);
                int j1 = (int) ((long) b * m2 / r);
                int j2 = (int) ((long) (b + 1) * m2 / r);
                int a = cycEnd[i1];
                int e = cycEnd[i2];
                if (e <= a) {
                    throw new IllegalArgumentException("Batch " + (b + 1) + " holds no class-" + kk
                            + " job; increase m1 or reduce batches.");
                }
                double sa = 0;
                for (int j = j1; j < j2; j++) {
                    sa += alpha[j];
                }
                qb[b] = quantile(Rv, Lv, a, e, p, i2 - i1, j2 - j1, sa)[0];
            }
            double ss = 0;
            for (double v : qb) {
                ss += (v - q) * (v - q);
            }
            double hw = tcrit * Math.sqrt(ss / (r - 1)) / Math.sqrt(r);

            Result res = new Result();
            res.classIndex = kk;
            res.p = p;
            res.quantile = q;
            res.ciLower = q - hw;
            res.ciUpper = q + hw;
            res.halfWidth = hw;
            res.tailProb = (qt[1] / m1) / abar;
            res.batchQuantiles = qb;
            res.lambdaIS = lamIS;
            res.muIS = muIS;
            res.gammaMax = gsw;
            res.ceIterations = ceIter;
            res.ceLevels = new double[ceLevels.size()];
            for (int i = 0; i < ceLevels.size(); i++) {
                res.ceLevels[i] = ceLevels.get(i);
            }
            res.numSamples = Rv.length;
            res.meanAlpha = abar;
            res.m1 = m1;
            res.m2 = m2;
            res.importance = importance;
            results.add(res);
        }
        return results;
    }

    private static double var(double[] x) {
        int n = x.length;
        if (n < 2) {
            return 0;
        }
        double s = 0;
        for (double v : x) {
            s += v;
        }
        double mx = s / n;
        double acc = 0;
        for (double v : x) {
            acc += (v - mx) * (v - mx);
        }
        return acc / (n - 1);
    }

    /** Eq. (8) over R[from, to): {estimate, tail weight above it}. */
    private static double[] quantile(double[] R, double[] L, int from, int to, double p,
                                     int m1, int m2, double sumAlpha) {
        int n = to - from;
        Integer[] ord = new Integer[n];
        for (int i = 0; i < n; i++) {
            ord[i] = from + i;
        }
        final double[] Rr = R;
        Arrays.sort(ord, (a, b) -> Double.compare(Rr[a], Rr[b]));  // stable merge sort
        double thr = (1 - p) * m1 / m2 * sumAlpha;
        double suf = 0;
        int np = n + 1;
        for (int i = n; i >= 1; i--) {
            suf += L[ord[i - 1]];
            if (suf <= thr) {
                np = i;
            } else {
                break;
            }
        }
        if (np > n) {
            np = n;
        }
        double q = R[ord[np - 1]];
        double tail = 0;
        for (int i = n; i >= 1; i--) {
            if (R[ord[i - 1]] > q) {
                tail += L[ord[i - 1]];
            } else {
                break;
            }
        }
        return new double[]{q, tail};
    }

    /** Closed-form CE solution, eqs. (5)-(6). */
    private static double[][] ceUpdate(double[] w, double[] T, int[][] nA, int[][] nS, double[][] sS,
                                       double[] lamOld, double[] muOld) {
        int K = lamOld.length;
        double[] lamNew = lamOld.clone();
        double[] muNew = muOld.clone();
        double wT = 0;
        for (int i = 0; i < w.length; i++) {
            wT += w[i] * T[i];
        }
        for (int l = 0; l < K; l++) {
            double na = 0;
            double ns = 0;
            double ws = 0;
            for (int i = 0; i < w.length; i++) {
                na += w[i] * nA[i][l];
                ns += w[i] * nS[i][l];
                ws += w[i] * sS[i][l];
            }
            if (na > 0 && wT > 0) {
                lamNew[l] = na / wT;
            }
            if (ns > 0 && ws > 0) {
                muNew[l] = ns / ws;
            }
        }
        return new double[][]{lamNew, muNew};
    }

    /** Growable primitive double list. */
    private static final class DoubleList {
        double[] a = new double[64];
        int size = 0;

        void add(double v) {
            if (size == a.length) {
                a = Arrays.copyOf(a, 2 * size);
            }
            a[size++] = v;
        }

        double[] toArray() {
            return Arrays.copyOf(a, size);
        }
    }

    /** L'Ecuyer's MRG32k3a in double precision (SSJ's nextValue). */
    static final class Mrg {
        private static final double M1 = 4294967087.0;
        private static final double M2 = 4294944443.0;
        private static final double NORM = 2.328306549295727688e-10;
        private final double[] s = new double[6];

        Mrg(long seed) {
            long[] a = {1, 65539, 69069, 1, 65539, 69069};
            long[] b = {12345, 54321, 98765, 13579, 24680, 11111};
            for (int i = 0; i < 6; i++) {
                long m = i < 3 ? 4294967087L : 4294944443L;
                s[i] = (double) (1 + (seed * a[i] + b[i]) % (m - 1));
            }
        }

        double next() {
            double p1 = 1403580.0 * s[1] - 810728.0 * s[0];
            p1 -= Math.floor(p1 / M1) * M1;
            if (p1 < 0.0) {
                p1 += M1;
            }
            s[0] = s[1];
            s[1] = s[2];
            s[2] = p1;
            double p2 = 527612.0 * s[5] - 1370589.0 * s[3];
            p2 -= Math.floor(p2 / M2) * M2;
            if (p2 < 0.0) {
                p2 += M2;
            }
            s[3] = s[4];
            s[4] = s[5];
            s[5] = p2;
            return p1 > p2 ? (p1 - p2) * NORM : (p1 - p2 + M1) * NORM;
        }
    }

    /** One regenerative cycle; buffers are reused across cycles. */
    private static final class Cycle {
        final int K;
        double[] R = new double[16];
        double[] logL = new double[16];
        int nJobs;
        final int[] nArr;
        final int[] nA;
        final int[] nS;
        final double[] sS;
        double T;
        private final double[] na;
        private double[][] qa;
        private double[][] qs;
        private final int[] head;
        private final int[] tail;

        Cycle(int K) {
            this.K = K;
            nArr = new int[K];
            nA = new int[K];
            nS = new int[K];
            sS = new double[K];
            na = new double[K];
            qa = new double[K][16];
            qs = new double[K][16];
            head = new int[K];
            tail = new int[K];
        }

        double[] rArray() {
            return Arrays.copyOf(R, nJobs);
        }

        double[] lArray() {
            double[] out = new double[nJobs];
            for (int j = 0; j < nJobs; j++) {
                out[j] = Math.exp(logL[j]);
            }
            return out;
        }

        private void record(double r, double ll) {
            if (nJobs == R.length) {
                R = Arrays.copyOf(R, 2 * nJobs);
                logL = Arrays.copyOf(logL, 2 * nJobs);
            }
            R[nJobs] = r;
            logL[nJobs] = ll;
            nJobs++;
        }

        private void enqueue(int l, double t, double S) {
            if (tail[l] == qa[l].length) {
                qa[l] = Arrays.copyOf(qa[l], 2 * tail[l]);
                qs[l] = Arrays.copyOf(qs[l], 2 * tail[l]);
            }
            qa[l][tail[l]] = t;
            qs[l][tail[l]] = S;
            tail[l]++;
        }

        void run(double[] lam, double[] mu, double[] lamIS, double[] muIS, int k, double gsw,
                 boolean useIS, Mrg rng) {
            nJobs = 0;
            Arrays.fill(nArr, 0);
            Arrays.fill(nA, 0);
            Arrays.fill(nS, 0);
            Arrays.fill(sS, 0.0);
            Arrays.fill(head, 0);
            Arrays.fill(tail, 0);
            T = 0;
            boolean isOn = useIS;
            double logJ = 0;
            double c = 0;
            for (int l = 0; l < K; l++) {
                c += lamIS[l] - lam[l];
            }
            double logFrozen = 0;
            for (int l = 0; l < K; l++) {
                double rate = isOn ? lamIS[l] : lam[l];
                na[l] = -Math.log(rng.next()) / rate;
            }
            boolean busy = false;
            double dep = Double.POSITIVE_INFINITY;
            int svcCls = -1;
            double svcArr = 0;
            double svcLogL = 0;
            double work = 0;
            int nqk = 0;
            while (true) {
                double tmin = na[0];
                int l = 0;
                for (int j = 1; j < K; j++) {
                    if (na[j] < tmin) {
                        tmin = na[j];
                        l = j;
                    }
                }
                if (busy && dep <= tmin) {
                    double t = dep;
                    if (svcCls == k) {
                        record(t - svcArr, svcLogL);
                    }
                    int j = -1;
                    for (int jj = 0; jj < K; jj++) {
                        if (head[jj] < tail[jj]) {
                            j = jj;
                            break;
                        }
                    }
                    if (j < 0) {
                        if (isOn) {
                            T = t;
                        }
                        return;
                    }
                    double arr = qa[j][head[j]];
                    double S = qs[j][head[j]];
                    head[j]++;
                    if (j <= k) {
                        work -= S;
                        nqk--;
                        if (nqk == 0) {
                            work = 0;
                        }
                    }
                    if (j > k) {
                        double rate = isOn ? muIS[j] : mu[j];
                        S = -Math.log(rng.next()) / rate;
                        if (isOn) {
                            nS[j]++;
                            sS[j] += S;
                            logJ += Math.log(mu[j] / muIS[j]) - (mu[j] - muIS[j]) * S;
                        }
                    }
                    dep = t + S;
                    svcCls = j;
                    svcArr = arr;
                    if (j == k) {
                        svcLogL = isOn ? logJ + c * t : logFrozen;
                    }
                } else {
                    double t = tmin;
                    nArr[l]++;
                    if (isOn) {
                        nA[l]++;
                        logJ += Math.log(lam[l] / lamIS[l]);
                    }
                    double S = 0;
                    if (l <= k) {
                        double rate = isOn ? muIS[l] : mu[l];
                        S = -Math.log(rng.next()) / rate;
                        if (isOn) {
                            nS[l]++;
                            sS[l] += S;
                            logJ += Math.log(mu[l] / muIS[l]) - (mu[l] - muIS[l]) * S;
                        }
                    }
                    boolean switched = false;
                    if (l == k && isOn) {
                        double rp = busy ? dep - t + work + S : work + S;
                        if (rp > gsw) {
                            isOn = false;
                            switched = true;
                            T = t;
                            logFrozen = logJ + c * t;
                            for (int j = 0; j < K; j++) {
                                na[j] = t - Math.log(rng.next()) / lam[j];
                            }
                        }
                    }
                    if (!switched) {
                        double rate = isOn ? lamIS[l] : lam[l];
                        na[l] = t - Math.log(rng.next()) / rate;
                    }
                    if (!busy) {
                        if (l > k) {
                            double rate = isOn ? muIS[l] : mu[l];
                            S = -Math.log(rng.next()) / rate;
                            if (isOn) {
                                nS[l]++;
                                sS[l] += S;
                                logJ += Math.log(mu[l] / muIS[l]) - (mu[l] - muIS[l]) * S;
                            }
                        }
                        busy = true;
                        dep = t + S;
                        svcCls = l;
                        svcArr = t;
                        if (l == k) {
                            svcLogL = isOn ? logJ + c * t : logFrozen;
                        }
                    } else {
                        enqueue(l, t, S);
                        if (l <= k) {
                            work += S;
                            nqk++;
                        }
                    }
                }
            }
        }
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import jline.lang.processes.Disabled;
import jline.lang.processes.Distribution;

/**
 * Cumulative incidence functions of the transitions out of one semi-Markov
 * stage, and the stage's holding-time CDF, on ascending instants.
 *
 * <p>{@code arcs[h]} is the law of the transition to h, or null where there is
 * none. {@code probs} selects how they combine:
 * <ul>
 * <li>null: COMPETING arcs. Each is a latent clock started on entry and the
 * first to ring picks the destination, so the transition intensity of arc h is
 * the hazard of its own law (Asanjarani et al., Approach II) and
 * CIF_h(t) = int_0^t prod_{k!=h} (1 - F_k(s)) dF_h(s),
 * Fhold(t) = 1 - prod_k (1 - F_k(t)).</li>
 * <li>an E-vector: KERNEL arcs. The destination is drawn on entry with
 * probability probs[h] and the sojourn then follows arcs[h] (Approach I), so
 * CIF_h(t) = probs[h] F_h(t) and Fhold(t) = sum_h probs[h] F_h(t).</li>
 * </ul>
 *
 * <p>The competing integral is a Stieltjes sum with the survival of the other
 * clocks at each interval's midpoint; when t[0] &gt; 0 the stretch [0, t[0]] is
 * summed on 200 intervals of its own so that C[h][0] is not a one-interval guess.
 *
 * <p>Port of MATLAB smp_stage_cif.m. Reference: A. Asanjarani, B. Liquet,
 * Y. Nazarathy, Estimation of semi-Markov multi-state models: a comparison of the
 * sojourn times and transition intensities approaches, arXiv:2005.14462 (2020),
 * Eqs. (7), (9), (12).
 */
public final class Smp_stage_cif {

    private Smp_stage_cif() {
    }

    /** The cumulative incidences C (E x nt, zero rows where there is no arc) and the holding-time CDF. */
    public static final class Result {
        public final double[][] C;
        public final double[] Fhold;

        Result(double[][] C, double[] Fhold) {
            this.C = C;
            this.Fhold = Fhold;
        }
    }

    public static Result smp_stage_cif(Distribution[] arcs, double[] probs, double[] t) {
        int E = arcs.length;
        int nt = t.length;
        double[][] C = new double[E][nt];
        double[] Fhold = new double[nt];
        int[] live = liveArcs(arcs);
        if (nt == 0 || live.length == 0) {
            return new Result(C, Fhold);
        }
        if (probs != null) {
            for (int h : live) {
                double[] Fh = cdfRow(arcs[h], t);
                for (int k = 0; k < nt; k++) {
                    C[h][k] = probs[h] * Fh[k];
                    Fhold[k] += probs[h] * Fh[k];
                }
            }
            return new Result(C, Fhold);
        }
        int npre = 0;
        double[] g = t;
        if (t[0] > 0) {
            double[] pre = linspace(0, t[0], 201);
            g = new double[200 + nt];
            System.arraycopy(pre, 0, g, 0, 200);
            System.arraycopy(t, 0, g, 200, nt);
            npre = 200;
        }
        int ng = g.length;
        int nl = live.length;
        double[][] F = new double[nl][];
        double[][] Fm = new double[nl][];
        double[] gm = new double[ng - 1];
        for (int k = 0; k < ng - 1; k++) {
            gm[k] = (g[k] + g[k + 1]) / 2;
        }
        for (int k = 0; k < nl; k++) {
            F[k] = cdfRow(arcs[live[k]], g);
            Fm[k] = cdfRow(arcs[live[k]], gm);
        }
        for (int k = 0; k < nl; k++) {
            double acc = 0;
            double[] Ck = new double[ng];
            for (int j = 0; j < ng - 1; j++) {
                double sother = 1;
                for (int o = 0; o < nl; o++) {
                    if (o != k) {
                        sother *= 1 - Fm[o][j];
                    }
                }
                acc += (F[k][j + 1] - F[k][j]) * sother;
                Ck[j + 1] = acc;
            }
            System.arraycopy(Ck, npre, C[live[k]], 0, nt);
        }
        for (int j = 0; j < nt; j++) {
            double s = 1;
            for (int k = 0; k < nl; k++) {
                s *= 1 - F[k][npre + j];
            }
            Fhold[j] = 1 - s;
        }
        return new Result(C, Fhold);
    }

    /** Indices of the arcs that exist (neither null nor Disabled). */
    static int[] liveArcs(Distribution[] arcs) {
        int n = 0;
        for (Distribution a : arcs) {
            if (a != null && !(a instanceof Disabled)) {
                n++;
            }
        }
        int[] live = new int[n];
        n = 0;
        for (int h = 0; h < arcs.length; h++) {
            if (arcs[h] != null && !(arcs[h] instanceof Disabled)) {
                live[n++] = h;
            }
        }
        return live;
    }

    /** The law's CDF on the instants t, clamped to [0,1]. */
    static double[] cdfRow(Distribution d, double[] t) {
        double[] F = new double[t.length];
        for (int k = 0; k < t.length; k++) {
            F[k] = Math.min(Math.max(d.evalCDF(t[k]), 0.0), 1.0);
        }
        return F;
    }

    /** MATLAB linspace: d1 + k*(d2-d1)/(n-1), with both ends exact. */
    public static double[] linspace(double d1, double d2, int n) {
        double[] y = new double[n];
        if (n == 1) {
            y[0] = d2;
            return y;
        }
        int n1 = n - 1;
        for (int k = 0; k < n; k++) {
            y[k] = d1 + k * (d2 - d1) / n1;
        }
        y[0] = d1;
        y[n1] = d2;
        return y;
    }
}

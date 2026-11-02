/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.mc;

import java.util.Arrays;

import jline.lang.processes.Distribution;

/**
 * Embedded jump probabilities P and mean holding time m of one semi-Markov
 * stage whose transitions are given as in {@link Smp_stage_cif}: competing latent
 * clocks when probs is null, a kernel (destination drawn on entry, then its
 * sojourn law) when probs is an E-vector.
 *
 * <p>A kernel stage needs no quadrature: P = probs and m = sum_h probs[h] E[arcs[h]].
 * A competing stage has P[h] = CIF_h(Inf) and m = int_0^Inf prod_k (1-F_k(t)) dt,
 * summed on a grid shared by all four codebases:
 * <ul>
 * <li>U starts at the largest arc mean and doubles until the joint survival is
 * at most 1e-12, or until U reaches 1e8 times that mean (heavy tails);</li>
 * <li>the grid is 20001 equispaced points on [0,U], joined with 4001 points on
 * [0, min(U, 40 E[arcs[k]])] and the instant E[arcs[k]] for every arc k, so a
 * fast clock beside a slow one is resolved on its own scale and a Det arc jumps
 * on a grid point;</li>
 * <li>P sums the Stieltjes increments of Smp_stage_cif and is renormalized to 1,
 * and m is Simpson's rule per interval.</li>
 * </ul>
 * Every arc must have a finite positive mean. Port of MATLAB smp_stage_quad.m.
 */
public final class Smp_stage_quad {

    private Smp_stage_quad() {
    }

    /** P (length E), the mean holding time m and the support end U. */
    public static final class Result {
        public final double[] P;
        public final double m;
        public final double U;

        Result(double[] P, double m, double U) {
            this.P = P;
            this.m = m;
            this.U = U;
        }
    }

    public static Result smp_stage_quad(Distribution[] arcs, double[] probs) {
        int E = arcs.length;
        double[] P = new double[E];
        int[] live = Smp_stage_cif.liveArcs(arcs);
        if (live.length == 0) {
            return new Result(P, 0, 0);
        }
        double[] mu = new double[live.length];
        for (int k = 0; k < live.length; k++) {
            mu[k] = arcs[live[k]].getMean();
            if (!(Double.isFinite(mu[k]) && mu[k] > 0)) {
                throw new IllegalArgumentException(String.format("The %s law of the transition to stage %d has mean %g: "
                        + "a semi-Markov stage needs every transition law to have a finite positive mean.",
                        arcs[live[k]].getClass().getSimpleName(), live[k] + 1, mu[k]));
            }
        }
        if (probs != null) {
            double m = 0;
            double mumax = 0;
            for (int k = 0; k < live.length; k++) {
                P[live[k]] = probs[live[k]];
                m += probs[live[k]] * mu[k];
                mumax = Math.max(mumax, mu[k]);
            }
            return new Result(P, m, mumax);
        }
        double mumax = 0;
        for (double v : mu) {
            mumax = Math.max(mumax, v);
        }
        double U = mumax;
        while (survival(arcs, live, U) > 1e-12 && U < 1e8 * mumax) {
            U = 2 * U;
        }
        int ng = 20001 + live.length * 4002;
        double[] g = new double[ng];
        int pos = 0;
        double[] base = Smp_stage_cif.linspace(0, U, 20001);
        System.arraycopy(base, 0, g, pos, base.length);
        pos += base.length;
        for (int k = 0; k < live.length; k++) {
            double[] lk = Smp_stage_cif.linspace(0, Math.min(U, 40 * mu[k]), 4001);
            System.arraycopy(lk, 0, g, pos, lk.length);
            pos += lk.length;
            g[pos++] = Math.min(mu[k], U);
        }
        g = unique(g);
        Smp_stage_cif.Result r = Smp_stage_cif.smp_stage_cif(arcs, null, g);
        int n = g.length;
        double tot = 0;
        for (int h = 0; h < E; h++) {
            P[h] = r.C[h][n - 1];
            tot += P[h];
        }
        if (tot > 0) {
            for (int h = 0; h < E; h++) {
                P[h] /= tot;
            }
        }
        double[] gm = new double[n - 1];
        for (int k = 0; k < n - 1; k++) {
            gm[k] = (g[k] + g[k + 1]) / 2;
        }
        double[] Fm = Smp_stage_cif.smp_stage_cif(arcs, null, gm).Fhold;
        double m = 0;
        for (int k = 0; k < n - 1; k++) {
            m += ((1 - r.Fhold[k]) + 4 * (1 - Fm[k]) + (1 - r.Fhold[k + 1])) * (g[k + 1] - g[k]);
        }
        m /= 6;
        return new Result(P, m, U);
    }

    private static double survival(Distribution[] arcs, int[] live, double t) {
        double s = 1;
        for (int k : live) {
            s *= 1 - arcs[k].evalCDF(t);
        }
        return s;
    }

    /** Sorted distinct values, as MATLAB unique. */
    public static double[] unique(double[] v) {
        double[] s = v.clone();
        Arrays.sort(s);
        int n = 0;
        for (int k = 0; k < s.length; k++) {
            if (n == 0 || s[k] != s[n - 1]) {
                s[n++] = s[k];
            }
        }
        return Arrays.copyOf(s, n);
    }
}

/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.pfqn.nc;

import java.util.List;
import java.util.function.ToDoubleFunction;

/**
 * Importance-sampling (IS) estimate of the normalizing constant of a closed
 * two-station order-independent (OI) tandem. This is {@link Pfqn_pas_is} with an
 * EMPTY swap graph: it does not restrict the sampled orderings to a pass-and-swap
 * communicating class but samples over ALL microstates (every ordering of the
 * present jobs is feasible), thereby recovering the plain OI normalizing constant
 * of pfqn_ncoi (which it estimates by Monte Carlo rather than exact
 * balanced-fairness convolution).
 *
 * <p>Two OI stations (1 = upstream, 2 = downstream) hold all N jobs (no delay).
 * Writing Phi_m for the balanced-fairness balance function of station m,
 *   G = sum_{c in D} sum_{k=0..ell} Phi_1(c_{1..k}) Phi_2(c_{ell..k+1}),
 * with the ordered product Phi_m(q) = prod_p 1/mu_m(n(q_{1..p})), n(.) the per-class
 * COUNT vector of the prefix. Orderings c are drawn by placing, at each step, a
 * uniformly random present class; xi = number of class-r jobs in the prefix yields
 * the class-r mean queue length at station 1 (auto-normalized IS).
 *
 * <p>Port of matlab/src/api/pfqn/pfqn_oi_is.m.
 */
public final class Pfqn_oi_is {
    private Pfqn_oi_is() {}

    /** Result of {@link #pfqn_oi_is}: G, log G, and (2 x R) mean queue lengths. */
    public static final class Result {
        public final double G;
        public final double lG;
        public final double[][] Q;   // Q[0] station 1, Q[1] station 2

        public Result(double G, double lG, double[][] Q) {
            this.G = G;
            this.lG = lG;
            this.Q = Q;
        }
    }

    /**
     * @param N        (1 x R) closed population vector (the macrostate), finite.
     * @param mu       list of exactly two OI rank-rate handles; mu.get(m)(n) returns
     *                 the total OI rank rate of station m for the per-class occupancy
     *                 (count) vector n.
     * @param nsamples number of IS samples (MATLAB default 1e4).
     * @param seed     RNG seed for reproducibility.
     * @param verbose  print progress when true.
     */
    public static Result pfqn_oi_is(int[] N, List<ToDoubleFunction<int[]>> mu,
                                   long nsamples, long seed, boolean verbose) {
        return pfqn_oi_is(N, mu, nsamples, seed, verbose, true);
    }

    /**
     * As {@link #pfqn_oi_is(int[], List, long, long, boolean)}, with the queue-length
     * coefficients made optional (MATLAB options.qlen). False estimates ONLY G: the
     * prefix-count coefficients are not accumulated and Q comes back zero. The
     * ordering is drawn from the same stream either way, so G is unchanged.
     */
    public static Result pfqn_oi_is(int[] N, List<ToDoubleFunction<int[]>> mu,
                                   long nsamples, long seed, boolean verbose, boolean wantQlen) {
        if (mu == null || mu.size() != 2) {
            throw new RuntimeException("pfqn_oi_is models a two-station OI tandem: mu must have exactly two rate functions.");
        }
        for (int r = 0; r < N.length; r++) {
            if (!Double.isFinite(N[r])) {
                throw new RuntimeException("pfqn_oi_is requires finite (closed) populations.");
            }
        }
        // Empty swap graph: every ordering of the present jobs is feasible.
        Pfqn_pas_is.Result res = Pfqn_pas_is.pfqn_pas_is(N, mu, null, nsamples, seed, verbose, wantQlen);
        return new Result(res.G, res.lG, res.Q);
    }

    /** MATLAB defaults: 1e4 samples, queue lengths estimated, not verbose. */
    public static Result pfqn_oi_is(int[] N, List<ToDoubleFunction<int[]>> mu, long seed) {
        return pfqn_oi_is(N, mu, 10000L, seed, false, true);
    }
}

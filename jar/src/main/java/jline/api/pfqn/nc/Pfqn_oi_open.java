/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.pfqn.nc;

import java.util.Arrays;
import java.util.function.Predicate;
import java.util.function.ToDoubleFunction;

/**
 * Exact steady-state means of an OPEN order-independent (OI) station fed by
 * Poisson traffic.
 *
 * <p>Port of {@code matlab/src/api/pfqn/pfqn_oi_open.m}. An OI queue is
 * quasi-reversible (Berezner, Kriel and Krzesinski 1995, Thm 1), so in an open
 * network of OI and BCMP stations each OI station has the isolated
 * product-form marginal
 * <pre>
 *   pi(n) = P0 * Phi(n) * prod_r lambda_r^{n_r},
 *   Phi(0) = 1,  Phi(n) = (1/mu(n)) sum_{r: n_r&gt;0} Phi(n - e_r),
 * </pre>
 * with lambda_r the class-r traffic offered to the station. The infinite sum
 * P0 = 1/sum_n Phi(n) lambda^n is evaluated exactly by the saturation
 * recursion of {@link Pfqn_oi_mixed} (the open station is its table with no
 * closed class: a one-point lattice) whenever the rate saturates, and by the
 * doubling-cutoff {@code oi.trunc} branch otherwise. With unit cutoffs the
 * recursion is the class-subset recursion of Bonald, Comte and Mathieu (2017),
 * G(A)(mu(A) - lambda(A)) = sum_{i in A} lambda_i G(A \ {i}).
 */
public final class Pfqn_oi_open {
    private Pfqn_oi_open() {}

    /** Means of the open OI station. */
    public static final class Result {
        /** (R) mean number of class-r jobs E[n_r] (Inf when unstable). */
        public final double[] Q;
        /** (R) mean number of class-r jobs in service E[sir_r] (Inf when unstable). */
        public final double[] Usir;
        /** probability that the station is empty (0 when unstable). */
        public final double P0;
        /** false when some reachable macrostate has den(m) &lt;= 0. */
        public final boolean stable;
        /** (R) cutoffs used (frozen T for {@code oi.trunc}). */
        public final int[] tau;
        /** {@code oi} (exact) or {@code oi.trunc}. */
        public final String method;

        public Result(double[] Q, double[] Usir, double P0, boolean stable, int[] tau, String method) {
            this.Q = Q;
            this.Usir = Usir;
            this.P0 = P0;
            this.stable = stable;
            this.tau = tau;
            this.method = method;
        }
    }

    public static Result pfqn_oi_open(double[] lambda, ToDoubleFunction<int[]> mu) {
        return pfqn_oi_open(lambda, mu, Pfqn_oi_mixed.DEFAULT_TOL, Pfqn_oi_mixed.DEFAULT_TAUMAX,
                Pfqn_oi_mixed.DEFAULT_MAXSTATES);
    }

    /**
     * @param lambda    (R) class traffic offered to the station (&gt;= 0)
     * @param mu        permutation-invariant total rate mu(n) on the per-class count vector
     * @param tol       relative tolerance of the {@code oi.trunc} branch
     * @param taumax    per-class cutoff search limit
     * @param maxstates macrostate budget of the {@code oi.trunc} branch
     * @return the station means
     */
    public static Result pfqn_oi_open(double[] lambda, ToDoubleFunction<int[]> mu,
                                      double tol, int taumax, double maxstates) {
        return pfqn_oi_open(lambda, mu, tol, taumax, maxstates, null);
    }

    /** As {@link #pfqn_oi_open(double[], ToDoubleFunction, double, int, double)} with default options and an admissible set. */
    public static Result pfqn_oi_open(double[] lambda, ToDoubleFunction<int[]> mu, Predicate<int[]> admissible) {
        return pfqn_oi_open(lambda, mu, Pfqn_oi_mixed.DEFAULT_TOL, Pfqn_oi_mixed.DEFAULT_TAUMAX,
                Pfqn_oi_mixed.DEFAULT_MAXSTATES, admissible);
    }

    /**
     * @param lambda     (R) class traffic offered to the station (&gt;= 0)
     * @param mu         permutation-invariant total rate mu(n) on the per-class count vector
     * @param tol        relative tolerance of the {@code oi.trunc} branch
     * @param taumax     per-class cutoff search limit
     * @param maxstates  macrostate budget of the {@code oi.trunc} branch
     * @param admissible admissible(n) on the per-class count vector, or null. When
     *                   given, the station holds only the states with admissible(n)
     *                   true and an arrival that would leave the set is lost (an OI
     *                   loss queue). The set must contain 0 and be closed under
     *                   removing a job; the law is the unrestricted one renormalized
     *                   over it. Example: the FCFM non-bipartite matching model
     *                   (Comte 2022) is mu(n) = lambda(N(supp n)) with admissible(n)
     *                   true when supp n is an independent set of the compatibility
     *                   graph. See {@link Pfqn_oi_mixed}.
     * @return the station means
     */
    public static Result pfqn_oi_open(double[] lambda, ToDoubleFunction<int[]> mu,
                                      double tol, int taumax, double maxstates, Predicate<int[]> admissible) {
        int R = lambda.length;
        double[] N = new double[R];
        Arrays.fill(N, Double.POSITIVE_INFINITY);
        Pfqn_oi_mixed.Result res = Pfqn_oi_mixed.pfqn_oi_mixed(lambda, N, mu, tol, taumax, maxstates, admissible);
        double[] Q = new double[R];
        double[] Usir = new double[R];
        if (!res.stable) {
            for (int r = 0; r < R; r++) {
                Q[r] = lambda[r] <= 0 ? 0.0 : Double.POSITIVE_INFINITY;
                Usir[r] = Q[r];
            }
            return new Result(Q, Usir, 0.0, false, res.tau, res.method);
        }
        double W = res.W[0];
        for (int r = 0; r < R; r++) {
            Q[r] = res.H[0][r] / W;
            Usir[r] = res.S[0][r] / W;
        }
        return new Result(Q, Usir, 1.0 / W, true, res.tau, res.method);
    }
}

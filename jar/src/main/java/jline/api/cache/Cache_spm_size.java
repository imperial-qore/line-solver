/**
 * @file Cache_spm_size.java
 * @brief Ray (WKB) asymptotic expansion of the cost-capped cache normalizing constant.
 *
 * Port of matlab/src/api/cache/cache_spm_size.m. Approximates what
 * Cache_erec.cache_erec(gamma, m, sigma, k) computes exactly, in the SAME
 * normalization, so the two are interchangeable. This is the item-size extension
 * of Retrieval_rayint, which carries the size-free expansion; call that one when
 * there are no storage costs.
 *
 * Writing E = prod_j m_j! * H, the size-free recursion
 *
 *   E(m,n) = E(m,n-1) + sum_j gamma_{n,j} m_j E(m-1_j,n-1),  E(0,0)=1
 *
 * relaxes to H ~ exp(phi/eps) with n = y/eps, m_j = x_j/eps, whose eikonal
 * e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_j} carries the ray constants
 * xi_j = e^{-phi_j}. With per-item storage costs sigma_i and per-list cost caps
 * k_j the recursion gains the cost coordinate,
 *
 *   E(m,k) = E_i(m,k) + sum_j m_j gamma_ij E_i(m-1_j, k-sigma_i 1_j),
 *
 * so the shift 1_j becomes e_j(y) = (1_j, s(y) 1_j) in the enlarged space
 * X = (x,kappa) and the eikonal picks up the size tilt
 *
 *   e^{phi_y} = 1 + sum_j gamma_j(y) e^{-phi_{x_j} - s(y) phi_{kappa_j}},
 *
 * with the second family of ray constants zeta_j = e^{-phi_{kappa_j}}. The rays
 * integrate to the discrete saddle point of the product generating function
 *
 *   sum_{m,k} H(m,k) prod_j z_j^{m_j} w_j^{k_j}
 *       = prod_i ( 1 + sum_j gamma_ij z_j w_j^{sigma_i} ),
 *
 * namely, with D_i = 1 + sum_j gamma_ij xi_j zeta_j^{sigma_i} and
 * Psi = sum_i log D_i,
 *
 *   m_j = sum_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 *   k_j = sum_i sigma_i gamma_ij xi_j zeta_j^{sigma_i} / D_i,
 *   log H(m,k) ~ Psi - sum_j m_j log xi_j - sum_j k_j log zeta_j
 *                - (d/2) log(2 pi) - (1/2) log det grad^2 Psi,
 *
 * where d is the number of saddle coordinates and, with
 * pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i and
 * Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il,
 *
 *   grad^2 Psi = sum_i [1; sigma_i] [1; sigma_i]' (x) Q^i .
 *
 * Setting zeta_j = 1 recovers the size-free expansion exactly.
 *
 * CAPS ARE CUMULATIVE. Cache_erec sums over the states of cost AT MOST k_j, so
 * this class does the same by default (ATMOST). The shadow price
 * eta_j = log zeta_j <= 0 obeys complementary slackness: a list whose
 * unconstrained mean cost already meets its cap is SLACK, keeps zeta_j = 1, and
 * drops out of the saddle, which then degenerates continuously to the size-free
 * expansion; a list whose cap BINDS sits at eta_j < 0, and the attainable costs
 * below the cap decay geometrically, contributing the amplitude factor
 * 1/(1-zeta_j^d_j), with d_j the span of the cost lattice described below. EXACT
 * gives instead the constant resolving the cost exactly at k_j, which is the raw
 * Laplace formula above with no such factor.
 *
 * THE TRANSITION IS RESOLVED UNIFORMLY. Neither factor holds for a cap within a
 * few standard deviations of the mean cost: 1/(1-zeta_j^d_j) diverges from the
 * binding side and the slack factor 1 misses a probability near 1/2. With the
 * other binding costs held at their caps, the sum over the costs of list j below
 * k_j is a conditional tail probability, and it is evaluated by the saddle-point
 * tail formula (Lugannani-Rice, in Daniels' lattice form and Skovgaard's
 * conditional form)
 *
 *   P_j = Phi(-w) + phi(w) (1/u - 1/w),   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
 *   u = (1 - zeta_j^d_j)/d_j * sqrt(det H1 / det H0),
 *
 * where f1, H1 and eta_j belong to the saddle resolving the cost of list j at k_j
 * and f0, H0 to the one leaving it free. P_j tends to the geometric factor far on
 * the binding side and to 1 far on the slack side. The lists are corrected one at
 * a time, so the correlation between two costs is neglected when two caps sit in
 * their transitions at once.
 *
 * THE COST LIVES ON A LATTICE. The cost of list j is a sum of m_j sizes, so it
 * takes the values lo_j + d_j*Z, with lo_j the cost of its m_j cheapest items and
 * d_j the gcd of the DIFFERENCES between the sizes the list can hold. This is not
 * the gcd of the sizes: {1,3} has gcd 1 and reaches only the costs of the parity
 * of m_j. A cap between two attainable costs is the attainable cost below it, the
 * exact-cost constant is zero off the lattice, and the density of the Laplace
 * formula is multiplied by d_j. A divisor common to all the sizes is divided out
 * first, which is an exact reduction.
 *
 * SIZE DIVERSITY IS REQUIRED. The Hessian integrand
 * [1;sigma_i][1;sigma_i]' (x) Q^i has rank h, not 2h, so grad^2 Psi is
 * nonsingular only if the sizes actually vary. This is not an artefact: a list
 * that can hold a single size has cost sigma*m_j identically and its cap carries
 * no information. Such a list is answered exactly (slack, or zero when the cap
 * cannot be met) and gets no cost coordinate; when that holds for every list the
 * size-free expansion is returned.
 *
 * A CAP AT THE LEAST COST PINS THE LIST. At k_j = lo_j, and in EXACT mode also at
 * the greatest cost, the saddle escapes to infinity but the list is fixed by hand:
 * it holds every item cheaper than its m_j-th cheapest size s and fills up from
 * the items of size s alone. The items so fixed leave the problem with their
 * weight (occupancy 1), the list is left with a single size, and Result.zeta is 0
 * for it. An item that no remaining list can hold drops out too, and the reduced
 * problem has the boundaries of the original one: no state when the lists need
 * more items than are left, and the same refusal as sum(m) = n when they need all
 * of them. A list with exactly as many items within reach as slots holds them all,
 * whatever its cap, and leaves the problem the same way.
 *
 * THE LISTS SHARE THE ITEMS. Caps that each list can meet alone need not be met
 * together. A list confined to one size claims m_j items of it, and the lists
 * whose cost varies draw on what is left: a set S of them needs sum_S m_j items
 * costing at most sum_S k_j, against the cheapest items left (and at least that
 * much against the dearest, when the cost is resolved exactly). The least cost is
 * convex in the number of items, so it is enough to take the lists in order of cap
 * per slot k_j/m_j and test the leading sets. Where a test fails there is no state
 * and the constant is zero. Where one holds with equality some items are held in
 * every state by lists that share them, a full cache within the cache: the saddle
 * is at infinity as at sum(m) = n, and the call is refused the same way. The same
 * test guards the auxiliary saddles of the transition correction. It is exact when
 * every list can hold every item that can be cached; where gamma has other zeros
 * the items within reach of each set are counted, which keeps both verdicts right
 * but can miss a case.
 *
 * OCCUPANCY. Result.pij is the saddle occupancy
 * pi_il = gamma_il xi_l zeta_l^{sigma_i} / D_i and Result.K its per-list cost.
 * These are EXACT-COST quantities: the saddle conditions are sum_i pi_ij = m_j
 * and sum_i sigma_i pi_ij = k_j, so Result.K equals the cap exactly on every
 * binding list. Under cumulative caps the true mean cost is strictly below the
 * cap; use Cache_cost and Cache_prob_erec for that.
 *
 * ACCURACY. The expansion is O(1/n) at fixed occupancy, uniformly in the cap of
 * any one list: the observed error in log E is around 5e-3 at n = 200, binding,
 * slack or in between, and halves at each doubling of n. Two regions are outside
 * that statement. A cap one or two attainable costs above the least cost leaves
 * few states and an error near 0.1 in log E whatever n is. Two caps in their
 * transitions at once leave a relative error of the order of the correlation
 * between the two costs, a few per cent. Result.zeta and Result.binding report
 * where the saddle sits.
 *
 * @since LINE 3.0
 */
package jline.api.cache;


import jline.io.ErrorId;
import jline.io.LineNumericalException;
import org.apache.commons.math3.special.Erf;
public final class Cache_spm_size {
    private Cache_spm_size() {}

    /** Sum over states of cost AT MOST k, matching Cache_erec. */
    public static final String ATMOST = "atmost";
    /** Resolve the cost exactly at k. */
    public static final String EXACT = "exact";

    /** Expansion result. */
    public static final class Result {
        /** Normalizing constant, same normalization as Cache_erec (may overflow; use logE). */
        public double E;
        /** Natural logarithm of E, safe for large n. */
        public double logE;
        /** Saddle point xi_j, one entry per list (0 for a list of zero capacity). */
        public double[] xi;
        /** Cost tilt zeta_j on the original size lattice (1 for a slack or absent list, 0 for a pinned one). */
        public double[] zeta;
        /** Whether each list's cost cap binds. */
        public boolean[] binding;
        /** Occupancy pi, n x (h+1), column 0 the miss probability. */
        public double[][] pij;
        /** Mean storage cost held by each list. */
        public double[] K;
        /** The exponent Psi - m.log xi - k.log zeta. */
        public double phi;
        /** log det of the Hessian in (log xi, log zeta), restricted to the free coordinates. */
        public double logdetSigma;
        /** Span of the cost lattice: the gcd of the differences between item sizes (of the sizes, when they are all equal). */
        public int span;
        /** "spm-size", "spm", "uniform-size", "lattice" or "boundary". */
        public String method;
        /** Size-free error baseline 0.14*(1/min_j m_j + 1/(n - sum_j m_j)); see ACCURACY. */
        public double relerrEst;
        /** Newton iterations used. */
        public int iter;
    }

    /**
     * Cost-capped ray expansion with cumulative caps (matches Cache_erec).
     *
     * @param gamma access factors gamma[i][j], n x h
     * @param m     cache list capacities, length h
     * @param sigma item storage costs, length n, positive integers
     * @param k     per-list storage cost caps, length h
     * @return the expansion result
     */
    public static Result cache_spm_size(double[][] gamma, double[] m, double[] sigma, double[] k) {
        return cache_spm_size(gamma, m, sigma, k, ATMOST);
    }

    /**
     * Cost-capped ray expansion.
     *
     * @param gamma    access factors gamma[i][j], n x h
     * @param m        cache list capacities, length h
     * @param sigma    item storage costs, length n, positive integers
     * @param k        per-list storage cost caps, length h
     * @param costmode ATMOST (matches Cache_erec) or EXACT
     * @return the expansion result
     */
    public static Result cache_spm_size(double[][] gamma, double[] m, double[] sigma,
                                           double[] k, String costmode) {
        if (gamma == null || gamma.length == 0) {
            throw new RuntimeException("cache_spm_size: the access factors must be a non-empty "
                    + "n x h matrix.");
        }
        int n0 = gamma.length;
        int h0 = gamma[0].length;
        if (m == null || m.length != h0) {
            throw new RuntimeException("cache_spm_size: the capacity vector must have one entry "
                    + "per cache list (" + (m == null ? 0 : m.length) + " given, " + h0 + " expected).");
        }
        for (int j = 0; j < h0; j++) {
            if (m[j] < 0 || Math.abs(m[j] - Math.rint(m[j])) > 0) {
                throw new RuntimeException("cache_spm_size: list capacities must be non-negative "
                        + "integers.");
            }
        }
        if (sigma == null || k == null || sigma.length == 0 || k.length == 0) {
            throw new RuntimeException("cache_spm_size: the item sizes and the cost caps are both "
                    + "required. Use Retrieval_rayint for the size-free expansion.");
        }
        if (sigma.length != n0) {
            throw new RuntimeException("cache_spm_size: the item size vector must have one entry "
                    + "per item.");
        }
        if (k.length != h0) {
            throw new RuntimeException("cache_spm_size: the cost cap vector must have one entry "
                    + "per cache list.");
        }
        for (int i = 0; i < n0; i++) {
            if (sigma[i] <= 0 || Math.abs(sigma[i] - Math.rint(sigma[i])) > 0) {
                throw new RuntimeException("cache_spm_size: item sizes must be positive integers.");
            }
        }
        for (int j = 0; j < h0; j++) {
            if (Math.abs(k[j] - Math.rint(k[j])) > 0) {
                throw new RuntimeException("cache_spm_size: storage cost caps must be integers.");
            }
        }
        String mode = (costmode == null) ? ATMOST : costmode.toLowerCase();
        if (!ATMOST.equals(mode) && !EXACT.equals(mode)) {
            throw new RuntimeException("cache_spm_size: the cost mode must be '" + ATMOST + "' or '"
                    + EXACT + "' ('" + costmode + "' given).");
        }
        boolean exact = EXACT.equals(mode);
        boolean capped = true;   // cleared below when a single item size makes the cap uninformative

        Result out = new Result();
        out.xi = new double[h0];
        out.zeta = new double[h0];
        out.binding = new boolean[h0];
        out.K = new double[h0];
        out.span = 1;
        out.phi = Double.NaN;
        out.logdetSigma = Double.NaN;
        out.relerrEst = Double.NaN;
        out.method = "";
        for (int j = 0; j < h0; j++) { out.zeta[j] = 1.0; }
        out.pij = new double[n0][h0 + 1];
        for (int i = 0; i < n0; i++) { out.pij[i][0] = 1.0; }

        // --- boundaries, matching Cache_erec ---
        double msum = 0;
        for (int j = 0; j < h0; j++) { msum += m[j]; }
        boolean negcap = false;
        for (int j = 0; j < h0; j++) { if (k[j] < 0) { negcap = true; } }
        if (msum > n0 || negcap) {
            out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
        }
        if (msum == 0) {
            boolean poscap = false;
            for (int j = 0; j < h0; j++) { if (k[j] > 0) { poscap = true; } }
            out.method = "boundary";
            if (exact && poscap) {
                out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY;
            } else {
                out.E = 1.0; out.logE = 0.0;
            }
            return out;
        }

        // --- items that can never be cached and lists of zero capacity drop out ---
        int n = 0;
        int[] alive = new int[n0];
        for (int i = 0; i < n0; i++) {
            double s = 0;
            for (int j = 0; j < h0; j++) { s += gamma[i][j]; }
            if (s > 0) { alive[n] = i; n++; }
        }
        int hk = 0;
        for (int j = 0; j < h0; j++) { if (m[j] > 0) { hk++; } }
        int[] keep = new int[hk];
        double[] mk = new double[hk];
        double[] kk = new double[hk];
        int t = 0;
        for (int j = 0; j < h0; j++) { if (m[j] > 0) { keep[t] = j; mk[t] = m[j]; kk[t] = k[j]; t++; } }
        double[][] G = new double[n][hk];
        double[] sg = new double[n];
        for (int a = 0; a < n; a++) {
            sg[a] = sigma[alive[a]];
            for (int b = 0; b < hk; b++) { G[a][b] = gamma[alive[a]][keep[b]]; }
        }
        double mksum = 0;
        for (int b = 0; b < hk; b++) { mksum += mk[b]; }
        if (mksum > n) {
            out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
        }
        if (mksum == n) {
            throw new RuntimeException("cache_spm_size: the expansion requires sum(m) < n; at "
                    + "sum(m) = n the saddle point escapes to infinity. Use Cache_erec for a full cache.");
        }

        // --- exact reductions on the cost lattice ---
        long unit = 0;
        for (int a = 0; a < n; a++) { unit = gcd(unit, (long) Math.rint(sg[a])); }
        out.span = (int) unit;
        if (exact) {
            for (int b = 0; b < hk; b++) {
                if (Math.rint(kk[b]) % unit != 0) {   // unreachable off the sublattice
                    out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "lattice"; return out;
                }
            }
        }
        for (int a = 0; a < n; a++) { sg[a] = sg[a] / unit; }
        for (int b = 0; b < hk; b++) { kk[b] = Math.floor(kk[b] / unit); }
        // Per list: feasibility (the m_j cheapest and dearest reachable items bound the
        // cost), the lattice its cost lives on, and the caps that pin it. The cost of
        // list j is a sum of m_j sizes, so it lives on lo_j + d_j*Z with d_j the gcd of
        // the DIFFERENCES between the sizes the list can hold: sizes {1,3} have gcd 1
        // and yet reach only the costs of the parity of m_j. A cap between two
        // attainable costs is the same cap as the attainable cost below it. A cap AT
        // the least cost (or, resolved exactly, at the greatest) leaves the saddle at
        // infinity, but fixes the list by hand: it must hold every item cheaper than
        // its m_j-th cheapest size s, and fills up from the items of size s alone. The
        // items so fixed leave the problem with their weight, and the list keeps a
        // single size, hence no cost coordinate. Fixing items changes what the other
        // lists can reach, so the pass repeats until nothing moves.
        int[] fix = new int[n];             // fix[a] = b: every admissible state holds item a in list b
        java.util.Arrays.fill(fix, -1);
        boolean[] pin = new boolean[hk];    // lists capped at an extreme of their cost
        double logfix = 0;                  // weight of the items a pinning cap fixes
        long[] dl = new long[hk];           // span of the cost lattice of list b (0: a single size)
        double[] hi = new double[hk];       // dearest load list b can hold
        boolean changed = true;
        while (changed) {
            changed = false;
            for (int b = 0; b < hk; b++) {
                int mj = (int) Math.rint(mk[b]);
                if (mj == 0) { continue; }
                int cnt = 0;
                for (int a = 0; a < n; a++) { if (G[a][b] > 0 && fix[a] < 0) { cnt++; } }
                if (cnt < mj) {
                    out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
                }
                double[] srt = new double[cnt];
                int c = 0;
                for (int a = 0; a < n; a++) { if (G[a][b] > 0 && fix[a] < 0) { srt[c] = sg[a]; c++; } }
                java.util.Arrays.sort(srt);
                double lo = 0;
                for (int a = 0; a < mj; a++) { lo += srt[a]; }
                double top = 0;
                for (int a = cnt - mj; a < cnt; a++) { top += srt[a]; }
                if (lo > kk[b]) {
                    out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
                }
                if (exact && top < kk[b]) {
                    out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
                }
                long dj = 0;
                for (int a = 1; a < cnt; a++) { dj = gcd(dj, (long) Math.rint(srt[a] - srt[0])); }
                dl[b] = dj;
                hi[b] = top;
                double spin = 0;
                boolean low = true;
                boolean atExtreme = false;
                if (dj > 0) {               // a single size leaves no cost to resolve: m_j times it
                    double off = (kk[b] - lo) % dj;
                    if (off != 0) {
                        if (exact) {        // unreachable off the sublattice
                            out.span = (int) (unit * dj);
                            out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "lattice"; return out;
                        }
                        kk[b] -= off;
                    }
                    if (kk[b] == lo) {
                        spin = srt[mj - 1];
                        low = true;
                        atExtreme = true;
                    } else if (exact && kk[b] == top) {
                        spin = srt[cnt - mj];
                        low = false;
                        atExtreme = true;
                    }
                }
                if (!atExtreme) {
                    if (cnt == mj) {
                        // as many items within reach as slots: the list holds them
                        // all, whatever its cap
                        for (int a = 0; a < n; a++) {
                            if (G[a][b] > 0 && fix[a] < 0) {
                                logfix += Math.log(G[a][b]);
                                fix[a] = b;
                            }
                        }
                        mk[b] = 0;
                        changed = true;
                    }
                    continue;
                }
                int nmust = 0;
                int nsame = 0;
                for (int a = 0; a < n; a++) {
                    if (G[a][b] > 0 && fix[a] < 0) {
                        if (low ? sg[a] < spin : sg[a] > spin) { nmust++; }
                        else if (sg[a] == spin) { nsame++; }
                    }
                }
                boolean all = (nsame == mj - nmust);    // the list is fully determined
                int taken = 0;
                double cost = 0;
                for (int a = 0; a < n; a++) {
                    if (G[a][b] > 0 && fix[a] < 0) {
                        boolean must = low ? sg[a] < spin : sg[a] > spin;
                        if (must || (all && sg[a] == spin)) {
                            logfix += Math.log(G[a][b]);
                            fix[a] = b;
                            taken++;
                            cost += sg[a];
                        }
                    }
                }
                for (int a = 0; a < n; a++) { if (sg[a] != spin) { G[a][b] = 0.0; } }
                mk[b] -= taken;
                kk[b] -= cost;
                pin[b] = true;
                changed = true;
            }
        }
        int nfix = 0;
        for (int a = 0; a < n; a++) { if (fix[a] >= 0) { nfix++; } }
        int[] fixitem = new int[nfix];
        int[] fixlist = new int[nfix];
        t = 0;
        for (int a = 0; a < n; a++) {
            if (fix[a] >= 0) { fixitem[t] = alive[a]; fixlist[t] = keep[fix[a]]; t++; }
        }
        boolean[] pinned = new boolean[h0];
        boolean anyPin = false;
        for (int b = 0; b < hk; b++) { if (pin[b]) { pinned[keep[b]] = true; anyPin = true; } }
        int hr = 0;
        for (int b = 0; b < hk; b++) { if (mk[b] > 0) { hr++; } }
        // a pinning cap confines its list to one size, which can leave an item with no
        // list to go to: such an item drops out like one that could never be cached
        boolean[] stays = new boolean[n];
        int nr = 0;
        for (int a = 0; a < n; a++) {
            if (fix[a] < 0) {
                for (int b = 0; b < hk; b++) { if (mk[b] > 0 && G[a][b] > 0) { stays[a] = true; } }
            }
            if (stays[a]) { nr++; }
        }
        if (nr < n || hr < hk) {
            int[] rowOf = new int[nr];
            int[] colOf = new int[hr];
            t = 0;
            for (int a = 0; a < n; a++) { if (stays[a]) { rowOf[t] = a; t++; } }
            t = 0;
            for (int b = 0; b < hk; b++) { if (mk[b] > 0) { colOf[t] = b; t++; } }
            double[][] Gr = new double[nr][hr];
            double[] sgr = new double[nr];
            int[] aliver = new int[nr];
            int[] keepr = new int[hr];
            double[] mkr = new double[hr];
            double[] kkr = new double[hr];
            long[] dlr = new long[hr];
            double[] hir = new double[hr];
            for (int a = 0; a < nr; a++) {
                sgr[a] = sg[rowOf[a]];
                aliver[a] = alive[rowOf[a]];
                for (int b = 0; b < hr; b++) { Gr[a][b] = G[rowOf[a]][colOf[b]]; }
            }
            for (int b = 0; b < hr; b++) {
                keepr[b] = keep[colOf[b]];
                mkr[b] = mk[colOf[b]];
                kkr[b] = kk[colOf[b]];
                dlr[b] = dl[colOf[b]];
                hir[b] = hi[colOf[b]];
            }
            G = Gr; sg = sgr; alive = aliver; keep = keepr; mk = mkr; kk = kkr; dl = dlr; hi = hir;
            n = nr;
            hk = hr;
            mksum = 0;
            for (int b = 0; b < hk; b++) { mksum += mk[b]; }
        }
        boolean[] free = new boolean[hk];   // lists whose cost is not fixed by their occupancy
        long lat = 0;
        for (int b = 0; b < hk; b++) {
            free[b] = dl[b] > 0;
            lat = gcd(lat, dl[b]);
        }
        out.span = (int) (unit * Math.max(lat, 1L));
        double logfact = 0;
        for (int j = 0; j < h0; j++) { logfact += logGamma(m[j] + 1.0); }
        for (int c = 0; c < nfix; c++) {
            out.pij[fixitem[c]][0] = 0.0;
            out.pij[fixitem[c]][1 + fixlist[c]] = 1.0;
        }
        if (hk == 0) {
            // every list is fully determined: the constant is the weight of that one state
            out.logE = logfix + logfact;
            out.E = Math.exp(out.logE);
            for (int j = 0; j < h0; j++) {
                if (pinned[j]) { out.zeta[j] = 0.0; out.binding[j] = true; }
                double cs = 0;
                for (int i = 0; i < n0; i++) { cs += sigma[i] * out.pij[i][1 + j]; }
                out.K[j] = cs;
            }
            out.phi = logfix;
            out.relerrEst = 0.0;
            out.method = "boundary";
            return out;
        }
        // the boundaries of the reduced problem are those of the original one
        if (mksum > n) {
            out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
        }
        if (mksum == n) {
            throw new RuntimeException("cache_spm_size: the expansion requires sum(m) < n; at "
                    + "sum(m) = n the saddle point escapes to infinity. Here the cost caps leave the "
                    + "lists exactly as many items as they hold. Use Cache_erec for a full cache.");
        }
        // the lists share the items, so the caps can be met one by one and not together
        double[] kmin = new double[hk];
        for (int b = 0; b < hk; b++) { kmin[b] = exact ? kk[b] : Double.NEGATIVE_INFINITY; }
        int verdict = joint(G, sg, mk, kk, kmin, dl);
        if (verdict == 1) {
            out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "boundary"; return out;
        }
        if (verdict == 2) {
            throw new RuntimeException("cache_spm_size: the cost caps are tight jointly across the "
                    + "lists; some lists can only be filled by holding between them every item of "
                    + "the sizes they share, so that part of the cache is full and the saddle point "
                    + "escapes to infinity. Use Cache_erec, which is exact.");
        }
        // a single item size makes the cost of list j equal to sigma*m_j identically,
        // so the cap carries no information and the 2h saddle is singular (rank h)
        boolean uniform = true;
        for (int a = 1; a < n; a++) { if (sg[a] != sg[0]) { uniform = false; } }
        if (uniform) {
            boolean feasible = true;
            for (int b = 0; b < hk; b++) {
                double cost = sg[0] * mk[b];
                if (exact ? (cost != kk[b]) : (cost > kk[b])) { feasible = false; }
            }
            if (!feasible) {
                out.E = 0.0; out.logE = Double.NEGATIVE_INFINITY; out.method = "uniform-size"; return out;
            }
            capped = false;                     // fall through to the size-free expansion
            // "uniform-size" says that the items GIVEN share one size; a pinning cap
            // that leaves a single size is still the size-tilted problem
            out.method = anyPin ? "spm-size" : "uniform-size";
        }

        // --- saddle point ---
        double[] th;
        double[] et = new double[hk];
        boolean[] bind = new boolean[hk];
        int[] iters = new int[1];
        double[][] P;
        double[] D;
        double phi;
        double logdet;
        double logH;
        if (capped) {
            double[][] state = new double[2][];
            saddleCost(G, mk, sg, kk, !exact, free, state, bind, iters);
            th = state[0];
            et = state[1];
            D = new double[n];
            P = occupancy(G, sg, th, et, D);
            int nb = 0;
            for (int b = 0; b < hk; b++) { if (bind[b]) { nb++; } }
            int[] ix = new int[nb];
            int c = 0;
            for (int b = 0; b < hk; b++) { if (bind[b]) { ix[c] = b; c++; } }
            phi = 0;
            for (int a = 0; a < n; a++) { phi += Math.log(D[a]); }
            for (int b = 0; b < hk; b++) { phi -= mk[b] * th[b]; }
            for (int b = 0; b < nb; b++) { phi -= kk[ix[b]] * et[ix[b]]; }
            logdet = logdetChol(hessian(P, sg, ix));
            logH = phi - 0.5 * (hk + nb) * Math.log(2 * Math.PI) - 0.5 * logdet;
            for (int b = 0; b < nb; b++) {       // one attainable cost every d_j units
                logH += Math.log((double) dl[ix[b]]);
            }
            if (!exact) {
                for (int b = 0; b < nb; b++) {   // resummation of the attainable costs below the cap
                    logH -= Math.log(-Math.expm1(dl[ix[b]] * et[ix[b]]));
                }
                logH += uniformFactor(G, mk, sg, kk, dl, hi, free, et, bind, P, phi, logdet);
            }
            if (out.method.isEmpty()) { out.method = "spm-size"; }
        } else {
            double[] zeros = new double[n];
            th = saddleFree(G, mk, iters);
            D = new double[n];
            P = occupancy(G, zeros, th, new double[hk], D);
            phi = 0;
            for (int a = 0; a < n; a++) { phi += Math.log(D[a]); }
            for (int b = 0; b < hk; b++) { phi -= mk[b] * th[b]; }
            logdet = logdetChol(hessian(P, zeros, new int[0]));
            logH = phi - 0.5 * hk * Math.log(2 * Math.PI) - 0.5 * logdet;
            if (out.method.isEmpty()) { out.method = "spm"; }
        }

        logH += logfix;                         // weight of the items fixed by a pinning cap
        out.logE = logH + logfact;              // back to the Cache_erec normalization
        out.E = Math.exp(out.logE);

        // --- ray quantities, reported on the original item and list indexing ---
        for (int b = 0; b < hk; b++) {
            out.xi[keep[b]] = Math.exp(th[b]);
            out.zeta[keep[b]] = Math.exp(et[b] / unit);
            out.binding[keep[b]] = bind[b];
        }
        for (int j = 0; j < h0; j++) {          // a pinning cap is the limit zeta_j -> 0
            if (pinned[j]) { out.zeta[j] = 0.0; out.binding[j] = true; }
        }
        for (int a = 0; a < n; a++) {
            double hit = 0;
            for (int b = 0; b < hk; b++) { out.pij[alive[a]][1 + keep[b]] = P[a][b]; hit += P[a][b]; }
            out.pij[alive[a]][0] = 1.0 - hit;
        }
        for (int j = 0; j < h0; j++) {
            double s = 0;
            for (int i = 0; i < n0; i++) { s += sigma[i] * out.pij[i][1 + j]; }
            out.K[j] = s;
        }
        out.phi = phi + logfix;
        out.logdetSigma = logdet;
        out.iter = iters[0];
        double mmin = Double.POSITIVE_INFINITY;
        for (int b = 0; b < hk; b++) { if (mk[b] < mmin) { mmin = mk[b]; } }
        out.relerrEst = 0.14 * (1.0 / mmin + 1.0 / (n - mksum));
        return out;
    }

    // ---------------------------------------------------------------------
    // The saddle machinery. h is the list count, so every linear algebra step
    // below is on a matrix of order at most 2h and a dense solve is right.

    private static long gcd(long a, long b) {
        long x = Math.abs(a);
        long y = Math.abs(b);
        while (y != 0) { long r = x % y; x = y; y = r; }
        return x;
    }

    /**
     * pi_ij = gamma_ij xi_j zeta_j^{sigma_i} / D_i, D_i = 1 + sum_j (that numerator).
     *
     * @param dOut filled with the D_i when non-null, so the caller need not recompute them
     */
    private static double[][] occupancy(double[][] G, double[] sg, double[] th, double[] et,
                                        double[] dOut) {
        int n = G.length;
        int h = th.length;
        double[][] P = new double[n][h];
        for (int a = 0; a < n; a++) {
            double s = 1.0;
            for (int b = 0; b < h; b++) {
                P[a][b] = G[a][b] * Math.exp(th[b] + sg[a] * et[b]);
                s += P[a][b];
            }
            if (dOut != null) { dOut[a] = s; }
            for (int b = 0; b < h; b++) { P[a][b] /= s; }
        }
        return P;
    }

    private static double[] theta0(double[][] G, double[] tgt) {
        int n = G.length;
        int h = tgt.length;
        double tsum = 0;
        for (int b = 0; b < h; b++) { tsum += tgt[b]; }
        double slack = Math.max(1.0 - tsum / n, 1e-9);
        double[] th = new double[h];
        for (int b = 0; b < h; b++) {
            double gb = 0;
            for (int a = 0; a < n; a++) { gb += G[a][b]; }
            th[b] = Math.log(Math.max(tgt[b], 1e-12) / Math.max(gb * slack, 1e-12));
        }
        return th;
    }

    /** The convex dual f = sum_i log D_i - m.theta - k.eta, over the binding eta only. */
    private static double obj(double[][] G, double[] sg, double[] th, double[] et,
                              double[] tgtm, double[] tgtk, boolean[] bind) {
        double[] D = new double[G.length];
        occupancy(G, sg, th, et, D);
        double f = 0;
        for (int a = 0; a < G.length; a++) { f += Math.log(D[a]); }
        for (int b = 0; b < th.length; b++) {
            f -= tgtm[b] * th[b];
            if (bind[b]) { f -= tgtk[b] * et[b]; }
        }
        return f;
    }

    /**
     * grad^2 Psi in (theta, eta), restricted to the free eta coordinates ix. Coordinate
     * u &lt; h is theta_u with weight 1; coordinate h+b is eta_{ix[b]} with weight sigma_i.
     * The block is then sum_i w_u(i) w_v(i) Q^i_{ju,jv} with
     * Q^i_{jl} = delta_{jl} pi_ij - pi_ij pi_il.
     */
    private static double[][] hessian(double[][] P, double[] sg, int[] ix) {
        int n = P.length;
        int h = (n == 0) ? 0 : P[0].length;
        int nb = ix.length;
        int p = h + nb;
        int[] coord = new int[p];
        for (int u = 0; u < h; u++) { coord[u] = u; }
        for (int b = 0; b < nb; b++) { coord[h + b] = ix[b]; }
        double[][] H = new double[p][p];
        double[] w = new double[p];
        for (int a = 0; a < n; a++) {
            for (int u = 0; u < h; u++) { w[u] = 1.0; }
            for (int b = 0; b < nb; b++) { w[h + b] = sg[a]; }
            for (int u = 0; u < p; u++) {
                int ju = coord[u];
                for (int v = 0; v < p; v++) {
                    int jv = coord[v];
                    double q = (ju == jv ? P[a][ju] : 0.0) - P[a][ju] * P[a][jv];
                    H[u][v] += w[u] * w[v] * q;
                }
            }
        }
        return H;
    }

    /** Gaussian elimination with partial pivoting; the order is at most 2h, so tiny. */
    private static double[] solve(double[][] A, double[] b) {
        int p = b.length;
        double[][] M = new double[p][p + 1];
        for (int i = 0; i < p; i++) {
            System.arraycopy(A[i], 0, M[i], 0, p);
            M[i][p] = b[i];
        }
        for (int c = 0; c < p; c++) {
            int piv = c;
            for (int i = c + 1; i < p; i++) { if (Math.abs(M[i][c]) > Math.abs(M[piv][c])) { piv = i; } }
            if (Math.abs(M[piv][c]) < 1e-300) {
                throw new RuntimeException("cache_spm_size: the saddle-point Newton step is not "
                        + "finite. With item sizes this is the rank-h degeneracy of the size-tilted "
                        + "Hessian: the sizes must genuinely vary for the cost coordinate to carry "
                        + "information.");
            }
            double[] tmp = M[c]; M[c] = M[piv]; M[piv] = tmp;
            for (int i = c + 1; i < p; i++) {
                double f = M[i][c] / M[c][c];
                for (int j = c; j <= p; j++) { M[i][j] -= f * M[c][j]; }
            }
        }
        double[] x = new double[p];
        for (int i = p - 1; i >= 0; i--) {
            double s = M[i][p];
            for (int j = i + 1; j < p; j++) { s -= M[i][j] * x[j]; }
            x[i] = s / M[i][i];
        }
        return x;
    }

    /** log det via Cholesky; the Hessian of a strictly convex objective is positive definite. */
    private static double logdetChol(double[][] A) {
        int p = A.length;
        double[][] L = new double[p][p];
        double ld = 0;
        for (int i = 0; i < p; i++) {
            for (int j = 0; j <= i; j++) {
                double s = 0.5 * (A[i][j] + A[j][i]);
                for (int c = 0; c < j; c++) { s -= L[i][c] * L[j][c]; }
                if (i == j) {
                    if (s <= 0) {
                        throw new LineNumericalException(ErrorId.numerical("Singular"), "cache_spm_size: the saddle-point Hessian is "
                                + "not positive definite; the ray map is singular here. With item "
                                + "sizes this happens when the sizes do not vary over the items the "
                                + "cache can hold, in which case the cost cap carries no information.");
                    }
                    L[i][j] = Math.sqrt(s);
                    ld += 2.0 * Math.log(L[i][j]);
                } else {
                    L[i][j] = s / L[j][j];
                }
            }
        }
        return ld;
    }

    /** Keeps the tilts within a factor e^2 per iteration. */
    private static double damp(double[] d) {
        double dmax = 0;
        for (int i = 0; i < d.length; i++) { dmax = Math.max(dmax, Math.abs(d[i])); }
        double step = 1.0;
        while (step * dmax > 2.0) { step /= 2.0; }
        return step;
    }

    /** Size-free saddle: Newton on theta = log xi for sum_i gamma_ij xi_j / D_i = m_j. */
    private static double[] saddleFree(double[][] G, double[] tgt, int[] iters) {
        int n = G.length;
        int h = tgt.length;
        double[] zeros = new double[n];
        double[] zh = new double[h];
        double[] th = theta0(G, tgt);
        double tmax = 1.0;
        for (int b = 0; b < h; b++) { tmax = Math.max(tmax, Math.abs(tgt[b])); }
        int it = 0;
        for (it = 1; it <= 200; it++) {
            double[][] P = occupancy(G, zeros, th, zh, null);
            double[] g = new double[h];
            double gmax = 0;
            for (int b = 0; b < h; b++) {
                double s = 0;
                for (int a = 0; a < n; a++) { s += P[a][b]; }
                g[b] = s - tgt[b];
                gmax = Math.max(gmax, Math.abs(g[b]));
            }
            if (gmax <= 1e-12 * tmax) { break; }
            double[] d = solve(hessian(P, zeros, new int[0]), g);
            for (int b = 0; b < h; b++) { d[b] = -d[b]; }
            double step = damp(d);
            for (int b = 0; b < h; b++) { th[b] += step * d[b]; }
        }
        iters[0] = it;
        return th;
    }

    /**
     * Cost-constrained saddle. Minimises the convex dual
     * f(theta,eta) = sum_i log D_i - m.theta - k.eta over eta &lt;= 0 when the caps
     * are cumulative, so that complementary slackness selects the binding lists;
     * over all of R^{2h} when the cost is resolved exactly. Only the lists in
     * free carry a cost coordinate: eta_j stays 0 on the others.
     */
    private static void saddleCost(double[][] G, double[] tgtm, double[] sg, double[] tgtk,
                                   boolean cumulative, boolean[] free, double[][] state,
                                   boolean[] bind, int[] iters) {
        int n = G.length;
        int h = tgtm.length;
        double[] th = theta0(G, tgtm);
        double[] et = new double[h];
        for (int b = 0; b < h; b++) { bind[b] = free[b]; }
        double tol = 1.0;
        for (int b = 0; b < h; b++) {
            tol = Math.max(tol, Math.abs(tgtm[b]));
            tol = Math.max(tol, Math.abs(tgtk[b]));
        }
        tol *= 1e-12;
        int it = 0;
        for (it = 1; it <= 200; it++) {
            double[][] P = occupancy(G, sg, th, et, null);
            double[] gth = new double[h];
            double[] get = new double[h];
            for (int b = 0; b < h; b++) {
                double s1 = 0;
                double s2 = 0;
                for (int a = 0; a < n; a++) { s1 += P[a][b]; s2 += sg[a] * P[a][b]; }
                gth[b] = s1 - tgtm[b];
                get[b] = s2 - tgtk[b];
            }
            if (cumulative) {
                // at eta_j = 0 the cap binds when the mean cost exceeds it
                for (int b = 0; b < h; b++) { bind[b] = free[b] && ((et[b] < 0) || (get[b] > 0)); }
            }
            int nb = 0;
            for (int b = 0; b < h; b++) { if (bind[b]) { nb++; } }
            int[] ix = new int[nb];
            int c = 0;
            for (int b = 0; b < h; b++) { if (bind[b]) { ix[c] = b; c++; } }
            double[] g = new double[h + nb];
            double gmax = 0;
            for (int b = 0; b < h; b++) { g[b] = gth[b]; gmax = Math.max(gmax, Math.abs(g[b])); }
            for (int b = 0; b < nb; b++) {
                g[h + b] = get[ix[b]];
                gmax = Math.max(gmax, Math.abs(g[h + b]));
            }
            if (gmax <= tol) { break; }
            double[] d = solve(hessian(P, sg, ix), g);
            for (int b = 0; b < d.length; b++) { d[b] = -d[b]; }
            double step = damp(d);
            double fcur = obj(G, sg, th, et, tgtm, tgtk, bind);
            // Backtrack until the dual decreases. The slack is essential, not cosmetic:
            // Newton reaches the floating-point floor of f in a handful of steps, and a
            // strict test then rejects every step and halves to zero without converging.
            double ftol = 1e-12 * (1.0 + Math.abs(fcur));
            double[] thn = new double[h];
            double[] etn = new double[h];
            for (int ls = 0; ls < 40; ls++) {
                for (int b = 0; b < h; b++) { thn[b] = th[b] + step * d[b]; etn[b] = et[b]; }
                for (int b = 0; b < nb; b++) { etn[ix[b]] = et[ix[b]] + step * d[h + b]; }
                if (cumulative) {
                    for (int b = 0; b < h; b++) { if (etn[b] > 0) { etn[b] = 0.0; } }
                }
                if (obj(G, sg, thn, etn, tgtm, tgtk, bind) <= fcur + ftol) { break; }
                step /= 2.0;
            }
            double moved = 0;
            for (int b = 0; b < h; b++) {
                moved = Math.max(moved, Math.abs(thn[b] - th[b]));
                moved = Math.max(moved, Math.abs(etn[b] - et[b]));
            }
            System.arraycopy(thn, 0, th, 0, h);
            System.arraycopy(etn, 0, et, 0, h);
            if (moved <= 1e-13) { break; }   // the iterate can no longer move: at the floor
        }
        iters[0] = it;
        if (cumulative) {
            for (int b = 0; b < h; b++) { bind[b] = et[b] < 0; }
        }
        state[0] = th;
        state[1] = et;
    }

    /**
     * Below this |w| the two saddles of the uniform correction nearly coincide and
     * 1/u - 1/w is a difference of two large numbers; it is then taken from the same
     * formula at the cap moved two such widths either way, where it is smooth.
     */
    private static final double WTIE = 0.02;
    /**
     * A slack cap further than this many standard deviations above the mean cost
     * leaves a tail below 1e-15, so the list contributes a factor 1.
     */
    private static final double ZFAR = 8.0;

    /** A saddle resolving the cost exactly on a set of lists. */
    private static final class Saddle {
        double f;       // dual value
        double ld;      // log-determinant of its Hessian
        double[] et;    // eta
        boolean ok;     // whether the Newton iteration met the saddle conditions
    }

    /**
     * Log of the uniform correction to the cumulative amplitude.
     *
     * The plain expansion treats a list as either binding (the costs below the cap
     * resummed geometrically, a factor 1/(1-zeta_j^{d_j})) or slack (a factor 1).
     * Neither holds when the cap sits within a few standard deviations of the mean
     * cost: the factor blows up from the binding side and misses a probability near
     * 1/2 from the slack side. With every other binding cost held at its cap, the
     * sum over the costs of list j below k_j is a conditional tail probability, and
     * its saddle-point form valid through the transition (Lugannani-Rice in the
     * lattice form of Daniels, conditional form of Skovgaard) is
     *
     *   P_j = Phi(-w) + phi(w) (1/u - 1/w),
     *   w = sgn(-eta_j) sqrt(2 (f0 - f1)),
     *   u = (1 - zeta_j^{d_j}) / d_j * sqrt(det H1 / det H0),
     *
     * where f1, H1, eta_j belong to the saddle resolving the cost of list j at k_j
     * and f0, H0 to the one that leaves it free. Far on the binding side
     * P_j -&gt; phi(w)/u, which is the geometric factor already applied, so the
     * correction there is P_j u / phi(w) = 1 + u (Phi(-w)/phi(w) - 1/w); on the
     * slack side it is P_j itself. The lists are corrected one at a time.
     */
    private static double uniformFactor(double[][] G, double[] tgtm, double[] sg,
                                        double[] tgtk, long[] dl, double[] hi, boolean[] free,
                                        double[] et, boolean[] bind, double[][] P, double phi,
                                        double logdet) {
        int n = G.length;
        int h = tgtm.length;
        double corr = 0;
        for (int j = 0; j < h; j++) {
            if (!free[j]) { continue; }
            boolean[] withj = bind.clone();
            withj[j] = true;
            double f0;
            double ld0;
            double f1;
            double ld1;
            double ej;
            boolean ok;
            if (bind[j]) {
                boolean[] without = bind.clone();
                without[j] = false;
                Saddle s0 = saddleExact(G, tgtm, sg, tgtk, without);
                f0 = s0.f; ld0 = s0.ld; ok = s0.ok;
                f1 = phi; ld1 = logdet; ej = et[j];
            } else {
                if (tgtk[j] >= hi[j]) { continue; }   // every load the list can hold fits under the cap
                f0 = phi; ld0 = logdet;
                // Gaussian screen: conditional variance of the cost of list j, as the
                // Schur complement of its coordinate in the Hessian at this saddle
                double var = Math.exp(logdetChol(hessian(P, sg, indices(withj))) - logdet);
                double mean = 0;
                for (int a = 0; a < n; a++) { mean += sg[a] * P[a][j]; }
                if (tgtk[j] - mean > ZFAR * Math.sqrt(var)) { continue; }
                if (joint(G, sg, tgtm, resolved(tgtk, withj, true), resolved(tgtk, withj, false), dl) != 0) {
                    continue;               // jointly with the binding lists, likewise
                }
                Saddle s1 = saddleExact(G, tgtm, sg, tgtk, withj);
                f1 = s1.f; ld1 = s1.ld; ej = s1.et[j]; ok = s1.ok;
            }
            if (!ok) { continue; }
            double a = Math.sqrt(Math.max(2.0 * (f0 - f1), 0.0));
            double ua = Math.abs(Math.expm1(dl[j] * ej)) / dl[j] * Math.exp(0.5 * (ld1 - ld0));
            double val;
            if (a >= WTIE) {
                if (bind[j]) {
                    val = 1.0 + ua * millsExcess(a);
                } else {
                    val = 1.0 - npdf(a) * (millsExcess(a) + 1.0 / ua);
                }
            } else {
                double dk = 2.0 * WTIE * Math.exp(0.5 * (ld1 - ld0));
                double lam = 0;
                for (int sgn = 1; sgn >= -1; sgn -= 2) {
                    double[] kn = tgtk.clone();
                    kn[j] += sgn * dk;
                    if (joint(G, sg, tgtm, resolved(kn, withj, true), resolved(kn, withj, false), dl) != 0) {
                        ok = false;         // the displaced cost is not attainable
                        break;
                    }
                    Saddle sn = saddleExact(G, tgtm, sg, kn, withj);
                    double an = Math.sqrt(Math.max(2.0 * (f0 - sn.f), 0.0));
                    double uan = Math.abs(Math.expm1(dl[j] * sn.et[j])) / dl[j]
                            * Math.exp(0.5 * (sn.ld - ld0));
                    ok = ok && sn.ok && an > 0.0;
                    if (ok) {
                        lam += (sn.et[j] < 0 ? 0.5 : -0.5) * (1.0 / uan - 1.0 / an);
                    }
                }
                if (!ok) { continue; }
                if (bind[j]) {
                    val = ua * (mills(a) + lam);
                } else {
                    val = 1.0 - npdf(a) * (mills(a) - lam);
                }
            }
            // the saddle-point tail formula is not confined to (0,1] on very small
            // problems; outside it the uniform term is dropped for this list
            if (!Double.isNaN(val) && !Double.isInfinite(val) && val > 0.0 && (bind[j] || val <= 1.0)) {
                corr += Math.log(val);
            }
        }
        return corr;
    }

    /**
     * Whether the costs can be met TOGETHER by lists that share the items.
     *
     * List j is to hold mk[j] items at a cost between kmin[j] and kmax[j] (equal
     * when the cost is resolved exactly, infinite where there is no bound). Each
     * list passes its own test on entry, against the items within its reach. That
     * is not enough once two lists draw on the same items. A list confined to one
     * size (dl == 0: pinned by its cap, or holding a single size from the start)
     * claims mk items of that size; the claims on a size cannot exceed its items,
     * and exhaust them only if those lists are a full cache of their own. What the
     * claims leave is shared by the lists whose cost varies, and a set S of those
     * needs sum_S mk items costing at most sum_S kmax. The least such cost is that
     * of the cheapest items left, a convex function of their number, so over all
     * the sets S the slack sum_S kmax minus that cost is least on a set of the form
     * {j: kmax_j/mk_j &lt; s}: the lists are taken in order of cap per slot and only
     * the leading sets are examined. The lower bounds are tested the same way from
     * above, with the dearest items and the lists in decreasing order of
     * kmin_j/mk_j.
     *
     * Returns 0 when the saddle point is finite, 1 when no state is admissible, and
     * 2 when the costs are met only with some items held in every admissible state
     * by lists that share them: a full cache within the cache, whose saddle point
     * is at infinity. The test is exact when every list can hold every item of the
     * sizes it is not excluded from by its cap; where gamma has other zeros the
     * items within reach of the set are counted instead, which keeps both verdicts
     * right but can miss a case.
     */
    private static int joint(double[][] G, double[] sg, double[] mk, double[] kmax,
                             double[] kmin, long[] dl) {
        int n = G.length;
        int h = mk.length;
        double[] sizes = sg.clone();        // the distinct sizes, in increasing order
        java.util.Arrays.sort(sizes);
        int nc = 0;
        for (int a = 0; a < n; a++) {
            if (a == 0 || sizes[a] != sizes[a - 1]) { sizes[nc] = sizes[a]; nc++; }
        }
        int[] cls = new int[n];
        for (int a = 0; a < n; a++) { cls[a] = java.util.Arrays.binarySearch(sizes, 0, nc, sg[a]); }
        boolean tight = false;
        // claims of the lists confined to one size
        double[] claim = new double[nc];
        boolean[] held = new boolean[n];    // items within reach of a confined list
        for (int b = 0; b < h; b++) {
            if (dl[b] != 0) { continue; }
            boolean first = true;
            for (int a = 0; a < n; a++) {
                if (G[a][b] > 0) {
                    if (first) { claim[cls[a]] += mk[b]; first = false; }
                    held[a] = true;
                }
            }
        }
        double[] room = new double[nc];
        for (int a = 0; a < n; a++) { if (held[a]) { room[cls[a]] += 1; } }
        for (int c = 0; c < nc; c++) {
            if (claim[c] > room[c]) { return 1; }
            if (claim[c] == room[c] && claim[c] > 0) { tight = true; }
        }
        // the lists whose cost varies, in order of cap per slot
        double[] avail = new double[nc];
        double[] both = new double[nc];
        for (int pass = 0; pass < 2; pass++) {
            boolean dearest = pass == 1;
            double[] kk = dearest ? kmin : kmax;
            int[] seq = new int[h];
            int ns = 0;
            for (int b = 0; b < h; b++) {   // stable insertion by cap per slot
                if (dl[b] <= 0 || Double.isInfinite(kk[b])) { continue; }
                double r = kk[b] / mk[b];
                int pos = ns;
                while (pos > 0) {
                    double rp = kk[seq[pos - 1]] / mk[seq[pos - 1]];
                    if (dearest ? rp >= r : rp <= r) { break; }
                    seq[pos] = seq[pos - 1];
                    pos--;
                }
                seq[pos] = b;
                ns++;
            }
            boolean[] within = new boolean[n];  // items within reach of the leading lists
            double need = 0;
            double cap = 0;
            for (int q = 0; q < ns; q++) {
                int b = seq[q];
                need += mk[b];
                cap += kk[b];
                java.util.Arrays.fill(avail, 0.0);
                java.util.Arrays.fill(both, 0.0);
                for (int a = 0; a < n; a++) {
                    if (G[a][b] > 0) { within[a] = true; }
                    if (within[a]) { avail[cls[a]] += 1; }
                    if (within[a] || held[a]) { both[cls[a]] += 1; }
                }
                double total = 0;
                double cost = 0;
                for (int t = 0; t < nc; t++) {
                    int c = dearest ? nc - 1 - t : t;
                    double av = Math.min(avail[c], both[c] - claim[c]);
                    cost += sizes[c] * Math.min(Math.max(need - total, 0.0), av);
                    total += av;
                }
                if (total < need) { return 1; }
                if (total == need) { tight = true; }
                if (dearest ? cost < cap : cost > cap) { return 1; }
                if (cost == cap) { tight = true; }
            }
        }
        return tight ? 2 : 0;
    }

    /** Cost bounds of the saddle resolving the cost exactly on the lists coords only. */
    private static double[] resolved(double[] tgtk, boolean[] coords, boolean upper) {
        double[] k = new double[tgtk.length];
        for (int b = 0; b < k.length; b++) {
            k[b] = coords[b] ? tgtk[b]
                    : (upper ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY);
        }
        return k;
    }

    private static int[] indices(boolean[] mask) {
        int nb = 0;
        for (int b = 0; b < mask.length; b++) { if (mask[b]) { nb++; } }
        int[] ix = new int[nb];
        int c = 0;
        for (int b = 0; b < mask.length; b++) { if (mask[b]) { ix[c] = b; c++; } }
        return ix;
    }

    /** Saddle resolving the cost exactly on the lists coords, free elsewhere. */
    private static Saddle saddleExact(double[][] G, double[] tgtm, double[] sg, double[] tgtk,
                                      boolean[] coords) {
        int n = G.length;
        int h = tgtm.length;
        double[][] state = new double[2][];
        boolean[] bind = new boolean[h];
        int[] iters = new int[1];
        saddleCost(G, tgtm, sg, tgtk, false, coords, state, bind, iters);
        double[] th = state[0];
        double[] et = state[1];
        double[] D = new double[n];
        double[][] P = occupancy(G, sg, th, et, D);
        Saddle s = new Saddle();
        double f = 0;
        for (int a = 0; a < n; a++) { f += Math.log(D[a]); }
        double res = 0;
        double scale = 1.0;
        for (int b = 0; b < h; b++) {
            double s1 = 0;
            double s2 = 0;
            for (int a = 0; a < n; a++) { s1 += P[a][b]; s2 += sg[a] * P[a][b]; }
            f -= tgtm[b] * th[b];
            res = Math.max(res, Math.abs(s1 - tgtm[b]));
            if (coords[b]) {
                f -= tgtk[b] * et[b];
                res = Math.max(res, Math.abs(s2 - tgtk[b]));
            }
            scale = Math.max(scale, Math.max(Math.abs(tgtm[b]), Math.abs(tgtk[b])));
        }
        s.f = f;
        s.ld = logdetChol(hessian(P, sg, indices(coords)));
        s.et = et;
        s.ok = res <= 1e-8 * scale;
        return s;
    }

    private static double npdf(double a) {
        return Math.exp(-0.5 * a * a) / Math.sqrt(2.0 * Math.PI);
    }

    /** Mills ratio Phi(-a)/phi(a) for a &gt;= 0. */
    private static double mills(double a) {
        if (a > 25.0) { return millsExcess(a) + 1.0 / a; }
        return 0.5 * Erf.erfc(a / Math.sqrt(2.0)) / npdf(a);
    }

    /** Phi(-a)/phi(a) - 1/a for a &gt; 0, by its asymptotic series once a is large. */
    private static double millsExcess(double a) {
        if (a > 25.0) {
            double a2 = a * a;
            return (-1.0 + (3.0 - 15.0 / a2) / a2) / (a2 * a);
        }
        return mills(a) - 1.0 / a;
    }

    /** Lanczos log-Gamma, so that the m_j! normalization does not overflow. */
    private static double logGamma(double x) {
        double[] c = {676.5203681218851, -1259.1392167224028, 771.32342877765313,
                -176.61502916214059, 12.507343278686905, -0.13857109526572012,
                9.9843695780195716e-6, 1.5056327351493116e-7};
        if (x < 0.5) {
            return Math.log(Math.PI / Math.sin(Math.PI * x)) - logGamma(1 - x);
        }
        double z = x - 1;
        double a = 0.99999999999980993;
        double tt = z + 7.5;
        for (int i = 0; i < c.length; i++) { a += c[i] / (z + i + 1); }
        return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(tt) - tt + Math.log(a);
    }
}

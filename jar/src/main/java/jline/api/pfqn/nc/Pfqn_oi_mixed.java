/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.pfqn.nc;

import java.util.Arrays;
import java.util.function.Predicate;
import java.util.function.ToDoubleFunction;

/**
 * Closed-lattice station tables of an order-independent (OI) station visited by
 * CLOSED and OPEN classes, with the open classes summed out exactly.
 *
 * <p>Port of {@code matlab/src/api/pfqn/pfqn_oi_mixed.m}. Class r is closed
 * when N[r] is finite and open when N[r] is infinite. For each closed count
 * vector c (0 &lt;= c &lt;= N on the closed classes) the routine returns
 * <pre>
 *   W(c)   = sum_o Phi(c, o) * prod_r lambda_r^{n_r},
 *   H_r(c) = sum_o n_r Phi(c, o) * prod_r lambda_r^{n_r},
 *   S_r(c) = sum_o Xi_r(c, o) * prod_r lambda_r^{n_r},
 * </pre>
 * where o runs over ALL open count vectors, n = (c, o), Phi is the OI balance
 * function ({@link Pfqn_ncoi}) and Xi_r its in-service weight
 * ({@link jline.api.pfqn.ld.Pfqn_oi_insvc}). lambda is the visit ratio of a
 * closed class and the offered traffic lambda_r * V_ir of an open class. W is
 * the station's factor in the closed-chain convolution of a MIXED product-form
 * network (OI queues are quasi-reversible, Berezner, Kriel, Krzesinski 1995);
 * H and S give the per-class mean and in-service weights for that convolution.
 * With no closed class the lattice is the single point c = 0 and
 * E[n_r] = H_r/W, E[sir_r] = S_r/W are the open station's means
 * ({@link Pfqn_oi_open}).
 *
 * <p>SATURATION RECURSION. With tau_r the per-class cutoffs of the OPEN
 * classes, mu(c, o) = mu(c, min(o, tau)) for every closed c &lt;= N, the open
 * coordinates collapse into macrostates (m_r = tau_r stands for every
 * o_r &gt;= tau_r) while the closed coordinates stay exact. Summing the balance
 * recursion over a macrostate, with den(m) = mu(m) - sum_{r open, m_r = tau_r}
 * lambda_r,
 * <pre>
 *   G(m)   den(m) = sum_{r: m_r&gt;0} lambda_r G(m - e_r)
 *   H_j(m) den(m) = sum_{r: m_r&gt;0} lambda_r H_j(m - e_r)
 *                   + lambda_j 1{m_j&gt;0} (1{j open, m_j = tau_j} G(m) + G(m - e_j))
 *   S_j(m) den(m) = sum_{r: m_r&gt;0} lambda_r S_j(m - e_r)
 *                   + lambda_j 1{m_j&gt;0} 1{mu(m) &gt; mu(m - e_j)} G(m - e_j)
 * </pre>
 * and W, H, S are the sums of G, H, S over the open macrostates at each c. A
 * reachable macrostate with den(m) &lt;= 0 makes its open series diverge: the
 * station is unstable. With every cutoff 1 and no closed class this is the
 * Bonald-Comte-Mathieu (2017) class-subset recursion.
 *
 * <p>NON-SATURATING RATES. When the open coordinates do not saturate within
 * taumax, the rate is frozen at a uniform open cutoff T and T is doubled until
 * the tables move by less than tol (relative); the method is then
 * {@code oi.trunc}, and the run fails by name past maxstates macrostates.
 *
 * <p>ADMISSIBLE SET. With an admissible predicate, the station only holds count
 * vectors n with admissible(n) true, and an arrival that would leave the set is
 * lost. The stationary law is the unrestricted OI law renormalized over the set
 * (Berezner, Kriel, Krzesinski 1995, Sec. 6; Berezner, Krzesinski 1996), which
 * holds when the set contains 0 and is closed under removing a job (n
 * admissible implies n - e_r admissible for every r with n_r &gt; 0); a mask
 * that is not is refused by name. The recursion then runs over the admissible
 * macrostates only. The cutoff search treats the mask as part of the rate and
 * then probes it taumax beyond each saturated coordinate, growing the cutoffs
 * until the mask is constant on each macrostate; a mask that does not saturate
 * within taumax is frozen with the rate in {@code oi.trunc}. Example: the FCFM
 * non-bipartite matching model (Comte 2022) is the open station with
 * mu(n) = lambda(N(supp n)) and admissible(n) true when supp n is an
 * independent set of the compatibility graph. A loss station is NOT
 * quasi-reversible, so the tables with a mask describe the station in
 * isolation only.
 */
public final class Pfqn_oi_mixed {
    private Pfqn_oi_mixed() {}

    /** Default relative tolerance of the {@code oi.trunc} branch. */
    public static final double DEFAULT_TOL = 1e-8;
    /** Default per-class cutoff search limit. */
    public static final int DEFAULT_TAUMAX = 64;
    /** Default macrostate budget. */
    public static final double DEFAULT_MAXSTATES = 2e6;

    /** Station tables over the closed lattice. */
    public static final class Result {
        /** (ncl) column-major table over the closed lattice, closed classes in their original order. */
        public final double[] W;
        /** (ncl x R) per-class mean weights. */
        public final double[][] H;
        /** (ncl x R) per-class in-service weights. */
        public final double[][] S;
        /** false when some reachable macrostate has den(m) &lt;= 0. */
        public final boolean stable;
        /** (R) open cutoffs used (0 for closed and idle classes). */
        public final int[] tau;
        /** {@code oi} (exact) or {@code oi.trunc}. */
        public final String method;

        public Result(double[] W, double[][] H, double[][] S, boolean stable, int[] tau, String method) {
            this.W = W;
            this.H = H;
            this.S = S;
            this.stable = stable;
            this.tau = tau;
            this.method = method;
        }
    }

    public static Result pfqn_oi_mixed(double[] lambda, double[] N, ToDoubleFunction<int[]> mu) {
        return pfqn_oi_mixed(lambda, N, mu, DEFAULT_TOL, DEFAULT_TAUMAX, DEFAULT_MAXSTATES);
    }

    /**
     * @param lambda    (R) closed visit ratios / open offered traffic (&gt;= 0)
     * @param N         (R) closed populations, infinite for an open class
     * @param mu        total rate mu(n) on the per-class count vector (length R)
     * @param tol       relative tolerance of the {@code oi.trunc} branch
     * @param taumax    per-class cutoff search limit
     * @param maxstates macrostate budget
     * @return the closed-lattice tables
     */
    public static Result pfqn_oi_mixed(double[] lambda, double[] N, final ToDoubleFunction<int[]> mu,
                                       double tol, int taumax, double maxstates) {
        return pfqn_oi_mixed(lambda, N, mu, tol, taumax, maxstates, null);
    }

    /**
     * @param lambda     (R) closed visit ratios / open offered traffic (&gt;= 0)
     * @param N          (R) closed populations, infinite for an open class
     * @param mu         total rate mu(n) on the per-class count vector (length R)
     * @param tol        relative tolerance of the {@code oi.trunc} branch
     * @param taumax     per-class cutoff search limit
     * @param maxstates  macrostate budget
     * @param admissible admissible(n) on the per-class count vector (length R),
     *                   true for an admissible state; null for no restriction
     * @return the closed-lattice tables
     */
    public static Result pfqn_oi_mixed(double[] lambda, double[] N, final ToDoubleFunction<int[]> mu,
                                       double tol, int taumax, double maxstates,
                                       final Predicate<int[]> admissible) {
        if (mu == null) {
            throw new IllegalArgumentException("pfqn_oi_mixed: mu must be a rate function mu(n) on the per-class count vector.");
        }
        final int R = lambda.length;
        if (N.length != R) {
            throw new IllegalArgumentException("pfqn_oi_mixed: lambda and N must have the same number of classes.");
        }
        for (int r = 0; r < R; r++) {
            if (!Double.isFinite(lambda[r]) || lambda[r] < 0) {
                throw new IllegalArgumentException("pfqn_oi_mixed: lambda must be finite and nonnegative.");
            }
        }
        boolean[] isOpen = new boolean[R];
        int[] Nc = new int[R];
        int nclosed = 0;
        for (int r = 0; r < R; r++) {
            isOpen[r] = Double.isInfinite(N[r]);
            Nc[r] = isOpen[r] ? 0 : (int) Math.round(N[r]);
            if (!isOpen[r]) nclosed++;
        }
        int[] closedIdx = new int[nclosed];
        int[] dimsC = new int[nclosed];
        int ncl = 1;
        for (int r = 0, a = 0; r < R; r++) {
            if (!isOpen[r]) {
                closedIdx[a] = r;
                dimsC[a] = Nc[r] + 1;
                ncl *= dimsC[a];
                a++;
            }
        }

        // classes that ever hold a job: closed with N>0 and lambda>0, open with lambda>0
        int nact = 0;
        for (int r = 0; r < R; r++) {
            if (lambda[r] > 0 && (isOpen[r] || Nc[r] > 0)) nact++;
        }
        final int[] act = new int[nact];
        for (int r = 0, a = 0; r < R; r++) {
            if (lambda[r] > 0 && (isOpen[r] || Nc[r] > 0)) act[a++] = r;
        }
        double[] W = new double[ncl];
        double[][] H = new double[ncl][R];
        double[][] S = new double[ncl][R];
        int[] tau = new int[R];
        String method = "oi";
        boolean stable = true;
        if (nact == 0) {
            W[0] = 1.0;     // only the empty station is reachable
            return new Result(W, H, S, true, tau, method);
        }
        double[] lamA = new double[nact];
        final boolean[] openA = new boolean[nact];
        int[] capA = new int[nact];
        for (int a = 0; a < nact; a++) {
            lamA[a] = lambda[act[a]];
            openA[a] = isOpen[act[a]];
            capA[a] = Nc[act[a]];
        }
        final ToDoubleFunction<int[]> muA = new ToDoubleFunction<int[]>() {
            @Override
            public double applyAsDouble(int[] na) {
                int[] n = new int[R];
                for (int a = 0; a < act.length; a++) {
                    n[act[a]] = na[a];
                }
                double v = mu.applyAsDouble(n);
                if (!Double.isFinite(v) || v < 0) {
                    v = 0;
                }
                return v;
            }
        };

        final Predicate<int[]> admA;
        final ToDoubleFunction<int[]> fCut;
        if (admissible == null) {
            admA = null;
            fCut = muA;
        } else {
            admA = new Predicate<int[]>() {
                @Override
                public boolean test(int[] na) {
                    int[] n = new int[R];
                    for (int a = 0; a < act.length; a++) {
                        n[act[a]] = na[a];
                    }
                    return admissible.test(n);
                }
            };
            if (!admA.test(new int[nact])) {
                throw new IllegalArgumentException("pfqn_oi_mixed: the admissible set must contain the empty state.");
            }
            fCut = new ToDoubleFunction<int[]>() {
                @Override
                public double applyAsDouble(int[] na) {
                    return admA.test(na) ? muA.applyAsDouble(na) : -1.0;   // -1 marks an inadmissible state
                }
            };
        }

        int[] tauA = new int[nact];
        boolean bounded = cutoffs(fCut, openA, capA, taumax, maxstates, tauA, null);
        // The cutoff search compares neighbours inside the current box only, which a
        // joint constraint such as sum(n) <= K passes long before it binds: verify the
        // mask far beyond each saturated coordinate and grow the cutoffs until it holds.
        while (bounded && admA != null) {
            int[] bad = maskCheck(admA, tauA, openA, capA, taumax);
            if (bad == null) break;
            boolean[] grow = new boolean[nact];
            double box = 1;
            boolean over = false;
            for (int a = 0; a < nact; a++) {
                grow[a] = openA[a] && bad[a] > tauA[a];
                if (grow[a]) tauA[a]++;
                if (openA[a] && tauA[a] > taumax) over = true;
                box *= openA[a] ? tauA[a] + 1 : capA[a] + 1;
            }
            if (over || box > maxstates) {
                for (int a = 0; a < nact; a++) {
                    if (grow[a]) tauA[a]--;
                }
                bounded = false;
                break;
            }
            bounded = cutoffs(fCut, openA, capA, taumax, maxstates, tauA, tauA.clone());
        }
        if (!bounded) {
            method = "oi.trunc";
            int T = 2;
            for (int a = 0; a < nact; a++) {
                if (openA[a]) T = Math.max(T, tauA[a]);
            }
            double[] prevW = null;
            double[][] prevH = null;
            int[] tauT;
            while (true) {
                tauT = tauA.clone();
                double box = 1;
                for (int a = 0; a < nact; a++) {
                    if (openA[a]) tauT[a] = T;
                    box *= openA[a] ? (T + 1) : (capA[a] + 1);
                }
                if (box > maxstates) {
                    throw new RuntimeException(String.format("pfqn_oi_mixed: the order-independent rate does not "
                            + "saturate in the open classes and the truncated macrostate box (cutoff %d) exceeds "
                            + "maxstates = %g before the tables settled to tol = %g; give the station a saturating rate.",
                            T, maxstates, tol));
                }
                final int[] tauF = tauT;
                ToDoubleFunction<int[]> muT = new ToDoubleFunction<int[]>() {
                    @Override
                    public double applyAsDouble(int[] na) {
                        int[] m = na.clone();
                        for (int a = 0; a < m.length; a++) {
                            if (openA[a]) m[a] = Math.min(m[a], tauF[a]);
                        }
                        return muA.applyAsDouble(m);
                    }
                };
                Predicate<int[]> admT = null;
                if (admA != null) {
                    admT = new Predicate<int[]>() {
                        @Override
                        public boolean test(int[] na) {
                            int[] m = na.clone();
                            for (int a = 0; a < m.length; a++) {
                                if (openA[a]) m[a] = Math.min(m[a], tauF[a]);
                            }
                            return admA.test(m);
                        }
                    };
                }
                Macro mac = macro(lamA, muT, tauT, openA, capA, admT);
                if (mac.stable) {
                    double[] Wn = new double[ncl];
                    double[][] Hn = new double[ncl][R];
                    double[][] Sn = new double[ncl][R];
                    marginalize(mac, tauT, openA, capA, act, closedIdx, dimsC, Wn, Hn, Sn);
                    if (prevW != null && maxRelDiff(Wn, prevW) < tol && maxRelDiff(Hn, prevH) < tol) {
                        W = Wn;
                        H = Hn;
                        S = Sn;
                        stable = true;
                        break;
                    }
                    prevW = Wn;
                    prevH = Hn;
                }
                T = 2 * T;
            }
            tauA = tauT;
        } else {
            Macro mac = macro(lamA, muA, tauA, openA, capA, admA);
            stable = mac.stable;
            if (stable) {
                marginalize(mac, tauA, openA, capA, act, closedIdx, dimsC, W, H, S);
            }
        }
        if (!stable) {
            Arrays.fill(W, Double.POSITIVE_INFINITY);
            for (int k = 0; k < ncl; k++) {
                Arrays.fill(H[k], Double.POSITIVE_INFINITY);
                Arrays.fill(S[k], Double.POSITIVE_INFINITY);
            }
        }
        for (int a = 0; a < nact; a++) {
            if (openA[a]) tau[act[a]] = tauA[a];
        }
        return new Result(W, H, S, stable, tau, method);
    }

    // =========================================================================

    private static double maxRelDiff(double[] a, double[] b) {
        double mx = 0;
        for (int i = 0; i < a.length; i++) {
            mx = Math.max(mx, Math.abs(a[i] - b[i]) / Math.max(Math.abs(a[i]), 1e-300));
        }
        return mx;
    }

    private static double maxRelDiff(double[][] a, double[][] b) {
        double mx = 0;
        for (int i = 0; i < a.length; i++) {
            mx = Math.max(mx, maxRelDiff(a[i], b[i]));
        }
        return mx;
    }

    /**
     * Smallest open cutoffs tau (&gt;= tau0 when non-null) with f(m + e_r) == f(m)
     * whenever m_r = tau_r, over the box (open: 0..tau, closed: 0..cap). Closed
     * classes are never searched. Writes tau in place; false when the search
     * exceeds taumax or maxstates (tau then holds the last admissible cutoffs).
     */
    private static boolean cutoffs(ToDoubleFunction<int[]> fAt, boolean[] openA, int[] capA,
                                   int taumax, double maxstates, int[] tau, int[] tau0) {
        int K = openA.length;
        double tolr = 1e-9;
        boolean anyOpen = false;
        for (int a = 0; a < K; a++) {
            tau[a] = openA[a] ? (tau0 != null ? Math.max(1, tau0[a]) : 1) : 0;
            anyOpen |= openA[a];
        }
        boolean changed = anyOpen;
        while (changed) {
            changed = false;
            for (int r = 0; r < K; r++) {
                if (!openA[r]) continue;
                int[] lim = new int[K];
                long total = 1;
                for (int j = 0; j < K; j++) {
                    lim[j] = openA[j] ? tau[j] + 1 : capA[j] + 1;
                }
                lim[r] = 1;
                for (int j = 0; j < K; j++) total *= lim[j];
                boolean sat = true;
                int[] m = new int[K];
                for (long li = 0; li < total; li++) {
                    long rem = li;
                    for (int j = 0; j < K; j++) {
                        if (j == r) {
                            m[j] = tau[r];
                        } else {
                            m[j] = (int) (rem % lim[j]);
                            rem = rem / lim[j];
                        }
                    }
                    int[] mp = m.clone();
                    mp[r] = mp[r] + 1;
                    double a = fAt.applyAsDouble(m.clone());
                    double b = fAt.applyAsDouble(mp);
                    if (Math.abs(b - a) > tolr * Math.max(1, Math.abs(a))) {
                        sat = false;
                        break;
                    }
                }
                if (!sat) {
                    tau[r] = tau[r] + 1;
                    changed = true;
                    double box = 1;
                    for (int j = 0; j < K; j++) {
                        box *= openA[j] ? tau[j] + 1 : capA[j] + 1;
                    }
                    if (tau[r] > taumax || box > maxstates) {
                        tau[r] = tau[r] - 1;
                        return false;
                    }
                }
            }
        }
        return true;
    }

    /**
     * First count vector n with admA(n) false although admA(min(n, tau)) is
     * true, probing each admissible macrostate m with every nonempty subset of
     * its saturated open coordinates pushed FAR further out (null when none).
     * For a set closed under removing a job, admissibility at the far point
     * covers every state in between.
     */
    private static int[] maskCheck(Predicate<int[]> admA, int[] tau, boolean[] openA, int[] capA, int far) {
        int K = openA.length;
        int[] dims = new int[K];
        long total = 1;
        for (int j = 0; j < K; j++) {
            dims[j] = openA[j] ? tau[j] + 1 : capA[j] + 1;
            total *= dims[j];
        }
        int[] satIdx = new int[K];
        for (long li = 0; li < total; li++) {
            int[] m = new int[K];
            long rem = li;
            int ns = 0;
            for (int j = 0; j < K; j++) {
                m[j] = (int) (rem % dims[j]);
                rem = rem / dims[j];
                if (openA[j] && m[j] == tau[j]) satIdx[ns++] = j;
            }
            if (ns == 0 || !admA.test(m.clone())) continue;
            for (int sbits = 1; sbits < (1 << ns); sbits++) {
                int[] n = m.clone();
                for (int b = 0; b < ns; b++) {
                    if (((sbits >> b) & 1) == 1) n[satIdx[b]] += far;
                }
                if (!admA.test(n.clone())) return n;
            }
        }
        return null;
    }

    private static final class Macro {
        double[] G;
        double[][] H;
        double[][] S;
        boolean stable;
    }

    /**
     * The saturation recursion over the box (open: 0..tau, closed: 0..cap),
     * restricted to the macrostates with adm(m) true when adm is non-null.
     */
    private static Macro macro(double[] lam, ToDoubleFunction<int[]> mu, int[] tau, boolean[] openA, int[] capA,
                               Predicate<int[]> adm) {
        int R = lam.length;
        int[] dims = new int[R];
        int[] strides = new int[R];
        int ngrid = 1;
        for (int r = 0; r < R; r++) {
            dims[r] = openA[r] ? tau[r] + 1 : capA[r] + 1;
            strides[r] = ngrid;
            ngrid *= dims[r];
        }
        final int[][] counts = new int[ngrid][R];
        final int[] tot = new int[ngrid];
        Integer[] ord = new Integer[ngrid];
        for (int k = 0; k < ngrid; k++) {
            int s = 0;
            for (int r = 0; r < R; r++) {
                counts[k][r] = (k / strides[r]) % dims[r];
                s += counts[k][r];
            }
            tot[k] = s;
            ord[k] = k;
        }
        // stable sort by total population, as MATLAB's sort
        Arrays.sort(ord, new java.util.Comparator<Integer>() {
            @Override
            public int compare(Integer x, Integer y) {
                return Integer.compare(tot[x], tot[y]);
            }
        });
        Macro out = new Macro();
        double[] G = new double[ngrid];
        double[][] H = new double[ngrid][R];
        double[][] S = new double[ngrid][R];
        double[] muv = new double[ngrid];
        out.G = G;
        out.H = H;
        out.S = S;
        out.stable = true;
        G[0] = 1.0;
        boolean[] satm = new boolean[R];
        boolean[] admv = new boolean[ngrid];
        Arrays.fill(admv, true);
        for (int kk = 1; kk < ngrid; kk++) {
            int k = ord[kk];
            int[] m = counts[k];
            if (adm != null) {
                admv[k] = adm.test(m.clone());
                if (!admv[k]) {
                    continue;   // outside the admissible set: weightless
                }
                for (int r = 0; r < R; r++) {
                    if (m[r] > 0 && !admv[k - strides[r]]) {
                        throw new IllegalArgumentException("pfqn_oi_mixed: the admissible set is not closed under "
                                + "removing a job: macrostate " + Arrays.toString(m)
                                + " is admissible but one of its predecessors is not.");
                    }
                }
            }
            muv[k] = mu.applyAsDouble(m.clone());
            double satLam = 0;
            for (int r = 0; r < R; r++) {
                satm[r] = m[r] > 0 && openA[r] && m[r] == tau[r];
                if (satm[r]) satLam += lam[r];
            }
            double den = muv[k] - satLam;
            double numG = 0;
            boolean anySat = false;
            for (int r = 0; r < R; r++) {
                if (m[r] > 0) numG += lam[r] * G[k - strides[r]];
                anySat |= satm[r];
            }
            if (numG <= 0) {
                continue;       // unreachable macrostate (all predecessors weightless)
            }
            if (den <= 0 || !Double.isFinite(den)) {
                if (anySat) {
                    out.stable = false;   // an open series diverges
                    return out;
                }
                continue;                 // zero rate at a finite closed state: weightless
            }
            G[k] = numG / den;
            for (int j = 0; j < R; j++) {
                double hj = 0;
                double sj = 0;
                for (int r = 0; r < R; r++) {
                    if (m[r] > 0) {
                        hj += lam[r] * H[k - strides[r]][j];
                        sj += lam[r] * S[k - strides[r]][j];
                    }
                }
                if (m[j] > 0) {
                    int kj = k - strides[j];
                    hj += lam[j] * ((satm[j] ? G[k] : 0.0) + G[kj]);
                    if (muv[k] - muv[kj] > 1e-12 * Math.max(1, Math.abs(muv[k]))) {
                        sj += lam[j] * G[kj];
                    }
                }
                H[k][j] = hj / den;
                S[k][j] = sj / den;
            }
        }
        return out;
    }

    /**
     * Sum the macro tables over the open coordinates, indexed by the closed
     * counts in the closed-lattice order of the caller (all closed classes,
     * active or not). Writes into W, Hout, Sout (zero on entry).
     */
    private static void marginalize(Macro mac, int[] tau, boolean[] openA, int[] capA, int[] act,
                                    int[] closedIdx, int[] dimsC, double[] W, double[][] Hout, double[][] Sout) {
        int Ra = tau.length;
        int[] dims = new int[Ra];
        int ngrid = 1;
        for (int a = 0; a < Ra; a++) {
            dims[a] = openA[a] ? tau[a] + 1 : capA[a] + 1;
            ngrid *= dims[a];
        }
        int[] stridesC = new int[dimsC.length];
        int s = 1;
        for (int a = 0; a < dimsC.length; a++) {
            stridesC[a] = s;
            s *= dimsC[a];
        }
        int[] posC = new int[Ra];
        for (int a = 0; a < Ra; a++) {
            posC[a] = -1;
            if (!openA[a]) {
                for (int b = 0; b < closedIdx.length; b++) {
                    if (closedIdx[b] == act[a]) posC[a] = b;
                }
            }
        }
        for (int k = 0; k < ngrid; k++) {
            boolean any = mac.G[k] != 0;
            for (int a = 0; a < Ra && !any; a++) {
                any = mac.H[k][a] != 0 || mac.S[k][a] != 0;
            }
            if (!any) continue;
            int li = k;
            int lc = 0;
            for (int a = 0; a < Ra; a++) {
                int ma = li % dims[a];
                li = li / dims[a];
                if (!openA[a]) {
                    lc += ma * stridesC[posC[a]];
                }
            }
            W[lc] += mac.G[k];
            for (int a = 0; a < Ra; a++) {
                Hout[lc][act[a]] += mac.H[k][a];
                Sout[lc][act[a]] += mac.S[k][a];
            }
        }
    }
}

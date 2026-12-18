"""Closed-form and envelope throughput bounds for single-class closed
product-form networks:

* pfqn_kriz_bounds  -- Kriz (1984), Perform. Eval. 4:1-10: balanced bounds
  with delay servers (Thm 3.2 hierarchy), the exponentiation upper bound
  (Thm 4.2, eq. 21-22) and the square-root bounds (Thms 5.1, 5.2).
* pfqn_ibjb_bounds  -- Dallery (1987), Oper. Res. Lett. 6(2):77-82: the
  improved (tight upper) balanced job bounds, Theorems 1 and 2.
* pfqn_ldsy_bounds  -- Shanthikumar and Yao (1988), Perform. Eval. 9:69-78:
  throughput bounds for arbitrary queue-dependent service rates
  (Thms 3.1, 3.2, 3.3, 4.2 and the Section-4.2 upper bound).

Mirrors matlab/src/api/pfqn/pfqn_kriz_bounds.m, pfqn_ibjb_bounds.m and
pfqn_ldsy_bounds.m.
"""

import numpy as np

from line_solver.api.io.errors import LineInputError


def _mva_x(D, N, Z):
    """Exact throughput of a single-class closed network of fixed-rate
    single-server stations with demands D and think time Z (Reiser-Lavenberg
    MVA). Returns X(N); X(0) = 0."""
    D = np.asarray(D, dtype=float).ravel()
    Q = np.zeros(D.size)
    X = 0.0
    for n in range(1, int(N) + 1):
        R = D * (1.0 + Q)
        X = n / (Z + float(np.sum(R)))
        Q = X * R
    return X


# ----------------------------- Kriz (1984) ---------------------------------

def pfqn_kriz_bounds(L, N, Z=0.0, level=0):
    """Kriz (1984) throughput bounds for a single-class closed network of
    single-server (fixed-rate) stations with loadings L and total delay
    (think) loading Z.

    Returns (Xlo, Xhi, info). Xlo is the larger of the square-root lower
    bound Y_s (Thm 5.1, eq. 26a) and, for level >= 1, the Theorem-3.2 balanced
    lower bound Y_level. Xhi is the smallest of the bottleneck bound (6), the
    square-root upper bound (eq. 26b), the exponentiation bounds Ye (eq. 21)
    and Yes (eq. 28) with B(N) from eq. (22), and, for level >= 1, the
    Theorem-3.2 balanced upper bound. Every term is a valid bound, so the
    combination is too. Levels above N are capped at N (Y_N is the best
    balanced bound). info holds every individual bound under the paper's names.
    """
    L = np.asarray(L, dtype=float).ravel()
    L = L[L > 0]
    if L.size == 0:
        raise LineInputError("pfqn_kriz_bounds needs at least one station with positive loading.", error_id='LINE:input:Invalid')
    Z = 0.0 if Z is None else float(np.sum(Z))
    N = int(N)
    if N < 1:
        raise LineInputError("pfqn_kriz_bounds needs N >= 1.", error_id='LINE:input:Invalid')
    # MATLAB round() takes a half away from zero; Python round() to even
    level = 0 if level is None else max(0, int(np.floor(float(level) + 0.5)))
    w = L.size
    T = float(np.sum(L))
    r = Z + T
    tp = float(np.max(L))          # t'
    tpp = T / w                    # t''
    # B(N) of eq. (22): w1 stations at t', w2 at the second largest loading t2
    ismax = np.abs(L - tp) <= 1e-12 * tp
    w1 = int(np.sum(ismax))
    rest = L[~ismax]
    if rest.size > 0:
        t2 = float(np.max(rest))
        w2 = int(np.sum(np.abs(rest - t2) <= 1e-12 * t2))
        B = w1 + w2 * (t2 / tp) ** N
    else:
        t2 = 0.0
        w2 = 0
        B = float(w1)

    Xab = min(N / r, 1.0 / tp)                                  # eq. (6)
    # Theorem 5.1, eq. (26)
    a1 = ((N - 1.0) / N) * Z * tp
    b1 = r + (N - 1.0) * tp
    Ys_lo = 2.0 * N / (b1 + np.sqrt(max(0.0, b1 ** 2 - 4.0 * a1 * N)))
    a2 = Z * tpp
    b2 = r + (N - 1.0) * tpp
    Ys_hi = min(2.0 * N / (b2 + np.sqrt(max(0.0, b2 ** 2 - 4.0 * a2 * N))), 1.0 / tp)
    # Theorem 4.2, eq. (21), with y(N-1) the bottleneck bound (6) at N-1
    y = min((N - 1.0) / r, 1.0 / tp)
    Ye = N / (Z + (N - 1.0 - Z * y + B) * tp)
    # Theorem 5.2, eq. (28)
    a = Z * tp
    b = Z + (N - 1.0 + B) * tp
    Yes = 2.0 * N / (b + np.sqrt(max(0.0, b ** 2 - 4.0 * a * N)))

    Ylo_i = np.nan
    Yhi_i = np.nan
    if level >= 1:
        Ylo_i, Yhi_i = _kriz_balanced(N, min(level, N), Z, r, tp, tpp)

    Xlo = Ys_lo if not np.isfinite(Ylo_i) else max(Ys_lo, Ylo_i)
    Xhi = min(Xab, Ys_hi, Ye, Yes)
    if np.isfinite(Yhi_i):
        Xhi = min(Xhi, Yhi_i)
    info = {'Ys_lo': Ys_lo, 'Ys_hi': Ys_hi, 'Ye': Ye, 'Yes': Yes, 'Xab': Xab,
            'Ylo_i': Ylo_i, 'Yhi_i': Yhi_i, 'level': min(level, N), 'B': B}
    return Xlo, Xhi, info


def _kriz_balanced(N, i, Z, r, tp, tpp):
    """Theorem 3.2 (eq. 16): the level-i balanced lower and upper bounds at
    population N, built from level i-1 at N-1 down to level 0 at N-i."""
    lo = 0.0                                   # Y_0(N-i) = 0
    n0 = N - i
    hi = min(n0 / r, 1.0 / tp) if n0 > 0 else 0.0   # Ybar_0(N-i)
    for j in range(1, i + 1):
        n = n0 + j
        lo = n / (r + (n - 1.0 - Z * lo) * tp)
        hi = min(n / (r + (n - 1.0 - Z * hi) * tpp), 1.0 / tp)
    return lo, hi


# ----------------------------- Dallery (1987) ------------------------------

def pfqn_ibjb_bounds(L, N, Z=0.0):
    """Improved balanced job bounds of Dallery (1987).

    Returns (Xlo, Xhi). Theorem 1 (Z = 0): N/(R0+(N-1)Lb) <= X(N) <=
    N/(R0+(N-1)Lc), Lc = sum L^2/R0. Theorem 2 (Z > 0): the lower bound gains Z
    in the denominator and the upper bound is the smaller of N/(R0+Z+(N-1)Ld),
    Ld = sum L^2/(R0+Z), and the delay-free Theorem-1 bound. The upper side is
    also capped by the bottleneck 1/Lb, the ABA bound the paper pairs it with
    (Sec. 3); the tight upper BJB itself can exceed it as N grows.
    """
    L = np.asarray(L, dtype=float).ravel()
    L = L[L > 0]
    if L.size == 0:
        raise LineInputError("pfqn_ibjb_bounds needs at least one station with positive loading.", error_id='LINE:input:Invalid')
    Z = 0.0 if Z is None else float(np.sum(Z))
    N = int(N)
    if N < 1:
        raise LineInputError("pfqn_ibjb_bounds needs N >= 1.", error_id='LINE:input:Invalid')
    R0 = float(np.sum(L))
    Lb = float(np.max(L))
    S2 = float(np.sum(L ** 2))
    Lc = S2 / R0
    Xlo = N / (R0 + Z + (N - 1.0) * Lb)
    Xhi = N / (R0 + (N - 1.0) * Lc)
    if Z > 0:
        Ld = S2 / (R0 + Z)
        Xhi = min(Xhi, N / (R0 + Z + (N - 1.0) * Ld))
    Xhi = min(Xhi, 1.0 / Lb)
    return Xlo, Xhi


# ------------------------- Shanthikumar-Yao (1988) -------------------------

def pfqn_ldsy_bounds(L, N, Z=0.0, mu=None, tol=1e-12):
    """Throughput bounds of Shanthikumar and Yao (1988) for a single-class
    closed product-form network whose stations have arbitrary queue-dependent
    service rates.

    L   base demands (M,): station i at population n has demand L[i]/mu[i,n-1].
    N   population (>= 1).
    Z   total think time of the infinite-server stations.
    mu  (M, Nmu) rate scaling, the pfqn_mvald convention; columns beyond Nmu
        repeat the last one (limited load dependence). Default all ones.

    Returns (Xlo, Xhi, info). A station whose scaling is mu[i,0]*n for every
    n <= N is an infinite server on the reachable range and is moved into Z
    exactly. Then:

    * Thm 3.1, both sides: the fixed-rate networks at the per-station minimum
      and maximum rate over n = 1..N, solved exactly by MVA.
    * Thm 3.2, lower, when every rate function is nondecreasing: the
      maximum-rate network with N - |a| jobs, a_i = n_i - 1, n_i the first
      population at which station i reaches its maximum rate.
    * Thm 3.3, both sides (closed form): mu*_i = max_n N mu_i(n)/n (upper) and
      min_n N mu_i(n)/n (lower); X <= or >= 1/(sum_i L_i/mu*_i + Z/N).
    * Thm 4.2, lower, when a station is a c-server station (mu = mu1*min(n,c),
      1 < c < N): it is replaced by a single server of rate c*mu1 plus an
      infinite server of rate c*mu1/(c-1); every other load-dependent station
      is first set to its minimum rate (the Thm 3.1 step), so the replaced
      network is made of nondecreasing rate functions as the theorem needs.
    * Sec. 4.2, upper: every load-dependent station becomes K single servers
      of rate mu* = max_n (n+K-1) mu(n)/n, and the balanced-load (Zahorjan)
      upper bound of the result, capped by its bottleneck, is minimized over
      the common K by the paper's stop-when-it-stops-improving scan. The
      delay is dropped there, which can only raise the throughput.

    Xlo is the largest applicable lower bound and Xhi the smallest applicable
    upper bound. info holds each of them (NaN when inapplicable), Kopt and
    sec42_bjb, the uncapped balanced-load bound UB(Kopt) the paper reports.
    """
    L = np.asarray(L, dtype=float).ravel()
    M = L.size
    Z = 0.0 if Z is None else float(np.sum(Z))
    N = int(N)
    if N < 1:
        raise LineInputError("pfqn_ldsy_bounds needs N >= 1.", error_id='LINE:input:Invalid')
    if mu is None:
        mu = np.ones((M, N))
    mu = np.asarray(mu, dtype=float)
    if mu.ndim == 1:
        mu = mu.reshape(M, -1)
    if mu.shape[0] != M:
        raise LineInputError("pfqn_ldsy_bounds: mu must have one row per station.", error_id='LINE:input:Invalid')
    if mu.shape[1] < N:
        mu = np.hstack([mu, np.repeat(mu[:, -1:], N - mu.shape[1], axis=1)])
    mu = mu[:, :N]
    if np.any(~np.isfinite(mu)) or np.any(mu <= 0):
        raise LineInputError("pfqn_ldsy_bounds: rate scalings must be finite and positive.", error_id='LINE:input:Invalid')
    keep = L > 0
    L = L[keep]
    mu = mu[keep, :]
    nvec = np.arange(1, N + 1, dtype=float)
    # Exact reduction: an infinite server on 1..N is a delay.
    isinf = np.all(np.abs(mu - np.outer(mu[:, 0], nvec)) <= tol * np.outer(mu[:, 0], nvec), axis=1)
    Z = Z + float(np.sum(L[isinf] / mu[isinf, 0]))
    L = L[~isinf]
    mu = mu[~isinf, :]
    info = {'thm31_lo': np.nan, 'thm31_hi': np.nan, 'thm32_lo': np.nan,
            'thm33_lo': np.nan, 'thm33_hi': np.nan, 'thm42_lo': np.nan,
            'sec42_bjb': np.nan, 'sec42_hi': np.nan, 'Kopt': np.nan}
    if L.size == 0:
        if Z <= 0:
            raise LineInputError("pfqn_ldsy_bounds needs a station with positive demand or a positive think time.", error_id='LINE:input:Invalid')
        X = N / Z
        info.update(thm31_lo=X, thm31_hi=X, thm33_lo=X, thm33_hi=X)
        return X, X, info

    muL = np.min(mu, axis=1)
    muU = np.max(mu, axis=1)
    isld = (muU - muL) > tol * muU

    # Theorem 3.1
    X31lo = _mva_x(L / muL, N, Z)
    X31hi = _mva_x(L / muU, N, Z)
    info['thm31_lo'] = X31lo
    info['thm31_hi'] = X31hi
    lows = [X31lo]
    highs = [X31hi]

    # Theorem 3.2 (nondecreasing rates)
    nondecreasing = N == 1 or bool(np.all(np.diff(mu, axis=1) >= -tol * mu[:, 1:]))
    if nondecreasing:
        a = np.zeros(L.size, dtype=int)
        for i in range(L.size):
            ni = int(np.argmax(mu[i, :] >= muU[i] * (1.0 - tol))) + 1
            a[i] = ni - 1
        A = int(np.sum(a))
        if A < N:
            X32 = _mva_x(L / muU, N - A, Z)
            info['thm32_lo'] = X32
            lows.append(X32)

    # Theorem 3.3 (closed form)
    ratio = N * mu / nvec.reshape(1, -1)
    X33hi = 1.0 / (float(np.sum(L / np.max(ratio, axis=1))) + Z / N)
    X33lo = 1.0 / (float(np.sum(L / np.min(ratio, axis=1))) + Z / N)
    info['thm33_hi'] = X33hi
    info['thm33_lo'] = X33lo
    lows.append(X33lo)
    highs.append(X33hi)

    # Theorem 4.2 (c-server stations)
    shape = mu / mu[:, :1]
    isms = np.zeros(L.size, dtype=bool)
    cvec = np.zeros(L.size)
    for i in range(L.size):
        c = float(round(shape[i, -1]))
        if 1 < c < N and np.all(np.abs(shape[i, :] - np.minimum(nvec, c)) <= tol * np.minimum(nvec, c)):
            isms[i] = True
            cvec[i] = c
    if np.any(isms):
        Dq = L / muL                       # Thm 3.1 step at the other LD stations
        Zq = Z
        for i in np.flatnonzero(isms):
            m1 = mu[i, 0]
            c = cvec[i]
            Dq[i] = L[i] / (c * m1)
            Zq += L[i] * (c - 1.0) / (c * m1)
        X42 = _mva_x(Dq, N, Zq)
        info['thm42_lo'] = X42
        lows.append(X42)

    # Section 4.2 upper bound over a common K. K is chosen as the paper does,
    # by scanning the balanced-load bound UB(K) from K = 1 and stopping when it
    # ceases to improve (f(K) of eq. (7) is concave); every scanned K gives a
    # valid bound, which is further capped by the bottleneck of its network.
    if np.any(isld):
        prev = np.inf
        Kopt = 1
        best = np.inf
        for K in range(1, N + 1):
            ubK, capK = _ldsy_sec42(L, mu, isld, K, N, nvec)
            best = min(best, ubK, capK)
            if ubK >= prev:
                break
            prev = ubK
            Kopt = K
        info['sec42_bjb'] = prev
        info['sec42_hi'] = best
        info['Kopt'] = Kopt
        highs.append(best)

    Xlo = float(max(lows))
    Xhi = float(min(highs))
    return Xlo, Xhi, info


def _ldsy_sec42(L, mu, isld, K, N, nvec):
    """Section 4.2: every load-dependent station is replaced by K single
    servers of rate max_n (n+K-1) mu(n)/n. Returns the balanced-load upper bound
    UB(K) of the paper and the bottleneck bound 1/Dmax of the same network."""
    # a station whose rate is constant on 1..N serves at that rate, not at 1
    Dfix = L[~isld] / mu[~isld, 0]
    muStar = np.max((nvec.reshape(1, -1) + K - 1.0) * mu[isld, :] / nvec.reshape(1, -1), axis=1)
    Dk = L[isld] / muStar              # demand of each of the K replicas
    Mtot = Dfix.size + K * Dk.size
    Dtot = float(np.sum(Dfix)) + K * float(np.sum(Dk))
    Dmax = max(float(np.max(Dfix)) if Dfix.size else 0.0, float(np.max(Dk)))
    return N / (Dtot + (N - 1.0) * Dtot / Mtot), 1.0 / Dmax


__all__ = ['pfqn_kriz_bounds', 'pfqn_ibjb_bounds', 'pfqn_ldsy_bounds']

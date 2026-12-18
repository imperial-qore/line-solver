"""
Closed-form transient distributions of the M/M/1 and M/M/1/K queues.

Native Python port of matlab/src/api/qsys/qsys_mm1_transient.m and
matlab/src/api/qsys/qsys_mm1k_transient.m (same algorithms, same outputs,
same refusals).

References:
    G. Rubino, "Transient analysis of Markovian queueing systems: a survey
    with focus on closed-forms and uniformization", in Advanced Trends in
    Queueing Theory 2, ISTE/Wiley, 2020 (hal-02431271).
    G. Rubino, A. Krinik, "The exponential-dual matrix method: applications
    to Markov chain analysis", Contemporary Mathematics 774, AMS, 2021
    (hal-03260400).
"""

import math

import numpy as np
from scipy.special import gammaln, ive

from line_solver.api.io.errors import LineInputError

_EPS = np.finfo(float).eps


def _arg_error(fname, msg):
    raise LineInputError('%s: %s' % (fname, msg), error_id='LINE:input:Argument')


def _check_rates(fname, lam, mu):
    for name, v in (('lambda', lam), ('mu', mu)):
        if not (np.isscalar(v) or np.size(v) == 1):
            _arg_error(fname, '%s must be a scalar' % name)
    lam = float(np.asarray(lam).ravel()[0])
    mu = float(np.asarray(mu).ravel()[0])
    if not (np.isfinite(lam) and lam > 0):
        _arg_error(fname, 'lambda must be finite and positive')
    if not (np.isfinite(mu) and mu > 0):
        _arg_error(fname, 'mu must be finite and positive')
    return lam, mu


def _check_int(fname, name, v, lo):
    if not (np.isscalar(v) or np.size(v) == 1):
        _arg_error(fname, '%s must be a scalar integer' % name)
    v = float(np.asarray(v).ravel()[0])
    if not np.isfinite(v) or v != round(v) or v < lo:
        _arg_error(fname, '%s must be an integer >= %d' % (name, lo))
    return int(round(v))


def _check_times(fname, t):
    t = np.asarray(t, dtype=float).ravel()
    if t.size == 0 or np.any(~np.isfinite(t)) or np.any(t < 0):
        _arg_error(fname, 't must be a nonempty vector of finite nonnegative times')
    return t


def _check_tol(fname, tol):
    tol = float(tol)
    if not (np.isfinite(tol) and 0 < tol < 1):
        _arg_error(fname, 'tol must lie in (0, 1)')
    return tol


def _chernoff_upper(x, m):
    """Bound on P(X >= m) for X ~ Poisson(x), m > x (Chernoff)."""
    u = (m - x) / x
    return math.exp(-x * ((1.0 + u) * math.log1p(u) - u))


def _chernoff_lower(x, m):
    """Bound on P(X <= m) for X ~ Poisson(x), 0 <= m < x (Chernoff)."""
    u = (m - x) / x
    if u <= -1.0:
        return math.exp(-x)
    return math.exp(-x * ((1.0 + u) * math.log1p(u) - u))


def _poisson_window(x, tol):
    """Poisson(x) weights on [nL, nR] with the mass left out bounded by bound.

    Returns (nL, nR, w, bound, left, right), where left and right bound the
    mass of n < nL and of n > nR respectively (bound = left + right).
    """
    if x == 0.0:
        return 0, 0, np.ones(1), 0.0, 0.0, 0.0
    a = 12.0 * math.sqrt(x) + 40.0
    lo = max(0, int(math.floor(x - a)))
    hi = int(math.ceil(x + a))
    n = np.arange(lo, hi + 1, dtype=float)
    w = np.exp(-x + n * math.log(x) - gammaln(n + 1.0))
    left = _chernoff_lower(x, lo - 1) if lo > 0 else 0.0
    right = _chernoff_upper(x, hi + 1)
    # trim at most tol/4 of mass on each side
    cl = np.cumsum(w)
    kL = int(np.searchsorted(cl, tol / 4.0, side='right'))
    cr = np.cumsum(w[::-1])
    kR = int(np.searchsorted(cr, tol / 4.0, side='right'))
    kL = min(kL, w.size - 1)
    kR = min(kR, w.size - 1 - kL)
    left += float(cl[kL - 1]) if kL > 0 else 0.0
    right += float(cr[kR - 1]) if kR > 0 else 0.0
    w = w[kL:w.size - kR]
    return lo + kL, hi - kR, w, left + right, left, right


_STIRL_S = (1.0 / 12, 1.0 / 360, 1.0 / 1260, 1.0 / 1680, 1.0 / 1188)


def _stirlerr(n):
    """log(n!) - log(sqrt(2 pi n) (n/e)^n) for integer-valued n >= 1 (Loader 2000)."""
    n = np.asarray(n, dtype=float)
    out = np.empty_like(n)
    S0, S1, S2, S3, S4 = _STIRL_S
    small = n <= 15
    ns = n[small]
    out[small] = gammaln(ns + 1.0) - (ns + 0.5) * np.log(ns) + ns - 0.5 * math.log(2.0 * math.pi)
    nb = n[~small]
    nn = nb * nb
    out[~small] = (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / nb
    return out


def _bd0(k, x):
    """Deviance term k log(k/x) + x - k, computed without cancellation (Loader 2000)."""
    k = np.asarray(k, dtype=float)
    out = k * np.log(k / x) + x - k
    near = np.abs(k - x) < 0.1 * (k + x)
    if np.any(near):
        kn = k[near]
        v = (kn - x) / (kn + x)
        s = (kn - x) * v
        ej = 2.0 * kn * v
        v2 = v * v
        for jj in range(1, 14):
            ej = ej * v2
            s = s + ej / (2 * jj + 1)
        out[near] = s
    return out


def _lpois(k, x):
    """log of the Poisson(x) pmf at integer k >= 0, accurate to a few ulps
    in relative terms of the pmf for any size of k and x (Loader's
    saddle-point evaluation, C. Loader, "Fast and accurate computation of
    binomial probabilities", 2000)."""
    k = np.asarray(k, dtype=float)
    out = np.full(k.shape, -x)
    pos = k > 0
    if np.any(pos):
        kp = k[pos]
        out[pos] = -_stirlerr(kp) - _bd0(kp, x) - 0.5 * np.log(2.0 * math.pi * kp)
    return out


def _mm1_uniformization_row(n, i, a, b, logrho):
    """Poisson-weighted n-step row w_n * (U^n)[i, 0..i+n] of the uniformized M/M/1.

    (U^n)[i, j] = p^u q^v [C(n, v) - C(n, v-i-1)] + rho^j C_{n, i+j+1},
    u = (n+j-i)/2, v = (n-j+i)/2: the first term is the walk killed below 0
    (reflection principle, Rubino 2020 eq. (4.4)), the second term is the
    closed form (4.1)-(4.2) of the walk started at 0, through the matrix
    generating function identity G_U = G_Uhat + rho^{-(i+1)} G_U[0, i+j+1]
    of Leguesdron et al. (1993) restated in Rubino 2020 Sec. 4; for i > j
    the reversibility P_ij = rho^(j-i) P_ji (eq. (4.3)) gives the same
    formula. Every term is positive, so the row is free of cancellation.

    With a = lambda t, b = mu t the Poisson weight cancels the factorials:
    w_n C(n, v) p^u q^v = Pois(u; a) Pois(v; b), and
    w_n rho^j phi_{n,k} = (n+1-2k) Pois(k; a) Pois(n+1-k; b) rho^j / b,
    so each term is a product of two Poisson pmfs, evaluated in the log
    domain with Loader's saddle-point formula (no log-gamma cancellation).
    """
    row = np.zeros(i + n + 1)
    # killed walk (reflection principle)
    vmax = min(n, (n + i) // 2)
    v = np.arange(vmax, -1, -1, dtype=float)          # decreasing v
    u = n - v
    j = (i + n - 2 * v).astype(int)
    keep = np.ones_like(v)
    if vmax >= i + 1:
        l = np.arange(0, i + 1, dtype=float)
        logr0 = float(np.sum(np.log1p((2.0 * vmax - n - 1.0 - 2.0 * l) / (n - vmax + 1.0 + l))))
        nv = vmax - i                                     # entries v = vmax..i+1
        vv = v[:nv - 1]                                   # steps from v to v-1
        steps = np.log1p(-(i + 1.0) / vv) + np.log1p(-(i + 1.0) / (n - vv + i + 2.0))
        logr = np.empty(nv)
        logr[0] = logr0
        if nv > 1:
            logr[1:] = logr0 + np.cumsum(steps)
        keep[:nv] = -np.expm1(np.minimum(logr, 0.0))
    kval = np.exp(_lpois(u, a) + _lpois(v, b)) * keep
    row[j] += kval
    # contribution of the walk started at 0: rho^j C_{n, i+j+1}, j = 0..n-i-1
    if n >= i + 1:
        kmax = (n - i - 1) // 2
        k = np.arange(0, kmax + 1, dtype=float)
        logphi = (np.log(n + 1.0 - 2.0 * k) + _lpois(k, a) + _lpois(n + 1.0 - k, b)
                  - math.log(b))
        logS = np.logaddexp.accumulate(logphi)
        jj = np.arange(0, n - i, dtype=float)
        kk = (n - i - 1 - np.arange(0, n - i)) // 2
        row[:n - i] += np.exp(jj * logrho + logS[kk])
    return row


def _mm1_uniformization(lam, mu, i, t, tol):
    x = (lam + mu) * t
    nL, nR, w, bound, left, right = _poisson_window(x, tol)
    full = np.zeros(i + nR + 1)
    a = lam * t
    b = mu * t
    logrho = math.log(lam / mu)
    for n in range(nL, nR + 1):
        r = _mm1_uniformization_row(n, i, a, b, logrho)
        full[:r.size] += r
    wR = w[-1] if w.size else 0.0
    errmean = (i + nL) * left + i * right + x * (wR + right)
    return full, bound, errmean, (nL, nR)


def _logcumsumexp_rev(a):
    return np.logaddexp.accumulate(a[::-1])[::-1]


def _log_ive(kmax, z):
    """log(exp(-z) I_k(z)) for k = 0..kmax, z > 0, without underflow.

    Where the exponentially scaled Bessel function is representable
    (> 1e-290) it is used directly; beyond the last such order k0 the values
    are continued by the ratios r_k = I_{k+1}(z)/I_k(z), obtained by the
    backward recurrence r_{k-1} = 1/(2k/z + r_k), which is stable (errors
    contract by r^2 per step) and is started 60 orders above
    max(kmax, z) from the bound r ~ z/(k+1+sqrt((k+1)^2+z^2)).
    """
    k = np.arange(0, kmax + 1, dtype=float)
    vals = ive(k, z)
    good = vals > 1e-290
    out = np.full(kmax + 1, -np.inf)
    out[good] = np.log(vals[good])
    if np.all(good):
        return out
    k0 = int(np.nonzero(good)[0][-1]) if np.any(good) else 0
    if not np.any(good):
        out[0] = math.log(ive(0.0, z))
    ks = max(kmax, int(math.ceil(z))) + 60
    r = np.empty(ks + 1)
    r[ks] = z / ((ks + 1.0) + math.sqrt((ks + 1.0) ** 2 + z * z))
    for kk in range(ks, k0, -1):
        r[kk - 1] = 1.0 / (2.0 * kk / z + r[kk])
    out[k0 + 1:] = out[k0] + np.cumsum(np.log(r[k0:kmax]))
    return out


def _mm1_bessel(lam, mu, i, t, tol):
    """Classical modified-Bessel closed form for N(0) = i (Rubino 2020 (3.3)).

    p_j(t) = e^{-(lam+mu)t} [ rho^{(j-i)/2} I_{j-i}(z) + rho^{(j-i-1)/2} I_{j+i+1}(z)
             + (1-rho) rho^j sum_{k >= j+i+2} rho^{-k/2} I_k(z) ],  z = 2t sqrt(lam mu),
    evaluated with exponentially scaled Bessel functions.
    """
    rho = lam / mu
    logrho = math.log(rho)
    z = 2.0 * t * math.sqrt(lam * mu)
    delta = (math.sqrt(mu) - math.sqrt(lam)) ** 2
    J = i + int(math.ceil(lam * t + 12.0 * math.sqrt(lam * t) + 40.0))
    # Poisson(lam t) arrivals bound N(t) <= i + A(t)
    bound = _chernoff_upper(lam * t, J - i + 1)
    kmax = J + i + 2 + int(math.ceil(12.0 * math.sqrt(z) + 40.0))
    while True:
        k = np.arange(0, kmax + 1, dtype=float)
        logI = _log_ive(kmax, z)
        logterm = -0.5 * k * logrho + logI - delta * t
        tailok = (logterm[-1] < np.max(logterm) + math.log(_EPS) - 60.0
                  and logterm[-1] <= logterm[-2])
        if tailok or not np.isfinite(logterm[-1]):
            break
        kmax *= 2
    logT = _logcumsumexp_rev(logterm)                 # log sum_{k >= m}
    jv = np.arange(0, J + 1)
    d = np.abs(jv - i)
    t1 = np.exp(0.5 * (jv - i) * logrho + logI[d] - delta * t)
    t2 = np.exp(0.5 * (jv - i - 1) * logrho + logI[jv + i + 1] - delta * t)
    t3 = (1.0 - rho) * np.exp(jv * logrho + logT[jv + i + 2])
    full = t1 + t2 + t3
    full = np.maximum(full, 0.0)
    errmean = J * abs(1.0 - float(np.sum(full))) + lam * t * bound
    return full, max(bound, abs(1.0 - float(np.sum(full)))), errmean


def _finish(fname, fulls, nt, nmax, tol):
    Jall = max(f.size for f in fulls) - 1
    F = np.zeros((nt, Jall + 1))
    for r, f in enumerate(fulls):
        F[r, :f.size] = f
    jv = np.arange(Jall + 1, dtype=float)
    EN = F @ jv
    tails = np.cumsum(F[:, ::-1], axis=1)[:, ::-1]     # tails[:, m] = sum_{j >= m}
    if nmax is None:
        over = np.max(tails, axis=0) > tol
        idx = np.nonzero(over)[0]
        nmax = int(idx[-1]) if idx.size else 0
    else:
        nmax = _check_int(fname, 'nmax', nmax, 0)
    if nmax > Jall:
        P = np.zeros((nt, nmax + 1))
        P[:, :Jall + 1] = F
        tail = np.zeros(nt)
    else:
        P = F[:, :nmax + 1].copy()
        tail = tails[:, nmax + 1] if nmax + 1 <= Jall else np.zeros(nt)
    return P, EN, nmax, tail


def qsys_mm1_transient(lambda_val, mu, n0, t, nmax=None, tol=1e-14, method='auto'):
    """Transient queue-length distribution of the M/M/1 queue.

    P[r, j] = P(N(t_r) = j | N(0) = n0) for j = 0..nmax, together with the
    mean number in system E[N(t_r)] and the probability of an empty system
    P(N(t_r) = 0), for any load rho = lambda/mu (rho < 1, = 1 or > 1).

    METHODS.
      'uniformization' (Rubino 2020, eqs. (4.1)-(4.6)): Jensen's
          uniformization at rate lambda+mu with the closed form of the n-step
          probabilities of the uniformized chain,
              (U^n)[i, j] = p^u q^v [C(n, v) - C(n, v-i-1)] + rho^j C_{n, i+j+1},
              C_{n, m} = sum_{k=0}^{floor((n-m)/2)} (n+1-2k)/(n+1) C(n+1, k) p^k q^(n-k),
          p = lambda/(lambda+mu), q = 1-p, u = (n+j-i)/2, v = (n-j+i)/2. All
          terms are positive and are summed in the log domain, so there is no
          cancellation and no overflow. The Poisson series is truncated to a
          window [nL, nR] whose left-out mass is bounded rigorously (trimmed
          mass plus a Chernoff bound): every probability has absolute
          truncation error <= res['errBound'] (<= tol), the mean
          <= res['errBoundMean'] (Rubino 2020 Sec. 2.2 and 4.1). Cost
          O(sqrt(x) * x) for x = (lambda+mu) t.
      'bessel' (classical form, Rubino 2020 eq. (3.3) generalized to
          N(0) = n0): exponentially scaled modified Bessel functions I_k with a
          log-domain reverse tail sum. Cost O(x). res['errBound'] is the
          Chernoff bound on P(N(t) > J) for the state truncation J plus the
          computed mass defect, an a-posteriori estimate.
      'auto' (default): 'uniformization' when (lambda+mu) t <= 1000, else
          'bessel', decided per time point.

    ACCURACY. In 'uniformization' every term is a product of two Poisson
    pmfs evaluated with Loader's saddle-point formula, so the relative
    rounding error of a probability stays near 1e-14 independently of
    (lambda+mu) t; against a 40-digit mpmath uniformization the measured
    absolute deviation is <= 1e-15 up to (lambda+mu) t = 2200, and the
    relative one <= 1e-13 on every probability above 1e-12. 'bessel' agrees
    with 'uniformization' to <= 4e-15 up to (lambda+mu) t = 20000.

    Args:
        lambda_val: arrival rate (> 0).
        mu: service rate (> 0).
        n0: initial number in system (integer >= 0).
        t: vector of times (>= 0).
        nmax: largest state reported. Default: the smallest index beyond
            which the mass is <= tol at every requested time.
        tol: truncation tolerance on the Poisson series (default 1e-14).
        method: 'auto', 'uniformization' or 'bessel'.

    Returns:
        (P, EN, P0, res): P the (len(t), nmax+1) array of p_j(t), EN the
        (len(t),) means E[N(t)] over ALL states (not only 0..nmax), P0 the
        (len(t),) empty probabilities, and res a dict with keys rho, nmax,
        tol, method (list, one per time), errBound, errBoundMean, tailMass
        (computed mass beyond nmax), window ((nL, nR) per time, None for
        bessel).
    """
    fname = 'qsys_mm1_transient'
    lam, mu = _check_rates(fname, lambda_val, mu)
    i = _check_int(fname, 'n0', n0, 0)
    t = _check_times(fname, t)
    tol = _check_tol(fname, tol)
    method = method.lower() if isinstance(method, str) else method   # MATLAB lower()
    if method not in ('auto', 'uniformization', 'bessel'):
        _arg_error(fname, "method must be 'auto', 'uniformization' or 'bessel'")
    nt = t.size
    fulls, eb, ebm, meths, wins = [], np.zeros(nt), np.zeros(nt), [], []
    for r in range(nt):
        if t[r] == 0.0:
            f = np.zeros(i + 1)
            f[i] = 1.0
            fulls.append(f)
            meths.append('exact')
            wins.append((0, 0))
            continue
        x = (lam + mu) * t[r]
        m = method
        if m == 'auto':
            m = 'uniformization' if x <= 1000.0 else 'bessel'
        if m == 'uniformization':
            f, eb[r], ebm[r], win = _mm1_uniformization(lam, mu, i, t[r], tol)
            wins.append(win)
        else:
            f, eb[r], ebm[r] = _mm1_bessel(lam, mu, i, t[r], tol)
            wins.append(None)
        fulls.append(f)
        meths.append(m)
    P, EN, nmax, tail = _finish(fname, fulls, nt, nmax, tol)
    res = {'rho': lam / mu, 'nmax': nmax, 'tol': tol, 'method': meths,
           'errBound': eb, 'errBoundMean': ebm, 'tailMass': tail, 'window': wins}
    return P, EN, P[:, 0].copy(), res


def _mm1k_stationary(rho, K):
    j = np.arange(K + 1, dtype=float)
    if rho == 1.0:
        return np.full(K + 1, 1.0 / (K + 1))
    lr = math.log(rho)
    a = j * lr
    a -= np.max(a)
    e = np.exp(a)
    return e / np.sum(e)


def qsys_mm1k_transient(lambda_val, mu, K, n0, t, tol=1e-14, method='auto'):
    """Transient queue-length distribution of the M/M/1/K queue.

    P[r, j] = P(N(t_r) = j | N(0) = n0), j = 0..K (K counts the job in
    service), for any load rho = lambda/mu, with the mean E[N(t_r)] and the
    probability of an empty system. P[:, K] is the time-t blocking
    probability seen by a Poisson arrival.

    METHODS.
      'spectral' (Takacs, as given in Rubino 2020 eqs. (3.5)-(3.6), here
          for any N(0) = i):
              P_ij(t) = pi_j + 2/(K+1) rho^{(j-i)/2} sum_{h=1}^{K}
                        e^{g_h t} w_h(i) w_h(j) / (1 + rho - 2 sqrt(rho) cos th_h),
              th_h = h pi/(K+1), g_h = -(lambda+mu) + 2 sqrt(lambda mu) cos th_h,
              w_h(j) = sqrt(rho) sin((j+1) th_h) - sin(j th_h),
          the eigen-expansion of the symmetrized generator, valid for rho = 1
          as well. The rho^{(j-i)/2} prefactors make it ill-conditioned when
          rho^{K/2} is large or small; res['kappa'] is the conditioning bound
          and the absolute error is about kappa * eps.
      'uniformization' (Rubino 2020 Sec. 2.2, Rubino-Krinik 2021 Sec. 2):
          Jensen's method on the (K+1)-state chain with rate lambda+mu and a
          rigorously bounded Poisson window: absolute error <= res['errBound']
          on every probability, cost O(K (lambda+mu) t).
      'auto' (default): 'spectral' when kappa * eps <= tol, else
          'uniformization'.

    Args:
        lambda_val, mu: arrival and service rates (> 0).
        K: capacity (integer >= 1).
        n0: initial number in system (0 <= n0 <= K).
        t: vector of times (>= 0).
        tol: Poisson truncation tolerance (default 1e-14).
        method: 'auto', 'spectral' or 'uniformization'.

    Returns:
        (P, EN, P0, res): P (len(t), K+1), EN (len(t),), P0 (len(t),), res a
        dict with rho, method, kappa, errBound (per time), pi (stationary law,
        the t -> inf limit, equal to the law behind qsys_mm1k_loss).
    """
    fname = 'qsys_mm1k_transient'
    lam, mu = _check_rates(fname, lambda_val, mu)
    K = _check_int(fname, 'K', K, 1)
    i = _check_int(fname, 'n0', n0, 0)
    if i > K:
        _arg_error(fname, 'n0 must not exceed K')
    t = _check_times(fname, t)
    tol = _check_tol(fname, tol)
    method = method.lower() if isinstance(method, str) else method   # MATLAB lower()
    if method not in ('auto', 'spectral', 'uniformization'):
        _arg_error(fname, "method must be 'auto', 'spectral' or 'uniformization'")
    rho = lam / mu
    sr = math.sqrt(rho)
    nt = t.size
    pi = _mm1k_stationary(rho, K)
    h = np.arange(1, K + 1, dtype=float)
    th = h * math.pi / (K + 1)
    den = 1.0 + rho - 2.0 * sr * np.cos(th)
    jv = np.arange(K + 1, dtype=float)
    A = float(np.max(np.exp(0.5 * (jv - i) * math.log(rho))))
    kappa = A * float(np.sum(2.0 * (1.0 + sr) ** 2 / ((K + 1) * den))) + 1.0
    if method == 'auto':
        method = 'spectral' if kappa * _EPS <= tol else 'uniformization'
    P = np.zeros((nt, K + 1))
    eb = np.zeros(nt)
    if method == 'spectral':
        g = -(lam + mu) + 2.0 * math.sqrt(lam * mu) * np.cos(th)
        W = sr * np.sin(np.outer(jv + 1.0, th)) - np.sin(np.outer(jv, th))   # (K+1, K)
        pref = np.exp(0.5 * (jv - i) * math.log(rho))
        coef = W[i, :] / den                                               # (K,)
        for r in range(nt):
            s = W @ (np.exp(g * t[r]) * coef)
            P[r, :] = pi + 2.0 / (K + 1) * pref * s
            eb[r] = kappa * _EPS
    else:
        Lam = lam + mu
        p = lam / Lam
        q = mu / Lam
        wins = [_poisson_window(Lam * tr, tol) for tr in t]
        nRmax = max(wv[1] for wv in wins)
        v = np.zeros(K + 1)
        v[i] = 1.0
        for n in range(nRmax + 1):
            for r in range(nt):
                nL, nR, w = wins[r][0], wins[r][1], wins[r][2]
                if nL <= n <= nR:
                    P[r, :] += w[n - nL] * v
            if n < nRmax:
                vn = np.empty(K + 1)
                vn[0] = q * v[0] + q * v[1]
                vn[1:K] = p * v[0:K - 1] + q * v[2:K + 1]
                vn[K] = p * v[K - 1] + p * v[K]
                v = vn
        for r in range(nt):
            eb[r] = wins[r][3]
    EN = P @ jv
    res = {'rho': rho, 'method': method, 'kappa': kappa, 'errBound': eb, 'pi': pi,
           'tol': tol}
    return P, EN, P[:, 0].copy(), res

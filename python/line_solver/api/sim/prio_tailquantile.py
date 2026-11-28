"""
Tail quantile of the sojourn time in a non-preemptive priority M/M/1 queue.

Native Python twin of matlab/src/api/sim/sim_prio_tailquantile.m, implementing
Algorithm 1 of J. Guang, G. Hong, X. Chen, X. Peng, L. Chen, B. Bai, G. Zhang,
"Tail quantile estimation for non-preemptive priority queues", Proc. Winter
Simulation Conference 2022, 85-96: regenerative simulation with a switching
importance-sampling change of measure tuned by the adaptive cross-entropy
method, and a batching confidence interval justified by the paper's CLT, with
the Student-t quantile on r - 1 degrees of freedom (Section 4 prints the normal
1.96, the r -> infinity limit, which covers only 92% at the default r = 10).

The random numbers come from one MRG32k3a stream in L'Ecuyer's double-precision
form, seeded and consumed exactly as in the MATLAB, JAR and C++ versions, so the
four return the same estimates for the same seed (up to last-ulp differences of
the platform's log()).
"""

from math import ceil, floor, log, exp, sqrt
from typing import Any, Dict, List, Optional, Sequence

from .dist import norminv, tinv
from ..io.logging import line_warning

__all__ = ['sim_prio_tailquantile']

_M1 = 4294967087.0
_M2 = 4294944443.0
_NORM = 2.328306549295727688e-10


class _Mrg32k3a:
    """L'Ecuyer's MRG32k3a in double precision (SSJ's nextValue)."""

    __slots__ = ('s',)

    def __init__(self, seed: int):
        a = (1, 65539, 69069, 1, 65539, 69069)
        b = (12345, 54321, 98765, 13579, 24680, 11111)
        s = []
        for i in range(6):
            m = 4294967087 if i < 3 else 4294944443
            s.append(float(1 + (seed * a[i] + b[i]) % (m - 1)))
        self.s = s

    def next(self) -> float:
        s = self.s
        p1 = 1403580.0 * s[1] - 810728.0 * s[0]
        p1 -= floor(p1 / _M1) * _M1
        if p1 < 0.0:
            p1 += _M1
        s[0] = s[1]
        s[1] = s[2]
        s[2] = p1
        p2 = 527612.0 * s[5] - 1370589.0 * s[3]
        p2 -= floor(p2 / _M2) * _M2
        if p2 < 0.0:
            p2 += _M2
        s[3] = s[4]
        s[4] = s[5]
        s[5] = p2
        if p1 > p2:
            return (p1 - p2) * _NORM
        return (p1 - p2 + _M1) * _NORM


def _cycle(lam, mu, lam_is, mu_is, k, gsw, use_is, rng):
    """One regenerative cycle; k is 0-based. See prio_cycle in the MATLAB twin."""
    K = len(lam)
    R: List[float] = []
    logL: List[float] = []
    n_arr = [0] * K
    nA = [0] * K
    nS = [0] * K
    sS = [0.0] * K
    T = 0.0
    is_on = use_is
    logJ = 0.0
    c = sum(lam_is[l] - lam[l] for l in range(K))
    log_frozen = 0.0
    nxt = rng.next
    na = [0.0] * K
    for l in range(K):
        rate = lam_is[l] if is_on else lam[l]
        na[l] = -log(nxt()) / rate
    queues = [[] for _ in range(K)]
    heads = [0] * K
    busy = False
    dep = float('inf')
    svc_cls = -1
    svc_arr = 0.0
    svc_logL = 0.0
    work = 0.0
    nqk = 0
    while True:
        tmin = na[0]
        l = 0
        for j in range(1, K):
            if na[j] < tmin:
                tmin = na[j]
                l = j
        if busy and dep <= tmin:
            t = dep
            if svc_cls == k:
                R.append(t - svc_arr)
                logL.append(svc_logL)
            j = -1
            for jj in range(K):
                if heads[jj] < len(queues[jj]):
                    j = jj
                    break
            if j < 0:
                if is_on:
                    T = t
                return R, logL, n_arr, T, nA, nS, sS
            arr, S = queues[j][heads[j]]
            heads[j] += 1
            if j <= k:
                work -= S
                nqk -= 1
                if nqk == 0:
                    work = 0.0
            if j > k:
                rate = mu_is[j] if is_on else mu[j]
                S = -log(nxt()) / rate
                if is_on:
                    nS[j] += 1
                    sS[j] += S
                    logJ += log(mu[j] / mu_is[j]) - (mu[j] - mu_is[j]) * S
            dep = t + S
            svc_cls = j
            svc_arr = arr
            if j == k:
                svc_logL = (logJ + c * t) if is_on else log_frozen
        else:
            t = tmin
            n_arr[l] += 1
            if is_on:
                nA[l] += 1
                logJ += log(lam[l] / lam_is[l])
            S = 0.0
            if l <= k:
                rate = mu_is[l] if is_on else mu[l]
                S = -log(nxt()) / rate
                if is_on:
                    nS[l] += 1
                    sS[l] += S
                    logJ += log(mu[l] / mu_is[l]) - (mu[l] - mu_is[l]) * S
            switched = False
            if l == k and is_on:
                Rp = (dep - t + work + S) if busy else (work + S)
                if Rp > gsw:
                    is_on = False
                    switched = True
                    T = t
                    log_frozen = logJ + c * t
                    for j in range(K):
                        na[j] = t - log(nxt()) / lam[j]
            if not switched:
                rate = lam_is[l] if is_on else lam[l]
                na[l] = t - log(nxt()) / rate
            if not busy:
                if l > k:
                    rate = mu_is[l] if is_on else mu[l]
                    S = -log(nxt()) / rate
                    if is_on:
                        nS[l] += 1
                        sS[l] += S
                        logJ += log(mu[l] / mu_is[l]) - (mu[l] - mu_is[l]) * S
                busy = True
                dep = t + S
                svc_cls = l
                svc_arr = t
                if l == k:
                    svc_logL = (logJ + c * t) if is_on else log_frozen
            else:
                queues[l].append((t, S))
                if l <= k:
                    work += S
                    nqk += 1


def _var(x: Sequence[float]) -> float:
    n = len(x)
    if n < 2:
        return 0.0
    mx = sum(x) / n
    return sum((v - mx) ** 2 for v in x) / (n - 1)


def _quantile(R, L, p, m1, m2, sum_alpha):
    """Eq. (8) of the paper; returns the estimate and the tail weight above it."""
    order = sorted(range(len(R)), key=lambda i: R[i])  # Python's sort is stable
    Rs = [R[i] for i in order]
    Ls = [L[i] for i in order]
    n = len(Rs)
    thr = (1.0 - p) * m1 / m2 * sum_alpha
    suf = 0.0
    np_ = n + 1
    for i in range(n, 0, -1):
        suf += Ls[i - 1]
        if suf <= thr:
            np_ = i
        else:
            break
    if np_ > n:
        np_ = n
    q = Rs[np_ - 1]
    tail = 0.0
    for i in range(n, 0, -1):
        if Rs[i - 1] > q:
            tail += Ls[i - 1]
        else:
            break
    return q, tail


def _ce_update(w, T, nA, nS, sS, lam_old, mu_old):
    """Closed-form CE solution, eqs. (5)-(6)."""
    K = len(lam_old)
    lam_new = list(lam_old)
    mu_new = list(mu_old)
    wT = 0.0
    for i in range(len(w)):
        wT += w[i] * T[i]
    for l in range(K):
        na = 0.0
        ns = 0.0
        ws = 0.0
        for i in range(len(w)):
            na += w[i] * nA[i][l]
            ns += w[i] * nS[i][l]
            ws += w[i] * sS[i][l]
        if na > 0 and wT > 0:
            lam_new[l] = na / wT
        if ns > 0 and ws > 0:
            mu_new[l] = ns / ws
    return lam_new, mu_new


def sim_prio_tailquantile(lambda_, mu, p: float, cycles: int = 10000,
                          m1: Optional[int] = None, m2: Optional[int] = None,
                          ceSamples: int = 10000, rho: float = 0.1, maxIter: int = 50,
                          gammaMax=None, importance: str = 'ce', isRates=None,
                          classes: Optional[Sequence[int]] = None, batches: int = 10,
                          confidence: float = 0.95, seed: int = 23000) -> List[Dict[str, Any]]:
    """
    Tail quantile of the steady-state sojourn time per class in a non-preemptive
    priority M/M/1 queue (class 1 highest), with a batching confidence interval.

    Args:
        lambda_: arrival rates, one per class
        mu: service rates, one per class
        p: quantile level in (0,1), typically close to 1
        cycles: m1 = m2, the number of regenerative cycles
        m1, m2: importance-sampled and plain cycles separately (override cycles)
        ceSamples: N, cycles per cross-entropy iteration
        rho: CE elite fraction
        maxIter: CE iteration cap
        gammaMax: known upper bound of Q_k(p), scalar or one per target class;
            None uses the Remark 1 stopping test, keeps the CE cycles under the
            importance rates while those are stable (sum lambda~/mu~ < 0.95), and
            switches back at the eq. (8) pilot quantile of the last CE batch
        importance: 'ce' or 'none' (plain regenerative estimator)
        isRates: [lambda~..., mu~...] (2K values, or one row per target class)
            to skip CE; requires gammaMax
        classes: 1-based target classes (default all)
        batches: r, batches for the interval
        confidence: interval level
        seed: integer in [0, 2^31)

    Returns:
        One dict per target class with keys ``class`` (1-based), ``p``,
        ``quantile``, ``ciLower``, ``ciUpper``, ``halfWidth``, ``tailProb``,
        ``batchQuantiles``, ``lambdaIS``, ``muIS``, ``gammaMax``,
        ``ceIterations``, ``ceLevels``, ``numSamples``, ``meanAlpha``, ``m1``,
        ``m2``, ``importance``.

    References:
        MATLAB: matlab/src/api/sim/sim_prio_tailquantile.m
    """
    lam = [float(x) for x in (lambda_ if hasattr(lambda_, '__len__') else [lambda_])]
    mu = [float(x) for x in (mu if hasattr(mu, '__len__') else [mu])]
    K = len(lam)
    if K < 1 or len(mu) != K:
        raise ValueError('lambda and mu must be nonempty vectors of equal length.')
    if any(not (x > 0 and x < float('inf')) for x in lam + mu):
        raise ValueError('The arrival and service rates must be positive and finite.')
    util = sum(lam[i] / mu[i] for i in range(K))
    if util >= 1:
        raise ValueError('The queue must be stable, utilization %g >= 1.' % util)
    if not (0 < p < 1):
        raise ValueError('p must be a scalar in (0,1).')
    m1 = cycles if m1 is None else m1
    m2 = cycles if m2 is None else m2
    N = ceSamples
    r = batches

    def is_int(x):
        return isinstance(x, (int, float)) and x == x and abs(x) != float('inf') and x == int(x)

    if not is_int(r) or r < 2:
        raise ValueError('batches must be an integer >= 2.')
    if not is_int(m1) or not is_int(m2) or m1 < r or m2 < r:
        raise ValueError('m1 and m2 must be integers no smaller than the number of batches.')
    if not is_int(N) or N < 1:
        raise ValueError('ceSamples must be a positive integer.')
    if not (0 < rho < 1):
        raise ValueError('rho must lie in (0,1).')
    if not is_int(maxIter) or maxIter < 1:
        raise ValueError('maxIter must be a positive integer.')
    if not (0 < confidence < 1):
        raise ValueError('confidence must lie in (0,1).')
    if not is_int(seed) or seed < 0 or seed >= 2 ** 31:
        raise ValueError('seed must be an integer in [0, 2^31).')
    m1, m2, N, r, maxIter, seed = int(m1), int(m2), int(N), int(r), int(maxIter), int(seed)
    if classes is None:
        classes = list(range(1, K + 1))
    else:
        classes = list(classes) if hasattr(classes, '__len__') else [classes]
    if not classes or any((not is_int(c)) or c < 1 or c > K for c in classes):
        raise ValueError('classes must be indices in 1..K.')
    classes = [int(c) for c in classes]
    nc = len(classes)
    importance = str(importance).lower()
    if importance not in ('ce', 'none'):
        raise ValueError("importance must be 'ce' or 'none'.")
    gmax = None
    if gammaMax is not None:
        gmax = [float(x) for x in (gammaMax if hasattr(gammaMax, '__len__') else [gammaMax])]
        if len(gmax) == 1:
            gmax = gmax * nc
        if len(gmax) != nc or any(not (g > 0) for g in gmax):
            raise ValueError('gammaMax must be positive, a scalar or one value per target class.')
    isr = None
    if isRates is not None:
        rows = [list(map(float, row)) for row in isRates] if hasattr(isRates[0], '__len__') \
            else [list(map(float, isRates))]
        if any(len(row) != 2 * K for row in rows) or len(rows) not in (1, nc):
            raise ValueError('isRates must be 1 x 2K or one row of 2K rates per target class.')
        if any(not (v > 0 and v < float('inf')) for row in rows for v in row):
            raise ValueError('isRates must be positive and finite.')
        if gmax is None:
            raise ValueError('isRates needs gammaMax, the level at which the measure switches back.')
        isr = rows * nc if len(rows) == 1 else rows
        importance = 'given'
    z = norminv((1 + confidence) / 2)  # Remark 1 test (large-sample CLT)
    tcrit = tinv((1 + confidence) / 2, r - 1)  # batching interval, t_{r-1}

    rng = _Mrg32k3a(seed)
    alpha_all = []
    for _ in range(m2):
        out = _cycle(lam, mu, lam, mu, 0, float('inf'), False, rng)
        alpha_all.append(out[2])

    results = []
    for ci, kk in enumerate(classes):
        k = kk - 1
        alpha = [row[k] for row in alpha_all]
        sum_alpha = float(sum(alpha))
        abar = sum_alpha / m2
        if abar <= 0:
            raise ValueError('No class-%d job was seen in %d cycles; increase m2.' % (kk, m2))
        ce_levels: List[float] = []
        ce_iter = 0
        if importance == 'none':
            lam_is, mu_is, gsw, use_is = list(lam), list(mu), float('inf'), False
        elif importance == 'given':
            lam_is, mu_is, gsw, use_is = isr[ci][:K], isr[ci][K:], gmax[ci], True
        else:
            lam_is, mu_is, use_is = list(lam), list(mu), True
            g_prev = float('inf')
            reached = False
            g_target = gmax[ci] if gmax is not None else None
            for it in range(1, maxIter + 1):
                # CE-stage switching level: with a known target switch there; otherwise
                # keep the whole cycle under the importance rates while they are stable,
                # so the CE statistics see the full excursion, else use the last level.
                if g_target is not None:
                    gsw_ce = g_target
                else:
                    load_is = 0.0
                    for l in range(K):
                        load_is += lam_is[l] / mu_is[l]
                    gsw_ce = float('inf') if load_is < 0.95 else g_prev
                maxR = [0.0] * N
                T = [0.0] * N
                nA = [None] * N
                nS = [None] * N
                sS = [None] * N
                jobsR = [None] * N
                jobsL = [None] * N
                for i in range(N):
                    R, logL, _, Ti, nAi, nSi, sSi = _cycle(lam, mu, lam_is, mu_is, k, gsw_ce, True, rng)
                    jobsR[i] = R
                    jobsL[i] = [exp(v) for v in logL]
                    if R:
                        maxR[i] = max(R)
                    T[i] = Ti
                    nA[i] = nAi
                    nS[i] = nSi
                    sS[i] = sSi
                srt = sorted(maxR)
                g = srt[int(ceil((1 - rho) * N)) - 1]
                if g_target is not None:
                    g = min(g, g_target)
                w = [0.0] * N
                for i in range(N):
                    acc = 0.0
                    for Rv, Lv in zip(jobsR[i], jobsL[i]):
                        if Rv > g:
                            acc += Lv
                    w[i] = acc
                lam_is, mu_is = _ce_update(w, T, nA, nS, sS, lam_is, mu_is)
                ce_iter = it
                ce_levels.append(g)
                if g_target is not None:
                    stop = g >= g_target
                else:
                    Ghat = (sum(w) / N) / abar
                    se = sqrt(_var(w) / N + Ghat ** 2 * _var(alpha) / m2) / abar
                    stop = Ghat + z * se < 1 - p
                g_prev = g
                if stop:
                    reached = True
                    break
            if not reached:
                line_warning('sim_prio_tailquantile',
                             'class %d: the CE level did not pass Q(p) in %d iterations (last level %g); '
                             'the estimate stays unbiased but may be inefficient.' % (kk, maxIter, g_prev))
            gsw = g_prev
            if g_target is None and reached:
                # Pilot switching level: the eq. (8) quantile of the last CE batch.
                Rp = [v for r in jobsR for v in r]
                Lp = [v for r in jobsL for v in r]
                if Rp:
                    gsw = _quantile(Rp, Lp, p, N, m2, sum_alpha)[0]

        Rall: List[float] = []
        Lall: List[float] = []
        cyc = [0]
        for _ in range(m1):
            R, logL, *_rest = _cycle(lam, mu, lam_is, mu_is, k, gsw, use_is, rng)
            Rall.extend(R)
            Lall.extend(exp(v) for v in logL)
            cyc.append(len(Rall))
        if not Rall:
            raise ValueError('No class-%d job was seen in %d importance-sampled cycles; increase m1.' % (kk, m1))
        q, tail_num = _quantile(Rall, Lall, p, m1, m2, sum_alpha)
        qb = []
        for b in range(r):
            i1, i2 = (b * m1) // r, ((b + 1) * m1) // r
            j1, j2 = (b * m2) // r, ((b + 1) * m2) // r
            a, e = cyc[i1], cyc[i2]
            if e <= a:
                raise ValueError('Batch %d holds no class-%d job; increase m1 or reduce batches.' % (b + 1, kk))
            qb.append(_quantile(Rall[a:e], Lall[a:e], p, i2 - i1, j2 - j1, float(sum(alpha[j1:j2])))[0])
        sig = sqrt(sum((v - q) ** 2 for v in qb) / (r - 1))
        hw = tcrit * sig / sqrt(r)
        results.append({
            'class': kk,
            'p': p,
            'quantile': q,
            'ciLower': q - hw,
            'ciUpper': q + hw,
            'halfWidth': hw,
            'tailProb': (tail_num / m1) / abar,
            'batchQuantiles': qb,
            'lambdaIS': list(lam_is),
            'muIS': list(mu_is),
            'gammaMax': gsw,
            'ceIterations': ce_iter,
            'ceLevels': ce_levels,
            'numSamples': len(Rall),
            'meanAlpha': abar,
            'm1': m1,
            'm2': m2,
            'importance': importance,
        })
    return results

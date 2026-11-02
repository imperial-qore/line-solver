"""
Coupling From The Past (CFTP) exact/approximate stationary sampler for closed networks.

Reference: S. Kijima and T. Matsui, "Approximate/Perfect Samplers for Closed Jackson
Networks", Proc. Winter Simulation Conference, 2005.
"""

import numpy as np
from typing import Tuple


def pfqn_cftp(L: np.ndarray, N: int, S: np.ndarray = None,
              nsamples: int = 1, method: str = 'cftp') -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact (perfect) stationary state sampling for closed single-class multiserver
    product-form networks via monotone Coupling From The Past.

    Args:
        L: Service demands (stations,), L[i] = theta_i / mu_i
        N: Total closed population (scalar)
        S: Number of servers per station (default 1; use np.inf for infinite server).
           If None, defaults to ones.
        nsamples: Number of independent samples to draw (default 1)
        method: 'cftp' for exact/perfect sampling (default) or 'approx' for
                rapidly-mixing approximate sampler M_A

    Returns:
        Q: Empirical mean queue length per station (1 x stations)

        X: Sampled states, one per row (nsamples x stations), each row sums to N

        T: Per-sample coalescence horizon ('cftp') or mixing steps used
           ('approx'), as (nsamples,)

    Raises:
        ValueError: If less than 2 stations or non-positive demands
    """
    L = np.asarray(L, dtype=float).flatten()
    M = len(L)

    if S is None:
        S = np.ones(M)
    else:
        S = np.asarray(S, dtype=float).flatten()

    K = int(round(N))

    if M < 2:
        raise ValueError("pfqn_cftp: at least two stations required")
    if np.any(L <= 0):
        raise ValueError("pfqn_cftp: all demands L must be strictly positive")

    logfac = _precompute_logfac(L, S, K, M)
    logL = np.log(L)

    # every draw advances in lockstep, vectorized across samples; each keeps its own
    # randomness, so the per-sample law is that of the scalar sampler
    tables = _SplitTables(logL, logfac)
    if method.lower() == 'cftp':
        X, T = _draw_cftp_batch(tables, K, M, nsamples)
    elif method.lower() == 'approx':
        X, T = _draw_approx_batch(tables, K, M, nsamples)
    else:
        raise ValueError(f"pfqn_cftp: unknown method '{method}'")

    Q = np.mean(X, axis=0)
    return Q, X, T


class _SplitTables:
    """Lazily cached inverse-CDF tables of the pairwise split g^k_{ij}."""

    def __init__(self, logL, logfac):
        self.logL = logL
        self.logfac = logfac
        self.cache = {}

    def cdf(self, i, j, k):
        key = (i, j, k)
        c = self.cache.get(key)
        if c is None:
            s = np.arange(k + 1)
            lw = (s * self.logL[i] - self.logfac[i, s]) + ((k - s) * self.logL[j] - self.logfac[j, k - s])
            w = np.exp(lw - np.max(lw))
            c = np.cumsum(w)
            c = c / c[-1]
            self.cache[key] = c
        return c

    def split(self, i, j, k, lam):
        """Inverse-CDF split, smallest l with lam <= g^k_{ij}(l), over equal-length arrays."""
        out = np.empty(len(k), dtype=int)
        M = self.logL.size
        K1 = self.logfac.shape[1]
        codes = (np.asarray(i) * M + np.asarray(j)) * K1 + np.asarray(k)
        uniq, inv = np.unique(codes, return_inverse=True)
        for g, code in enumerate(uniq):
            sel = inv == g
            kk = int(code % K1)
            ii, jj = divmod(int(code // K1), M)
            out[sel] = np.minimum(np.searchsorted(self.cdf(ii, jj, kk), lam[sel]), kk)
        return out


def _monotone_update_batch(x, u, tables, M):
    """One uniform per row encodes the adjacent pair and its split: x is (n, M), u is (n,)."""
    lam = 1 + u * (M - 1)
    jj = np.minimum(np.floor(lam).astype(int), M - 1)
    Lambda = lam - jj
    p = jj - 1
    rows = np.arange(x.shape[0])
    k = x[rows, p] + x[rows, p + 1]
    l = tables.split(p, p + 1, k, Lambda)
    x[rows, p] = l
    x[rows, p + 1] = k - l
    return x


def _draw_cftp_batch(tables, K, M, nsamples):
    """nsamples exact draws by monotone CFTP, doubling the horizon together."""
    X = np.zeros((nsamples, M), dtype=int)
    T = np.zeros(nsamples, dtype=int)
    active = np.arange(nsamples)
    u = np.zeros((nsamples, 0))
    Tback = 1
    while active.size:
        old = u.shape[1]
        # prepend randomness for the newly exposed older steps, per active draw
        u = np.concatenate([np.random.rand(active.size, Tback - old), u], axis=1)
        xU = np.zeros((active.size, M), dtype=int)
        xU[:, 0] = K
        xL = np.zeros((active.size, M), dtype=int)
        xL[:, -1] = K
        for t in range(Tback):
            xU = _monotone_update_batch(xU, u[:, t], tables, M)
            xL = _monotone_update_batch(xL, u[:, t], tables, M)
        done = np.all(xU == xL, axis=1)
        X[active[done]] = xU[done]
        T[active[done]] = Tback
        active = active[~done]
        u = u[~done]
        Tback *= 2
    return X, T


def _draw_approx_batch(tables, K, M, nsamples, eps=1e-2):
    """nsamples draws of the rapidly-mixing approximate sampler M_A."""
    steps = int(np.ceil(M * (M - 1) / 2 * np.log(K / eps)))
    x = np.zeros((nsamples, M), dtype=int)
    x[:, 0] = K
    rows = np.arange(nsamples)
    for _ in range(steps):
        # a uniformly random unordered pair, ordered uniformly: i != j
        i = np.random.randint(0, M, nsamples)
        j = (i + np.random.randint(1, M, nsamples)) % M
        k = x[rows, i] + x[rows, j]
        l = tables.split(i, j, k, np.random.rand(nsamples))
        x[rows, i] = l
        x[rows, j] = k - l
    return x, np.full(nsamples, steps, dtype=int)


def _precompute_logfac(L: np.ndarray, S: np.ndarray, K: int, M: int) -> np.ndarray:
    """
    Precompute cumulative log service factors.
    logfac[i, m+1] = sum_{t=1}^m log(min(t, S[i])), m = 0..K
    So log alpha_i(m) = m*log(L[i]) - logfac[i, m+1]
    """
    logfac = np.zeros((M, K + 1))
    for i in range(M):
        acc = 0.0
        for m in range(1, K + 1):
            acc += np.log(min(m, S[i]))
            logfac[i, m] = acc
    return logfac

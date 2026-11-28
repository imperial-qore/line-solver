"""debeMVA: MVA-based approximation of closed networks with finite (BAS) buffers.

Port of MATLAB ``pfqn_debemva.m``; see it for the full description.
"""

from typing import NamedTuple

import numpy as np

from ..io.errors import LineInputError, LineUnsupportedError

__all__ = ['pfqn_debemva', 'PfqnDebemvaResult']


class PfqnDebemvaResult(NamedTuple):
    X: np.ndarray
    Q: np.ndarray
    U: np.ndarray
    R: np.ndarray
    BT: np.ndarray
    z: np.ndarray
    theta: int
    iter: int
    converged: bool


def pfqn_debemva(N, S, P, K, isdelay=None, tol: float = 0.0,
                 iter_max: int = 100000) -> PfqnDebemvaResult:
    """debeMVA (Algorithms 1-2) of V. de Nitto Persone and A. Di Lonardo,
    "Approximating finite resources: An approach based on MVA", Performance
    Evaluation 131:1-21, 2019.

    Closed single-class network of M stations. A queue is a single exponential
    server with total capacity ``K[i]``; a delay is an infinite server of any
    distribution, never full. Blocking is Blocking-After-Service with
    first-blocked-first-unblocked release.

    MVA on k = 1..N with residence time ``S*(z + n(k-1)) + BT`` at a queue and
    ``S + BT/k`` at a delay. The arrival job function z (start 1) and blocking
    time BT (start 0) persist across populations. Algorithm 2 first adjusts
    them around the slowest finite stations once k > K[j]+1; each pass then
    moves the share ``1-K[j]/k`` of z[j] upstream for every station with
    ``n[j] > K[j]+tol`` and charges the blocking time
    ``P[i,j]*S[j]**2/(S[i]+S[j])``, and restores any queue that fell below its
    value at k-1 by taking the difference from its upstream stations.
    Passes repeat until no capacity is exceeded. ``tol = 0`` is the paper's
    strict test. A capacity ``K[i] >= N`` is treated as ``inf``.

    Results follow the paper: a blocked job is counted at the SOURCE, whereas
    LINE's CTMC/JMT/LDES count it at the full destination.

    Args:
        N: population (positive integer).
        S: mean service time per visit at each station (M,).
        P: station routing matrix (M, M), row-stochastic and irreducible.
        K: station capacity (M,), ``inf`` for unbounded; ignored at delays.
        isdelay: True at infinite-server stations (M,), default all False.
        tol: slack on the capacity test (default 0).
        iter_max: maximum passes at one population (default 1e5).

    Returns:
        PfqnDebemvaResult with per-station throughput X, mean jobs Q (blocked
        jobs at the source), utilization U = X*S, residence time R (blocking
        included), blocking time BT and arrival job function z per station, the
        number ``theta`` of corrected capacity violations, the total number of
        passes ``iter`` and ``converged`` (False when a population exhausted
        ``iter_max`` passes).
    """
    S = np.asarray(S, dtype=float).ravel()
    K = np.asarray(K, dtype=float).ravel()
    P = np.asarray(P, dtype=float)
    M = S.size
    isdelay = np.zeros(M, dtype=bool) if isdelay is None else np.asarray(isdelay, dtype=bool).ravel()
    caller = 'pfqn_debemva'
    if (not np.isscalar(N) and np.size(N) != 1) or not np.isfinite(float(N)) \
            or float(N) <= 0 or float(N) != np.floor(float(N)):
        raise LineInputError('%s: debeMVA requires a positive integer population N.' % caller,
                             error_id='LINE:input:Argument')
    N = int(float(N))
    if P.shape != (M, M) or K.size != M or isdelay.size != M:
        raise LineInputError('%s: debeMVA requires S, K and isdelay of length M and an M x M '
                             'routing matrix P.' % caller, error_id='LINE:input:Argument')
    if np.any(S < 0) or not np.all(np.isfinite(S)):
        raise LineInputError('%s: debeMVA requires finite nonnegative service times.' % caller,
                             error_id='LINE:input:Argument')
    if np.any(K[~isdelay] < 1):
        raise LineInputError('%s: debeMVA requires every queue capacity K(i) to be at least 1.'
                             % caller, error_id='LINE:input:Argument')
    if np.any(P < 0) or np.any(np.abs(P.sum(axis=1) - 1) > 1e-8):
        raise LineInputError('%s: debeMVA requires a row-stochastic routing matrix P.' % caller,
                             error_id='LINE:input:Argument')
    reach = (P > 0) | np.eye(M, dtype=bool)
    for _ in range(int(np.ceil(np.log2(max(M, 2)))) + 1):
        reach = reach | ((reach.astype(float) @ reach.astype(float)) > 0)
    if not np.all(reach):
        raise LineInputError('%s: debeMVA requires a routing matrix that is irreducible on the '
                             'stations.' % caller, error_id='LINE:input:Argument')

    B = K.copy()
    B[isdelay | (B >= N)] = np.inf
    fin = np.isfinite(B)
    # minimum total capacity of a directed cycle of finite stations (Floyd-Warshall)
    W = np.full((M, M), np.inf)
    for i in range(M):
        for j in range(M):
            if i != j and P[i, j] > 0 and fin[j]:
                W[i, j] = B[j]
    for h in range(M):
        W = np.minimum(W, W[:, [h]] + W[[h], :])
    cyc = float(np.min(np.diag(W)))
    if N >= cyc:
        raise LineUnsupportedError('%s: debeMVA requires N below the total capacity %g of every cycle '
                                   'of finite stations, to rule out a deadlock of the blocking '
                                   'network; N = %d.' % (caller, cyc, N),
                                   error_id='LINE:unsupported:Structure')

    # visit ratios e = e*P, normalized at station 1; every output is invariant to the scale
    A = P.T - np.eye(M)
    A[0, :] = 0.0
    A[0, 0] = 1.0
    b = np.zeros(M)
    b[0] = 1.0
    e = np.linalg.solve(A, b)

    offd = (P > 0) & ~np.eye(M, dtype=bool)
    up = [np.where(offd[:, j])[0] for j in range(M)]
    dest = [np.where(P[i, :] > 0)[0] for i in range(M)]
    nd = (P > 0).sum(axis=1)
    slow = np.where(fin & (S == S[fin].max()))[0] if np.any(fin) else np.array([], dtype=int)

    def nu(i, j):
        return S[j] / (S[j] + S[i])

    z = np.ones(M)
    BT = np.zeros(M)
    n = np.zeros(M)
    first = np.zeros(M, dtype=bool)
    theta = 0
    it = 0
    converged = True
    X = np.zeros(M)
    t = S.copy()
    for k in range(1, N + 1):
        nprev = n.copy()
        beta = np.zeros(M)
        bind = B < k
        beta[bind] = 1.0 - B[bind] / k
        # Algorithm 2: initialization around the slowest finite stations
        for j in slow:
            if k > B[j] + 1 and not first[j]:
                first[j] = True
                for i in up[j]:
                    z[i] += P[i, j] * z[j] * beta[j]
                    BT[i] += P[i, j] * S[j] * nu(i, j)
                z[j] -= z[j] * beta[j]
        for j in slow:
            if k > B[j] + 1:
                for i in up[j]:
                    if nd[i] > 1:
                        for l in dest[i]:
                            if l != j:
                                z[l] += z[i] * beta[j] * P[i, l]
                        z[i] -= z[i] * beta[j]
        # Algorithm 1: passes until no capacity is exceeded
        passes = 0
        while True:
            passes += 1
            it += 1
            t = S * (z + nprev) + BT
            t[isdelay] = S[isdelay] + BT[isdelay] / k
            X = k * e / float(e @ t)
            n = t * X
            rep = False
            for j in range(M):
                if n[j] > B[j] + tol:
                    rep = True
                    theta += 1
                    for i in up[j]:
                        if isdelay[i] or n[i] < B[i]:
                            z[i] += P[i, j] * z[j] * beta[j]
                            BT[i] += P[i, j] * S[j] * nu(i, j)
                    z[j] -= z[j] * beta[j]
                elif n[j] < nprev[j]:
                    d = nprev[j] - n[j]
                    n[j] = nprev[j]
                    den = float(np.sum(P[up[j], j]))
                    if den > 0:
                        for i in up[j]:
                            n[i] -= P[i, j] * d / den
            if not rep:
                break
            if passes >= iter_max:
                converged = False
                break
    return PfqnDebemvaResult(X=X, Q=n, U=X * S, R=t, BT=BT, z=z, theta=theta, iter=it,
                             converged=converged)

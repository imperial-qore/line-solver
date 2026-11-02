"""MVABLO: approximate MVA for closed networks with Blocking-After-Service (BAS).

Port of MATLAB ``pfqn_mvablo.m``; see it for the full description.
"""

from typing import NamedTuple

import numpy as np

from ..io.errors import LineInputError, LineUnsupportedError

__all__ = ['pfqn_mvablo', 'PfqnMvabloResult']


class PfqnMvabloResult(NamedTuple):
    X: np.ndarray
    Q: np.ndarray
    U: np.ndarray
    R: np.ndarray
    BT: np.ndarray
    iter: int
    converged: bool


def pfqn_mvablo(N, S, P, K, isdelay=None, tol: float = 1e-4,
                iter_max: int = 1000) -> PfqnMvabloResult:
    """MVABLO of I. F. Akyildiz, IEEE TSE 14(4):418-428, 1988 (Sec. III-IV).

    Closed single-class network of M stations with exponential service. A queue
    is a single server with total capacity ``K[i]`` (waiting plus in service).
    Blocking is Blocking-After-Service (BAS): a job
    completing service at j whose next station i is full stays at j, and j's
    server stops, until i releases a job. Delay (infinite-server) stations are
    a LINE extension: no queueing term, never full, but they can be blocked.

    The population recursion is exact MVA until a mean queue length exceeds its
    capacity, ``Q[i] > K[i] + tol``. The pass is then repeated with station i
    marked full (its arriving job's own "+1" term is dropped, eq. 15) and each
    upstream station j charged the blocking time ``S[i]*P[j,i]*e[j]/e[i]``
    (eq. 14). Passes repeat until no capacity is exceeded; the full marks and
    blocking times carry over to the next population, as in the paper.

    Results follow the paper, so a blocked job is counted at the SOURCE,
    whereas LINE's CTMC/JMT/LDES count it at the full destination.

    Args:
        N: population (positive integer).
        S: mean service time per visit at each station (M,).
        P: station routing matrix (M, M), row-stochastic and irreducible.
        K: station capacity (M,), ``inf`` for unbounded; ignored at delays.
        isdelay: True at infinite-server stations (M,), default all False.
        tol: slack on the capacity test.
        iter_max: maximum passes at one population.

    Returns:
        PfqnMvabloResult with per-station throughput X, mean jobs Q (blocked
        jobs at the source), utilization U = X*S, per-visit residence time R
        (blocking included), the per-visit blocking-time matrix BT[j, i] at j
        caused by a full i, the total number of passes ``iter``, and
        ``converged`` (False when a population exhausted ``iter_max`` passes,
        the paper's deadlock outcome).
    """
    S = np.asarray(S, dtype=float).ravel()
    K = np.asarray(K, dtype=float).ravel()
    P = np.asarray(P, dtype=float)
    M = S.size
    isdelay = np.zeros(M, dtype=bool) if isdelay is None else np.asarray(isdelay, dtype=bool).ravel()
    caller = 'pfqn_mvablo'
    if (not np.isscalar(N) and np.size(N) != 1) or not np.isfinite(float(N)) \
            or float(N) <= 0 or float(N) != np.floor(float(N)):
        raise LineInputError('%s: MVABLO requires a positive integer population N.' % caller,
                             error_id='LINE:input:Argument')
    N = int(float(N))
    if P.shape != (M, M) or K.size != M or isdelay.size != M:
        raise LineInputError('%s: MVABLO requires S, K and isdelay of length M and an M x M '
                             'routing matrix P.' % caller, error_id='LINE:input:Argument')
    if np.any(S < 0) or not np.all(np.isfinite(S)):
        raise LineInputError('%s: MVABLO requires finite nonnegative service times.' % caller,
                             error_id='LINE:input:Argument')
    if np.any(K[~isdelay] < 1):
        raise LineInputError('%s: MVABLO requires every queue capacity K(i) to be at least 1.'
                             % caller, error_id='LINE:input:Argument')
    if np.any(P < 0) or np.any(np.abs(P.sum(axis=1) - 1) > 1e-8):
        raise LineInputError('%s: MVABLO requires a row-stochastic routing matrix P.' % caller,
                             error_id='LINE:input:Argument')
    reach = (P > 0) | np.eye(M, dtype=bool)
    for _ in range(int(np.ceil(np.log2(max(M, 2)))) + 1):
        reach = reach | ((reach.astype(float) @ reach.astype(float)) > 0)
    if not np.all(reach):
        raise LineInputError('%s: MVABLO requires a routing matrix that is irreducible on the '
                             'stations.' % caller, error_id='LINE:input:Argument')
    if not np.any(isdelay) and N >= np.sum(K):
        raise LineUnsupportedError('%s: MVABLO requires N < sum(K) = %g to rule out a deadlock of '
                                   'the blocking network; N = %d.' % (caller, np.sum(K), N),
                                   error_id='LINE:unsupported:Structure')

    # visit ratios e = e*P, normalized at station 1; every output is invariant to the scale
    A = P.T - np.eye(M)
    A[0, :] = 0.0
    A[0, 0] = 1.0
    b = np.zeros(M)
    b[0] = 1.0
    e = np.linalg.solve(A, b)

    Q = np.zeros(M)
    z = np.ones(M)
    BT = np.zeros((M, M))
    it = 0
    converged = True
    lam = 0.0
    for k in range(1, N + 1):
        Qprev = Q.copy()
        passes = 0
        while True:
            passes += 1
            it += 1
            R = S * (z + Qprev) + BT.sum(axis=1)
            R[isdelay] = S[isdelay] + BT[isdelay, :].sum(axis=1)
            lam = k / float(e @ R)
            Q = e * lam * R
            full = np.where(~isdelay & (Q > K + tol))[0]
            if full.size == 0:
                break
            if passes >= iter_max:
                converged = False
                break
            for i in full:
                z[i] = 0.0
                for j in range(M):
                    if j != i and P[j, i] > 0:
                        BT[j, i] += S[i] * P[j, i] * e[j] / e[i]
    X = e * lam
    return PfqnMvabloResult(X=X, Q=Q, U=X * S, R=R, BT=BT, iter=it, converged=converged)

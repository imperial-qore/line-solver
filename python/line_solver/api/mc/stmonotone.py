"""
Stochastically monotone upper bounds of Markov chains.

dtmc_stmonotone builds, for a row-stochastic matrix P on a totally ordered
state space, the st-monotone matrix Q that dominates P row by row in the strong
stochastic order, by the algorithm of Abu-Amsha and Vincent (1998), as restated
in Busic and Fourneau (SAINT-W 2005, Algorithm 1):

    sum_{k>=l} Q(1,k) = sum_{k>=l} P(1,k)
    sum_{k>=l} Q(i,k) = max( sum_{k>=l} Q(i-1,k), sum_{k>=l} P(i,k) ),  i >= 2

with the columns filled from the last one backwards. Every row tail of Q then
dominates the same tail of P (P <=st Q row-wise) and is nondecreasing in the
row index (st-monotonicity), so the stationary vector of Q st-dominates that of
P (Busic and Fourneau 2005, Theorem 1). It is the least such matrix: each tail
takes the smallest value the two constraints allow.

ctmc_stmonotone applies it to a generator through uniformization at
q = max|Q|: P = I + Q/q is bounded and mapped back as q*(Pub - I).

Twins: MATLAB matlab/src/api/mc/ctmc_stmonotone.m and dtmc_stmonotone.m; JAR
jline.api.mc.Ctmc_stmonotone; C++ line/api/mc/ctmc_stmonotone.h.
"""

import numpy as np

from .ctmc import ctmc_makeinfgen, issym
from .dtmc import dtmc_makestochastic

__all__ = ['dtmc_stmonotone', 'ctmc_stmonotone']


def _as_square(M, name):
    if issym(M):
        raise ValueError(f"{name}: the st-monotone bound is numeric; the matrix must not be symbolic")
    if hasattr(M, 'toarray'):
        M = M.toarray()
    A = np.array(M, dtype=np.float64)
    if A.ndim != 2 or A.size == 0:
        raise ValueError(f"{name}: the matrix is empty")
    if A.shape[0] != A.shape[1]:
        raise ValueError(f"{name}: the matrix is not square")
    return A


def dtmc_stmonotone(P):
    """
    St-monotone upper bound of a DTMC (Abu-Amsha and Vincent 1998).

    Args:
        P: (n x n) row-stochastic transition matrix, states in increasing order

    Returns:
        (n x n) row-stochastic st-monotone matrix Q with P <=st Q row-wise

    The row tails are filled by the recursion of Busic and Fourneau (2005),
    Algorithm 1; the first row of Q is the first row of P. Each entry is the
    difference of two consecutive tails of Q, which are nonincreasing in the
    column index, so the entries are nonnegative in floating point as well.
    """
    P = _as_square(P, "dtmc_stmonotone")
    n = P.shape[0]
    # tail sums TP[i, l] = sum_{k>=l} P[i, k], with a zero column at l = n
    TP = np.zeros((n, n + 1))
    TP[:, :n] = np.cumsum(P[:, ::-1], axis=1)[:, ::-1]
    TQ = np.empty_like(TP)
    TQ[0, :] = TP[0, :]
    for i in range(1, n):
        TQ[i, :] = np.maximum(TQ[i - 1, :], TP[i, :])
    Q = TQ[:, :n] - TQ[:, 1:]
    Q[0, :] = P[0, :]
    return Q


def ctmc_stmonotone(Q):
    """
    St-monotone upper bound of a CTMC.

    The generator is uniformized at q = max|Q| (q = 1 when Q is all zero),
    P = I + Q/q is repaired with dtmc_makestochastic, bounded with
    dtmc_stmonotone and mapped back to the generator q*(Pub - I).

    Args:
        Q: (n x n) infinitesimal generator, states in increasing order

    Returns:
        (n x n) generator of the st-monotone upper bound; its stationary
        vector st-dominates that of Q, and it equals Q when Q is already
        st-monotone

    The JAR and C++ twins return Pub - I, that is the bound divided by q,
    which has the same stationary vector but a time scale divided by q.
    """
    Q = _as_square(Q, "ctmc_stmonotone")
    n = Q.shape[0]
    q = float(np.max(np.abs(Q)))
    if q == 0.0:
        q = 1.0
    P = dtmc_makestochastic(np.eye(n) + Q / q)
    Pub = dtmc_stmonotone(P)
    return np.asarray(ctmc_makeinfgen(q * Pub), dtype=np.float64)

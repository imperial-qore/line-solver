"""
Pseudo stochastic complement and Kolmogorov product-form test of a CTMC.

ctmc_pseudostochcomp censors a generator on the kept states I. The exact
complement needs the inverse of Q22; the pseudo complement replaces that inverse
by the rank-one return law

    S = Q11 + Q12 * 1 * y,   y = pi(Ic) Q21 / sum(pi(Ic) Q21),

where pi is the stationary vector of Q: every excursion into Ic re-enters I
through the stationary re-entry distribution y, independently of where it left.
T = Q12 * 1 * y = S - Q11.

ctmc_testpf_kolmogorov applies Kolmogorov's reversibility criterion as a
product-form test: an irreducible chain is reversible iff, for every simple
cycle c0 -> c1 -> ... -> c0, the product of the rates around the cycle equals
the product around the reverse cycle, both on the SAME generator (relative gap
1e-6). Negative off-diagonals are clipped and the diagonal is reset to close the
rows. The cost is exponential in the number of states; use it on small chains.

Twins: MATLAB matlab/src/api/mc/ctmc_pseudostochcomp.m and
ctmc_testpf_kolmogorov.m; JAR jline.api.mc.Ctmc_pseudostochcomp and
Ctmc_testpf_kolmogorov; C++ line/api/mc/ctmc_pseudostochcomp.h and
ctmc_testpf_kolmogorov.h. Index sets are 0-based here, as in the JAR and C++.
"""

import numpy as np

from .ctmc import ctmc_solve

__all__ = ['ctmc_pseudostochcomp', 'ctmc_testpf_kolmogorov']


def _dense_square(Q, name):
    if hasattr(Q, 'toarray'):
        Q = Q.toarray()
    A = np.array(Q, dtype=np.float64)
    if A.ndim != 2 or A.size == 0 or A.shape[0] != A.shape[1]:
        raise ValueError(f"{name}: the generator must be a nonempty square matrix")
    return A


def ctmc_pseudostochcomp(Q, I=None):
    """
    Pseudo stochastic complement of a generator on the kept states I.

    Args:
        Q: (n x n) infinitesimal generator
        I: 0-based indices of the kept states; default the first ceil(n/2)

    Returns:
        (S, Q11, Q12, Q21, Q22, T) with S = Q11 + T
    """
    Q = _dense_square(Q, "ctmc_pseudostochcomp")
    n = Q.shape[0]
    if I is None or len(I) == 0:
        I = np.arange(int(np.ceil(n / 2)))
    I = np.asarray(I, dtype=int).ravel()
    selected = np.zeros(n, dtype=bool)
    selected[I] = True
    Ic = np.flatnonzero(~selected)
    Q11 = Q[np.ix_(I, I)]
    Q12 = Q[np.ix_(I, Ic)]
    Q21 = Q[np.ix_(Ic, I)]
    Q22 = Q[np.ix_(Ic, Ic)]
    abar = np.asarray(ctmc_solve(Q), dtype=np.float64).ravel()
    Y = abar[Ic] @ Q21
    T = np.outer(Q12 @ np.ones(Q12.shape[1]), Y / np.sum(Y))
    S = Q11 + T
    return S, Q11, Q12, Q21, Q22, T


def _kolmogorov_paths(adj, nodes, current_path, start, target):
    """All simple paths from start to target in adj over the unused nodes."""
    nodes = nodes.copy()
    nodes[start] = False
    new_path = current_path + [start]
    if start == target:
        return [new_path]
    paths = []
    for child in np.flatnonzero(adj[start] & nodes):
        paths.extend(_kolmogorov_paths(adj, nodes, new_path, int(child), target))
    return paths


def ctmc_testpf_kolmogorov(Q):
    """
    Kolmogorov's reversibility criterion as a product-form test.

    Args:
        Q: (n x n) infinitesimal generator

    Returns:
        True when every simple cycle has equal forward and reverse rate products
        (relative gap 1e-6), False otherwise
    """
    Q = _dense_square(Q, "ctmc_testpf_kolmogorov")
    n = Q.shape[0]
    off = Q - np.diag(np.diag(Q))
    off[off < 0] = 0.0
    Qn = off - np.diag(off.sum(axis=1))
    A = off > 0
    for start in range(n):
        for target in range(n):
            if target != start and A[target, start]:
                for cycle in _kolmogorov_paths(A, np.ones(n, dtype=bool), [], start, target):
                    cyc = cycle + [start]
                    q = 1.0
                    qr = 1.0
                    for i in range(len(cyc) - 1):
                        q *= Qn[cyc[i], cyc[i + 1]]
                        qr *= Qn[cyc[i + 1], cyc[i]]
                    if q == 0:
                        continue
                    if abs(q - qr) / abs(q) > 1e-6:
                        return False
    return True

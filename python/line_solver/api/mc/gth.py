"""
GTH elimination, the Cesaro limit matrix and the stochastically stable distribution.

Native twins of MATLAB ctmc_gth.m / dtmc_gth.m, ctmc_cesaro.m / dtmc_cesaro.m and
ctmc_ssd.m / dtmc_ssd.m, with the same operation order as the MATLAB private
gth_irreducible.m.

Key algorithms:
    ctmc_gth / dtmc_gth: stationary vector by Grassmann-Taksar-Heyman elimination,
        subtraction-free, so every probability keeps small relative error
        (Grassmann, Taksar, Heyman 1985)
    ctmc_cesaro / dtmc_cesaro: limit matrix J = lim expm(Q t) (CTMC) or the Cesaro
        limit of P^k (DTMC) for any number of closed classes and any periodicity
        (Agaev and Chebotarev 2000)
    ctmc_ssd / dtmc_ssd: exact limit eps -> 0+ of the stationary vector of a chain
        with rates C(i,j) eps^R(i,j) (Wicks 2009, Ch. 7)

Only the off-diagonal entries of Q (or P) are read, so dtmc_* apply ctmc_* to P.
"""

from typing import Tuple

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def _gth_irreducible(A0: np.ndarray) -> Tuple[np.ndarray, bool]:
    """GTH on the off-diagonal rates of an irreducible chain; ok is False when a
    pivot is not positive and finite (x is NaN). A0 is not modified."""
    A = np.array(A0, dtype=np.float64, copy=True)
    n = A.shape[0]
    if n == 1:
        return np.ones(1), True
    np.fill_diagonal(A, 0.0)
    for k in range(n - 1, 0, -1):
        s = A[k, :k].sum()
        if not (s > 0.0) or not np.isfinite(s):
            return np.full(n, np.nan), False
        A[:k, k] /= s
        A[:k, :k] += np.outer(A[:k, k], A[k, :k])
    x = np.zeros(n)
    x[0] = 1.0
    for k in range(1, n):
        x[k] = x[:k] @ A[:k, k]
    return x / x.sum(), True


def _off_diagonal(Q, fn: str) -> np.ndarray:
    from .ctmc import issym
    if issym(Q):
        raise ValueError(f"{fn}: the computation is numeric; Q must not be symbolic")
    if hasattr(Q, 'toarray'):
        Q = Q.toarray()
    A = np.array(Q, dtype=np.float64, copy=True)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"{fn}: the generator must be a square matrix")
    np.fill_diagonal(A, 0.0)
    if np.any(~np.isfinite(A)) or np.any(A < 0):
        raise ValueError(f"{fn}: the off-diagonal rates must be finite and nonnegative")
    return A


def _scc(adj: np.ndarray):
    """Strongly connected components of the graph adj != 0: labels (0-based) and a
    boolean per component, True when no edge leaves it (closed class)."""
    n = adj.shape[0]
    ncomp, lab = connected_components(csr_matrix(adj != 0), directed=True,
                                      connection='strong')
    closed = np.ones(ncomp, dtype=bool)
    rows, cols = np.nonzero(adj)
    leave = lab[rows] != lab[cols]
    closed[np.unique(lab[rows[leave]])] = False
    return lab, closed


def ctmc_gth(Q) -> Tuple[np.ndarray, int]:
    """
    Stationary distribution of a CTMC by Grassmann-Taksar-Heyman elimination.

    Every pivot is the sum of the off-diagonal rates still present in its row,
    never a difference, so the algorithm makes no subtraction and the
    probabilities keep small relative error componentwise, also on stiff and
    nearly completely decomposable chains. Dense, O(n^3). Unichain generators
    are accepted: transient states get zero mass.

    Args:
        Q: generator (only the off-diagonal entries are read)

    Returns:
        (p, flag): flag 0 on success; flag 1 when the chain has several closed
        classes and p is NaN (use ctmc_cesaro).

    Reference: W. K. Grassmann, M. I. Taksar, D. P. Heyman, "Regenerative
    analysis and steady state distributions for Markov chains", Operations
    Research 33(5):1107-1116, 1985.
    """
    A = _off_diagonal(Q, 'ctmc_gth')
    n = A.shape[0]
    if n == 1:
        return np.ones(1), 0
    lab, closed = _scc(A)
    cl = np.flatnonzero(closed)
    if cl.size != 1:
        return np.full(n, np.nan), 1
    S = np.flatnonzero(lab == cl[0])
    x, ok = _gth_irreducible(A[np.ix_(S, S)])
    if not ok:
        raise ArithmeticError("ctmc_gth: GTH elimination met a zero pivot on a closed "
                              "class: the rates underflowed")
    p = np.zeros(n)
    p[S] = x
    return p, 0


def dtmc_gth(P) -> Tuple[np.ndarray, int]:
    """Stationary distribution of a DTMC by GTH elimination; the self-loops are
    not read, so periodic chains are fine. Returns (p, flag) as ctmc_gth."""
    return ctmc_gth(P)


def ctmc_cesaro(Q) -> np.ndarray:
    """
    Limit matrix J = lim_{t->inf} expm(Q t) of any finite CTMC.

    Row i of J is the limiting distribution from state i, for any number of
    closed classes. J is the matrix of maximum out-forests of the transition
    digraph: stochastic, idempotent, Q J = J Q = 0. Each closed class C_k gets
    its stationary vector pi_k by GTH, and each transient state i gets
    J(i, C_k) = H(i, k) pi_k with H = (-Q_TT)^{-1} Q_{T,C} 1 the absorption
    probabilities.

    Reference: R. P. Agaev, P. Yu. Chebotarev, "The matrix of maximum out
    forests of a digraph and its applications", Automation and Remote Control
    61(9):1424-1450, 2000.
    """
    A = _off_diagonal(Q, 'ctmc_cesaro')
    n = A.shape[0]
    J = np.zeros((n, n))
    if n == 1:
        J[0, 0] = 1.0
        return J
    lab, closed = _scc(A)
    cl = np.flatnonzero(closed)
    K = cl.size
    T = np.flatnonzero(~closed[lab])
    H = np.zeros((T.size, K))
    if T.size > 0:
        QTT = A[np.ix_(T, T)] - np.diag(A[T, :].sum(axis=1))
        Rr = np.column_stack([A[np.ix_(T, np.flatnonzero(lab == c))].sum(axis=1)
                              for c in cl])
        H = np.linalg.solve(-QTT, Rr)
        H = np.maximum(H, 0.0)
        H = H / H.sum(axis=1, keepdims=True)
    for k, c in enumerate(cl):
        Ck = np.flatnonzero(lab == c)
        pik, ok = _gth_irreducible(A[np.ix_(Ck, Ck)])
        if not ok:
            raise ArithmeticError("ctmc_cesaro: GTH elimination met a zero pivot on a "
                                  "closed class: the rates underflowed")
        J[np.ix_(Ck, Ck)] = np.tile(pik, (Ck.size, 1))
        if T.size > 0:
            J[np.ix_(T, Ck)] = np.outer(H[:, k], pik)
    return J


def dtmc_cesaro(P) -> np.ndarray:
    """Cesaro limit lim (1/N) sum_{k<N} P^k of any finite DTMC, periodic or
    reducible; equal to ctmc_cesaro(P - I), so only off-diagonals are read."""
    return ctmc_cesaro(P)


def _pmm_mult(C1, R1, C2, R2, tol):
    a, b = C1.shape
    c = C2.shape[1]
    Rc = np.full((a, c), np.inf)
    Cc = np.zeros((a, c))
    for t in range(b):
        with np.errstate(invalid='ignore'):
            rcand = R1[:, t][:, None] + R2[t, :][None, :]
        ccand = np.outer(C1[:, t], C2[t, :])
        valid = np.isfinite(rcand) & (ccand > 0)
        with np.errstate(invalid='ignore'):
            better = valid & (rcand < Rc - tol)
            tie = valid & ~better & (np.abs(rcand - Rc) <= tol)
        Cc[better] = ccand[better]
        Rc[better] = rcand[better]
        Cc[tie] += ccand[tie]
    return Cc, Rc


def _pmm_add(C1, R1, C2, R2, tol):
    Rc = R1.copy()
    Cc = C1.copy()
    fin = np.isfinite(R2)
    with np.errstate(invalid='ignore'):
        better = fin & (R2 < R1 - tol)
        tie = fin & ~better & (np.abs(R2 - R1) <= tol)
    Rc[better] = R2[better]
    Cc[better] = C2[better]
    Cc[tie] += C2[tie]
    return Cc, Rc


def _ssd_recurse(C, R, tol, depth):
    n = C.shape[0]
    if n == 1:
        return np.ones(1)
    if depth <= 0:
        raise RuntimeError("ctmc_ssd: the SSD recursion did not terminate; please "
                           "report the input matrices")
    R = R.copy()
    C = C.copy()
    fin = np.isfinite(R)
    R[fin] -= R[fin].min()
    Z = fin & (R <= tol)
    R[Z] = 0.0
    lab, closed = _scc(Z)
    cl = np.flatnonzero(closed)
    if cl.size == 1:
        S = np.flatnonzero(lab == cl[0])
        p = np.zeros(n)
        p[S], _ = _gth_irreducible(C[np.ix_(S, S)] * Z[np.ix_(S, S)])
        return p
    sizes = np.bincount(lab)
    if sizes.max() > 1:
        S = np.flatnonzero(lab == int(np.argmax(sizes)))
        # Lemma 7.22: positive-resistance edges inside a class of G0 lie on no
        # minimum-resistance spanning tree, so dropping them keeps the SSD.
        drop = np.zeros((n, n), dtype=bool)
        drop[np.ix_(S, S)] = ~Z[np.ix_(S, S)]
        np.fill_diagonal(drop, False)
        C[drop] = 0.0
        R[drop] = np.inf
        s = S[1:]
        keep = np.setdiff1d(np.arange(n), s)
        C0 = C * Z
        Qss = C0[np.ix_(s, s)] - np.diag(C0[s, :].sum(axis=1))
        N0 = np.linalg.inv(-Qss)
        N0[N0 < 0] = 0.0
        RN = np.where(N0 > 0, 0.0, np.inf)
        Cks, Rks = _pmm_mult(C[np.ix_(keep, s)], R[np.ix_(keep, s)], N0, RN, tol)
        Cv, Rv = _pmm_mult(Cks, Rks, C[np.ix_(s, keep)], R[np.ix_(s, keep)], tol)
        Cr, Rr = _pmm_add(C[np.ix_(keep, keep)], R[np.ix_(keep, keep)], Cv, Rv, tol)
        np.fill_diagonal(Cr, 0.0)
        np.fill_diagonal(Rr, np.inf)
        x = _ssd_recurse(Cr, Rr, tol, depth - 1)
        p = np.zeros(n)
        p[keep] = x
        p[s] = x @ C0[np.ix_(keep, s)] @ N0
        return p / p.sum()
    # Every class of G0 is a single state and several are absorbing in G0.
    closed_mask = closed[lab]
    Rc = R[closed_mask, :]
    smin = Rc[np.isfinite(Rc)].min()
    R[closed_mask, :] -= smin
    x = _ssd_recurse(C, R, tol, depth - 1)
    p = x * closed_mask
    if not (p.sum() > 0):
        raise RuntimeError("ctmc_ssd: internal error: the scaled chain put no mass on "
                           "the closed states")
    return p / p.sum()


def ctmc_ssd(C, R) -> np.ndarray:
    """
    Stochastically stable distribution of a perturbed CTMC.

    The off-diagonal rates behave as Q_eps(i,j) ~ C(i,j) eps^R(i,j) as
    eps -> 0+ (cost C > 0, resistance R real, a zero rate is R = Inf or C = 0;
    rows are sources). Returns lim_{eps->0+} pi_eps exactly, without
    substituting any eps. Q_eps must be irreducible for eps > 0. Diagonals of C
    and R are ignored. Resistances are compared with a relative tolerance of
    1e-10. See MATLAB ctmc_ssd.m for the algorithm.

    Reference: J. R. Wicks, "An algorithm to compute the stochastically stable
    distribution of a perturbed Markov matrix", PhD thesis, Brown University,
    2009 (Ch. 7).
    """
    C = np.array(C.toarray() if hasattr(C, 'toarray') else C, dtype=np.float64, copy=True)
    R = np.array(R.toarray() if hasattr(R, 'toarray') else R, dtype=np.float64, copy=True)
    n = C.shape[0]
    if C.shape != (n, n) or R.shape != (n, n):
        raise ValueError("ctmc_ssd: C and R must be square matrices of the same size")
    np.fill_diagonal(C, 0.0)
    np.fill_diagonal(R, np.inf)
    if np.any(np.isnan(C)) or np.any(np.isnan(R)) or np.any(C < 0) or np.any(np.isinf(C)):
        raise ValueError("ctmc_ssd: costs must be finite and nonnegative, and neither "
                         "C nor R may contain NaN")
    if np.any(R == -np.inf):
        raise ValueError("ctmc_ssd: a resistance of -Inf is not a valid perturbation order")
    absent = (C == 0) | np.isinf(R)
    C[absent] = 0.0
    R[absent] = np.inf
    if n == 1:
        return np.ones(1)
    _, closed = _scc(~absent)
    if closed.sum() != 1:
        raise ValueError(f"ctmc_ssd: the perturbed chain has {int(closed.sum())} closed "
                         "classes for eps > 0, so it has no unique stationary distribution "
                         "and no stochastically stable distribution")
    tol = 1e-10 * max(1.0, float(np.abs(R[~absent]).max()))
    return _ssd_recurse(C, R, tol, 4 * n + 8)


def dtmc_ssd(C, R) -> np.ndarray:
    """Stochastically stable distribution of a perturbed transition matrix with
    P_eps(i,j) ~ C(i,j) eps^R(i,j), i != j; equal to ctmc_ssd(C, R)."""
    return ctmc_ssd(C, R)

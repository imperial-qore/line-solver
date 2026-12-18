"""
Exact analysis of the FCFM stochastic matching model (Comte 2022).

Port of matlab/src/api/qsys/qsys_match_fcfm.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import numpy as np


def qsys_match_fcfm(lam, G, K=np.inf):
    """
    Exact analysis of the first-come-first-matched (FCFM) matching model.

    Items of class i = 0..R-1 arrive as independent Poisson processes of rate
    ``lam[i]``. ``G`` is the symmetric 0/1 compatibility graph between classes,
    with a zero diagonal. An arriving class-i item is matched at once with the
    OLDEST waiting item whose class is a neighbour of i in G, and both leave.
    When no compatible item is waiting, the arrival joins the queue, or is lost
    when the queue already holds K items (K = inf: no limit).

    The ordered queue (c_1..c_m), oldest first, has the order-independent
    product form pi(c_1..c_m) = (1/Z) prod_p lam[c_p] / mu(V_p), with
    mu(A) = lam(N(A)) and V_p = {c_1..c_p}. With K = inf this requires NCond:
    lam(A) < lam(N(A)) for every non-empty independent set A.

    Args:
        lam: (R,) arrival rates (>= 0).
        G: (R, R) symmetric 0/1 compatibility graph, zero diagonal.
        K: capacity on the total number of waiting items (default inf).

    Returns:
        dict with keys Q, W, X, omega, pblock (R,), pmatch, rmatch (R, R), P0,
        Z, piSet (2^R,), stable (bool), analyzer. See the MATLAB help of
        QSYS_MATCH_FCFM for their meaning.

    References:
        Comte (2022). Stochastic non-bipartite matching models and
        order-independent loss queues. Stochastic Models 38(1):1-36.
        Berezner, Krzesinski (1996). Order independent loss queues.
        Queueing Systems 23:331-335.
    """
    lam = np.asarray(lam, dtype=float).ravel()
    R = lam.size
    if np.any(lam < 0) or not np.all(np.isfinite(lam)):
        raise ValueError('Arrival rates must be finite and non-negative.')
    G = np.asarray(G)
    if G.shape != (R, R):
        raise ValueError('The compatibility graph must be a %dx%d matrix.' % (R, R))
    G = G != 0
    if np.any(np.diag(G)) or not np.array_equal(G, G.T):
        raise ValueError('The compatibility graph must be symmetric with a zero diagonal.')
    if R > 24:
        raise ValueError('qsys_match_fcfm enumerates the 2^R class sets; R > 24 classes is not supported.')
    if K is None:
        K = np.inf
    if not (np.isinf(K) or (K >= 0 and K == np.floor(K))):
        raise ValueError('The capacity K must be a non-negative integer or inf.')

    nS = 1 << R
    nbmask = [int(sum(1 << j for j in range(R) if G[i, j])) for i in range(R)]

    def members(A):
        return [i for i in range(R) if (A >> i) & 1]

    indep = np.zeros(nS, dtype=bool)
    muA = np.zeros(nS)
    lamA = np.zeros(nS)
    indep[0] = True
    for A in range(1, nS):
        low = (A & -A).bit_length() - 1
        Ar = A ^ (1 << low)
        indep[A] = indep[Ar] and (Ar & nbmask[low]) == 0
        if indep[A]:
            nbA = 0
            cls = members(A)
            for i in cls:
                nbA |= nbmask[i]
            muA[A] = sum(lam[j] for j in members(nbA))
            lamA[A] = sum(lam[i] for i in cls)
    sets = [A for A in range(nS) if indep[A]]   # subsets precede supersets

    result = dict(Q=None, W=None, X=None, omega=None, pblock=None, pmatch=None,
                  rmatch=None, P0=None, Z=None, piSet=None, stable=True,
                  analyzer='qsys_match_fcfm')

    if np.isinf(K):
        den = muA - lamA
        bad = indep & (den <= 0)
        bad[0] = False
        if np.any(bad):
            result.update(stable=False, Q=np.full(R, np.inf), W=np.full(R, np.inf),
                          X=np.full(R, np.nan), omega=np.full(R, np.nan),
                          pblock=np.zeros(R), pmatch=np.full((R, R), np.nan),
                          rmatch=np.full((R, R), np.nan), P0=0.0, Z=np.inf,
                          piSet=np.full(nS, np.nan))
            return result
        Gs = np.zeros(nS)
        H = np.zeros((R, nS))
        Gs[0] = 1.0
        for A in sets[1:]:
            cls = members(A)
            g = 0.0
            h = np.zeros(R)
            for c in cls:
                Ac = A ^ (1 << c)
                g += lam[c] * Gs[Ac]
                h += lam[c] * H[:, Ac]
            Gs[A] = g / den[A]
            for i in cls:
                h[i] += lam[i] * (Gs[A] + Gs[A ^ (1 << i)])
            H[:, A] = h / den[A]
        F = np.zeros(nS)
        for B in reversed(sets):
            f = 1.0
            for c in range(R):
                if (B >> c) & 1:
                    continue
                Bc = B | (1 << c)
                if indep[Bc]:
                    f += lam[c] / muA[Bc] * F[Bc]
            if B > 0:
                f /= (1.0 - lamA[B] / muA[B])
            F[B] = f
        Z = float(np.sum(Gs))
        L = np.sum(H, axis=1) / Z
        piSet = Gs / Z
        pblock = np.zeros(R)
    else:
        K = int(K)
        Gm = np.zeros((nS, K + 1))
        Hm = np.zeros((nS, K + 1, R))
        Gm[0, 0] = 1.0
        for m in range(1, K + 1):
            for A in sets[1:]:
                if muA[A] <= 0:
                    continue
                cls = members(A)
                g = lamA[A] * Gm[A, m - 1]
                h = lamA[A] * Hm[A, m - 1, :].copy()
                for c in cls:
                    Ac = A ^ (1 << c)
                    g += lam[c] * Gm[Ac, m - 1]
                    h += lam[c] * Hm[Ac, m - 1, :]
                    h[c] += lam[c] * (Gm[A, m - 1] + Gm[Ac, m - 1])
                Gm[A, m] = g / muA[A]
                Hm[A, m, :] = h / muA[A]
        for A in sets[1:]:
            if muA[A] <= 0 and K >= len(members(A)):
                raise ValueError('A class with no compatible neighbour is never matched; '
                                 'remove it or give it a neighbour.')
        Z = float(np.sum(Gm))
        L = np.sum(Hm, axis=(0, 1)) / Z
        piSet = np.sum(Gm, axis=1) / Z
        F = np.zeros((nS, K + 1))
        F[:, 0] = 1.0
        for k in range(1, K + 1):
            for B in reversed(sets):
                f = 1.0
                if B > 0:
                    f += lamA[B] / muA[B] * F[B, k - 1]
                for c in range(R):
                    if (B >> c) & 1:
                        continue
                    Bc = B | (1 << c)
                    if indep[Bc]:
                        f += lam[c] / muA[Bc] * F[Bc, k - 1]
                F[B, k] = f
        pblock = np.zeros(R)
        for i in range(R):
            for A in sets:
                if (A & nbmask[i]) == 0:
                    pblock[i] += Gm[A, K]
        pblock /= Z

    omega = np.zeros(R)
    pmatch = np.zeros((R, R))
    for i in range(R):
        for A in sets:
            if (A & nbmask[i]) != 0:
                continue
            omega[i] += Gs[A] if np.isinf(K) else np.sum(Gm[A, :])
            for j in range(R):
                if not G[i, j]:
                    continue
                Aj = A | (1 << j)
                if not indep[Aj]:
                    continue
                if np.isinf(K):
                    pmatch[i, j] += Gs[A] * lam[j] / muA[Aj] * F[Aj]
                else:
                    for m in range(K):
                        pmatch[i, j] += Gm[A, m] * lam[j] / muA[Aj] * F[Aj, K - m - 1]
    omega /= Z
    pmatch /= Z
    flow = lam[:, None] * pmatch
    rmatch = flow + flow.T
    X = np.sum(flow, axis=1) + np.sum(flow, axis=0)
    acc = lam * (1.0 - pblock)
    with np.errstate(divide='ignore', invalid='ignore'):
        W = np.where(acc > 0, L / np.where(acc > 0, acc, 1.0), 0.0)

    result.update(Q=L, W=W, X=X, omega=omega, pblock=pblock, pmatch=pmatch,
                  rmatch=rmatch, P0=1.0 / Z, Z=Z, piSet=piSet)
    return result

"""
COSIMLA (COmbined SIMulation and Linear Algebra) with a general finite
regeneration set: stationary expectations of Markov chains with large or
infinite state spaces.

Glynn and Zheng (WSC 2023), extending Zheng, Infanger and Glynn (WSC 2022).
Linear algebra solves a finite center set A exactly; simulation estimates the
excursions that leave A, each run from a boundary state until it returns to a
regeneration set K contained in A. Unlike truncation, the estimate targets the
stationary expectation of the UNTRUNCATED chain, with a delta-method
confidence interval.

A CTMC is analysed through its embedded jump chain: with q(x) the total
outgoing rate, pi*r = E[sum r(X_j)/q(X_j)] / E[sum 1/q(X_j)] over one
regenerative cycle, so the DTMC estimator applies with the reward r/q and the
holding weight 1/q in place of the constant e.

Port of matlab/src/api/mc/dtmc_cosimla.m, ctmc_cosimla.m and
private/cosimla_core.m. The simulation draws from MT19937 seeded with
``seed`` through genrand_res53 (numpy's legacy RandomState), the stream
MATLAB's RandStream('mt19937ar') produces, so with the same transition
function the sample paths are the MATLAB ones draw for draw. Row indices of
K are 0-based here and 1-based in MATLAB.
"""

import time
from typing import Callable, Dict, Optional, Tuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from line_solver.api.io.errors import LineInputError, LineNumericalError
from line_solver.api.sim.dist import norminv

__all__ = ['dtmc_cosimla', 'ctmc_cosimla']


def _key(x: np.ndarray) -> tuple:
    return tuple(float(v) for v in x)


def _reward(reward: Callable, x: np.ndarray, caller: str) -> np.ndarray:
    rx = np.atleast_1d(np.asarray(reward(x.copy()), dtype=float)).ravel()
    if rx.size == 0 or not np.all(np.isfinite(rx)):
        raise LineInputError('%s: the reward function returned an empty or non-finite value at state %s.'
                             % (caller, x.tolist()), error_id='LINE:input:Argument')
    return rx


def _step(trans: Callable, x: np.ndarray, isctmc: bool, caller: str):
    """Successors, jump probabilities, raw weights and holding weight of x."""
    Y, w = trans(x.copy())
    w = np.atleast_1d(np.asarray(w, dtype=float)).ravel()
    Y = np.asarray(Y, dtype=float)
    if Y.size == 0:
        Y = np.zeros((0, x.size))
    Y = Y.reshape(-1, x.size) if Y.ndim == 1 and x.size > 1 else np.atleast_2d(Y)
    if x.size == 1 and Y.shape[1] != 1:
        Y = Y.reshape(-1, 1)
    if Y.shape[0] != w.size or Y.shape[1] != x.size:
        raise LineInputError('%s: the transition function must return one successor row of width %d per weight.'
                             % (caller, x.size), error_id='LINE:input:Argument')
    if np.any(w < 0) or not np.all(np.isfinite(w)):
        raise LineInputError('%s: the transition function returned a negative or non-finite weight at state %s.'
                             % (caller, x.tolist()), error_id='LINE:input:Argument')
    keep = w > 0
    if isctmc:
        keep &= ~np.all(Y == x[None, :], axis=1)  # a self-loop is not a CTMC transition
    Y = Y[keep, :]
    w = w[keep]
    q = float(np.sum(w))
    if isctmc:
        if q <= 0:
            raise LineInputError('%s: state %s is absorbing (zero total outgoing rate): the chain is not irreducible.'
                                 % (caller, x.tolist()), error_id='LINE:input:Argument')
        return Y, w / q, w, 1.0 / q
    if abs(q - 1.0) > 1e-8:
        raise LineInputError('%s: the transition probabilities out of state %s sum to %g, not 1.'
                             % (caller, x.tolist(), q), error_id='LINE:input:Argument')
    return Y, w, w, 1.0


def _cosimla(A, K, trans, reward, nsamples, seed, maxsteps, conflevel, isctmc, caller):
    from line_solver.api.mc.ctmc import ctmc_solve
    from line_solver.api.mc.dtmc import dtmc_solve

    nsamples_i = int(nsamples)
    if nsamples_i != nsamples or nsamples_i < 2:
        raise LineInputError('%s: nsamples must be an integer >= 2 (it sets the variance estimate of every '
                             'boundary state).' % caller, error_id='LINE:input:Option')
    if not 0.0 < conflevel < 1.0:
        raise LineInputError('%s: conflevel must lie in (0,1).' % caller, error_id='LINE:input:Option')
    if not maxsteps >= 1:
        raise LineInputError('%s: maxsteps must be a positive number.' % caller, error_id='LINE:input:Option')

    A = np.asarray(A, dtype=float)
    if A.ndim == 1:
        A = A.reshape(-1, 1)
    if A.size == 0 or A.ndim != 2:
        raise LineInputError('%s: the center set A must be a non-empty matrix with one state per row.' % caller,
                             error_id='LINE:input:Argument')
    nA, dim = A.shape
    K = np.asarray(K)
    if K.dtype == bool:
        if K.size != nA:
            raise LineInputError('%s: a boolean K must have one entry per row of A.' % caller,
                                 error_id='LINE:input:Argument')
        Kidx = np.flatnonzero(K.ravel())
    else:
        Kraw = np.atleast_1d(K).ravel()
        if Kraw.size and np.any(Kraw != np.round(Kraw)):
            raise LineInputError('%s: the regeneration set K must be a set of row indices of A.' % caller,
                                 error_id='LINE:input:Argument')
        Kidx = np.unique(Kraw.astype(int))
    if Kidx.size == 0 or Kidx.min() < 0 or Kidx.max() >= nA:
        raise LineInputError('%s: the regeneration set K must be a non-empty set of row indices of A.' % caller,
                             error_id='LINE:input:Argument')
    isK = np.zeros(nA, dtype=bool)
    isK[Kidx] = True
    Aprime = np.flatnonzero(~isK)
    nK = Kidx.size
    posK = np.full(nA, -1, dtype=int)
    posK[Kidx] = np.arange(nK)

    Amap: Dict[tuple, int] = {}
    for i in range(nA):
        k = _key(A[i])
        if k in Amap:
            raise LineInputError('%s: the center set A contains the state %s twice.' % (caller, A[i].tolist()),
                                 error_id='LINE:input:Argument')
        Amap[k] = i

    # one-step transitions out of every state of A, boundary set D
    tla = time.perf_counter()
    Dmap: Dict[tuple, int] = {}
    Dlist = []
    R = None
    rA = rrA = None
    hA = np.zeros(nA)
    tI, tJ, tV, tR = [], [], [], []
    dI, dJ, dV = [], [], []
    for i in range(nA):
        x = A[i]
        Y, p, w, h = _step(trans, x, isctmc, caller)
        rx = _reward(reward, x, caller)
        if R is None:
            R = rx.size
            rA = np.zeros((nA, R))
            rrA = np.zeros((nA, R))
        elif rx.size != R:
            raise LineInputError('%s: the reward function must return the same number of rewards in every state.'
                                 % caller, error_id='LINE:input:Argument')
        rA[i] = rx
        rrA[i] = rx * h
        hA[i] = h
        for j in range(Y.shape[0]):
            k = _key(Y[j])
            if k in Amap:
                tI.append(i); tJ.append(Amap[k]); tV.append(p[j]); tR.append(w[j])
            else:
                d = Dmap.get(k)
                if d is None:
                    d = len(Dlist)
                    Dmap[k] = d
                    Dlist.append(Y[j].copy())
                dI.append(i); dJ.append(d); dV.append(p[j])
    nD = len(Dlist)
    Dstates = np.array(Dlist).reshape(nD, dim)
    PAA = sparse.csr_matrix((tV, (tI, tJ)), shape=(nA, nA))
    PAD = sparse.csr_matrix((dV, (dI, dJ)), shape=(nA, nD))

    # linear algebra on the center (Section 3 of the paper)
    P11 = PAA[Kidx][:, Kidx].toarray()
    P12 = PAA[Kidx][:, Aprime]
    P21 = PAA[Aprime][:, Kidx].toarray()
    P22 = PAA[Aprime][:, Aprime]
    P13 = PAD[Kidx].toarray()
    P23 = PAD[Aprime].toarray()
    nAp = Aprime.size
    if nAp > 0:
        rhs = np.hstack([rrA[Aprime], hA[Aprime].reshape(-1, 1), P21, P23])
        X = spsolve(sparse.csc_matrix(sparse.identity(nAp) - P22), rhs)
        X = np.asarray(X).reshape(nAp, -1)
        ar = rrA[Kidx] + P12 @ X[:, :R]                       # a(r) = r1 + P12 (I-P22)^-1 r2
        ae = hA[Kidx] + P12 @ X[:, R]                         # a(e), e -> holding weight
        Atil = P11 + P12 @ X[:, R + 1:R + 1 + nK]             # A~ = P11 + P12 (I-P22)^-1 P21
        F = P13 + P12 @ X[:, R + 1 + nK:R + 1 + nK + nD]      # F  = P13 + P12 (I-P22)^-1 P23
    else:
        ar = rrA[Kidx].copy()
        ae = hA[Kidx].copy()
        Atil = P11
        F = P13
    ar = np.asarray(ar).reshape(nK, R)
    ae = np.asarray(ae).ravel()
    Atil = np.asarray(Atil).reshape(nK, nK)
    F = np.asarray(F).reshape(nK, nD)
    latime = time.perf_counter() - tla

    # simulation of the excursions from D back to K
    tsim = time.perf_counter()
    rng = np.random.RandomState(int(seed))
    wr = np.zeros((nD, R))
    we = np.zeros(nD)
    Hn = np.zeros((nD, nK))
    pathR = np.zeros((nD, nsamples_i, R))
    pathE = np.zeros((nD, nsamples_i))
    pathHit = np.zeros((nD, nsamples_i), dtype=int)
    cache: Dict[tuple, tuple] = {}
    totsteps = 0
    for d in range(nD):
        for s in range(nsamples_i):
            x = Dstates[d]
            key = _key(x)
            Rsum = np.zeros(R)
            Esum = 0.0
            steps = 0
            while True:
                c = cache.get(key)
                if c is None:
                    Yc, pc, _, hc = _step(trans, x, isctmc, caller)
                    rc = _reward(reward, x, caller)
                    if rc.size != R:
                        raise LineInputError('%s: the reward function must return the same number of rewards in '
                                             'every state.' % caller, error_id='LINE:input:Argument')
                    c = (Yc, np.cumsum(pc), rc * hc, hc)
                    cache[key] = c
                Rsum += c[2]
                Esum += c[3]
                u = rng.random_sample()
                cum = c[1]
                j = int(np.searchsorted(cum, u * cum[-1], side='right'))
                if j >= cum.size:
                    j = cum.size - 1
                x = c[0][j]
                key = _key(x)
                steps += 1
                ia = Amap.get(key)
                if ia is not None and isK[ia]:
                    break
                if steps >= maxsteps:
                    raise LineNumericalError(
                        '%s: an excursion from boundary state %s did not return to the regeneration set within '
                        'maxsteps = %g steps; the chain may not be positive recurrent, or K should be enlarged.'
                        % (caller, Dstates[d].tolist(), maxsteps), error_id='LINE:numerical:NonConvergence')
            totsteps += steps
            pathR[d, s] = Rsum
            pathE[d, s] = Esum
            pathHit[d, s] = posK[ia]
        wr[d] = pathR[d].mean(axis=0)
        we[d] = pathE[d].mean()
        Hn[d] = np.bincount(pathHit[d], minlength=nK) / nsamples_i
    simtime = time.perf_counter() - tsim

    # estimator (1)
    PKhat = Atil + F @ Hn
    piK = np.asarray(dtmc_solve(PKhat), dtype=float).ravel()
    piK = piK / piK.sum()
    num = piK @ (ar + F @ wr)
    den = float(piK @ (ae + F @ we))
    alpha = np.asarray(num / den, dtype=float).ravel()

    # delta-method confidence interval (linearization after (1))
    z = norminv((1.0 + conflevel) / 2.0)
    stderr = np.zeros(R)
    if nD > 0:
        G = np.linalg.inv(np.eye(nK) - PKhat + np.outer(np.ones(nK), piK))
        f = piK @ F
        for k in range(R):
            cvec = G @ (ar[:, k] - alpha[k] * ae + F @ (wr[:, k] - alpha[k] * we))
            v = 0.0
            for d in range(nD):
                Z = pathR[d, :, k] - alpha[k] * pathE[d] + cvec[pathHit[d]]
                v += f[d] ** 2 * np.var(Z, ddof=1) / nsamples_i
            stderr[k] = np.sqrt(v) / den
    halfwidth = z * stderr
    ci = np.column_stack([alpha - halfwidth, alpha + halfwidth])

    # plain truncation at the same center, for comparison
    if isctmc:
        QA = sparse.csr_matrix((tR, (tI, tJ)), shape=(nA, nA)).toarray()
        QA -= np.diag(QA.sum(axis=1))
        piT = np.asarray(ctmc_solve(QA), dtype=float).ravel()
    else:
        PT = PAA.toarray() + np.diag(np.asarray(PAD.sum(axis=1)).ravel())
        piT = np.asarray(dtmc_solve(PT), dtype=float).ravel()
    alphaTrunc = piT @ rA

    info = {
        'halfwidth': halfwidth,
        'stderr': stderr,
        'conflevel': conflevel,
        'piK': piK,
        'PK': PKhat,
        'D': Dstates,
        'nA': nA,
        'nK': nK,
        'nD': nD,
        'nsamples': nsamples_i,
        'steps': totsteps,
        'alphaTrunc': np.asarray(alphaTrunc).ravel(),
        'latime': latime,
        'simtime': simtime,
    }
    return alpha, ci, info


def dtmc_cosimla(A, K, trans: Callable, reward: Callable, nsamples: int = 1000, seed: int = 23000,
                 maxsteps: float = 1e7, conflevel: float = 0.95) -> Tuple[np.ndarray, np.ndarray, dict]:
    """
    Stationary expectation of a DTMC with a large or infinite state space by
    COSIMLA with a general regeneration set (Glynn and Zheng, WSC 2023).

    Args:
        A: (nA, d) array, one state of the center set per row.
        K: 0-based row indices (or a boolean mask over the rows) of A forming
            the regeneration set; non-empty.
        trans: ``Y, P = trans(x)``: for a state x of length d, the (m, d)
            successor states and their transition probabilities (summing to 1;
            a self-loop is a row equal to x). Must accept any reachable state.
        reward: ``r = reward(x)``: scalar or length-R array of rewards.
        nsamples: paths simulated from each boundary state (>= 2).
        seed: seed of the MT19937 stream (the global numpy RNG is untouched).
        maxsteps: cap on one excursion's length; reaching it raises
            LINE:numerical:NonConvergence rather than truncating silently.
        conflevel: confidence level of the interval.

    Returns:
        (alpha, ci, info): alpha is the length-R estimate of pi*r, ci the
        (R, 2) [lower, upper] delta-method interval, info a dict with
        halfwidth, stderr, conflevel, piK, PK, D, nA, nK, nD, nsamples, steps,
        alphaTrunc (plain truncation on the same center), latime, simtime.
    """
    return _cosimla(A, K, trans, reward, nsamples, seed, maxsteps, conflevel, False, 'dtmc_cosimla')


def ctmc_cosimla(A, K, trans: Callable, reward: Callable, nsamples: int = 1000, seed: int = 23000,
                 maxsteps: float = 1e7, conflevel: float = 0.95) -> Tuple[np.ndarray, np.ndarray, dict]:
    """
    Stationary expectation of a CTMC with a large or infinite state space by
    COSIMLA with a general regeneration set (Glynn and Zheng, WSC 2023),
    through the embedded jump chain with reward r/q and holding weight 1/q.

    Args:
        A, K, reward, nsamples, seed, maxsteps, conflevel: as in dtmc_cosimla.
        trans: ``Y, rates = trans(x)``: successor states and non-negative
            transition rates (a row equal to x is ignored).

    Returns:
        (alpha, ci, info) as in dtmc_cosimla; info['alphaTrunc'] is the
        stationary expectation of the generator truncated to A (arcs leaving A
        dropped), which is what SolverCTMC computes under a cutoff.
    """
    return _cosimla(A, K, trans, reward, nsamples, seed, maxsteps, conflevel, True, 'ctmc_cosimla')

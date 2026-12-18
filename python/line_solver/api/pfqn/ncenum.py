"""
Normalizing constant and mean measures by direct summation over the state
space of a mixed open/closed limited load-dependent network.

Port of MATLAB pfqn_ncenum.m. Queueing station i holding the occupancy vector
n_i, with total |n_i|, contributes

    f_i(n_i) = |n_i|! / prod_{j=1}^{|n_i|} a_i(j) * prod_r rho_ir^n_ir / n_ir!

with a_i(j) = mu[i, min(j, W) - 1] (held at its last column beyond W, all ones
when W = 0), rho_ir = L[i, r] on a closed chain and lambda[r] * L[i, r] on an
open one. The delay contributes prod_r Z[r]^n_0r / n_0r! over the closed
chains. The sum runs over every composition of each closed population across
the stations it visits (the delay included) and, on an open chain, over
n_ir = 0..cutoff[i, r]: the open state space is TRUNCATED there.

Within one station the open occupancies are summed first for every closed
total t, which is the same finite sum rearranged by distributivity; the closed
compositions are then enumerated jointly. No recursion in the population.

lG = log G(N) - log G(0), the closed-conditional constant pfqn_ncldmx reports.

Reference: F. Baskett, K. M. Chandy, R. R. Muntz, F. G. Palacios, "Open,
closed and mixed networks of queues with different classes of customers",
J. ACM 22(2):248-260, 1975.
"""

import itertools
from typing import Tuple

import numpy as np
from scipy.special import gammaln

from ..io.errors import LineInputError

__all__ = ['pfqn_ncenum']


def _bad(msg: str) -> None:
    raise LineInputError('pfqn_ncenum: ' + msg, error_id='LINE:input:Argument')


def _compositions(parts: int, total: int) -> np.ndarray:
    """All vectors of `parts` nonnegative integers summing to `total`, in the
    order MATLAB multichoose lists them (first coordinate ascending)."""
    if parts == 1:
        return np.array([[total]], dtype=int)
    rows = []
    for first in range(total + 1):
        for rest in _compositions(parts - 1, total - first):
            rows.append(np.concatenate(([first], rest)))
    return np.array(rows, dtype=int)


def pfqn_ncenum(lambda_, L, N, Z=None, mu=None, cutoff=None
                ) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Direct-summation normalizing constant of a mixed LLD network.

    Args:
        lambda_: Arrival rates (R,), zero on closed chains.
        L: Demands at the queueing stations (M x R).
        N: Populations (R,), inf on open chains.
        Z: Delay demands (R,).
        mu: Limited load-dependent scalings (M x W), W >= 0.
        cutoff: Open-chain truncation, scalar or (M x R); read on open chains only.

    Returns:
        (lG, XN, QN, QZ): log closed-conditional constant, chain throughputs
        (R,), queue lengths at the queueing stations (M x R), at the delay (R,).
    """
    L = np.atleast_2d(np.asarray(L, dtype=float))
    M, R = L.shape
    lam = np.asarray(lambda_, dtype=float).reshape(R)
    N = np.asarray(N, dtype=float).reshape(R)
    Z = np.zeros(R) if Z is None else np.asarray(Z, dtype=float).reshape(R)
    mu = np.zeros((M, 0)) if mu is None else np.asarray(mu, dtype=float)
    if mu.ndim == 1:
        mu = mu.reshape(M, -1)
    if cutoff is None:
        cutoff = np.inf
    cutoff = np.asarray(cutoff, dtype=float)
    if cutoff.ndim == 0:
        cutoff = float(cutoff) * np.ones((M, R))
    if cutoff.shape != (M, R):
        _bad('cutoff must be a scalar or an %d x %d matrix (stations x chains).' % (M, R))
    if mu.shape[0] != M:
        _bad('mu must have one row per queueing station (%d).' % M)
    if np.any(L < 0) or np.any(Z < 0) or np.any(lam < 0) or np.any(mu <= 0):
        _bad('pfqn_ncenum requires nonnegative demands, think times and arrival rates, '
                   'and positive load-dependent scalings.')

    is_open = np.isinf(N)
    if np.any(lam[~is_open] > 0):
        _bad('An arrival rate cannot be specified on a closed chain.')
    Nc = np.where(is_open, 0.0, N)
    if np.any(Nc < 0) or np.any(np.abs(Nc - np.round(Nc)) > 0):
        _bad('pfqn_ncenum requires nonnegative integer closed populations.')
    Nc = np.round(Nc).astype(int)

    rho = L.copy()
    rho[:, is_open] = L[:, is_open] * lam[is_open][None, :]
    open_active = (rho > 0) & is_open[None, :]
    cut_act = cutoff[open_active]
    if np.any(~np.isfinite(cut_act)) or np.any(cut_act < 0):
        _bad('Method enum truncates every open chain at options.cutoff jobs per station and chain, '
                   'and this model has an open chain with a non-finite cutoff. Set options.cutoff to a finite value.')
    cutoff = np.where(open_active, np.round(np.where(np.isfinite(cutoff), cutoff, 0)), 0).astype(int)

    Ntot = int(np.sum(Nc))
    with np.errstate(divide='ignore'):
        logrho = np.where(rho > 0, np.log(np.where(rho > 0, rho, 1.0)), 0.0)

    # Per station: sum the open box for every closed total t = 0..Ntot
    W = mu.shape[1]
    logPhi = np.zeros((M, Ntot + 1))
    Eopen = np.zeros((M, Ntot + 1, R))
    Erate = np.zeros((M, Ntot + 1))
    for i in range(M):
        oi = np.flatnonzero(open_active[i, :])
        if len(oi) == 0:
            mbox = np.zeros((1, 0), dtype=int)
        else:
            axes = [np.arange(cutoff[i, r] + 1) for r in oi]
            mbox = np.array(list(itertools.product(*axes)), dtype=int).reshape(-1, len(oi))
        s = mbox.sum(axis=1)
        logp = mbox @ logrho[i, oi] - gammaln(mbox + 1).sum(axis=1) if len(oi) else np.zeros(1)
        nmax = Ntot + int(s.max())
        if W == 0:
            a = np.ones(nmax)
        else:
            a = mu[i, np.minimum(np.arange(1, nmax + 1), W) - 1]
        logA = np.concatenate(([0.0], np.cumsum(np.log(a))))
        for t in range(Ntot + 1):
            n = t + s
            lw = gammaln(n + 1) - logA[n] + logp
            lmax = lw.max()
            w = np.exp(lw - lmax)
            sw = w.sum()
            logPhi[i, t] = lmax + np.log(sw)
            for k, r in enumerate(oi):
                Eopen[i, t, r] = w @ mbox[:, k] / sw
            if t >= 1:
                Erate[i, t] = w @ (a[n - 1] / n) / sw

    # Closed compositions per chain over the stations it visits plus the delay
    closedR = [r for r in range(R) if not is_open[r] and Nc[r] > 0]
    comp, pre = [], []
    for r in closedR:
        sup = list(np.flatnonzero(rho[:, r] > 0))
        if Z[r] > 0:
            sup.append(M)
        if not sup:
            _bad('Closed chain %d has a positive population but no station with '
                       'positive demand.' % (r + 1))
        Kc = _compositions(len(sup), int(Nc[r]))
        full = np.zeros((Kc.shape[0], M + 1), dtype=int)
        full[:, sup] = Kc
        lwr = np.concatenate((logrho[:, r], [np.log(Z[r]) if Z[r] > 0 else 0.0]))
        comp.append(full)
        pre.append(full @ lwr - gammaln(full + 1).sum(axis=1))

    # Joint enumeration: chain 1 vectorized, the others by odometer
    G = 0.0
    ref = -np.inf
    QC = np.zeros((M + 1, R))
    QO = np.zeros((M, R))
    XR = np.zeros((M, R))
    nC = len(closedR)
    if nC == 0:
        others = [()]
    else:
        others = itertools.product(*[range(c.shape[0]) for c in comp[1:]])
    for idx in others:
        if nC == 0:
            tot = np.zeros((1, M), dtype=int)
            lw = np.zeros(1)
        else:
            tot = comp[0][:, :M].copy()
            lw = pre[0].copy()
            for c, j in enumerate(idx, start=1):
                tot += comp[c][j, :M][None, :]
                lw += pre[c][j]
        for i in range(M):
            lw = lw + logPhi[i, tot[:, i]]
        bmax = lw.max()
        if bmax > ref:
            scale = np.exp(ref - bmax) if np.isfinite(ref) else 0.0
            G *= scale
            QC *= scale
            QO *= scale
            XR *= scale
            ref = bmax
        w = np.exp(lw - ref)
        sw = w.sum()
        G += sw
        for c, r in enumerate(closedR):
            if c == 0:
                kr = comp[0]
                QC[:, r] += w @ kr
            else:
                row = comp[c][idx[c - 1], :]
                kr = np.repeat(row[None, :], len(w), axis=0)
                QC[:, r] += sw * row
            for i in range(M):
                if rho[i, r] > 0:
                    XR[i, r] += w @ (kr[:, i] * Erate[i, tot[:, i]])
        for i in range(M):
            for r in np.flatnonzero(open_active[i, :]):
                QO[i, r] += w @ Eopen[i, tot[:, i], r]

    lGN = ref + np.log(G)
    lG0 = float(np.sum(logPhi[:, 0]))
    lG = float(lGN - lG0)

    QN = np.zeros((M, R))
    QZ = np.zeros(R)
    XN = np.zeros(R)
    for r in closedR:
        QN[:, r] = QC[:M, r] / G
        QZ[r] = QC[M, r] / G
    QN[:, is_open] = QO[:, is_open] / G
    QZ[is_open] = lam[is_open] * Z[is_open]
    XN[is_open] = lam[is_open]
    for r in closedR:
        if Z[r] > 0:
            XN[r] = QZ[r] / Z[r]
        else:
            istar = int(np.argmax(rho[:, r]))
            XN[r] = XR[istar, r] / G / L[istar, r]
    return lG, XN, QN, QZ

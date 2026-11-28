"""OQNRC: approximate MVA for open queueing networks with restricted capacity.

Port of MATLAB ``pfqn_oqnrc.m``; see it for the full description.
"""

from typing import NamedTuple

import numpy as np

from ..io.errors import LineInputError, LineNumericalError

__all__ = ['pfqn_oqnrc', 'PfqnOqnrcResult']


class PfqnOqnrcResult(NamedTuple):
    Q: np.ndarray
    T: np.ndarray
    U: np.ndarray
    R: np.ndarray
    X: np.ndarray
    Qext: np.ndarray
    Ploss: np.ndarray
    iter: int


def pfqn_oqnrc(lam, A, S, SCV, nservers, isps, pool, Ncap, waitq=True,
               tol: float = 1e-8, iter_max: int = 1000) -> PfqnOqnrcResult:
    """Approximate MVA of R. Buitenhek, G.-J. van Houtum, H. Zijm (1997).

    Open network whose inner system holds at most ``Ncap[g]`` jobs of the
    classes in token pool ``g``. Blocked arrivals wait outside (``waitq``,
    the paper) or are lost. Each pool is a closed token chain with a
    load-dependent synchronization station, nu(1) = lam_g/q_g,
    q_g = 1 - lam_g/TH_g^C(N_g) (q_g = 1 when arrivals are lost), solved by
    the approximate MVA recursion of the paper's Appendix.

    Args:
        lam: external arrival rate of each class (R,).
        A: arrival rate of class r at station m (M, R).
        S: mean service time (M, R).
        SCV: squared coefficient of variation of the service time (M, R).
        nservers: servers per station, inf at a delay (M,).
        isps: True at processor-sharing stations (M,).
        pool: token pool of each class, 0-based (R,).
        Ncap: tokens of each pool (G,).
        waitq: True when blocked arrivals wait, False when they are lost.
        tol, iter_max: multi-pool fixed point controls.

    Returns:
        PfqnOqnrcResult (Q, T, U, R as (M, R); X, Qext, Ploss as (R,); iter).
    """
    lam = np.asarray(lam, dtype=float).ravel()
    A = np.atleast_2d(np.asarray(A, dtype=float))
    S = np.atleast_2d(np.asarray(S, dtype=float))
    SCV = np.atleast_2d(np.asarray(SCV, dtype=float))
    nservers = np.asarray(nservers, dtype=float).ravel()
    isps = np.asarray(isps, dtype=bool).ravel()
    pool = np.asarray(pool, dtype=int).ravel()
    Ncap = np.asarray(Ncap, dtype=float).ravel()
    M, R = A.shape
    G = Ncap.size
    if np.any(Ncap < 1) or np.any(Ncap != np.round(Ncap)):
        raise LineInputError('pfqn_oqnrc: Every token pool needs a positive integer number of tokens.',
                             error_id='LINE:input:Argument')
    Ncap = Ncap.astype(int)
    lamg = np.array([lam[pool == g].sum() for g in range(G)])
    if np.any(lamg <= 0):
        raise LineInputError('pfqn_oqnrc: Every token pool needs a positive arrival rate.',
                             error_id='LINE:input:Argument')

    isdelay = np.isinf(nservers)
    D = np.zeros((M, G)); V = np.zeros((M, G)); ES = np.zeros((M, G)); ESrem = np.zeros((M, G))
    for g in range(G):
        cls = np.where(pool == g)[0]
        for m in range(M):
            a = A[m, cls]
            if a.sum() <= 0:
                continue
            V[m, g] = a.sum() / lamg[g]
            D[m, g] = (a * S[m, cls]).sum() / lamg[g]
            ES[m, g] = D[m, g] / V[m, g]
            if not isdelay[m] and ES[m, g] > 0:
                c = nservers[m]
                ES2 = (a * (1 + SCV[m, cls]) * S[m, cls] ** 2).sum() / a.sum()
                ESrem[m, g] = (c - 1) / (c + 1) * ES[m, g] / c + 2 / (c + 1) * (1 / c) * ES2 / (2 * ES[m, g])
    cs = dict(lam=lamg, D=D, V=V, ES=ES, ESrem=ESrem, S=S, pool=pool,
              nservers=nservers, isdelay=isdelay, isps=isps)

    q = np.ones(G)
    THC = [None] * G
    it = 0
    if waitq:
        for it in range(1, int(iter_max) + 1):
            qnew = q.copy()
            for g in range(G):
                hasSync = np.ones(G, dtype=bool)
                hasSync[g] = False
                TH, stride, _ = _oqnrc_lattice(cs, Ncap, hasSync, q, False)
                base = sum(Ncap[h] * stride[h] for h in range(G) if h != g)
                THC[g] = TH[base + np.arange(1, Ncap[g] + 1) * stride[g], g]
                if lamg[g] >= THC[g][-1] * (1 - 1e-12):
                    raise LineNumericalError(
                        'pfqn_oqnrc: Token pool %d is unstable: its arrival rate %g is not below the throughput %g '
                        'of the region holding N=%d tokens, so the queue of waiting arrivals grows without bound.'
                        % (g + 1, lamg[g], THC[g][-1], Ncap[g]), error_id='LINE:numerical:Instability')
                qnew[g] = 1 - lamg[g] / THC[g][-1]
            delta = np.max(np.abs(qnew - q))
            q = qnew
            if G == 1 or delta < tol:
                break

    TH, _, ETr = _oqnrc_lattice(cs, Ncap, np.ones(G, dtype=bool), q, True)
    THN = TH[-1, :]

    Xg = np.zeros(G); Qg = np.zeros(G); Pg = np.zeros(G)
    for g in range(G):
        if waitq:
            Xg[g] = lamg[g]
            pik = np.cumprod(np.concatenate(([1.0], lamg[g] / THC[g])))
            rho = lamg[g] / THC[g][-1]
            Z = pik[:-1].sum() + pik[-1] / (1 - rho)
            Qg[g] = pik[-1] * rho / (1 - rho) ** 2 / Z
        else:
            Xg[g] = THN[g]
            Pg[g] = max(0.0, 1 - THN[g] / lamg[g])
    Q = np.zeros((M, R)); T = np.zeros((M, R)); U = np.zeros((M, R)); Rt = np.zeros((M, R))
    X = np.zeros(R); Qext = np.zeros(R); Ploss = np.zeros(R)
    for r in range(R):
        g = pool[r]
        T[:, r] = A[:, r] * Xg[g] / lamg[g]
        Q[:, r] = THN[g] * A[:, r] / lamg[g] * ETr[:, r]
        X[r] = lam[r] * Xg[g] / lamg[g]
        Qext[r] = Qg[g] * lam[r] / lamg[g]
        Ploss[r] = Pg[g]
    for m in range(M):
        U[m, :] = T[m, :] * S[m, :] / (1.0 if isdelay[m] else nservers[m])
    pos = T > 0
    Rt[pos] = Q[pos] / T[pos]
    return PfqnOqnrcResult(Q, T, U, Rt, X, Qext, Ploss, it)


def _oqnrc_lattice(cs, Npop, hasSync, q, wantET):
    """Approximate MVA over the population lattice 0..Npop (pool 0 fastest).

    Returns (TH, stride, ETr): chain throughputs at every lattice point, the
    mixed-radix strides and, when wantET, per-class residence times at Npop.
    """
    D, V, ES, ESrem, S = cs['D'], cs['V'], cs['ES'], cs['ESrem'], cs['S']
    lamg, pool, c = cs['lam'], cs['pool'], cs['nservers']
    isdelay, isps = cs['isdelay'], cs['isps']
    M, G = D.shape
    Rn = pool.size
    dims = np.asarray(Npop, dtype=int) + 1
    stride = np.concatenate(([1], np.cumprod(dims[:-1]))).astype(int)
    P = int(np.prod(dims))
    cfin = c[~isdelay]
    cmax = int(max([1] + list(cfin)))
    pm = np.zeros((P, M, cmax)); pm[0, :, 0] = 1.0
    Qh = np.zeros((P, M, G)); ELh = np.zeros((P, M, G))
    sp0 = np.ones((P, G)); sQ = np.zeros((P, G)); sL = np.zeros((P, G))
    TH = np.zeros((P, G))
    ETr = np.zeros((M, Rn))
    n = np.zeros(G, dtype=int)
    for idx in range(1, P):
        rr = idx
        for g in range(G - 1, -1, -1):
            n[g] = rr // stride[g]
            rr -= n[g] * stride[g]
        for g in range(G):
            if n[g] == 0:
                continue
            prev = idx - stride[g]
            Qall = Qh[prev].sum(axis=1)
            ELall = ELh[prev].sum(axis=1)
            den = 0.0
            for m in range(M):
                if V[m, g] <= 0:
                    continue
                if isdelay[m]:
                    base, fac = 0.0, 1.0
                elif isps[m]:
                    base, fac = 0.0, 1 + (Qall[m] + ELall[m]) / c[m]
                else:
                    base = (Qh[prev, m, :] * ESrem[m, :]).sum() + (ELh[prev, m, :] * ES[m, :]).sum() / c[m]
                    fac = 1.0
                den += V[m, g] * (base + fac * ES[m, g])
                if wantET and idx == P - 1:
                    for r in np.where(pool == g)[0]:
                        ETr[m, r] = base + fac * S[m, r]
            if hasSync[g]:
                den += (sL[prev, g] + sQ[prev, g] + sp0[prev, g] * q[g]) / lamg[g]
            TH[idx, g] = n[g] / den
        for m in range(M):
            if isdelay[m]:
                continue
            cm = int(c[m])
            for h in range(G):
                if n[h] == 0 or D[m, h] <= 0:
                    continue
                prev = idx - stride[h]
                Qp = Qh[prev, m, :].sum()
                ELp = ELh[prev, m, :].sum()
                coef = D[m, h] * TH[idx, h]
                Qh[idx, m, h] = coef / cm * (Qp + pm[prev, m, cm - 1])
                ELh[idx, m, h] = coef / cm * (ELp + Qp)
                for l in range(1, cm):
                    pm[idx, m, l] += coef / l * pm[prev, m, l - 1]
            pm[idx, m, 0] = max(0.0, 1 - pm[idx, m, 1:cm].sum() - Qh[idx, m, :].sum())
        for g in range(G):
            if hasSync[g] and n[g] > 0:
                prev = idx - stride[g]
                ETs = (sL[prev, g] + sQ[prev, g] + sp0[prev, g] * q[g]) / lamg[g]
                sQ[idx, g] = min(1.0, TH[idx, g] / lamg[g] * (sQ[prev, g] + sp0[prev, g] * q[g]))
                sL[idx, g] = TH[idx, g] * ETs
                sp0[idx, g] = 1 - sQ[idx, g]
    return TH, stride, ETr

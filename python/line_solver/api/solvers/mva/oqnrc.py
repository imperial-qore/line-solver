"""OQNRC handler for SolverMVA (Buitenhek-van Houtum-Zijm approximate MVA for
open queueing networks with restricted capacity).

Ports of MATLAB ``oqnrc_scope_reason.m`` and ``solver_oqnrc.m``.
"""

import time
from types import SimpleNamespace

import numpy as np

from ...io.errors import LineUnsupportedError
from ...sn.network_struct import NodeType
from .handler import SolverMVAReturn

__all__ = ['oqnrc_scope_reason', 'solver_oqnrc']

_WAITQ = -1
_DROP = 1


def _name(x) -> str:
    return getattr(x, 'name', str(x))


def _station_name(sn, i) -> str:
    return sn.nodenames[int(np.asarray(sn.stationToNode).ravel()[i])]


def _is_source(sn):
    s2n = np.asarray(sn.stationToNode).ravel().astype(int)
    return np.array([sn.nodetype[int(n)] == NodeType.SOURCE for n in s2n])


def oqnrc_scope_reason(sn):
    """(reason, kind, pool, Ncap, waitq) for method 'oqnrc'; reason '' when in scope.

    pool gives the 0-based token pool of each class, Ncap the tokens of each
    pool and waitq is True for the WAITQ drop rule (False for DROP). Mirrors
    MATLAB oqnrc_scope_reason.
    """
    alt = ' Use SolverCTMC, SolverLDES or SolverJMT instead.'
    K = int(sn.nclasses)

    def no(reason, kind):
        return reason, kind, None, None, True

    F = int(getattr(sn, 'nregions', 0) or 0)
    if F == 0:
        return no('OQNRC needs a finite capacity region (addRegion) holding the inner system.' + alt, 'Region')
    if F != 1:
        return no('OQNRC supports a single finite capacity region; this model has %d.%s' % (F, alt), 'Region')
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if np.any(np.isfinite(njobs)):
        return no('OQNRC is defined for open networks only; this model has a closed class.' + alt, 'ClosedClass')
    if any(_name(t) in ('FORK', 'JOIN') for t in sn.nodetype):
        return no('OQNRC does not support fork-join.' + alt, 'Fork')
    if int(sn.nstateful) != int(sn.nstations):
        return no('OQNRC supports networks whose stateful nodes are all stations (Source, queues and delays).'
                  + alt, 'Node')
    for f in ('lldscaling', 'cdscaling', 'jdscaling'):
        v = getattr(sn, f, None)
        if v is not None and np.size(v) > 0:
            return no('OQNRC does not support load-, class- or joint-dependent service.' + alt, 'LoadDependence')
    M = int(sn.nstations)
    issource = _is_source(sn)
    members = np.asarray(sn.regionmembers[0], dtype=bool).ravel()
    cap = np.asarray(sn.cap, dtype=float).ravel()
    for i in range(M):
        if issource[i]:
            continue
        sched = _name(sn.sched.get(i))
        if sched not in ('FCFS', 'PS', 'INF'):
            return no('OQNRC supports FCFS, PS and INF stations; station %s is %s.%s'
                      % (_station_name(sn, i), sched, alt), 'Scheduling')
        if np.isfinite(cap[i]) and sched != 'INF':
            return no('OQNRC models the region cap only; station %s also has a finite buffer (setCapacity).%s'
                      % (_station_name(sn, i), alt), 'FiniteCapacity')
        if not members[i]:
            return no("OQNRC needs the region to hold every station but the Source; station %s is outside it.%s"
                      % (_station_name(sn, i), alt), 'Region')
    if np.any(members[issource]):
        return no('OQNRC cannot place the Source inside the region.' + alt, 'Region')
    maxmem = getattr(sn, 'regionmaxmem', None)
    if maxmem is not None and len(maxmem) > 0 and maxmem[0] is not None:
        mm = np.asarray(maxmem[0], dtype=float).ravel()
        if np.any(mm[members[:mm.size]] != -1):
            return no('OQNRC does not support a region memory budget (setGlobalMaxMemory).' + alt, 'Region')
    rule = np.asarray(sn.regionrule, dtype=float).reshape(F, -1)[0, :K]
    if np.all(rule == _WAITQ):
        waitq = True
    elif np.all(rule == _DROP):
        waitq = False
    else:
        return no("OQNRC needs the same drop rule on every class of the region, either WAITQ (the paper's "
                  'external queue) or DROP (loss).' + alt, 'Region')
    reg = np.asarray(sn.region[0], dtype=float)
    row = reg[int(np.where(members)[0][0]), :]
    ccap = row[:K]
    gcap = row[K]
    lc = getattr(sn, 'regionlincon', None)
    lincon = lc is not None and len(lc) > 0 and lc[0] is not None and np.size(lc[0][0]) > 0
    if lincon:
        Acon = np.atleast_2d(np.asarray(lc[0][0], dtype=float))
        bcon = np.asarray(lc[0][1], dtype=float).ravel()
        if gcap != -1 or np.any(ccap != -1):
            return no('OQNRC supports linear constraints only without a global or per-class cap on the same region.'
                      + alt, 'Region')
        if (np.any((Acon != 0) & (Acon != 1)) or np.any(Acon.sum(axis=0) != 1) or np.any(Acon.sum(axis=1) == 0)
                or np.any(bcon < 1) or np.any(bcon != np.round(bcon))):
            return no('OQNRC supports linear constraints only as a partition of the classes into groups with unit '
                      'weights and a positive integer cap per group (dedicated token pools).' + alt, 'Region')
        pool = np.argmax(Acon, axis=0).astype(int)
        Ncap = bcon.astype(int)
    elif gcap > 0 and np.all(ccap == -1):
        pool = np.zeros(K, dtype=int)
        Ncap = np.array([int(gcap)])
    elif gcap == -1 and np.all(ccap > 0):
        pool = np.arange(K, dtype=int)
        Ncap = ccap.astype(int)
    else:
        return no('OQNRC needs either a global cap alone (setGlobalMaxJobs) or a per-class cap on every class '
                  '(setClassMaxJobs), not both and not a partial set.' + alt, 'Region')
    chains = np.atleast_2d(np.asarray(sn.chains))
    for c in range(int(sn.nchains)):
        inchain = np.where(chains[c, :] > 0)[0]
        if np.unique(pool[inchain]).size > 1:
            return no('OQNRC needs class switching to stay within one token pool; a chain here switches between '
                      'classes with separate caps.' + alt, 'ClassSwitch')
    src = int(np.where(issource)[0][0])
    rates = np.asarray(sn.rates, dtype=float).reshape(M, -1)
    for g in range(Ncap.size):
        lam = rates[src, pool == g]
        lam = np.where(np.isnan(lam), 0.0, lam)
        if lam.sum() <= 0:
            return no('OQNRC needs a positive arrival rate into every token pool; pool %d has none.%s'
                      % (g + 1, alt), 'Structure')
    return '', '', pool, Ncap, waitq


def solver_oqnrc(sn, tol: float = 1e-8, iter_max: int = 1000):
    """Run pfqn_oqnrc on sn; returns (SolverMVAReturn, fcr namespace).

    fcr carries the region pseudo-row (1 x K): QNfcr (jobs in the region plus
    those waiting to enter), TNfcr (carried throughput), RNfcr, DropRateNfcr,
    Ploss and Qext. Mirrors MATLAB solver_oqnrc.
    """
    from ...pfqn.oqnrc import pfqn_oqnrc
    t0 = time.time()
    reason, kind, pool, Ncap, waitq = oqnrc_scope_reason(sn)
    if reason:
        raise LineUnsupportedError('solver_oqnrc: ' + reason, error_id='LINE:unsupported:' + kind)
    M = int(sn.nstations)
    K = int(sn.nclasses)
    issource = _is_source(sn)
    src = int(np.where(issource)[0][0])
    inner = np.where(~issource)[0]
    rates = np.asarray(sn.rates, dtype=float).reshape(M, K)
    lam = rates[src, :].copy()
    lam[np.isnan(lam)] = 0.0
    s2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    chains = np.atleast_2d(np.asarray(sn.chains))
    A = np.zeros((M, K))
    for c in range(int(sn.nchains)):
        inchain = np.where(chains[c, :] > 0)[0]
        Vc = np.asarray(sn.visits[c], dtype=float)
        vref = Vc[s2sf[src], inchain].sum()
        if vref <= 0:
            continue
        lamc = lam[inchain].sum()
        for r in inchain:
            A[:, r] = lamc * Vc[s2sf, r] / vref
    with np.errstate(divide='ignore', invalid='ignore'):
        S = 1.0 / rates
    S[~np.isfinite(S)] = 0.0
    SCV = np.asarray(sn.scv, dtype=float).reshape(M, K).copy()
    SCV[~np.isfinite(SCV)] = 1.0
    nservers = np.asarray(sn.nservers, dtype=float).ravel().copy()
    sched = [_name(sn.sched.get(i)) for i in range(M)]
    nservers[[s == 'INF' for s in sched]] = np.inf
    isps = np.array([s == 'PS' for s in sched])
    res = pfqn_oqnrc(lam, A[inner, :], S[inner, :], SCV[inner, :], nservers[inner], isps[inner],
                     pool, Ncap, waitq, tol, iter_max)
    Q = np.zeros((M, K)); U = np.zeros((M, K)); R = np.zeros((M, K)); T = np.zeros((M, K))
    Q[inner, :] = res.Q; U[inner, :] = res.U; R[inner, :] = res.R; T[inner, :] = res.T
    T[src, :] = lam
    nch = int(sn.nchains)
    X = np.zeros((1, nch)); C = np.zeros((1, nch))
    for c in range(nch):
        inchain = np.where(chains[c, :] > 0)[0]
        X[0, c] = res.X[inchain].sum()
        if X[0, c] > 0:
            C[0, c] = Q[:, inchain].sum() / X[0, c]
    QNfcr = res.Q.sum(axis=0) + res.Qext
    RNfcr = np.zeros(K)
    pos = res.X > 0
    RNfcr[pos] = QNfcr[pos] / res.X[pos]
    fcr = SimpleNamespace(QNfcr=QNfcr.reshape(1, K), TNfcr=res.X.reshape(1, K), RNfcr=RNfcr.reshape(1, K),
                          DropRateNfcr=(lam * res.Ploss).reshape(1, K), Ploss=res.Ploss, Qext=res.Qext)
    ret = SolverMVAReturn(Q=Q, U=U, R=R, T=T, C=C, X=X, lG=np.nan, runtime=time.time() - t0,
                          method='oqnrc', it=res.iter)
    return ret, fcr

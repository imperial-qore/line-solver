"""MVABLO handler for SolverMVA (Akyildiz MVA for BAS blocking).

Ports of MATLAB ``mvablo_scope_reason.m`` and ``solver_mvablo.m``.
"""

import time

import numpy as np

from ...io.errors import LineUnsupportedError
from ...io.logging import line_warning
from .handler import SolverMVAReturn

__all__ = ['mvablo_scope_reason', 'mva_supports_mvablo', 'solver_mvablo']

_BAS = 2  # DropStrategy.BAS


def _name(x) -> str:
    return getattr(x, 'name', str(x))


def _station_name(sn, i) -> str:
    return sn.nodenames[int(np.asarray(sn.stationToNode).ravel()[i])]


def _droprule(sn) -> np.ndarray:
    M = int(sn.nstations)
    dr = getattr(sn, 'droprule', None)
    out = -np.ones(M, dtype=int)
    if dr is None:
        return out
    if isinstance(dr, dict):
        for i, v in dr.items():
            v = next(iter(v.values())) if isinstance(v, dict) else np.atleast_1d(v)[0]
            out[int(i)] = int(getattr(v, 'value', v))
        return out
    arr = np.asarray(dr)
    if arr.size == 0:
        return out
    arr = arr.reshape(M, -1)
    return np.array([int(getattr(x, 'value', x)) for x in arr[:, 0]])


def mvablo_scope_reason(sn):
    """(reason, kind): why method 'mvablo' cannot solve sn, or ('', '') when it can.

    Scope: a closed single-class network of single-server FCFS queues with
    exponential service and finite capacities under Blocking-After-Service,
    plus INF delays (a LINE extension). Every buffer that can bind must block
    its feeders BAS-style, declared on itself or on a feeder, and no delay may
    feed one. Mirrors MATLAB mvablo_scope_reason.
    """
    alt = ' Use SolverCTMC or SolverJMT instead.'
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if np.any(np.isinf(njobs)):
        return 'MVABLO is defined for closed networks only; this model has an open class.' + alt, 'OpenClass'
    if sn.nclasses != 1 or sn.nchains != 1:
        return ('MVABLO supports a single closed class; this model has %d classes '
                '(class switching included).%s' % (sn.nclasses, alt)), 'MultiClass'
    if sn.nclosedjobs <= 0:
        return 'MVABLO requires a positive closed population.' + alt, 'ClosedClass'
    if any(_name(t) in ('FORK', 'JOIN') for t in sn.nodetype):
        return 'MVABLO does not support fork-join.' + alt, 'Fork'
    if int(sn.nstateful) != int(sn.nstations):
        return ('MVABLO supports networks whose stateful nodes are all stations (queues and '
                'delays).' + alt), 'Node'
    for f in ('lldscaling', 'cdscaling', 'jdscaling'):
        v = getattr(sn, f, None)
        if v is not None and np.size(v) > 0:
            return 'MVABLO does not support load-, class- or joint-dependent service.' + alt, 'LoadDependence'
    M = int(sn.nstations)
    sched = [_name(sn.sched.get(i)) for i in range(M)]
    isdelay = np.array([s == 'INF' for s in sched])
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    procid = np.asarray(sn.procid, dtype=object).reshape(M, -1)
    for i in range(M):
        if not isdelay[i] and sched[i] != 'FCFS':
            return ('MVABLO supports FCFS queues and INF delays; station %s is %s.%s'
                    % (_station_name(sn, i), sched[i], alt)), 'Scheduling'
        if not isdelay[i] and nservers[i] != 1:
            return ('MVABLO supports single-server queues; station %s has %d servers.%s'
                    % (_station_name(sn, i), int(nservers[i]), alt)), 'MultiServer'
        if _name(procid[i, 0]) != 'EXP':
            return ('MVABLO requires exponential service; station %s is not exponential.%s'
                    % (_station_name(sn, i), alt)), 'Distribution'
    N = float(sn.nclosedjobs)
    cap = np.asarray(sn.cap, dtype=float).ravel()
    rt = np.asarray(sn.rt, dtype=float)
    s2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    dr = _droprule(sn)
    for i in range(M):
        if isdelay[i] or not np.isfinite(cap[i]) or cap[i] >= N:
            continue
        isbas = dr[i] == _BAS or any(dr[j] == _BAS and rt[s2sf[j], s2sf[i]] > 0 for j in range(M))
        if not isbas:
            return ('MVABLO models Blocking-After-Service only; the finite buffer of station %s '
                    'has no BAS drop rule.%s' % (_station_name(sn, i), alt)), 'FiniteCapacity'
        for j in range(M):
            if isdelay[j] and rt[s2sf[j], s2sf[i]] > 0:
                return ('MVABLO cannot block a delay: %s feeds the finite buffer of %s.%s'
                        % (_station_name(sn, j), _station_name(sn, i), alt)), 'Delay'
    return '', ''


def mva_supports_mvablo(sn, method):
    """(ok, reason) for 'mvablo'. Mirrors MATLAB SolverMVA.supportsMvablo."""
    if method != 'mvablo':
        return True, ''
    reason, _ = mvablo_scope_reason(sn)
    return reason == '', reason


def solver_mvablo(sn, tol: float = 1e-4, iter_max: int = 1000) -> SolverMVAReturn:
    """Run pfqn_mvablo on sn and assemble the station metrics.

    Results are the paper's: QLen is k_i of eq. (3) and RespT the per-visit
    residence time t_i, blocking included. The paper counts a blocked job at
    the station holding it, whereas LINE's CTMC/JMT/LDES count it at the full
    destination; BT is a calibration device that grows with the population and
    is NOT used to move jobs across. Mirrors MATLAB solver_mvablo.
    """
    from ...pfqn.mvablo import pfqn_mvablo
    t0 = time.time()
    reason, kind = mvablo_scope_reason(sn)
    if reason:
        raise LineUnsupportedError('solver_mvablo: ' + reason, error_id='LINE:unsupported:' + kind)
    M = int(sn.nstations)
    isdelay = np.array([_name(sn.sched.get(i)) == 'INF' for i in range(M)])
    S = 1.0 / np.asarray(sn.rates, dtype=float).reshape(M, -1)[:, 0]
    K = np.asarray(sn.cap, dtype=float).ravel().copy()
    K[isdelay] = np.inf
    rt = np.asarray(sn.rt, dtype=float)
    s2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    P = rt[np.ix_(s2sf, s2sf)]
    N = int(round(float(sn.nclosedjobs)))
    res = pfqn_mvablo(N, S, P, K, isdelay, tol, iter_max)
    if not res.converged:
        line_warning('solver_mvablo',
                     'MVABLO exhausted iter_max=%d passes at one population without meeting every '
                     'capacity (the deadlock outcome of the paper); results are not converged.' % iter_max)
    Q = res.Q
    T = res.X.copy()
    R = res.R
    ref = int(np.asarray(sn.refstat).ravel()[0])
    X = T[ref]
    return SolverMVAReturn(Q=Q.reshape(M, 1), U=res.U.reshape(M, 1), R=R.reshape(M, 1),
                           T=T.reshape(M, 1), C=np.array([[N / X]]), X=np.array([[X]]),
                           lG=np.nan, runtime=time.time() - t0, method='mvablo', it=res.iter)

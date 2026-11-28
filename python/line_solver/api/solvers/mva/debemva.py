"""debeMVA handler for SolverMVA (de Nitto Persone-Di Lonardo MVA for finite BAS buffers).

Ports of MATLAB ``debemva_scope_reason.m`` and ``solver_debemva.m``.
"""

import time

import numpy as np

from ...io.errors import LineUnsupportedError
from ...io.logging import line_warning
from .handler import SolverMVAReturn
from .mvablo import _BAS, _name, _station_name, _droprule

__all__ = ['debemva_scope_reason', 'mva_supports_debemva', 'solver_debemva']


def debemva_scope_reason(sn):
    """(reason, kind): why method 'debemva' cannot solve sn, or ('', '') when it can.

    Scope: a closed single-class network of single-server FCFS queues with
    exponential service and finite capacities under Blocking-After-Service,
    plus delays of any service distribution, which may feed a finite buffer
    but may not have a binding capacity themselves. Every buffer that can bind
    must block its feeders BAS-style, declared on itself or on a feeder.
    Mirrors MATLAB debemva_scope_reason.
    """
    alt = ' Use SolverCTMC or SolverJMT instead.'
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if np.any(np.isinf(njobs)):
        return 'debeMVA is defined for closed networks only; this model has an open class.' + alt, 'OpenClass'
    if sn.nclasses != 1 or sn.nchains != 1:
        return ('debeMVA supports a single closed class; this model has %d classes '
                '(class switching included).%s' % (sn.nclasses, alt)), 'MultiClass'
    if sn.nclosedjobs <= 0:
        return 'debeMVA requires a positive closed population.' + alt, 'ClosedClass'
    if any(_name(t) in ('FORK', 'JOIN') for t in sn.nodetype):
        return 'debeMVA does not support fork-join.' + alt, 'Fork'
    if int(sn.nstateful) != int(sn.nstations):
        return ('debeMVA supports networks whose stateful nodes are all stations (queues and '
                'delays).' + alt), 'Node'
    for f in ('lldscaling', 'cdscaling', 'jdscaling'):
        v = getattr(sn, f, None)
        if v is not None and np.size(v) > 0:
            return 'debeMVA does not support load-, class- or joint-dependent service.' + alt, 'LoadDependence'
    M = int(sn.nstations)
    sched = [_name(sn.sched.get(i)) for i in range(M)]
    isdelay = np.array([s == 'INF' for s in sched])
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    procid = np.asarray(sn.procid, dtype=object).reshape(M, -1)
    for i in range(M):
        if not isdelay[i] and sched[i] != 'FCFS':
            return ('debeMVA supports FCFS queues and INF delays; station %s is %s.%s'
                    % (_station_name(sn, i), sched[i], alt)), 'Scheduling'
        if not isdelay[i] and nservers[i] != 1:
            return ('debeMVA supports single-server queues; station %s has %d servers.%s'
                    % (_station_name(sn, i), int(nservers[i]), alt)), 'MultiServer'
        if not isdelay[i] and _name(procid[i, 0]) != 'EXP':
            return ('debeMVA requires exponential service at queues; station %s is not '
                    'exponential.%s' % (_station_name(sn, i), alt)), 'Distribution'
    N = float(sn.nclosedjobs)
    cap = np.asarray(sn.cap, dtype=float).ravel()
    for i in range(M):
        if isdelay[i] and np.isfinite(cap[i]) and cap[i] < N:
            return ('debeMVA treats a delay as never full; station %s has capacity %d below the '
                    'population.%s' % (_station_name(sn, i), int(cap[i]), alt)), 'FiniteCapacity'
    rt = np.asarray(sn.rt, dtype=float)
    s2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    dr = _droprule(sn)
    for i in range(M):
        if isdelay[i] or not np.isfinite(cap[i]) or cap[i] >= N:
            continue
        isbas = dr[i] == _BAS or any(dr[j] == _BAS and rt[s2sf[j], s2sf[i]] > 0 for j in range(M))
        if not isbas:
            return ('debeMVA models Blocking-After-Service only; the finite buffer of station %s '
                    'has no BAS drop rule.%s' % (_station_name(sn, i), alt)), 'FiniteCapacity'
    return '', ''


def mva_supports_debemva(sn, method):
    """(ok, reason) for 'debemva'. Mirrors the MATLAB SolverMVA debemva gate."""
    if method != 'debemva':
        return True, ''
    reason, _ = debemva_scope_reason(sn)
    return reason == '', reason


def solver_debemva(sn, iter_max: int = 1000) -> SolverMVAReturn:
    """Run pfqn_debemva on sn and assemble the station metrics.

    Results are the paper's: QLen is n_i after the last pass and RespT the
    per-visit residence time t_i, blocking included; a blocked job is counted
    at the station holding it, whereas LINE's CTMC/JMT/LDES count it at the
    full destination. The capacity test is strict (no tol) and the pass budget
    per population is max(iter_max, 1e5). Mirrors MATLAB solver_debemva.
    """
    from ...pfqn.debemva import pfqn_debemva
    t0 = time.time()
    reason, kind = debemva_scope_reason(sn)
    if reason:
        raise LineUnsupportedError('solver_debemva: ' + reason, error_id='LINE:unsupported:' + kind)
    M = int(sn.nstations)
    isdelay = np.array([_name(sn.sched.get(i)) == 'INF' for i in range(M)])
    S = 1.0 / np.asarray(sn.rates, dtype=float).reshape(M, -1)[:, 0]
    K = np.asarray(sn.cap, dtype=float).ravel().copy()
    K[isdelay] = np.inf
    rt = np.asarray(sn.rt, dtype=float)
    s2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    P = rt[np.ix_(s2sf, s2sf)]
    N = int(round(float(sn.nclosedjobs)))
    budget = max(int(iter_max), 100000)
    res = pfqn_debemva(N, S, P, K, isdelay, 0.0, budget)
    if not res.converged:
        line_warning('solver_debemva',
                     'debeMVA exhausted %d passes at one population without meeting every '
                     'capacity; results are not converged.' % budget)
    T = res.X.copy()
    ref = int(np.asarray(sn.refstat).ravel()[0])
    X = T[ref]
    return SolverMVAReturn(Q=res.Q.reshape(M, 1), U=res.U.reshape(M, 1), R=res.R.reshape(M, 1),
                           T=T.reshape(M, 1), C=np.array([[N / X]]), X=np.array([[X]]),
                           lG=np.nan, runtime=time.time() - t0, method='debemva', it=res.iter)

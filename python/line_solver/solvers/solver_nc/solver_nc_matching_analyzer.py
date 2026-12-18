"""
SolverNC route for a Matching (SchedStrategy.FCFM) node.

Exact analysis of an open model Source -> Matching -> Sink, the FCFM
stochastic matching model of Comte (2022), through qsys_match_fcfm.

Ports of matlab/src/solvers/NC/sn_is_matching_model.m, sn_matching_refusal.m
and solver_nc_matching_analyzer.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import time

import numpy as np


def _sched_name(sn, ist) -> str:
    s = sn.sched[ist]
    return str(getattr(s, 'name', s))


def _source_station(sn):
    from ...api.sn.network_struct import NodeType
    for ist in range(sn.nstations):
        if int(sn.nodetype[int(sn.stationToNode[ist])]) == int(NodeType.SOURCE):
            return ist
    return None


def sn_is_matching_model(sn):
    """(ismatch, qist): True when the model has a Matching (FCFM) station; qist
    is the 0-based index of the first one, None if none."""
    if sn is None or getattr(sn, 'sched', None) is None:
        return False, None
    for ist in range(sn.nstations):
        if _sched_name(sn, ist) == 'FCFM':
            return True, ist
    return False, None


def sn_matching_refusal(sn) -> str:
    """'' when a model with a Matching node fits the exact product-form route of
    solver_nc_matching_analyzer, otherwise the reason it does not: open classes
    only with Poisson arrivals, the Matching node as the only station besides
    the Source, Source -> Matching -> Sink routing without class switching, no
    patience, and every visiting class compatible with some class."""
    from ...constants import ProcessType
    ismatch, qist = sn_is_matching_model(sn)
    if not ismatch:
        return 'The model has no Matching node.'
    if not np.all(np.isinf(np.asarray(sn.njobs, dtype=float))):
        return 'A Matching node accepts open classes only.'
    srcist = _source_station(sn)
    nfcfm = sum(1 for ist in range(sn.nstations) if _sched_name(sn, ist) == 'FCFM')
    others = [ist for ist in range(sn.nstations) if ist not in (srcist, qist)]
    if others or nfcfm > 1 or srcist is None:
        return ('SolverNC solves a Matching node in isolation (Source -> Matching -> Sink); '
                'other stations in the same model are not supported. Use SolverCTMC.')
    if int(sn.nchains) != int(sn.nclasses):
        return 'SolverNC does not support class switching around a Matching node.'
    K = int(sn.nclasses)
    lam = np.array(sn.rates[srcist, :], dtype=float)
    lam[~np.isfinite(lam)] = 0.0
    names = list(sn.classnames) if getattr(sn, 'classnames', None) is not None else [str(r) for r in range(K)]
    for r in range(K):
        pid = sn.procid[srcist, r]
        pid = getattr(pid, 'value', pid)
        if lam[r] > 0 and int(pid) != int(ProcessType.EXP.value):
            return ('The Matching node product form needs Poisson arrivals; class %s has a '
                    'non-exponential arrival process. Use SolverCTMC.' % names[r])
    # sn.rt is indexed by stateful node; an exit to the Sink folds back onto the Source
    P = np.asarray(sn.rt, dtype=float)
    qsf = int(sn.stationToStateful[qist])
    ssf = int(sn.stationToStateful[srcist])
    for r in range(K):
        if lam[r] <= 0:
            continue
        if abs(P[qsf * K + r, ssf * K + r] - 1.0) > 1e-12:
            return ('Class %s does not leave the Matching node to the Sink; SolverNC requires '
                    'Source -> Matching -> Sink routing.' % names[r])
        if abs(P[ssf * K + r, qsf * K + r] - 1.0) > 1e-12:
            return ('Class %s is not routed from the Source to the Matching node with probability 1.'
                    % names[r])
    ic = getattr(sn, 'impatienceClass', None)
    if ic is not None and np.any(np.asarray(ic)[qist, :] != 0):
        return 'Patience at a Matching node breaks the product form; use SolverCTMC (with set_cap).'
    ind = int(sn.stationToNode[qist])
    G = np.asarray(sn.nodeparam[ind]['compatibility'], dtype=bool)
    for r in range(K):
        if lam[r] > 0 and not np.any(G[r, :]):
            return ('Class %s has no compatible class at the Matching node, so its jobs are never '
                    'matched.' % names[r])
    return ''


def solver_nc_matching_analyzer(sn, options=None):
    """Exact analysis of Source -> Matching -> Sink by qsys_match_fcfm.

    Returns (QN, UN, RN, TN, CN, XN, lG, runtime, iter, method, match). At the
    Matching station QN is the mean number waiting, TN the matched rate, RN
    QN over the accepted arrival rate, UN 0. When the node has no capacity and
    NCond fails, QN and RN are Inf and lG is Inf."""
    from ...api.qsys.matching import qsys_match_fcfm
    from ...api.io.errors import LineUnsupportedValueError
    tstart = time.time()
    why = sn_matching_refusal(sn)
    if why:
        raise LineUnsupportedValueError(why, error_id='LINE:unsupported:Structure')
    _, qist = sn_is_matching_model(sn)
    srcist = _source_station(sn)
    M = int(sn.nstations)
    K = int(sn.nclasses)
    lam = np.array(sn.rates[srcist, :], dtype=float)
    lam[~np.isfinite(lam) | (lam < 0)] = 0.0
    ind = int(sn.stationToNode[qist])
    G = np.asarray(sn.nodeparam[ind]['compatibility'], dtype=bool)
    match = qsys_match_fcfm(lam, G, float(sn.cap[qist]))

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    TN[srcist, :] = lam
    if match['stable']:
        QN[qist, :] = match['Q']
        TN[qist, :] = match['X']
        RN[qist, :] = match['W']
        lG = float(np.log(match['Z']))
    else:
        QN[qist, lam > 0] = np.inf
        RN[qist, lam > 0] = np.inf
        TN[qist, lam > 0] = np.nan
        lG = np.inf
        import warnings
        warnings.warn('The Matching node is unstable: the arrival rates violate NCond '
                      '(lambda(I) < lambda(N(I)) for every independent set I of classes). '
                      'Set a capacity with set_cap.')
    CN = RN.copy()
    XN = TN[qist, :].copy()
    return QN, UN, RN, TN, CN, XN, lG, time.time() - tstart, 1, 'matching', match

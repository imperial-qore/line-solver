"""
Exact analysis of an OPEN queueing network that mixes order-independent (OI)
stations with BCMP product-form stations (native Python port of
matlab/src/solvers/NC/solver_oi_open_analyzer.m). Shared by SolverNC
(solver_nc_oi_analyzer) and SolverMVA, since an open product-form network
decomposes station by station.

An OI queue is quasi-reversible (Berezner, Kriel, Krzesinski 1995), so with
Poisson arrivals and Markov routing the joint law is the product of the
isolated station marginals, each fed by its traffic-equation load
lambda_ir = lambda_r * V(i,r):
  - OI station: pfqn_oi_open, exact (saturation recursion) or 'oi.trunc';
  - INF: Poisson, Q_ir = lambda_ir / rate_ir;
  - c-server PS / LCFS-PR / class-independent-rate FCFS / SIRO: the
    load-dependent BCMP station with capacity min(k,c), i.e. the Erlang-C
    total queue length split in proportion to the class loads rho_ir.

An isolated Source -> OI -> Sink loss queue (sn_is_oi_loss) is solved by
qsys_oi_loss instead, offered traffic on the Source row and carried traffic on
the queue row (route 'oi.loss').

An unstable station follows the getAvg instability convention (open-class
QN/RN inf, UN split to a station total of 1, TN untouched). OI stations are
exempt from getAvg's own rho test, which reads sn.rates, the single-job rate
mu([r]) of an OI station rather than its saturated rate, so the decision is
taken here from the OI rate itself.
"""

import time
from math import lgamma, log, exp

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError


def _oi_microstate_rate(fun):
    """Rate handle on a per-class count vector: the service function evaluated
    on the canonical ordered microstate holding n_r jobs of class r."""
    return lambda n: fun(np.repeat(np.arange(np.asarray(n).size),
                                   np.round(np.asarray(n, dtype=float)).astype(int)))


def _sched_name(sn, ist):
    sched = sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]
    return getattr(sched, 'name', None)


def solver_oi_open_analyzer(sn, options):
    """Return (Q, U, R, T, C, X, lG, runtime, iter, method)."""
    from ...api.pfqn import pfqn_oi_open
    from ...api.sn.network_struct import NodeType
    from ...api.sn.predicates import sn_is_oi_loss
    from .solver_nc_oi_analyzer import nc_oi_refusal
    from .oi_open_traffic import oi_open_traffic

    tstart = time.time()
    M = sn.nstations
    K = sn.nclasses
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if not np.all(np.isinf(njobs)):
        raise LineUnsupportedError('solver_oi_open_analyzer serves open networks only.',
                                   error_id='LINE:unsupported:Structure')
    oi_reason = nc_oi_refusal(sn, 'oi')
    if oi_reason:
        raise LineUnsupportedError(oi_reason, error_id='LINE:unsupported:Structure')
    is_loss, qist = sn_is_oi_loss(sn, return_station=True)
    if is_loss:
        return _oi_loss_station(sn, qist, tstart)

    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    # ---- per-class arrival rate and station traffic lambda_ir --------------
    L, lam = oi_open_traffic(sn)

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    TN = np.zeros((M, K))
    RN = np.zeros((M, K))
    lG = 0.0
    methods = []
    any_unstable = False
    for ist in range(M):
        ind = int(sn.stationToNode[ist])
        TN[ist, :] = L[ist, :]
        if int(sn.nodetype[ind]) == int(NodeType.SOURCE):
            continue
        sv = nservers[ist]
        name = _sched_name(sn, ist)
        if name in ('OI', 'PAS'):
            fun = sn.nodeparam[ind]['svcRateFun']
            Q, Us, P0, stable, _, meth = pfqn_oi_open(L[ist, :], _oi_microstate_rate(fun), options)
            methods.append(meth)
            if not np.isfinite(sv) or sv <= 0:
                sv = 1.0
            if stable:
                QN[ist, :] = Q
                UN[ist, :] = Us / sv
                lG -= log(P0)
            else:
                any_unstable = True
                QN[ist, :], UN[ist, :] = _oi_unstable_row(L[ist, :])
        elif name == 'INF':
            with np.errstate(divide='ignore', invalid='ignore'):
                rho = L[ist, :] / rates[ist, :]
            rho[~np.isfinite(rho)] = 0.0
            QN[ist, :] = rho
            UN[ist, :] = rho
            lG += float(np.sum(rho))
        else:
            # c-server BCMP station; class-independent FCFS/SIRO already gated.
            with np.errstate(divide='ignore', invalid='ignore'):
                rho = L[ist, :] / rates[ist, :]
            rho[~np.isfinite(rho) | (L[ist, :] <= 0)] = 0.0
            a = float(np.sum(rho))
            if not np.isfinite(sv) or sv <= 0:
                sv = 1.0
            if a >= sv:
                any_unstable = True
                QN[ist, :], UN[ist, :] = _oi_unstable_row(rho)
                continue
            Ltot, P0 = _oi_erlangc_len(a, int(round(sv)))
            if a > 0:
                QN[ist, :] = Ltot * rho / a
            UN[ist, :] = rho / sv
            lG -= log(P0)
    for ist in range(M):
        for r in range(K):
            if TN[ist, r] > 0:
                RN[ist, r] = QN[ist, r] / TN[ist, r]
    if any_unstable:
        lG = np.inf
    CN = RN.copy()
    XN = lam.copy()
    runtime = time.time() - tstart
    method = 'oi.trunc' if 'oi.trunc' in methods else 'oi'
    return QN, UN, RN, TN, CN, XN, lG, runtime, 1, method


def _oi_loss_station(sn, qist, tstart):
    """Isolated OI loss queue (sn_is_oi_loss): qsys_oi_loss on the station,
    offered traffic at the Source row, carried traffic at the queue (the
    M/M/1/K convention of SolverNC's mm1k.loss branch)."""
    from ...api.qsys import qsys_oi_loss
    from ...api.sn.network_struct import NodeType
    M = sn.nstations
    K = sn.nclasses
    nt = [int(t) for t in sn.nodetype]
    src = int(sn.nodeToStation[nt.index(int(NodeType.SOURCE))])
    rates = np.asarray(sn.rates, dtype=float)
    lam = rates[src, :].copy()
    lam[~np.isfinite(lam) | (lam < 0)] = 0.0
    ind = int(sn.stationToNode[qist])
    fun = sn.nodeparam[ind]['svcRateFun']
    Kr = np.atleast_2d(np.asarray(sn.classcap, dtype=float))[qist, :]
    Kcap = float(np.asarray(sn.cap, dtype=float).ravel()[qist])
    Q, Us, _, Xadm, P0 = qsys_oi_loss(lam, _oi_microstate_rate(fun), Kcap, Kr)
    sv = float(np.asarray(sn.nservers, dtype=float).ravel()[qist])
    if not np.isfinite(sv) or sv <= 0:
        sv = 1.0
    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    QN[qist, :] = Q
    UN[qist, :] = Us / sv
    TN[qist, :] = Xadm
    TN[src, :] = lam
    for r in range(K):
        if Xadm[r] > 0:
            RN[qist, r] = Q[r] / Xadm[r]
    CN = RN.copy()
    XN = np.asarray(Xadm, dtype=float).copy()
    lG = -log(P0)
    runtime = time.time() - tstart
    return QN, UN, RN, TN, CN, XN, lG, runtime, 1, 'oi.loss'


def _oi_unstable_row(load):
    """getAvg instability convention: inf queue length for the offered
    classes, utilization split to a station total of 1."""
    load = np.asarray(load, dtype=float)
    q = np.zeros(load.shape)
    q[load > 0] = np.inf
    u = np.zeros(load.shape)
    if np.sum(load) > 0:
        u = load / np.sum(load)
    return q, u


def _oi_erlangc_len(a, c):
    """Mean number in an M/M/c queue with offered load a < c, and P(empty)."""
    if a == 0:
        return 0.0, 1.0
    la = log(max(a, np.finfo(float).tiny))
    logterms = [k * la - lgamma(k + 1) for k in range(c)]
    lastlog = c * la - lgamma(c + 1) - log(1 - a / c)
    mx = max(logterms + [lastlog])
    S = sum(exp(t - mx) for t in logterms) + exp(lastlog - mx)
    P0 = exp(-mx) / S
    PC = exp(lastlog - mx) / S
    Ltot = a + PC * (a / c) / (1 - a / c)
    return Ltot, P0

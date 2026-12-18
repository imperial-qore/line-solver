"""The priority branch of the 'mfq' fluid method: port of ``solver_mfq_prio.m``.

``solver_fluid_analyzer.m`` sends a single-queue open model (Source -> Queue ->
Sink) to ``solver_mfq`` when every class has the same priority and to
``solver_mfq_prio`` when they do not. The server then drains the
highest-priority fluid first, preemptively, so the per-class levels no longer
follow from one fluid-fluid queue.

Each open class arrives as a MAP {D0, D1}. The per-class background chains are
superposed into one joint chain by a Kronecker sum, and the joint chain
modulates a (K, N) input-rate matrix, one row per class. That pair with the
constant drain rate d = mu is the input of the fluid priority queue of
G. Horvath, "Efficient analysis of the MMAP[K]/PH[K]/1 priority queue", EJOR
246(1):128-139, 2015 (``mfq_prio_queue`` / BUTools ``FluidPrioQueue``). The
fluid level of a class is read as its queue length and its fluid sojourn as its
response time, the reading ``solver_mfq`` makes.

THE ROW ORDER IS INVERTED. LINE's ``classprio`` is a rank, the smaller value
the higher priority; FluidPrioQueue takes the LAST row as the highest priority.
The open classes are therefore sorted by ``classprio`` descending, stably, as
MATLAB's ``sort(...,'descend')`` does.

The reference falls back to the matrix method, with a warning, whenever the
fluid priority model degenerates (non-MAP arrival, class-dependent or
non-positive service, a single-state joint chain) or the fluid solve throws.
``fluid_mfq_admits`` states the first three ahead of the run, so here they are
reached only through a direct call; the caller receives the reason and
re-enters the matrix method, as the reference does.

A FLUID LEVEL IS NOT A JOB COUNT: a class whose peak arrival rate (together
with the classes above it) never exceeds d reports QN = 0 exactly, which is the
answer of the fluid model and not a failed solve.
"""

import time
from typing import Optional, Tuple

import numpy as np

from line_solver.api.io.errors import LineUnsupportedValueError
from line_solver.constants import GlobalConstants, SchedStrategy
from ..options import FLDResult, SolverFLDOptions


def _kron_all(factors):
    out = np.ones((1, 1))
    for f in factors:
        out = np.kron(out, f)
    return out


def _sched_of(sn, ist):
    sched = getattr(sn, 'sched', None)
    if isinstance(sched, dict):
        return sched.get(ist)
    if sched is not None and ist < len(sched):
        return sched[ist]
    return None


def _open_classes_by_rank(sn) -> np.ndarray:
    """Open classes ordered so that the LAST one is the highest priority."""
    njobs = np.asarray(sn.njobs, dtype=float).reshape(-1)
    open_classes = np.flatnonzero(np.isinf(njobs))
    prio = np.asarray(sn.classprio, dtype=float).reshape(-1)[open_classes]
    # MATLAB sort(...,'descend') is stable: ties keep class order
    return open_classes[np.argsort(-prio, kind='stable')]


def mfq_prio_raw(sn, options: SolverFLDOptions) -> Tuple[Optional[dict], str]:
    """The metrics ``solver_mfq_prio.m`` returns, before the analyzer post-processing.

    Returns
    -------
    (raw, reason)
        ``raw`` holds the (M, K) arrays QN, UN, RN, TN, or is None when the
        reference would fall back to the matrix method, ``reason`` naming why.
    """
    from line_solver.api.mam.mfq import mfq_prio_queue
    from ..mfq_admits import fluid_is_single_queue

    M = int(sn.nstations)
    K = int(sn.nclasses)
    ok, info = fluid_is_single_queue(sn)
    if not ok:
        raise LineUnsupportedValueError(
            'MFQ-prio requires single-queue topology: %s' % info['errorMsg'],
            error_id='LINE:unsupported:Topology')
    si = info['sourceStation']
    qi = info['queueStation']

    ord_c = _open_classes_by_rank(sn)
    Kc = ord_c.size
    rates = np.asarray(sn.rates, dtype=float)

    mu = np.array([rates[qi, k] for k in ord_c], dtype=float)
    if Kc == 0 or not np.all(np.isfinite(mu)) or np.any(mu <= 0):
        return None, 'invalid service rates'
    if np.any(np.abs(mu - mu[0]) > GlobalConstants.FineTol * max(1.0, mu[0])):
        return None, 'class-dependent service'
    d = float(mu[0])

    Qk, Rk, Nk, lam = [], [], [], []
    for k in ord_c:
        proc = sn.proc[si][int(k)] if sn.proc is not None else None
        if proc is None or len(proc) < 2 or np.asarray(proc[0]).ndim != 2:
            return None, 'non-MAP arrival'
        D0 = np.asarray(proc[0], dtype=float)
        D1 = np.asarray(proc[1], dtype=float)
        Qk.append(D0 + D1)
        Rk.append(D1.sum(axis=1).reshape(-1, 1))
        Nk.append(D0.shape[0])
        lam.append(float(rates[si, int(k)]))

    if int(np.prod(Nk)) < 2:
        return None, 'non-modulated (exponential) arrivals'

    # joint background CTMC (Kronecker sum) and per-class fluid rates
    Njoint = int(np.prod(Nk))
    Qjoint = np.zeros((Njoint, Njoint))
    for i in range(Kc):
        Qjoint += _kron_all([Qk[i] if j == i else np.eye(Nk[j]) for j in range(Kc)])
    Rjoint = np.zeros((Kc, Njoint))
    for i in range(Kc):
        v = _kron_all([Rk[i] if j == i else np.ones((Nk[j], 1)) for j in range(Kc)])
        Rjoint[i, :] = v.reshape(-1)

    prec = 1e-14
    tol = getattr(options, 'tol', None)
    if tol is not None:
        prec = float(tol)

    classes = list(range(1, Kc + 1))
    try:
        fl = mfq_prio_queue(Qjoint, Rjoint, d, 'flMoms', 1, prec=prec, classes=classes)
        st = mfq_prio_queue(Qjoint, Rjoint, d, 'stMoms', 1, prec=prec, classes=classes)
    except Exception as err:  # noqa: BLE001 - the reference catches every error and falls back, reporting it
        return None, str(err)
    # FluidPrioQueue unwraps a single result
    if Kc == 1:
        fl, st = [fl], [st]

    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    TN = np.zeros((M, K))
    for i, k in enumerate(ord_c):
        k = int(k)
        # The fluid level is the BUFFER and the sojourn excludes service, so the
        # class's own service is added back (solver_mfq_prio.m): QN = level +
        # lambda/d, RN = sojourn + 1/d. Without it the top class read QN = RN = 0
        # and the post-processing then zeroed its utilization as well.
        UN[qi, k] = min(1.0, lam[i] / d)
        QN[qi, k] = float(np.asarray(fl[i]).reshape(-1)[0]) + UN[qi, k]
        RN[qi, k] = float(np.asarray(st[i]).reshape(-1)[0]) + 1.0 / d
        TN[qi, k] = lam[i]
        TN[si, k] = lam[i]
    return {'QN': QN, 'UN': UN, 'RN': RN, 'TN': TN, 'queueStation': qi}, ''


def solve_mfq_prio(sn, options: SolverFLDOptions) -> Tuple[Optional[FLDResult], str]:
    """Run the priority branch and apply the analyzer's post-processing.

    ``solver_fluid_analyzer.m`` rewrites what the branch returns before getAvg
    reads it: a class holding no fluid has neither utilization nor response
    time, the utilization of the rest is min(1, QN/c, its throughput-weighted
    share of the raw total), and RN = QN/TN. Those are the numbers MATLAB
    reports, and the ones returned here.

    Returns
    -------
    (result, reason)
        ``result`` is None when the reference falls back to the matrix method,
        and ``reason`` then says why.
    """
    start = time.time()
    raw, reason = mfq_prio_raw(sn, options)
    if raw is None:
        return None, reason

    QN, UN0, TN = raw['QN'], raw['UN'], raw['TN']
    M, K = QN.shape
    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).reshape(-1)
    UN = UN0.copy()
    RN = np.zeros((M, K))
    qi = raw['queueStation']
    # an infinite-server queue reads UN = QN and keeps the method's own RN
    is_inf = _sched_of(sn, qi) == SchedStrategy.INF
    for ist in range(M):
        sd = np.flatnonzero(QN[ist, :] > 0)
        UN[ist, QN[ist, :] == 0] = 0.0
        if sd.size == 0:
            continue
        load = TN[ist, sd] / rates[ist, sd]
        for k in sd:
            if ist == qi and is_inf:
                UN[ist, k] = QN[ist, k]
                RN[ist, k] = raw['RN'][ist, k]
                continue
            share = np.sum(UN0[ist, sd]) * (TN[ist, k] / rates[ist, k]) / np.sum(load)
            UN[ist, k] = min(1.0, QN[ist, k] / nservers[ist], share)
            RN[ist, k] = QN[ist, k] / TN[ist, k] if TN[ist, k] > GlobalConstants.Zero else 0.0
    UN[np.isnan(UN)] = 0.0
    RN[np.isnan(RN)] = 0.0

    CN = np.sum(RN, axis=0, keepdims=True)
    XN = TN[raw['queueStation'], :].reshape(1, -1).copy()
    result = FLDResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, iterations=1, method='mfq')
    from ....api.sn.getters import sn_get_arvr_from_tput
    result.AN = sn_get_arvr_from_tput(sn, TN)
    result.runtime = time.time() - start
    return result, ''

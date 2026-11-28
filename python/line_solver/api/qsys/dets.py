"""
DETS: waiting-time distribution of the FCFS Mt/M/st+M queue under a known
time-varying staffing plan.

Konrad and Liu, "Real-time estimations for the waiting-time distribution in
time-varying queues", Proc. Winter Simulation Conference 2023, 315-326. The
tagged customer's queue position is a transient CTMC, moving down at rate
s*mu + q*theta between staffing changes and jumping by a matrix L(k) at each
change, so P(W > tau) is a product of matrix exponentials (Theorem 1). Three
work-releasing policies are covered: preemptive (PE), exhaustive completion
(EC) and exhaustive handoff (EH).

Port of matlab/src/api/qsys/qsys_mtmstm_dets.m.
"""

from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np
from scipy.linalg import expm

from line_solver.api.io.errors import LineInputError

__all__ = ['qsys_mtmstm_dets']

_CALLER = 'qsys_mtmstm_dets'


def _input(msg: str, kind: str = 'Argument') -> LineInputError:
    return LineInputError('%s: %s' % (_CALLER, msg), error_id='LINE:input:%s' % kind)


def _generator(qbar: int, rbar: int, s: float, mu: float, theta: float) -> Tuple[np.ndarray, np.ndarray]:
    """Transient generator over (q, r), index r*(qbar+1) + q."""
    nq1 = qbar + 1
    n = nq1 * (rbar + 1)
    Q = np.zeros((n, n))
    for r in range(rbar + 1):
        for q in range(qbar + 1):
            i = r * nq1 + q
            if r == 0:
                out = s * mu + q * theta
                if q > 0:
                    Q[i, i - 1] = out
            else:
                out = (s + r) * mu + q * theta
                Q[i, i - nq1] = (s + r) * mu
                if q > 0:
                    Q[i, i - 1] = q * theta
            Q[i, i] = -out
    return Q, Q - theta * np.eye(n)


def _jump(v: np.ndarray, qbar: int, rbar: int, add: int, rem: int, policy: str):
    """Apply the staffing change at t_k to the row vector v over (q, r)."""
    net = add - rem
    nq1 = qbar + 1
    if policy == 'pe':
        qn, rn = qbar - net, 0
    elif policy == 'ec':
        qn, rn = qbar - add, 0
    elif net >= 0:
        qn, rn = qbar - max(net - rbar, 0), max(rbar - net, 0)
    else:
        qn, rn = qbar, rbar - net
    if qn < 0:
        return np.zeros(0), qn, rn
    vnew = np.zeros((qn + 1) * (rn + 1))
    for r in range(rbar + 1):
        for q in range(qbar + 1):
            w = v[r * nq1 + q]
            if w == 0:
                continue
            if policy == 'pe':
                q2, r2 = q - net, 0
            elif policy == 'ec':
                q2, r2 = q - add, 0
            elif net >= 0:
                q2, r2 = q - max(net - r, 0), max(r - net, 0)
            else:
                q2, r2 = q, r - net
            if q2 >= 0:
                vnew[r2 * (qn + 1) + q2] += w
    return vnew, qn, rn


def _mean(v, Qs, tb, alive, theta, sK, kill) -> float:
    K = len(tb) - 1
    m = 0.0
    for k in range(K + 1):
        if not alive[k]:
            break
        Q = Qs[k]
        n = Q.shape[0]
        w = np.exp(-theta * tb[k]) * v[k]
        if not np.any(w):
            continue
        if k < K:
            d = tb[k + 1] - tb[k]
            B = np.zeros((n + 1, n + 1))
            B[:n, :n] = Q
            B[:n, n] = 1.0
            E = expm(B * d)
            m += float(w @ E[:n, n])
        elif sK == 0 and kill == 0:
            return float('inf')
        else:
            m += float(w @ np.linalg.solve(-Q, np.ones(n)))
    return m


def qsys_mtmstm_dets(mu: float, theta: float, s0: int, tk: Sequence[float], dsk: Any, nq: int,
                     tau: Sequence[float], policy: str, wait: str = 'pwt') -> Tuple[np.ndarray, Dict[str, Any]]:
    """
    Waiting-time CCDF of a customer arriving at time 0 to the Mt/M/st+M queue.

    The customer finds all ``s0`` servers busy and ``nq`` customers waiting
    ahead. Service is exponential of rate ``mu``, patience exponential of rate
    ``theta``, and the staffing changes at the times ``tk`` (measured from the
    arrival) by ``dsk``.

    Args:
        mu: service rate (> 0).
        theta: abandonment rate (>= 0).
        s0: servers at time 0.
        tk: strictly increasing positive change times ([] for constant staffing,
            the paper's myopic predictor).
        dsk: signed net change per time, or a (K, 2) array [added, removed];
            the two forms differ only under 'ec' (Remark 2).
        nq: customers waiting ahead of the tagged one.
        tau: waiting-time targets (>= 0).
        policy: 'pe' (preemptive), 'ec' (exhaustive completion) or 'eh'
            (exhaustive handoff).
        wait: 'pwt' (potential waiting time, default) or 'awt' (actual waiting
            time min(W, patience), Remark 1).

    Returns:
        (Fc, info): Fc[i] = P(W > tau[i]), right-continuous, the change at
        tk[k] applied at tau = tk[k]; info has cdf, meanPWT, meanAWT, poa
        (= theta*meanAWT) and s (staffing after each change).
    """
    wait = str(wait).lower()
    if wait not in ('pwt', 'awt'):
        raise _input("wait must be 'pwt' or 'awt'.", 'Option')
    policy = str(policy).lower()
    if policy not in ('pe', 'ec', 'eh'):
        raise _input("policy must be 'pe', 'ec' or 'eh'.")

    def is_int(v) -> bool:
        return np.isscalar(v) and np.isfinite(v) and float(v) == np.floor(float(v))

    if not np.isscalar(mu) or not np.isfinite(mu) or not mu > 0:
        raise _input('mu must be a positive finite rate.')
    if not np.isscalar(theta) or not np.isfinite(theta) or theta < 0:
        raise _input('theta must be a nonnegative finite rate.')
    if not is_int(s0) or s0 < 0:
        raise _input('s0 must be a nonnegative integer.')
    if not is_int(nq) or nq < 0:
        raise _input('nq must be a nonnegative integer.')
    s0 = int(s0)
    nq = int(nq)
    tk = np.asarray([] if tk is None else tk, dtype=float).ravel()
    K = tk.size
    if K > 0 and (np.any(~np.isfinite(tk)) or np.any(tk <= 0) or np.any(np.diff(tk) <= 0)):
        raise _input('tk must be strictly increasing, finite and positive.')
    D = np.asarray([] if dsk is None else dsk, dtype=float)
    if K == 0:
        if D.size != 0:
            raise _input('dsk must be empty when tk is.')
        add = np.zeros(0)
        rem = np.zeros(0)
    elif D.ndim <= 1 and D.size == K:
        d = D.ravel()
        add = np.maximum(d, 0)
        rem = np.maximum(-d, 0)
    elif D.shape == (K, 2):
        add = D[:, 0].copy()
        rem = D[:, 1].copy()
    else:
        raise _input('dsk must have one entry per change time, or be a (K, 2) [added, removed] array.')
    allc = np.concatenate([add, rem])
    if np.any(~np.isfinite(allc)) or np.any(allc != np.floor(allc)) or np.any(allc < 0):
        raise _input('the staffing changes must be integers.')
    add = add.astype(int)
    rem = rem.astype(int)
    s = s0 + np.cumsum(add - rem)
    if np.any(s < 0):
        raise _input('the staffing level becomes negative.')
    tau = np.asarray(tau, dtype=float).ravel()
    if tau.size == 0 or np.any(~np.isfinite(tau)) or np.any(tau < 0):
        raise _input('tau must be a non-empty vector of finite nonnegative times.')

    sk = np.concatenate([[s0], s]).astype(int)
    tb = np.concatenate([[0.0], tk])
    qbar = [0] * (K + 1)
    rbar = [0] * (K + 1)
    qbar[0] = nq
    v = [None] * (K + 1)
    v[0] = np.zeros(nq + 1)
    v[0][-1] = 1.0
    Qp = [None] * (K + 1)
    Qa = [None] * (K + 1)
    Qp[0], Qa[0] = _generator(qbar[0], rbar[0], sk[0], mu, theta)
    alive = [True] * (K + 1)
    for k in range(K):
        if not alive[k]:
            alive[k + 1] = False
            continue
        vend = v[k] @ expm(Qp[k] * (tb[k + 1] - tb[k]))
        v[k + 1], qbar[k + 1], rbar[k + 1] = _jump(vend, qbar[k], rbar[k], int(add[k]), int(rem[k]), policy)
        if qbar[k + 1] < 0:
            alive[k + 1] = False
        else:
            Qp[k + 1], Qa[k + 1] = _generator(qbar[k + 1], rbar[k + 1], sk[k + 1], mu, theta)

    Fc = np.zeros(tau.size)
    for i in range(tau.size):
        k = int(np.nonzero(tb <= tau[i])[0][-1])
        if not alive[k]:
            continue
        if wait == 'pwt':
            Fc[i] = float(np.sum(v[k] @ expm(Qp[k] * (tau[i] - tb[k]))))
        else:
            Fc[i] = float(np.exp(-theta * tb[k]) * np.sum(v[k] @ expm(Qa[k] * (tau[i] - tb[k]))))

    meanPWT = _mean(v, Qp, tb, alive, 0.0, sk[-1], 0.0)
    meanAWT = _mean(v, Qa, tb, alive, theta, sk[-1], theta)
    info = {
        'cdf': 1.0 - Fc,
        'meanPWT': meanPWT,
        'meanAWT': meanAWT,
        'poa': theta * meanAWT,
        's': s,
    }
    return Fc, info

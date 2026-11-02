"""
Exact analysis of a MAP/MAP/c FCFS queue with a CARRIED service phase.

Port of MATLAB qsys_mapmapc.m. The service MAP is one station-level process
whose successive draws are chained in service-START order, idle periods
included: each job starts in the phase the previous draw ENDED in, which is how
JMT and both LDES engines sample a MAP service and the law SolverCTMC follows
through its pair form. A renewal reading of the marginal (qsys_mapphc, or the
single-fast-server surrogate) discards the autocorrelation of the service times.

With V = (-S0)^-1 S1, a draw started in h lands in j with probability V(h, j);
a busy server is a PAIR (i, j) of current phase i and landing j, run under S0
conditioned on ending in j. Each level holds the MULTISET of busy pairs and the
landing phase of the draw started last. ``ldqbd_mphc(..., carry=True)`` builds
those blocks; this module lifts them to a MAP arrival stream and solves the
level-independent QBD above level c matrix-geometrically, as qsys_mapphc does
for a renewal service. At c = 1 the chain is the frozen-phase MAP/MAP/1 queue.

References:
    S. Asmussen and J.R. Moller, "Calculation of the steady state waiting time
    distribution in GI/PH/c and MAP/PH/c queues", Queueing Systems 37(1):9-29,
    2001.
    M. F. Neuts, "Matrix-geometric solutions in stochastic models", Johns
    Hopkins University Press, 1981.
"""

from dataclasses import dataclass

import numpy as np

from ..mam.qbd import qbd_R_logred
from ..mam.ldqbd_mphc import ldqbd_mphc
from .mapphc import _stat_left_null


@dataclass
class MapMapcResult:
    """Result structure for the exact MAP/MAP/c analysis with carried phase."""
    meanQueueLength: float
    meanWaitingTime: float
    meanSojournTime: float
    utilization: float
    queueLengthDist: np.ndarray
    waitingTimeMoments: np.ndarray
    probWait: float
    phaseCount: int
    analyzer: str


def _map_mean(S0: np.ndarray, S1: np.ndarray) -> float:
    """Mean inter-event time of the MAP (S0, S1)."""
    p = S0.shape[0]
    theta = _stat_left_null(S0 + S1)
    rate = float(theta @ S1 @ np.ones(p))
    return 1.0 / rate


def qsys_mapmapc(D0, D1, S0, S1, c: int, max_num_comp: int = 500,
                 num_w_moms: int = 3) -> MapMapcResult:
    """
    Analyze a MAP/MAP/c FCFS queue whose service phase is carried in start order.

    Args:
        D0, D1: arrival MAP of order ma.
        S0, S1: service MAP of order p (correlated).
        c: number of identical servers.
        max_num_comp: cap on the queue-length probabilities returned.
        num_w_moms: number of waiting-time moments.

    Returns:
        MapMapcResult with the mean queue length, waiting and sojourn times,
        per-server utilization, queue-length distribution, waiting-time moments,
        the probability of waiting and the repeating configuration count.
    """
    D0 = np.asarray(D0, dtype=float)
    D1 = np.asarray(D1, dtype=float)
    S0 = np.asarray(S0, dtype=float)
    S1 = np.asarray(S1, dtype=float)
    c = int(round(c))
    ma = D0.shape[0]
    p = S0.shape[0]
    if D0.shape != (ma, ma) or D1.shape != (ma, ma):
        raise ValueError('D0 and D1 must be square and of equal order.')
    if S0.shape != (p, p) or S1.shape != (p, p):
        raise ValueError('S0 and S1 must be square and of equal order.')
    if c < 1:
        raise ValueError('The number of servers c must be at least one.')

    theta = _stat_left_null(D0 + D1)
    lam = float(theta @ D1 @ np.ones(ma))
    mean_service = _map_mean(S0, S1)
    rho = lam * mean_service / c
    if rho >= 1 - np.finfo(float).eps:
        raise ValueError('The load %g of the system is not below one.' % rho)

    # Service blocks of the carried-phase construction at unit arrival rate:
    # Q1[k] = LOC_k - I, Q0[k] = UP_k (k < c), Q2[k-1] = DN_k (k <= c) and Q2[c]
    # the repeating completion that hands the server to the next job.
    Q0, Q1, Q2 = ldqbd_mphc(S0, S1, np.ones(p) / p, c, np.ones(c + 2), None, carry=True)
    LOC = [np.asarray(Q1[k]) + np.eye(np.asarray(Q1[k]).shape[0]) for k in range(c + 1)]
    UP = [np.asarray(Q0[k]) for k in range(c)]
    DN = [None] + [np.asarray(Q2[k - 1]) for k in range(1, c + 1)]
    CDEP = np.asarray(Q2[c])
    nc = CDEP.shape[0]

    Ima = np.eye(ma)
    Inc = np.eye(nc)
    A_up = np.kron(D1, Inc)
    A_loc = np.kron(D0, Inc) + np.kron(Ima, LOC[c])
    A_dn = np.kron(Ima, CDEP)
    R = qbd_R_logred(A_dn, A_loc, A_up)

    sz = [ma * LOC[k].shape[0] for k in range(c + 1)]
    off = np.concatenate([[0], np.cumsum(sz)]).astype(int)
    tot = int(off[-1])
    Q = np.zeros((tot, tot))
    for k in range(c + 1):
        r0, r1 = off[k], off[k + 1]
        Ick = np.eye(LOC[k].shape[0])
        if k < c:
            Q[r0:r1, r0:r1] = np.kron(D0, Ick) + np.kron(Ima, LOC[k])
            Q[r0:r1, off[k + 1]:off[k + 2]] = np.kron(D1, UP[k])
        else:
            Q[r0:r1, r0:r1] = A_loc + R @ A_dn
        if k > 0:
            Q[r0:r1, off[k - 1]:off[k]] = np.kron(Ima, DN[k])
    pi_vec = _stat_left_null(Q)

    n_op = nc * ma
    ImR_inv = np.linalg.inv(np.eye(n_op) - R)
    pi_c = pi_vec[off[c]:off[c + 1]]
    mass_boundary = float(np.sum(pi_vec[:off[c]]))
    mass_tail = float(pi_c @ ImR_inv @ np.ones(n_op))
    pi_vec = pi_vec / (mass_boundary + mass_tail)
    pi_c = pi_vec[off[c]:off[c + 1]]

    ql = [float(np.sum(pi_vec[off[k]:off[k + 1]])) for k in range(c)]
    tail = pi_c.copy()
    ql.append(float(np.sum(tail)))
    acc = float(np.sum(ql))
    while acc < 1 - 1e-12 and len(ql) < max_num_comp:
        tail = tail @ R
        ql.append(float(np.sum(tail)))
        acc += ql[-1]
    ql = np.asarray(ql)
    # E[N] in closed form over the matrix-geometric tail, as in qsys_mapphc
    u = ImR_inv @ np.ones(n_op)
    mean_ql = float(np.sum(np.arange(c) * ql[:c]) + pi_c @ (c * u + R @ (ImR_inv @ u)))

    # Waiting time: an arrival finding j waiting waits for j+1 completions of the
    # full-bank configuration process (LOC_c, CDEP), started at its arrival epoch.
    Lj = np.kron(Ima, LOC[c])
    Cj = np.kron(Ima, CDEP)
    G0 = ImR_inv @ np.kron(D1, Inc) / lam
    prob_wait = float(pi_c @ G0 @ np.ones(n_op))
    Iop = np.eye(n_op)
    Kop = np.kron((-Lj).T, Iop) - np.kron(Cj.T, R)
    w_moms = np.zeros(max(num_w_moms, 0))
    g_prev = None
    for k in range(1, num_w_moms + 1):
        rhs = G0 if k == 1 else -(k - 1) * g_prev
        g = np.linalg.solve(Kop, rhs.reshape(-1, order='F')).reshape(n_op, n_op, order='F')
        w_moms[k - 1] = k * ((-1.0) ** (k - 1)) * float(pi_c @ g @ np.ones(n_op))
        g_prev = g
    mean_wt = float(w_moms[0]) if num_w_moms >= 1 else mean_ql / lam - mean_service

    return MapMapcResult(
        meanQueueLength=mean_ql,
        meanWaitingTime=mean_wt,
        meanSojournTime=mean_wt + mean_service,
        utilization=rho,
        queueLengthDist=ql,
        waitingTimeMoments=w_moms,
        probWait=prob_wait,
        phaseCount=nc,
        analyzer="LINE:MAP/MAP/%d" % c,
    )

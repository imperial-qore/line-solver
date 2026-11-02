"""
Exact analysis of a MMAP[K]/MAP[K]/1 FCFS queue with CARRIED service phases.

Port of MATLAB qsys_mmapmap1.m. Each class owns ONE service process whose
successive draws are chained in the start order of THAT class: a class-k job
starts in the phase the previous class-k draw ended in, whatever was served in
between. That is how JMT and both LDES engines sample a MAP service, and the law
SolverCTMC follows through the per-class carried-phase local variable. A renewal
class keeps its marginal phase-type law, which is exact for it.

Under FCFS at one server the service-start order IS the arrival order, so the
landing phase of each class-k draw can be decided at the ARRIVAL of its job.
With V_k = (-S0)^-1 S1 a draw started in h ends in j with probability V_k(h, j),
and conditioned on (h, j) its duration is phase type: S0 restricted to the phases
i with V_k(i, j) > 0, moved by the Doob transform S0(i, i') V_k(i', j) / V_k(i, j)
and started in h. The queue is then a MMAP[K']/PH[K']/1 FCFS queue whose arrival
environment is (arrival phase, carried phase of every carried class) and whose
marks are (k, h, j); MMAPPH1FCFS (He, 2012) solves it exactly and the class
measures are the sums over each class's marks.

References:
    Q. He, "Analysis of a continuous time SM[K]/PH[K]/1/FCFS queue: Age
    process, sojourn times, and queue lengths", Journal of Systems Science and
    Complexity, 25(1):133-155, 2012.
"""

from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from ..mam.map_analysis import map_pie, map_prob


@dataclass
class MmapMap1Result:
    """Result structure for the carried-phase MMAP[K]/MAP[K]/1 analysis."""
    meanQueueLength: np.ndarray
    meanSojournTime: np.ndarray
    arrivalRate: np.ndarray
    carry: np.ndarray
    markCount: int
    analyzer: str


def _is_renewal(S0: np.ndarray, S1: np.ndarray) -> bool:
    """D1 = (-D0 e) alpha to within tolerance, as _is_renewal_map in the MAM handler."""
    ns = S0.shape[0]
    if ns == 1:
        return True
    t_exit = S1 @ np.ones(ns)
    alpha = np.asarray(map_pie(S0, S1)).flatten()
    return np.linalg.norm(S1 - np.outer(t_exit, alpha)) < 1e-9 * max(1.0, np.linalg.norm(S1))


def qsys_mmapmap1(D: List[np.ndarray], svc: List[List[np.ndarray]],
                  carry: Optional[np.ndarray] = None) -> MmapMap1Result:
    """
    Analyze a MMAP[K]/MAP[K]/1 FCFS queue whose per-class service phase is carried.

    Args:
        D: marked arrival process [D0, D1_1, ..., D1_K] (BUTools layout).
        svc: svc[k] = [S0, S1], the service MAP of class k.
        carry: optional per-class flags of the classes whose phase is carried
            (default: every arriving class whose MAP is not renewal).

    Returns:
        MmapMap1Result with per-class E[N_k] and E[W_k] (by Little's law).
    """
    from ..butools.queues import MMAPPH1FCFS

    K = len(D) - 1
    if len(svc) != K:
        raise ValueError('svc must give one service MAP per arrival mark (%d).' % K)
    D0 = np.asarray(D[0], dtype=float)
    Dk = [np.asarray(D[k + 1], dtype=float) for k in range(K)]
    ma = D0.shape[0]
    pi_a = np.asarray(map_prob(D0, sum(Dk))).flatten()
    lamk = np.array([float(pi_a @ Dk[k] @ np.ones(ma)) for k in range(K)])
    if carry is None:
        carry = np.array([lamk[k] > 0 and not _is_renewal(np.asarray(svc[k][0], dtype=float),
                                                          np.asarray(svc[k][1], dtype=float))
                          for k in range(K)])
    # A class that never arrives draws no service, so it has nothing to carry
    carry = np.asarray(carry, dtype=bool).flatten() & (lamk > 0)

    pk = np.ones(K, dtype=int)
    for k in np.flatnonzero(carry):
        pk[k] = np.asarray(svc[k][0]).shape[0]
    cidx = list(np.flatnonzero(carry))
    P = int(np.prod(pk[cidx])) if cidx else 1

    DL = [np.kron(D0, np.eye(P))]
    sigmaL = []
    SL = []
    mark_class = []
    for k in range(K):
        S0 = np.asarray(svc[k][0], dtype=float)
        S1 = np.asarray(svc[k][1], dtype=float)
        if not carry[k]:
            DL.append(np.kron(Dk[k], np.eye(P)))
            sigmaL.append(np.asarray(map_pie(S0, S1)).reshape(1, -1))
            SL.append(S0)
            mark_class.append(k)
            continue
        p = pk[k]
        V = np.linalg.solve(-S0, S1)
        V[np.abs(V) < 1e-14] = 0.0
        for h in range(p):
            for j in range(p):
                if V[h, j] <= 0:
                    continue
                # carried coordinate of class k moves h -> j, the others stay
                E = np.ones((1, 1))
                for kk in cidx:
                    if kk == k:
                        Ek = np.zeros((p, p))
                        Ek[h, j] = V[h, j]
                    else:
                        Ek = np.eye(pk[kk])
                    E = np.kron(E, Ek)
                Jset = np.flatnonzero(V[:, j] > 0)
                nJ = len(Jset)
                G = np.zeros((nJ, nJ))
                for a in range(nJ):
                    i = Jset[a]
                    G[a, a] = S0[i, i]
                    for b in range(nJ):
                        if b != a:
                            i2 = Jset[b]
                            G[a, b] = S0[i, i2] * V[i2, j] / V[i, j]
                sig = np.zeros((1, nJ))
                sig[0, Jset == h] = 1.0
                DL.append(np.kron(Dk[k], E))
                sigmaL.append(sig)
                SL.append(G)
                mark_class.append(k)

    # BuTools works on np.matrix: row sums of a plain ndarray would broadcast as rows
    mx = np.asmatrix
    ret = MMAPPH1FCFS([mx(d) for d in DL], [mx(s) for s in sigmaL], [mx(s) for s in SL], 'ncMoms', 1)
    if len(mark_class) == 1:
        ret = [ret]
    Qk = np.zeros(K)
    for m, k in enumerate(mark_class):
        qm = ret[m]
        Qk[k] += float(np.asarray(qm).flatten()[0])
    Wk = np.zeros(K)
    pos = lamk > 0
    Wk[pos] = Qk[pos] / lamk[pos]
    return MmapMap1Result(
        meanQueueLength=Qk,
        meanSojournTime=Wk,
        arrivalRate=lamk,
        carry=carry,
        markCount=len(mark_class),
        analyzer="LINE:MMAP[%d]/MAP[%d]/1" % (K, K),
    )

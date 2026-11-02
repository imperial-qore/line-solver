"""
Synchronous approximation of the M/G/c/K queue with dual bounds.

Key functions:
    qsys_mgck_sync: German's synchronized faster/slower M/G/c/K models

References:
    Original MATLAB: matlab/src/api/qsys/qsys_mgck_sync.m
    R. German, On Synchronous Approximations of Non-Markovian Processes with
        Dual Bounds, EPEW 2025. Code: github.com/cs7org/MD2K-SynchronousApproximation
    R. German, Performance Analysis of Communication Systems with
        Non-Markovian Stochastic Petri Nets, Wiley, 2000.
"""

from typing import Any, Dict, List, Tuple

import numpy as np

from .mapg1k import qsys_svclaw_coeffs
from line_solver.api.io.errors import LineInputError, LineNumericalValueError, LineUnsupportedValueError

__all__ = ['qsys_mgck_sync']


def qsys_mgck_sync(lam: float, c: int, K: int, svc: Dict[str, Any], variant: str,
                   nphases: int = 0, tol: float = 1e-12, nmax: int = 200000) -> Dict[str, Any]:
    """
    Synchronous approximation of the M/G/c/K queue with dual bounds (German, EPEW 2025).

    The concurrent service clocks of the c servers are replaced by clocks that
    are synchronized, so that at most one non-Markovian activity is enabled at
    any time and the process is solved exactly by Markov renewal theory through
    its embedded Markov chain. Synchronizing is done so that every customer
    receives either its true service time or a shorter one (variant='faster')
    or a longer one ('slower'), which brackets the M/G/c/K measures: the faster
    model gives a lower bound on the mean number in system, on the response
    time and on P(full), and an upper bound on P(idle) and the throughput; the
    slower model gives the opposite bounds. The argument is customer-wise and
    holds without losses; with blocking the bounds are observed, not proven.

    Args:
        lam: Poisson arrival rate (> 0)
        c: number of identical FCFS servers (>= 1)
        K: system capacity, jobs in service included (K >= c)
        svc: service time descriptor, as in qsys_mapg1k: dict with key 'type'
            among 'det' (d), 'gamma' (alpha, theta), 'ph' (alpha, T) and
            'density' (pdf, optional tmax)
        variant: 'faster' or 'slower'
        nphases: N >= 1 uses the synchronous phase expansion (deterministic
            service only): one server, the owner, keeps its exact service time,
            and the others count phases of length d/N on the owner's lattice,
            so that the faster/slower rounding applies to one phase only and
            the two bounds close in as N grows. N = 0 (default) is the
            approximation without state expansion.
        tol, nmax: control the uniformization series of the service law

    Returns:
        Dict with queueLengthDist (P(n jobs), n = 0..K), p0, pK,
        meanQueueLength, meanQueueLengthQ, throughput, lossProbability,
        meanSojournTime, meanWaitingTime, utilization (mean busy servers / c
        in the synchronized model), variant, nphases, stateSpaceSize, analyzer.

    Notes:
        Without expansion the state is the number of jobs in system and all
        jobs in service share one clock. 'faster': an arrival that finds a free
        server joins the running batch and completes with it. 'slower': such an
        arrival preempts the clock, so the whole batch restarts with it. On
        expiry min(i,c) jobs depart and the next min(i-c,c) start together.
        For c = 1 both variants are the exact M/G/1/K queue.

        With expansion the state is (a, B, q): a = 1 when the owner is busy, B
        the multiset of phases completed by the other busy servers, q the
        waiting jobs. See the MATLAB reference for the full description.

        The 'slower' expansion counts the jobs in phase -1 as in system. The
        reference notebooks leave those states out of the aggregation, which
        is why Table 1 of German25 reports R = 1.04482 at N = 10 for
        lambda = 0.5, where this function returns 1.05607 (both upper bounds
        of the exact 1.0375).

    Embedded chain (German 2000, cascaded embedding for the expansion):
        P = I_E - diag^{-1}(Q_E) Q_E + Omega*Delta + Psi*Qbar
        C = -diag^{-1}(Q_E) + Psi,   pi = u*C/(u*C*e),  u = u*P
    with Omega = I_G E[exp(Q_G S)], Psi = I_G E[int_0^S exp(Q_G t) dt], both
    evaluated by uniformization of Q_G at rate lam.
    """
    if not np.isscalar(lam) or not np.isreal(lam) or not (lam > 0):
        raise LineInputError('qsys_mgck_sync: lambda must be a positive real scalar')
    if not np.isscalar(c) or c < 1 or int(c) != c:
        raise LineInputError('qsys_mgck_sync: c must be a positive integer')
    if not np.isscalar(K) or K < c or int(K) != K:
        raise LineInputError('qsys_mgck_sync: K must be an integer >= c')
    if not np.isscalar(nphases) or nphases < 0 or int(nphases) != nphases:
        raise LineInputError('qsys_mgck_sync: nphases must be a non-negative integer')
    variant = str(variant).lower()
    if variant not in ('faster', 'slower'):
        raise LineInputError("qsys_mgck_sync: unknown variant '%s'; use 'faster' or 'slower'." % variant)
    if not isinstance(svc, dict) or 'type' not in svc:
        raise LineInputError("qsys_mgck_sync: service descriptor must be a dict with a 'type' key.")
    lam = float(lam)
    c = int(c)
    K = int(K)
    nph = int(nphases)
    faster = variant == 'faster'

    if nph == 0:
        pi, level = _plain(lam, c, K, svc, faster, tol, nmax)
    else:
        if str(svc['type']).lower() != 'det':
            raise LineUnsupportedValueError(
                'qsys_mgck_sync: the synchronous phase expansion (nphases >= 1) requires a '
                'deterministic service time.', error_id='LINE:unsupported:Distribution')
        pi, level = _expanded(lam, c, K, float(svc['d']), nph, faster, tol, nmax)

    plevel = np.zeros(K + 1)
    np.add.at(plevel, level, pi)
    n = np.arange(K + 1)
    L = float(n @ plevel)
    Lq = float(np.maximum(n - c, 0) @ plevel)
    pK = float(plevel[K])
    X = lam * (1.0 - pK)

    if nph == 0:
        analyzer = 'sync.%s:M/G/%d/%d' % (variant, c, K)
    else:
        analyzer = 'sync.%s.n%d:M/D/%d/%d' % (variant, nph, c, K)
    return {
        'queueLengthDist': plevel,
        'p0': float(plevel[0]),
        'pK': pK,
        'meanQueueLength': L,
        'meanQueueLengthQ': Lq,
        'throughput': X,
        'lossProbability': pK,
        'meanSojournTime': L / X,
        'meanWaitingTime': Lq / X,
        'utilization': float(np.minimum(n, c) @ plevel) / c,
        'variant': variant,
        'nphases': nph,
        'stateSpaceSize': int(pi.size),
        'analyzer': analyzer,
    }


def _plain(lam, c, K, svc, faster, tol, nmax):
    """Synchronous approximation without state expansion; state index i <-> i jobs."""
    dim = K + 1
    Q = np.zeros((dim, dim))
    Qbar = np.zeros((dim, dim))
    Delta = np.zeros((dim, dim))
    Q[0, 0] = -lam
    Q[0, 1] = lam
    for i in range(1, K + 1):
        if i < K:
            Q[i, i] = -lam
            if not faster and i < c:
                Qbar[i, i + 1] = lam   # joining a partial batch restarts its clock
            else:
                Q[i, i + 1] = lam
        Delta[i, max(i - c, 0)] = 1.0
    IE = np.zeros((dim, dim))
    IE[0, 0] = 1.0
    IG = np.eye(dim) - IE
    cn, _ = qsys_svclaw_coeffs(svc, lam, tol, nmax)
    Om, Ps = _unif(IG @ Q, cn, lam)
    Om = IG @ Om
    Ps = IG @ Ps
    pi = _emc(Q, IE, Om @ Delta, Ps, Qbar)
    return pi, np.arange(K + 1)


def _tick(a, q, B, nph):
    """Advance every non-owner phase by one tick; a completed job frees its server for a waiting one,
    which starts at phase 0 on the boundary."""
    B = [b + 1 for b in B]
    done = sum(1 for b in B if b >= nph)
    B = [b for b in B if b < nph]
    start = min(done, q)
    return (a, q - start) + tuple(sorted(B + [0] * start))


def _expanded(lam, c, K, d, nph, faster, tol, nmax):
    """Synchronous phase expansion; states are (a, q, sorted B phases)."""
    lo = 0 if faster else -1
    keys: Dict[Tuple[int, ...], int] = {}
    states: List[Tuple[int, ...]] = []

    def add(s):
        s = tuple(int(x) for x in s)
        idx = keys.get(s)
        if idx is None:
            idx = len(states)
            states.append(s)
            keys[s] = idx
        return idx

    add((0, 0))
    # transitions as triplets: Q, Qbar, DBA (tick, owner busy), DA (owner completion), DB (tick, owner idle)
    T = {k: [] for k in ('Q', 'Qbar', 'DBA', 'DA', 'DB')}
    inA: List[bool] = []
    inB: List[bool] = []
    head = 0
    while head < len(states):
        s = states[head]
        a, q, B = s[0], s[1], list(s[2:])
        tot = a + q + len(B)
        if tot == 0:
            T['Q'].append((head, head, -lam))
            T['Q'].append((head, add((1, 0)), lam / c))
            if c > 1:
                T['Q'].append((head, add((0, 0, 0)), lam * (c - 1) / c))
            inA.append(False)
            inB.append(False)
        elif a == 1:
            inA.append(True)
            inB.append(False)
            if tot < K:
                if 1 + len(B) < c:
                    t = (1, 0) + tuple(sorted(B + [lo]))
                else:
                    t = (1, q + 1) + tuple(B)
                T['Q'].append((head, head, -lam))
                T['Q'].append((head, add(t), lam))
            T['DBA'].append((head, add(_tick(1, q, B, nph)), 1.0))
            t = (1, q - 1) + tuple(B) if q > 0 else (0, 0) + tuple(B)
            T['DA'].append((head, add(t), 1.0))
        else:
            inA.append(False)
            inB.append(True)
            if tot < K:
                if faster:
                    Bn = [b + 1 for b in B if b + 1 < nph]   # a credited phase may complete the service
                else:
                    Bn = B
                T['Q'].append((head, head, -lam))
                T['Qbar'].append((head, add((1, 0) + tuple(Bn)), lam))
            T['DB'].append((head, add(_tick(0, q, B, nph)), 1.0))
        head += 1
    dim = len(states)

    def mat(trip):
        M = np.zeros((dim, dim))
        if trip:
            r, col, v = zip(*trip)
            np.add.at(M, (np.array(r), np.array(col)), np.array(v, dtype=float))
        return M

    Q = mat(T['Q'])
    Qbar = mat(T['Qbar'])
    DBA = mat(T['DBA'])
    DA = mat(T['DA'])
    DB = mat(T['DB'])
    inA_v = np.array(inA, dtype=bool)
    inB_v = np.array(inB, dtype=bool)
    IE = np.diag((~inA_v & ~inB_v).astype(float))
    IA = np.diag(inA_v.astype(float))
    IB = np.diag(inB_v.astype(float))

    theta = d / nph
    cn, _ = qsys_svclaw_coeffs({'type': 'det', 'd': theta}, lam, tol, nmax)
    eA, iA = _unif(IA @ Q, cn, lam)
    OmTick = IA @ eA @ DBA            # one tick with the owner busy, phases advanced
    PsiTick = IA @ iA @ IA
    PsiA = PsiTick.copy()
    W = OmTick.copy()
    for _ in range(nph - 1):
        PsiA = PsiA + W @ PsiTick
        W = W @ OmTick
    OmA = W @ DA                      # owner service: N ticks then its completion
    eB, iB = _unif(IB @ Q, cn, lam)
    OmB = IB @ eB @ DB
    PsiB = IB @ iB @ IB
    pi = _emc(Q, IE, OmA + OmB, PsiA + PsiB, Qbar)
    level = np.array([s[0] + s[1] + len(s) - 2 for s in states], dtype=int)
    return pi, level


def _unif(QG, cn, theta):
    """Om = E[exp(QG*S)], Ps = E[int_0^S exp(QG*t) dt] from c_n at rate theta, d_n = (1 - sum_{k<=n} c_k)/theta."""
    dim = QG.shape[0]
    P = np.eye(dim) + QG / theta
    tailc = np.cumsum(cn[::-1])[::-1]
    dn = np.concatenate([tailc[1:], [0.0]]) / theta
    Om = np.zeros((dim, dim))
    Ps = np.zeros((dim, dim))
    Pn = np.eye(dim)
    for k in range(cn.size):
        Om += cn[k] * Pn
        Ps += dn[k] * Pn
        if k < cn.size - 1:
            Pn = Pn @ P
    return Om, Ps


def _emc(Q, IE, OmDelta, Psi, Qbar):
    """Stationary law of the embedded chain at regenerations, converted to time."""
    dim = Q.shape[0]
    QE = IE @ Q
    dq = np.diag(QE)
    dinv = np.zeros(dim)
    nz = dq != 0
    dinv[nz] = 1.0 / dq[nz]
    P = IE - np.diag(dinv) @ QE + OmDelta + Psi @ Qbar
    C = -np.diag(dinv) + Psi
    rowdev = float(np.max(np.abs(P.sum(axis=1) - 1.0)))
    if rowdev > 1e-8:
        raise LineNumericalValueError('qsys_mgck_sync: embedded chain rows deviate from 1 by %.2e; '
                                      'raise nmax.' % rowdev, error_id='LINE:numerical:NonConvergence')
    A = (P - np.eye(dim)).T.copy()
    A[dim - 1, :] = C @ np.ones(dim)
    b = np.zeros(dim)
    b[dim - 1] = 1.0
    u = np.linalg.solve(A, b)
    pi = u @ C
    return pi / pi.sum()

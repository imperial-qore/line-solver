"""
Linear-programming bounds on the mean marking and the throughputs of a
stochastic timed Petri net.

The stationary chain is relaxed to a MOMENT POLYTOPE: the uniformized evolution
equation is written for E[X_p], E[X_p^2] and E[X_p1 X_p2], which gives linear
equalities among the mean marking x, the enabling probabilities q and the
products y(p,t) = E[X_p e_t]; behavioural and probabilistic inequalities are
added on top; and every reported measure is then obtained by minimising and
maximising its linear form over that polytope. Any stationary point of the true
chain satisfies every row, so the two optima BRACKET the exact value whatever
the polytope leaves out.

This is the Petri-net sibling of the QRF bounds in SolverBA: same technique, a
different index space, and a LINEAR objective, so there is no stationary point
to escape from and the answer is a property of the model alone.

VARIABLES, over place levels l = 0..L-1 and modes e = 0..E-1:

  x(l)     E[X_l], mean tokens                            >= 0
  q(e)     P(mode e enabled)                              in [0,1]
  th(e)    throughput of mode e                           >= 0
  u(e)     state-equation firing counts                   >= 0
  y(l,e)   E[X_l e_e]                                     >= 0   (Markovian only)

u is EXISTENTIAL and is not reported: E[X] is a convex combination of reachable
markings, each of which is m0 + C h for some nonnegative integer h, so the mean
satisfies m0 + C u for some nonnegative real u. It is not a mean firing count
and has no steady-state value.

LEVELS ARE (place, class) PAIRS, PLACE-MAJOR, level pp*R + k, the same
coordinates spn_mdd, spn_sinvariants and spn_conv use. MODES are (transition,
mode) pairs in node order.

THE TOKEN COUNTS CREATED BY A FIRING ARE DETERMINISTIC IN LINE, which removes a
whole branch of the reference: it allows sigma_{t,p}(n) to be random and splits
the covariance family into an independent case (its eq. 7) and a selective one
(its eq. 8). set_firing_outcome takes an integer weight, so E[sigma^2] =
sigma^2 and E[sigma_p1 sigma_p2] = sigma_p1 sigma_p2 hold exactly and eq. (7)
is the correct form. Eq. (8) has no LINE model behind it and is deliberately
absent.

LIVENESS IS OFF BY DEFAULT, AND THAT IS DELIBERATE. The reference's two
liveness rows (sum_t q_t >= 1 and x_p <= sum_t y_{p,t}) hold only on a live
net, and liveness is not something this function can cheaply certify -- an
inhibitor arc alone is enough to deadlock a net that looks well formed. A bound
that silently assumed it would be wrong rather than loose on exactly the models
where a bound is most wanted, so the rows are opt-in.

WHAT THE ROWS ARE WORTH, MEASURED. They are the whole of the lower side. On the
reference's own Table 2 (its Fig. 2b production line, five rate vectors)
assumelive reproduces its published l.b. column to four decimals -- 1.1653
against 1.165, 1.8288 against 1.829, 1.5814 against 1.581, 1.3592 against
1.359, 1.3497 against 1.350 -- while without them the Markovian lower bound
collapses onto the OPERATIONAL one (0.9302, 1.4815, 1.1111, 1.1110 against that
column's 0.930, 1.481, 1.111, 1.111) on four of the five. The upper side needs
neither row and matches the published u.b.2 either way.

THE LP IS ASSEMBLED HERE RATHER THAN THROUGH MapqnLpModel. That helper is
generic enough, but it re-assembles its sparse matrices on every solve and this
bound issues one solve per reported cell; it also raises on an infeasible LP
where the MATLAB reference returns NaN. Building the triplets directly keeps
the four ports structurally identical and the failure semantics the same.

Reference:
    Z. Liu, "Performance Analysis of Stochastic Timed Petri Nets Using Linear
    Programming Approach", IEEE Trans. Software Engineering 24(11), 1998,
    1014-1030. The constraint families are its Table 1, p. 1022; the bracket
    statement is its Theorem 3, p. 1021.

See also: spn_sinvariants, spn_metrics, spn_mdd.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, List, Optional, Sequence

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from ..io.logging import line_error
from ..sn.network_struct import NodeType
from .sinvariants import spn_sinvariants


def _param(nparam, name, default=None):
    if nparam is None:
        return default
    if isinstance(nparam, dict):
        return nparam.get(name, default)
    return getattr(nparam, name, default)


def _timing_name(t) -> str:
    # TimingStrategy lives in lang.nodes, which the api layer does not import;
    # spn_mdd compares by name for the same reason.
    if t is None:
        return ''
    if hasattr(t, 'name'):
        return str(t.name).upper()
    return str(t).upper().split('.')[-1]


def _arcvec(mat, places, R, nnodes, fillval):
    """(nnodes x nclasses) arc matrix -> length P*R place-major level vector.

    The row index is a NODE index; fillval is 0 for enabling and firing and inf
    for inhibiting, where inf means "no arc" and 0 would mean "inhibited
    always".
    """
    P = len(places)
    v = np.full(P * R, fillval, dtype=float)
    if mat is None:
        return v
    m = np.asarray(mat, dtype=float).reshape(nnodes, R)
    for pp in range(P):
        for k in range(R):
            x = m[places[pp], k]
            if fillval == 0.0:
                x = max(0.0, x)
            v[pp * R + k] = x
    return v


def _modes(sn, places, R, markovian):
    """The (transition, mode) table over place-major levels.

    spn_mdd builds the same table, but only as a step of reachable-set
    construction, which is the cost this bound exists to avoid.
    """
    nodetype = np.ravel(np.asarray(sn.nodetype, dtype=int))
    transitions = [int(i) for i in np.nonzero(nodetype == int(NodeType.TRANSITION))[0]]
    nnodes = int(sn.nnodes)
    md: List[Dict] = []
    for ind in transitions:
        nparam = sn.nodeparam[ind] if sn.nodeparam is not None else None
        nmodes = int(_param(nparam, 'nmodes', 0) or 0)
        enabling = _param(nparam, 'enabling', None) or []
        inhibiting = _param(nparam, 'inhibiting', None) or []
        firing = _param(nparam, 'firing', None) or []
        firingproc = _param(nparam, 'firingproc', None) or []
        firingpie = _param(nparam, 'firingpie', None) or []
        firingdep = _param(nparam, 'firingdep', None) or []
        nmodeservers = np.ravel(np.asarray(
            _param(nparam, 'nmodeservers', np.ones(nmodes)), dtype=float))
        timing = _param(nparam, 'timingstrategies', None)
        if timing is None:
            timing = _param(nparam, 'timing', None) or []
        for m in range(nmodes):
            if m < len(timing) and _timing_name(timing[m]) == 'IMMEDIATE':
                line_error('spn_lpbnd',
                           'mode %d of node %d is IMMEDIATE; the moment relaxation is written '
                           'for a net whose transitions all have finite rates, so vanishing '
                           'states must be eliminated first' % (m + 1, ind + 1), error_id='LINE:unsupported:Immediate')
            if m < len(firingdep) and firingdep[m] is not None:
                line_error('spn_lpbnd',
                           'mode %d of node %d has a marking-dependent firing rate; the '
                           'uniformization step needs one rate per mode' % (m + 1, ind + 1), error_id='LINE:unsupported:FiringRateDependence')
            servers = float(nmodeservers[m]) if m < nmodeservers.size else 1.0
            # A PHASE-TYPE FIRING LAW IS WHERE THE TWO VARIANTS PART. The mean
            # of a (D0,D1) pair is pie*(-D0)^-1*1 and is all the operational
            # bound needs; the Markovian one needs the marking alone to be the
            # state, which a multi-phase mode breaks. A law that is not
            # phase-type at all reaches sn as its own parameter list (Pareto
            # stores (shape, scale)), with no mean recoverable without a
            # per-distribution table, so BOTH variants refuse it.
            proc = firingproc[m] if m < len(firingproc) else None
            D0 = None
            if proc is not None and len(proc) >= 2:
                cand = np.asarray(proc[0], dtype=float)
                if cand.ndim == 2 and cand.shape[0] == cand.shape[1]:
                    D0 = cand
                    D1 = np.asarray(proc[1], dtype=float)
            if D0 is None:
                line_error('spn_lpbnd',
                           'mode %d of node %d has a firing law that is not phase-type; sn '
                           'carries its own parameters rather than a (D0,D1) pair, so neither '
                           'the Markovian nor the operational bound can read a mean firing rate '
                           'from it. Use a phase-type law, or an exact solver' % (m + 1, ind + 1), error_id='LINE:unsupported:NonMarkovian')
            nph = D0.shape[0]
            if servers != 1 and nph > 1:
                line_error('spn_lpbnd',
                           'mode %d of node %d has %g servers and a phase-type firing time; the '
                           "K-fold expansion of the reference's Section 7 is written for "
                           'exponential servers, and its state-machine expansion for a single '
                           'server, so the combination has no expansion' % (m + 1, ind + 1, servers),
                           error_id='LINE:unsupported:MultiServer')
            pv = np.ones(1)
            if nph == 1:
                rate = float(np.ravel(D1)[0])
            else:
                pv = firingpie[m] if m < len(firingpie) else None
                # a missing entry vector is e_1, as in the MATLAB reference and
                # the JAR (spn_lpbnd.m i_modes), not the uniform vector
                pv = np.eye(1, nph).ravel() if pv is None or len(pv) == 0 \
                    else np.ravel(np.asarray(pv, dtype=float))
                pv = pv / pv.sum()
                rate = 1.0 / float(pv @ np.linalg.solve(-D0, np.ones(nph)))
            if not np.isfinite(rate) or rate <= 0:
                line_error('spn_lpbnd',
                           'mode %d of node %d has mean firing rate %g; a bound needs a finite '
                           'positive one' % (m + 1, ind + 1, rate), error_id='LINE:input:Model')
            md.append({
                'trans': ind,
                'mode': m,
                'enab': _arcvec(enabling[m] if m < len(enabling) else None,
                                places, R, nnodes, 0.0),
                'inhib': _arcvec(inhibiting[m] if m < len(inhibiting) else None,
                                 places, R, nnodes, np.inf),
                'fire': _arcvec(firing[m] if m < len(firing) else None,
                                places, R, nnodes, 0.0),
                'rate': rate,
                'servers': servers,
                'nph': nph,
                'D0': np.asarray(D0, dtype=float),
                # LINE restarts a phase-type firing from firingpie and reads
                # only the row sums of D1 at completion (afterGlobalEvent)
                'exit': np.asarray(D1, dtype=float).sum(axis=1),
                'pie': pv,
            })
    if not md:
        line_error('spn_lpbnd', 'the net has no firing mode', error_id='LINE:input:Model')
    return md


def _expand(md, PI, SG, ETA, mu, S, V, m0, B, markovian):
    """The equivalent exponential single-server net of the reference's Sec. 7.

    K-FOLD TRANSITIONS. A mode with c servers fires at rate min(d, c) mu, where
    d is its enabling degree (afterGlobalEvent). It becomes K = min(c, d_max)
    copies, copy k consuming k*pi and returning (k-1)*pi, so it is enabled
    exactly when d >= k and its firing has the declared effect; d_max is read
    off the invariant caps B, and an infinite-server mode with no finite cap is
    refused, since the reference's construction needs bounded markings. A
    single-server exponential mode is the case K = 1, carried over as it is.

    STATE MACHINES. On the Markovian side a phase-type mode (alpha, D0, s)
    becomes one level per phase (holding one token, a new invariant) and the
    modes: phase move i -> j at D0(i,j), with test arcs on its inputs, and
    completion from i with next phase j at s_i alpha_j, which consumes and
    creates as the declared mode does. The reference's construction is AGE
    memory; LINE restarts a disabled firing (afterGlobalEvent drops the phase),
    and the two coincide exactly when the mode, once enabled, stays enabled
    until it fires. That is required here: no other mode may remove tokens from
    one of its input levels or add tokens to one of its inhibitor levels.
    """
    E0, L0 = PI.shape
    rows_pi, rows_sg, rows_eta, rates = [], [], [], []
    parent, comp = [], []
    reps = [[] for _ in range(E0)]
    phase_of = []  # (mode, nph, first new level)
    Lx = L0
    for e in range(E0):
        if markovian and md[e]['nph'] > 1:
            phase_of.append((e, md[e]['nph'], Lx))
            Lx += md[e]['nph']
    NET = SG - PI

    def pad(v, extra):
        out = np.zeros(Lx) if not np.isinf(extra) else np.full(Lx, np.inf)
        out[:L0] = v
        return out

    for e in range(E0):
        c = md[e]['servers']
        nph = md[e]['nph']
        if markovian and nph > 1:
            others = [x for x in range(E0) if x != e]
            for l in range(L0):
                if PI[e, l] > 0 and any(NET[x, l] < 0 for x in others) or \
                        np.isfinite(ETA[e, l]) and any(NET[x, l] > 0 for x in others):
                    line_error('spn_lpbnd',
                               'mode %d of node %d has a phase-type firing time and another mode '
                               'can disable it before it fires; LINE restarts a disabled firing, '
                               "while the state-machine expansion of the reference's Section 7 "
                               'keeps its phase, and the two agree only on a mode that stays '
                               'enabled until it fires. Use the operational bound, which needs '
                               'only the mean' % (md[e]['mode'] + 1, md[e]['trans'] + 1),
                               error_id='LINE:unsupported:PhaseType')
            base = [b for (x, n, b) in phase_of if x == e][0]
            D0 = md[e]['D0']
            ex = md[e]['exit']
            alpha = md[e]['pie']
            first = {}
            for i in range(nph):
                for j in range(nph):
                    if i != j and D0[i, j] > 0:
                        a = pad(PI[e], 0.0)
                        a[base + i] += 1.0
                        b = pad(PI[e], 0.0)
                        b[base + j] += 1.0
                        first.setdefault(i, len(rates))
                        rows_pi.append(a); rows_sg.append(b)
                        rows_eta.append(pad(ETA[e], np.inf)); rates.append(D0[i, j])
                        parent.append(e); comp.append(0)
            for i in range(nph):
                for j in range(nph):
                    if ex[i] * alpha[j] > 0:
                        a = pad(PI[e], 0.0)
                        a[base + i] += 1.0
                        b = pad(SG[e], 0.0)
                        b[base + j] += 1.0
                        first.setdefault(i, len(rates))
                        rows_pi.append(a); rows_sg.append(b)
                        rows_eta.append(pad(ETA[e], np.inf)); rates.append(ex[i] * alpha[j])
                        parent.append(e); comp.append(1)
            reps[e] = [first[i] for i in sorted(first)]
            continue
        if c == 1:
            K = 1
        else:
            ent = np.nonzero(PI[e, :] > 0)[0]
            dmax = min([np.floor(B[l] / PI[e, l]) for l in ent]) if ent.size else np.inf
            K = min(c, dmax)
            if not np.isfinite(K):
                line_error('spn_lpbnd',
                           'mode %d of node %d has %g servers and no finite bound on its '
                           "enabling degree; the K-fold expansion of the reference's Section 7 "
                           'needs bounded markings' % (md[e]['mode'] + 1, md[e]['trans'] + 1, c),
                           error_id='LINE:unsupported:MultiServer')
            K = max(1, int(K))
        for k in range(1, K + 1):
            if k == 1:
                reps[e] = [len(rates)]
            rows_pi.append(pad(k * PI[e], 0.0))
            rows_sg.append(pad(SG[e] + (k - 1) * PI[e], 0.0))
            rows_eta.append(pad(ETA[e], np.inf))
            rates.append(mu[e])
            parent.append(e); comp.append(1)
    PIx = np.vstack(rows_pi)
    SGx = np.vstack(rows_sg)
    ETAx = np.vstack(rows_eta)
    mux = np.asarray(rates, dtype=float)
    nnew = Lx - L0
    Sx = np.hstack([S, np.zeros((S.shape[0], nnew))]) if S.shape[0] else np.zeros((0, Lx))
    Vx = list(V)
    m0x = np.concatenate([m0, np.zeros(nnew)])
    Bx = np.concatenate([B, np.ones(nnew)])
    for (e, n, b) in phase_of:
        row = np.zeros(Lx)
        row[b:b + n] = 1.0
        Sx = np.vstack([Sx, row])
        Vx.append(1.0)
        j0 = int(np.nonzero(md[e]['pie'] > 0)[0][0])
        m0x[b + j0] = 1.0
    return (PIx, SGx, ETAx, mux, Sx, np.asarray(Vx, dtype=float), m0x, Bx,
            parent, comp, reps)


def _initmarking(sn, places, R):
    """Declared tokens per (place, class), or None when nothing is set."""
    nodetostateful = np.ravel(np.asarray(sn.nodeToStateful, dtype=int)) \
        if getattr(sn, 'nodeToStateful', None) is not None else None
    state = getattr(sn, 'state', None)
    if nodetostateful is None or state is None:
        return None
    init = np.zeros(len(places) * R)
    anyset = False
    for pp, nd in enumerate(places):
        isf = int(nodetostateful[nd])
        if isf < 0 or isf >= len(state) or state[isf] is None:
            continue
        row = np.ravel(np.asarray(state[isf], dtype=float))
        if row.size == 0:
            continue
        row = np.asarray(state[isf], dtype=float)
        row = row[0, :] if row.ndim == 2 else row
        for k in range(min(R, row.size)):
            init[pp * R + k] = row[k]
            anyset = anyset or row[k] > 0
    return init if anyset else None


def _levelbounds(S, V, L):
    """Tightest a priori bound per level, from the P-invariants."""
    B = np.full(L, np.inf)
    for i in range(len(V)):
        for l in range(L):
            if S[i][l] > 0:
                B[l] = min(B[l], np.floor(V[i] / S[i][l]))
    return B


def _cyclic_mva(D, N):
    """Throughput of a closed single-class network of single-server stations
    with demands D at population N, by exact MVA; 0 at N = 0."""
    D = np.asarray(D, dtype=float)
    Q = np.zeros(D.size)
    X = 0.0
    for n in range(1, int(N) + 1):
        Rk = D * (1.0 + Q)
        X = n / float(Rk.sum())
        Q = X * Rk
    return X


def _subnet_tput(PI, SG, ETA, mu, m0, maxcircuits=1000):
    """Per-mode caps theta_e <= theta'_e of Liu (1998) Thms 1 and 2.

    theta'_e is the throughput of mode e in a subnet considered in isolation,
    for two subnet classes whose isolated throughput is a product form:

    THM 1, elementary circuits of a strongly connected marked graph. A level is
    a marked-graph level when exactly one mode consumes from it and exactly one
    mode creates on it, both with weight 1; such a level touches no mode outside
    any circuit through it, which is the theorem's isolation premise. A circuit
    over those levels whose modes are all distinct is a cyclic network of
    single-server stations, one per mode, holding the circuit's tokens.

    THM 2, strongly connected state machines. A state-machine mode consumes one
    token from exactly one level and creates one on exactly one level; a
    state-machine level is touched only by such modes. A strongly connected
    component of those levels that every touching mode keeps inside is a closed
    Gordon-Newell network with one station per level. Its modes have a single
    input level in the whole net, so every conflict in it is an equal conflict
    there, which is the theorem's premise.

    A mode with an inhibitor arc on a level of its own subnet keeps that arc in
    isolation and breaks the product form, so such a subnet is skipped. Every
    cap is valid whatever subnets are left out; the set is only a tightening.
    """
    E, L = PI.shape
    cap = np.full(E, np.inf)
    ins = [np.nonzero(PI[:, l] > 0)[0] for l in range(L)]
    outs = [np.nonzero(SG[:, l] > 0)[0] for l in range(L)]

    # ---- Thm 1: circuits over marked-graph levels
    mg = np.zeros(L, dtype=bool)
    nxt_mode = np.full(L, -1, dtype=int)
    for l in range(L):
        if ins[l].size == 1 and outs[l].size == 1 and PI[ins[l][0], l] == 1 \
                and SG[outs[l][0], l] == 1:
            mg[l] = True
            nxt_mode[l] = ins[l][0]
    succ = [[] for _ in range(L)]
    for l in range(L):
        if mg[l]:
            e = nxt_mode[l]
            succ[l] = [l2 for l2 in range(L) if mg[l2] and SG[e, l2] > 0]
    circuits = []
    for s0 in range(L):
        if not mg[s0] or len(circuits) >= maxcircuits:
            continue
        stack = [(s0, iter(succ[s0]))]
        path = [s0]
        onpath = {s0}
        while stack and len(circuits) < maxcircuits:
            node, it = stack[-1]
            advanced = False
            for l2 in it:
                if l2 == s0:
                    circuits.append(list(path))
                elif l2 > s0 and l2 not in onpath:
                    path.append(l2)
                    onpath.add(l2)
                    stack.append((l2, iter(succ[l2])))
                    advanced = True
                    break
            if not advanced:
                stack.pop()
                onpath.discard(path.pop())
    for circ in circuits:
        cm = [int(nxt_mode[l]) for l in circ]
        if len(set(cm)) != len(cm):
            continue
        if any(np.isfinite(ETA[e, l]) for e in cm for l in circ):
            continue
        N = float(sum(m0[l] for l in circ))
        X = _cyclic_mva(1.0 / mu[cm], round(N))
        for e in cm:
            cap[e] = min(cap[e], X)

    # ---- Thm 2: strongly connected state machines
    sm_mode = np.zeros(E, dtype=bool)
    src = np.full(E, -1, dtype=int)
    dst = np.full(E, -1, dtype=int)
    for e in range(E):
        a = np.nonzero(PI[e, :] > 0)[0]
        b = np.nonzero(SG[e, :] > 0)[0]
        if a.size == 1 and b.size == 1 and PI[e, a[0]] == 1 and SG[e, b[0]] == 1:
            sm_mode[e] = True
            src[e] = a[0]
            dst[e] = b[0]
    sm = np.zeros(L, dtype=bool)
    for l in range(L):
        touch = np.union1d(ins[l], outs[l])
        sm[l] = touch.size > 0 and bool(np.all(sm_mode[touch]))
    reach = np.zeros((L, L), dtype=bool)
    for l in range(L):
        if not sm[l]:
            continue
        seen = {l}
        todo = [l]
        while todo:
            u = todo.pop()
            for e in ins[u]:
                v = int(dst[e])
                if sm[v] and v not in seen:
                    seen.add(v)
                    todo.append(v)
        for v in seen:
            reach[l, v] = True
    done = np.zeros(L, dtype=bool)
    for l in range(L):
        if not sm[l] or done[l]:
            continue
        comp = [v for v in range(L) if reach[l, v] and reach[v, l]]
        for v in comp:
            done[v] = True
        cset = set(comp)
        cmodes = sorted({int(e) for v in comp for e in np.union1d(ins[v], outs[v])})
        if any(int(src[e]) not in cset or int(dst[e]) not in cset for e in cmodes):
            continue
        if any(np.isfinite(ETA[e, v]) for e in cmodes for v in comp):
            continue
        pos = {v: i for i, v in enumerate(comp)}
        n = len(comp)
        rate = np.zeros(n)
        Pm = np.zeros((n, n))
        for e in cmodes:
            rate[pos[int(src[e])]] += mu[e]
        for e in cmodes:
            i = pos[int(src[e])]
            Pm[i, pos[int(dst[e])]] += mu[e] / rate[i]
        # visit ratios v = v P with v[0] = 1
        A = (np.eye(n) - Pm).T
        A[0, :] = 0.0
        A[0, 0] = 1.0
        rhs = np.zeros(n)
        rhs[0] = 1.0
        vis = np.linalg.solve(A, rhs)
        N = float(sum(m0[v] for v in comp))
        X = _cyclic_mva(vis / rate, round(N))
        for e in cmodes:
            i = pos[int(src[e])]
            cap[e] = min(cap[e], X * vis[i] * mu[e] / rate[i])
    return cap


class _Rows:
    """Triplet accumulator for one relation family."""

    def __init__(self):
        self.r: List[int] = []
        self.c: List[int] = []
        self.v: List[float] = []
        self.b: List[float] = []
        self.n = 0

    def add(self, idx, val, rhs):
        idx = np.asarray(idx, dtype=np.intp).ravel()
        val = np.asarray(val, dtype=float).ravel()
        keep = val != 0
        idx = idx[keep]
        val = val[keep]
        if idx.size == 0:
            return
        self.r.extend([self.n] * idx.size)
        self.c.extend(idx.tolist())
        self.v.extend(val.tolist())
        self.b.append(float(rhs))
        self.n += 1

    def matrix(self, nv):
        if self.n == 0:
            return None, None
        # duplicate (row, col) entries are summed by COO -> CSR, which is what
        # supplies the factor of two the l1 == l2 covariance row carries
        A = coo_matrix((self.v, (self.r, self.c)), shape=(self.n, nv)).tocsr()
        return A, np.asarray(self.b, dtype=float)


def spn_lpbnd(sn, options: Optional[Dict] = None) -> Dict[str, object]:
    """Bracket the mean tokens and the throughputs of a stochastic Petri net.

    Parameters
    ----------
    sn : a NetworkStruct holding Places and Transitions
    options : dict, all keys optional
        markovian  True (default) uses the second-moment, covariance and
            Little's law families, which need exponential firing times, so a
            phase-type mode is first expanded into the state machine of its
            phases (the reference's Sec. 7; refused when another mode can
            disable it before it fires); False drops them and the whole y
            block, leaving the operational bound, which needs only a mean
            firing time and so admits any phase-type law as it is. A law that
            is not phase-type at all is refused by both.
        assumelive  False (default). True adds the two liveness rows, which are
            valid only on a live net.
        subnet  False (default). True adds the subnet-throughput caps of the
            reference's Thms 1 and 2 (its u.b.1 column): theta_e <= theta'_e,
            the throughput of e in a circuit of a strongly connected marked
            graph or in a strongly connected state machine considered in
            isolation, both solved exactly as product forms. Markovian only:
            the isolated solve needs exponential firing times.
        init  initial tokens per place level, place-major
        tol  slack added to the inequality sides, default 0
        verbose  print the polytope size

    Returns
    -------
    dict with 'places', 'levelname', 'modes', 'tokens', 'placeTput',
    'modeTput', 'modeUtil' (each a 2 x n array, row 0 the minimum and row 1 the
    maximum), 'bound', 'nplacelevels', 'nclasses', 'markovian', 'nvars',
    'nrows'.
    """
    options = options or {}
    markovian = bool(options.get('markovian', True))
    assumelive = bool(options.get('assumelive', False))
    subnet = bool(options.get('subnet', False))
    tol = float(options.get('tol', 0.0))
    verbose = bool(options.get('verbose', False))

    nodetype = np.ravel(np.asarray(sn.nodetype, dtype=int))
    places = [int(i) for i in np.nonzero(nodetype == int(NodeType.PLACE))[0]]
    if not places or not np.any(nodetype == int(NodeType.TRANSITION)):
        line_error('spn_lpbnd', 'the model holds no Place or no Transition node', error_id='LINE:input:Model')
    R = int(sn.nclasses)
    P = len(places)
    L = P * R

    md = _modes(sn, places, R, markovian)
    E = len(md)

    PI = np.zeros((E, L))
    SG = np.zeros((E, L))
    ETA = np.full((E, L), np.inf)
    for e in range(E):
        PI[e, :] = md[e]['enab']
        SG[e, :] = md[e]['fire']
        ETA[e, :] = md[e]['inhib']
    NET = SG - PI
    mu = np.array([m['rate'] for m in md], dtype=float)

    # Per-level a priori bounds and the conserved sums, both off the same
    # minimal-support P-invariant basis. The reference writes its "cycle
    # population" family for UNWEIGHTED cycles; spn_sinvariants returns the
    # weighted invariants S m = V, which are equally linear and strictly
    # tighter, so those are what is emitted.
    init = options.get('init', None)
    if init is None:
        init = _initmarking(sn, places, R)
    inv = spn_sinvariants(sn, init)
    S = np.asarray(inv['S'], dtype=float).reshape(-1, L) if len(inv['S']) else np.zeros((0, L))
    V = np.asarray(inv['V'], dtype=float).ravel()
    m0 = np.asarray(inv['m0'], dtype=float).ravel()
    B = _levelbounds(S, V, L)

    # ---- Section 7 of the reference: expand every multi-server mode into K
    # single-server copies and every phase-type mode (Markovian side) into the
    # state machine of its phases, so that the relaxation below sees an
    # equivalent net with exponential single-server modes only. The reported
    # measures are mapped back onto the declared levels and modes at the end.
    L0, E0 = L, E
    PI, SG, ETA, mu, S, V, m0, B, parent, comp, reps = _expand(
        md, PI, SG, ETA, mu, S, V, m0, B, markovian)
    L = PI.shape[1]
    E = PI.shape[0]
    NET = SG - PI

    # ---- variable layout
    ix = np.arange(L)
    iq = L + np.arange(E)
    ith = L + E + np.arange(E)
    iu = L + 2 * E + np.arange(E)
    nv = L + 3 * E
    if markovian:
        iy = (nv + np.arange(L * E)).reshape(L, E)
        nv += L * E
    else:
        iy = None

    bounds: List = [(0.0, None)] * nv
    for e in range(E):
        bounds[iq[e]] = (0.0, 1.0)
    for l in range(L):
        if np.isfinite(B[l]):
            bounds[ix[l]] = (0.0, float(B[l]))
            if markovian:
                for e in range(E):
                    bounds[iy[l, e]] = (0.0, float(B[l]))

    # ---- subnet throughputs (Thms 1 and 2), opt-in: the reference's u.b.1
    # column. A cap on th(e) is a column bound, so it enters as one.
    if subnet and markovian:
        caps = _subnet_tput(PI, SG, ETA, mu, m0)
        for e in range(E):
            if np.isfinite(caps[e]):
                bounds[ith[e]] = (0.0, float(caps[e]))

    eq = _Rows()
    ub = _Rows()

    def le(idx, val, rhs):
        ub.add(idx, val, rhs)

    def ge(idx, val, rhs):
        ub.add(idx, -np.asarray(val, dtype=float), -rhs)

    # ---- (1) throughput: th_e = mu_e q_e
    for e in range(E):
        eq.add([ith[e], iq[e]], [1.0, -mu[e]], 0.0)

    # ---- (2) flow balance: tokens are created at a level at the rate they are
    # consumed there. Holds for any stable net, Markovian or not.
    for l in range(L):
        eq.add(iq, mu * NET[:, l], 0.0)

    # ---- (3)+(4) second moment and population covariance, from the
    # stationarity of E[X_l1 X_l2] under the uniformized chain. Table 1 writes
    # the q side as four sums over set intersections; since the memberships are
    # exactly "sigma > 0" and "pi > 0", those collapse to
    #     -(sigma_1 - pi_1)(sigma_2 - pi_2) = -net_1 net_2
    # per mode, which also makes the l1 == l2 case reduce to the second-moment
    # family with no separate derivation, as the reference notes it must.
    if markovian:
        for l1 in range(L):
            for l2 in range(l1, L):
                eq.add(np.concatenate([iy[l1, :], iy[l2, :], iq]),
                       np.concatenate([mu * NET[:, l2], mu * NET[:, l1],
                                       mu * NET[:, l1] * NET[:, l2]]),
                       0.0)

    # ---- (5) liveness, only when the caller vouches for it
    if assumelive:
        ge(iq, np.ones(E), 1.0)
        if markovian:
            for l in range(L):
                le(np.concatenate([[ix[l]], iy[l, :]]),
                   np.concatenate([[1.0], -np.ones(E)]), 0.0)

    # ---- (6) conflicting transitions: a mode that consumes no more and is
    # inhibited no sooner is enabled whenever the other is
    for e1 in range(E):
        for e2 in range(E):
            if e1 == e2:
                continue
            if np.all(PI[e1, :] <= PI[e2, :]) and np.all(ETA[e1, :] >= ETA[e2, :]):
                ge([iq[e1], iq[e2]], [1.0, -1.0], 0.0)

    # ---- (7) boundedness, per level; and (8) cycle population, as the
    # weighted invariant equalities and their y companions
    if markovian:
        for l in range(L):
            if not np.isfinite(B[l]):
                continue
            for e in range(E):
                le([iy[l, e], iq[e]], [1.0, -B[l]], 0.0)
                le([ix[l], iy[l, e], iq[e]], [1.0, -1.0, B[l]], B[l])
                if B[l] > 0:
                    ge([ix[l], iy[l, e], iq[e]], [1.0 - 1.0 / B[l], -1.0, 1.0], 0.0)
    for i in range(S.shape[0]):
        eq.add(ix, S[i, :], V[i])
        if markovian:
            for e in range(E):
                eq.add(np.concatenate([iy[:, e], [iq[e]]]),
                       np.concatenate([S[i, :], [-V[i]]]), 0.0)

    # ---- (9) reachable marking: the mean lies in the state-equation cone
    for l in range(L):
        eq.add(np.concatenate([[ix[l]], iu]),
               np.concatenate([[1.0], -NET[:, l]]), m0[l])

    # ---- (10) sample-path comparisons
    if markovian:
        mutot = float(mu.sum())
        for l in range(L):
            for e in range(E):
                le([iy[l, e], ix[l]], [1.0, -1.0], 0.0)
                if PI[e, l] > 0:
                    ge([iy[l, e], iq[e]], [1.0, -PI[e, l]], 0.0)
                if np.isfinite(ETA[e, l]):
                    le([iy[l, e], iq[e]], [1.0, -(ETA[e, l] - 1.0)], 0.0)
            ge(np.concatenate([[ix[l]], iy[l, :]]),
               np.concatenate([[mutot], -mu]), 0.0)
        for e in range(E):
            ent = np.nonzero(PI[e, :] > 0)[0]
            if ent.size == 1 and not np.any(np.isfinite(ETA[e, :])):
                l = int(ent[0])
                le([ix[l], iy[l, e]], [1.0, -1.0], PI[e, l] - 1.0)

    # ---- (11) enabling bounds, from Chernoff's inequality on the marking
    for e in range(E):
        ent = np.nonzero(PI[e, :] > 0)[0]
        inh = np.nonzero(np.isfinite(ETA[e, :]))[0]
        D = ent.size + inh.size
        if D == 0:
            continue
        if ent.size and np.all(np.isfinite(B[ent])):
            idx = [iq[e]]
            val = [1.0]
            rhs = 1.0
            ok = True
            for l in ent:
                den = B[l] - PI[e, l] + 1.0
                if den <= 0:
                    ok = False
                    break
                idx.append(ix[l])
                val.append(-1.0 / den)
                rhs -= B[l] / den
            if ok:
                for l in inh:
                    idx.append(ix[l])
                    val.append(1.0 / ETA[e, l])
                ge(idx, val, rhs)
        # Upper side. Every term of the sum over input levels carries a "min"
        # operator, and Table 1's convention is that either operand may be
        # taken; each choice is a valid row and the whole set is the tightest
        # linear relaxation, so all of them are emitted while the count stays
        # small.
        ok = True
        for l in inh:
            if not np.isfinite(B[l]) or B[l] - ETA[e, l] + 1.0 <= 0:
                ok = False
                break
        if not ok:
            continue
        base = 0.0
        bidx: List[int] = []
        bval: List[float] = []
        for l in inh:
            den = B[l] - ETA[e, l] + 1.0
            base += B[l] / den
            bidx.append(ix[l])
            bval.append(1.0 / den)
        nc = ent.size
        combos = range(1 << nc) if nc <= 4 else [0, (1 << nc) - 1]
        for c in combos:
            idx = [iq[e]] + bidx
            val = [float(D)] + bval
            rhs = base
            for j in range(nc):
                l = int(ent[j])
                if (c >> j) & 1 == 0:
                    idx.append(ix[l])
                    val.append(-1.0 / PI[e, l])
                else:
                    rhs += 1.0
            le(idx, val, rhs)

    # ---- (12) Little's law at each level: the mean sojourn time of a token is
    # at least the mean minimum firing time of the modes that can remove it
    if markovian:
        for l in range(L):
            out = float(mu[PI[:, l] > 0].sum())
            if out <= 0:
                continue
            ge(np.concatenate([[ix[l]], iq]),
               np.concatenate([[out], -(mu * SG[:, l])]), 0.0)

    A_eq, b_eq = eq.matrix(nv)
    A_ub, b_ub = ub.matrix(nv)
    if b_ub is not None and tol > 0:
        b_ub = b_ub + tol

    if verbose:
        print('\nSPN -> LP: %d place levels, %d modes, %d variables, %d equalities, '
              '%d inequalities' % (L, E, nv, eq.n, ub.n))

    def solve(c, minimize):
        res = linprog(c if minimize else -c, A_ub=A_ub, b_ub=b_ub,
                      A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs',
                      options={'maxiter': 100000})
        # success is the wrong predicate on its own; the finiteness of the
        # answer is what decides, matching the MATLAB reference
        if not res.success or res.x is None or not np.all(np.isfinite(res.x)):
            return np.nan
        return res.fun if minimize else -res.fun

    def bracket(idx, val):
        c = np.zeros(nv)
        c[np.asarray(idx, dtype=np.intp).ravel()] = val
        return solve(c, True), solve(c, False)

    # Measures over the DECLARED levels and modes. A copy or a completion of
    # mode e removes e's own enabling tokens once (comp = 1); an internal phase
    # move removes none. The throughput of e sums its completing children, and
    # P(e enabled) sums one child per phase (the first copy of a multi-server
    # mode is enabled exactly when e is).
    tokens = np.full((2, L0), np.nan)
    placeTput = np.full((2, L0), np.nan)
    for l in range(L0):
        tokens[0, l], tokens[1, l] = bracket([ix[l]], 1.0)
        w = np.array([mu[x] * md[parent[x]]['enab'][l] * comp[x] for x in range(E)])
        if np.any(w > 0):
            placeTput[0, l], placeTput[1, l] = bracket(iq, w)
        else:
            placeTput[:, l] = 0.0
    modeTput = np.full((2, E0), np.nan)
    modeUtil = np.full((2, E0), np.nan)
    for e in range(E0):
        kids = [x for x in range(E) if parent[x] == e and comp[x] > 0]
        modeTput[0, e], modeTput[1, e] = bracket(ith[kids], 1.0)
        modeUtil[0, e], modeUtil[1, e] = bracket(iq[reps[e]], 1.0)

    levelname = []
    for pp in range(P):
        for k in range(R):
            levelname.append('%s.%s' % (sn.nodenames[places[pp]], sn.classnames[k]))

    return {
        'places': places,
        'levelname': levelname,
        'modes': md,
        'tokens': tokens,
        'placeTput': placeTput,
        'modeTput': modeTput,
        'modeUtil': modeUtil,
        'bound': B[:L0],
        'nplacelevels': L0,
        'nclasses': R,
        'markovian': markovian,
        'nvars': nv,
        'nrows': eq.n + ub.n,
    }


__all__ = ['spn_lpbnd']

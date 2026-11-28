"""
Infinite-state stochastic Petri nets (iSPN) by the matrix-geometric method.

Port of matlab/src/api/spn/spn_ispn.m and spn_ispn_covered.m.

A net whose single unbounded place P0 is the level of a quasi-birth-death
process (Haverkort 1998, ch. 17): the iSPN requirements are checked (one-level
moves, repeating levels above a threshold K, level-independent rates), the
vanishing markings of immediate transitions are eliminated, R solves
A0 + R A1 + R^2 A2 = 0 by logarithmic reduction, and every measure is in closed
form through sums of powers of R, with no truncation of the level.

Indices are 0-based here: P0 is the row of the unbounded place in PRE/POST.

References:
    B.R. Haverkort, "Performance of Computer Communication Systems: A
    Model-Based Approach", Wiley, 1998, ch. 17.
    B.R. Haverkort, A. Ost, "Steady-state analysis of infinite stochastic
    Petri nets: comparing the spectral expansion and the matrix-geometric
    method", PNPM 1997, pp. 36-45.
    G. Latouche, V. Ramaswami, "A logarithmic reduction algorithm for
    quasi-birth-death processes", J. Appl. Probab. 30(3), 1993.
"""

from math import gcd
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

from ..io.logging import line_error
from ..mam.qbd import qbd_R, qbd_R_logred

_CALLER = 'spn_ispn'


def _opts(o: Optional[Dict]) -> Dict:
    opt = {'extra': 3, 'maxlevel': 200, 'maxstates': 200000, 'tol': 1e-9,
           'distmax': 100000, 'rewards': [], 'qbdmethod': 'logred'}
    for k, v in (o or {}).items():
        if k not in opt:
            line_error(_CALLER, "unknown option '%s'" % k, 'LINE:input:Argument')
        if v is not None:
            opt[k] = v
    if opt['extra'] < 3:
        line_error(_CALLER, 'OPTIONS.extra must be at least 3', 'LINE:input:Argument')
    if callable(opt['rewards']):
        opt['rewards'] = [opt['rewards']]
    return opt


def _enabled(net, m):
    T = net['T']
    en = np.zeros(T, dtype=bool)
    w = np.zeros(T)
    pre, inh = net['pre'], net['inh']
    for t in range(T):
        pr = pre[:, t]
        if np.any(m < pr) or np.any(m >= inh[:, t]):
            continue
        inp = pr > 0
        dg = int(np.min(np.floor(m[inp] / pr[inp]))) if np.any(inp) else 1
        en[t] = True
        w[t] = net['rate'][t] * min(dg, net['srv'][t])
    return en, w


def _explore(net, m0, cap, opt):
    p0 = net['p0']
    keys = {}
    S = []

    def lookup(m):
        k = tuple(int(v) for v in m)
        if k in keys:
            return keys[k]
        if len(S) + 1 > opt['maxstates']:
            line_error(_CALLER, ('iSPN requirement 1 violated: more than %d markings below level %d; '
                                 'a place other than %d appears unbounded. Raise OPTIONS.maxstates '
                                 'if the net is just large') % (opt['maxstates'], cap, p0),
                       'LINE:unsupported:Structure')
        S.append(np.array(k, dtype=float))
        keys[k] = len(S)        # 1-based ids, 0 is the escape
        return keys[k]

    if m0[p0] > cap:
        line_error(_CALLER, 'the initial marking of P0 exceeds the explored window', 'LINE:input:Argument')
    lookup(m0)
    src, dst, val, trn, isvan = [], [], [], [], []
    head = 0
    while head < len(S):
        m = S[head]
        head += 1
        en, w = _enabled(net, m)
        v = bool(np.any(en & net['imm']))
        isvan.append(v)
        if v:
            fire = np.nonzero(en & net['imm'] & (w > 0))[0]
            tot = np.sum(w[fire])
            if tot <= 0:
                line_error(_CALLER, 'an enabled immediate transition has zero weight', 'LINE:input:Argument')
            w = w / tot
        else:
            fire = np.nonzero(en & ~net['imm'] & (w > 0))[0]
        for t in fire:
            mn = m - net['pre'][:, t] + net['post'][:, t]
            ident = 0 if mn[p0] > cap else lookup(mn)
            src.append(head)
            dst.append(ident)
            val.append(w[t])
            trn.append(t)
    return {'S': np.array(S).T.reshape(net['P'], len(S)), 'src': np.array(src, dtype=int),
            'dst': np.array(dst, dtype=int), 'val': np.array(val, dtype=float),
            'trn': np.array(trn, dtype=int), 'isvan': np.array(isvan, dtype=bool), 'cap': cap}


def _eliminate(W, net, Ktop):
    S = W['S']
    n = S.shape[1]
    p0, other = net['p0'], net['other']
    isvan = W['isvan']
    tg = np.nonzero(~isvan)[0]
    vn = np.nonzero(isvan)[0]
    lev = S[p0, :]
    # tangible order: by level, then lexicographically on the other places
    keys = [S[p, tg] for p in reversed(other)] + [lev[tg]]
    tg = tg[np.lexsort(keys)] if len(tg) > 0 else tg
    nT, nV = len(tg), len(vn)
    mapT = np.zeros(n, dtype=int)
    mapT[tg] = np.arange(nT)
    mapV = np.zeros(n, dtype=int)
    mapV[vn] = np.arange(nV)
    esc = nT
    T = net['T']
    QTT = np.zeros((nT, nT + 1))
    QTV = np.zeros((nT, nV))
    PVT = np.zeros((nV, nT + 1))
    PVV = np.zeros((nV, nV))
    trate = np.zeros((nT, T))
    Fimm = np.zeros((nV, T))
    for s, d, v, t in zip(W['src'], W['dst'], W['val'], W['trn']):
        s0 = s - 1
        if not isvan[s0]:
            i = mapT[s0]
            trate[i, t] += v
            if d == 0:
                QTT[i, esc] += v
            elif isvan[d - 1]:
                QTV[i, mapV[d - 1]] += v
            else:
                QTT[i, mapT[d - 1]] += v
        else:
            i = mapV[s0]
            Fimm[i, t] += v
            if d == 0:
                PVT[i, esc] += v
            elif isvan[d - 1]:
                PVV[i, mapV[d - 1]] += v
            else:
                PVT[i, mapT[d - 1]] += v
    if nV > 0:
        IP = np.eye(nV) - PVV
        if np.linalg.cond(IP, 1) > 1e14:
            line_error(_CALLER, ('the immediate transitions contain a loop of vanishing markings '
                                 'that is never left (a timeless trap)'), 'LINE:unsupported:Structure')
        G = np.linalg.solve(IP, PVT)
        Q = QTT + QTV @ G
        trate = trate + QTV @ np.linalg.solve(IP, Fimm)
    else:
        Q = QTT
    levT = np.concatenate([lev[tg], [Ktop + 3]])
    ii, jj = np.nonzero(Q)
    for a, b in zip(ii, jj):
        if abs(levT[b] - levT[a]) > 1 and abs(Q[a, b]) > 1e-14 and levT[a] <= Ktop:
            line_error(_CALLER, ('iSPN requirement 2 violated: a timed firing followed by immediate '
                                 'firings moves the unbounded place from level %d to level %d, but a '
                                 'level may change by at most one') % (levT[a], levT[b]),
                       'LINE:unsupported:Structure')
    Q = Q.copy()
    Qs = Q[:, :nT]
    np.fill_diagonal(Qs, 0.0)
    Q[:, :nT] = Qs
    rs = Q.sum(axis=1)
    Q = Q[:, :nT]
    Q[np.arange(nT), np.arange(nT)] -= rs
    lt = lev[tg]
    levidx = [np.nonzero(lt == k)[0] for k in range(Ktop + 2)]
    return {'Q': Q, 'S': S[:, tg], 'levidx': levidx, 'trate': trate, 'nvan': nV, 'p0': p0}


def _findK(E, Ktop, opt):
    lv, Q, S = E['levidx'], E['Q'], E['S']
    keep = [p for p in range(S.shape[0]) if p != E['p0']]
    for c in range(0, Ktop - 2):
        ref = lv[c]
        if len(ref) == 0:
            continue
        ph = S[np.ix_(keep, ref)]
        ok = True
        for k in range(c + 1, Ktop + 2):
            pk = S[np.ix_(keep, lv[k])]
            if pk.shape != ph.shape or not np.array_equal(pk, ph):
                ok = False
                break
        if not ok:
            continue
        F0 = Q[np.ix_(lv[c], lv[c + 1])]
        L1 = Q[np.ix_(lv[c + 1], lv[c + 1])]
        D1 = Q[np.ix_(lv[c + 1], lv[c])]
        sc = max(1.0, np.max(np.abs(F0)), np.max(np.abs(L1)), np.max(np.abs(D1)))
        for k in range(c + 1, Ktop + 1):
            if (np.max(np.abs(Q[np.ix_(lv[k], lv[k + 1])] - F0)) > opt['tol'] * sc
                    or np.max(np.abs(Q[np.ix_(lv[k], lv[k])] - L1)) > opt['tol'] * sc
                    or np.max(np.abs(Q[np.ix_(lv[k], lv[k - 1])] - D1)) > opt['tol'] * sc):
                ok = False
                break
        if ok:
            return c
    return -1


def _expect(r, what, x, lv, K, Ktop, c1, c2, tol):
    y = 0.0
    for i in range(K + 1):
        y += float(x[i] @ r[lv[i]])
    a = r[lv[K + 1]]
    b = r[lv[K + 2]] - a
    sc = max(1.0, float(np.max(np.abs(a))) if a.size else 1.0, float(np.max(np.abs(b))) if b.size else 1.0)
    for j in range(3, Ktop - K + 1):
        if np.max(np.abs(r[lv[K + j]] - a - (j - 1) * b)) > tol * sc * j:
            line_error(_CALLER, ('the %s is not affine in the level above K = %d, so it has no '
                                 'closed form') % (what, K), 'LINE:input:Argument')
    return y + float(c1 @ a) + float(c2 @ b)


def spn_ispn(pre, post, inh=None, rate=None, imm=None, srv=None, m0=None, p0=0,
             options: Optional[Dict] = None) -> Dict:
    """
    Steady state of an infinite-state stochastic Petri net (iSPN) whose single
    unbounded place P0 is the level of a QBD, by the matrix-geometric method.

    Args:
        pre: P x T input multiplicities (consumed on firing)
        post: P x T output multiplicities
        inh: P x T inhibitor thresholds (t disabled when m(p) >= inh); inf for
            none; None means no inhibitor arcs
        rate: length-T timed rate, or weight of an immediate transition
        imm: length-T booleans, True for an immediate transition (None: timed)
        srv: length-T number of servers (inf allowed; None: all 1). A
            transition with no input place fires at rate(t)
        m0: length-P initial marking
        p0: 0-based index of the unbounded place
        options: dict with optional keys extra (3), maxlevel (200), maxstates
            (2e5), tol (1e-9), distmax (1e5), rewards (list of callables of the
            marking, affine in the level above K), qbdmethod ('logred' or
            'successive')

    Returns:
        dict with K, L, A0, A1, A2, R, B, x (list of level vectors 0..K),
        levelmarkings, drift, spR, meanmarking, varlevel, leveldist, leveltail,
        marginal, tput, reward, ntangible, nvanishing (see the MATLAB help)

    References:
        Original MATLAB: matlab/src/api/spn/spn_ispn.m
        Haverkort 1998, ch. 17
    """
    opt = _opts(options)
    pre = np.atleast_2d(np.asarray(pre, dtype=float))
    post = np.atleast_2d(np.asarray(post, dtype=float))
    P, T = pre.shape
    if post.shape != (P, T):
        line_error(_CALLER, 'PRE and POST must both be P x T', 'LINE:input:Argument')
    inh = np.full((P, T), np.inf) if inh is None or np.size(inh) == 0 else \
        np.atleast_2d(np.asarray(inh, dtype=float))
    imm = np.zeros(T, dtype=bool) if imm is None or np.size(imm) == 0 else \
        np.asarray(imm, dtype=bool).ravel()
    srv = np.ones(T) if srv is None or np.size(srv) == 0 else np.asarray(srv, dtype=float).ravel()
    rate = np.asarray(rate, dtype=float).ravel()
    m0 = np.asarray(m0, dtype=float).ravel()
    if inh.shape != (P, T) or rate.size != T or imm.size != T or srv.size != T or m0.size != P:
        line_error(_CALLER, 'INH must be P x T, RATE, IMM and SRV of length T and M0 of length P',
                   'LINE:input:Argument')
    if np.any(pre < 0) or np.any(post < 0) or np.any(m0 < 0) or np.any(rate < 0) or np.any(srv < 1):
        line_error(_CALLER, ('arc multiplicities, the initial marking and the rates must be '
                             'non-negative, servers >= 1'), 'LINE:input:Argument')
    if np.any(pre != np.round(pre)) or np.any(post != np.round(post)) or np.any(m0 != np.round(m0)):
        line_error(_CALLER, 'arc multiplicities and the initial marking must be integers',
                   'LINE:input:Argument')
    if not (isinstance(p0, (int, np.integer)) and 0 <= p0 < P):
        line_error(_CALLER, 'P0 must be the index of a place', 'LINE:input:Argument')
    p0 = int(p0)

    d0 = post[p0, :] - pre[p0, :]
    bad = np.nonzero(np.abs(d0) > 1)[0]
    if bad.size:
        t = int(bad[0])
        line_error(_CALLER, ('iSPN requirement 2 violated: transition %d changes the unbounded place '
                             '%d by %d tokens, but a firing may move the level by at most one')
                   % (t, p0, int(d0[t])), 'LINE:unsupported:Structure')
    other = [p for p in range(P) if p != p0]

    Kstr = 0
    infdeg = np.zeros(T, dtype=bool)
    for t in range(T):
        if pre[p0, t] > 0:
            Kstr = max(Kstr, int(pre[p0, t]))
            if np.isfinite(srv[t]):
                Kstr = max(Kstr, int(pre[p0, t] * srv[t]))
            elif np.any(pre[other, t] > 0):
                infdeg[t] = True
            else:
                line_error(_CALLER, ('iSPN requirement 3 violated: transition %d is infinite-server '
                                     'and consumes only from the unbounded place %d, so its rate grows '
                                     'with the level and never becomes level independent') % (t, p0),
                           'LINE:unsupported:Structure')
        if np.isfinite(inh[p0, t]):
            Kstr = max(Kstr, int(inh[p0, t]))

    net = {'pre': pre, 'post': post, 'inh': inh, 'rate': rate, 'imm': imm, 'srv': srv,
           'p0': p0, 'other': other, 'P': P, 'T': T}

    Kneed = Kstr
    Ktop = Kneed + opt['extra']
    while True:
        if Ktop > opt['maxlevel']:
            line_error(_CALLER, ('iSPN requirement 1/3 violated: the levels of place %d do not become '
                                 'identical (same phase markings and level-independent rates) up to '
                                 'level %d; either another place is unbounded or the rates depend on '
                                 'the level. Raise OPTIONS.maxlevel if the threshold is higher')
                       % (p0, opt['maxlevel']), 'LINE:unsupported:Structure')
        W = _explore(net, m0, Ktop + 2, opt)
        for t in np.nonzero(infdeg)[0]:
            inp = [p for p in other if pre[p, t] > 0]
            dg = np.min(np.floor(W['S'][inp, :] / pre[inp, t][:, None]), axis=0)
            Kneed = max(Kneed, int(pre[p0, t] * max(np.max(dg), 0)))
        if Ktop < Kneed + opt['extra']:
            Ktop = Kneed + opt['extra']
            continue
        E = _eliminate(W, net, Ktop)
        K = _findK(E, Ktop, opt)
        if K >= 0:
            break
        Ktop = 2 * Ktop + 1

    lv = E['levidx']
    Qt = E['Q']
    A0 = Qt[np.ix_(lv[K], lv[K + 1])].copy()
    A1 = Qt[np.ix_(lv[K + 1], lv[K + 1])].copy()
    A2 = Qt[np.ix_(lv[K + 1], lv[K])].copy()
    nL = len(lv[K])
    if np.all(A0 == 0):
        line_error(_CALLER, ('place %d is bounded: no transition raises its marking above level %d. '
                             'The net has a finite state space; solve it with SolverCTMC') % (p0, K),
                   'LINE:unsupported:Structure')
    if np.all(A2 == 0):
        line_error(_CALLER, ('the iSPN is unstable: no transition lowers the marking of place %d above '
                             'level %d, so it grows without bound') % (p0, K), 'LINE:numerical:Instability')

    A = A0 + A1 + A2
    Aa = A.copy()
    Aa[:, -1] = 1.0
    e_last = np.zeros(nL)
    e_last[-1] = 1.0
    piA = np.linalg.solve(Aa.T, e_last)
    up = float(piA @ A0 @ np.ones(nL))
    down = float(piA @ A2 @ np.ones(nL))
    if not (up < down * (1 - 1e-12)):
        line_error(_CALLER, ('the iSPN is unstable: the mean drift of place %d above level %d is up '
                             '%.6g >= down %.6g (Haverkort (17.7)); no steady state exists')
                   % (p0, K, up, down), 'LINE:numerical:Instability')

    qm = str(opt['qbdmethod']).lower()
    if qm == 'logred':
        Rm = qbd_R_logred(A2, A1, A0, iter_max=100000, tol=1e-12)
    elif qm == 'successive':
        Rm = qbd_R(A2, A1, A0)
    else:
        line_error(_CALLER, "unknown OPTIONS.qbdmethod '%s'; use 'logred' or 'successive'"
                   % opt['qbdmethod'], 'LINE:input:Argument')
    spR = float(np.max(np.abs(np.linalg.eigvals(Rm))))
    if not spR < 1:
        line_error(_CALLER, 'the iSPN is unstable: the spectral radius of R is %.6g >= 1' % spR,
                   'LINE:numerical:Instability')
    I = np.eye(nL)
    Ni = np.linalg.inv(I - Rm)

    bidx = np.concatenate([lv[i] for i in range(K + 1)])
    nb = bidx.size
    B = Qt[np.ix_(bidx, bidx)].copy()
    Bm = B.copy()
    kk = np.arange(nb - nL, nb)
    Bm[np.ix_(kk, kk)] += Rm @ A2
    w = np.ones(nb)
    w[kk] = Ni @ np.ones(nL)
    Bm[:, -1] = w
    rhs = np.zeros(nb)
    rhs[-1] = 1.0
    xb = np.linalg.solve(Bm.T, rhs)
    xb[np.abs(xb) < 1e-300] = 0.0
    x = []
    off = 0
    for i in range(K + 1):
        n = len(lv[i])
        x.append(xb[off:off + n].copy())
        off += n
    xK = x[K]

    c1 = xK @ Rm @ Ni
    c2 = xK @ Rm @ Rm @ Ni @ Ni

    def ev(r, what):
        return _expect(np.asarray(r, dtype=float), what, x, lv, K, Ktop, c1, c2, opt['tol'])

    S = E['S']
    meanmarking = np.array([ev(S[p, :], 'marking of place %d' % p) for p in range(P)])
    EL2 = sum(i ** 2 * float(np.sum(x[i])) for i in range(K + 1))
    EL2 += float(xK @ (K ** 2 * Rm @ Ni + 2 * K * Rm @ Ni @ Ni
                       + Rm @ (I + Rm) @ np.linalg.matrix_power(Ni, 3)) @ np.ones(nL))
    varlevel = max(EL2 - meanmarking[p0] ** 2, 0.0)

    dist = [float(np.sum(x[i])) for i in range(K + 1)]
    v = xK @ Rm
    tail = 1.0 - sum(dist)
    lvl = K
    distmax = opt['distmax']
    while lvl < distmax and tail > 1e-12:
        lvl += 1
        dist.append(float(np.sum(v)))
        tail -= dist[-1]
        v = v @ Rm
    if np.isfinite(distmax) and lvl > distmax:
        dist = dist[:int(distmax) + 1]
    dist = np.array(dist)
    leveltail = max(1.0 - float(np.sum(dist)), 0.0)

    marginal: List[np.ndarray] = [None] * P
    for p in other:
        nmax = int(np.max(S[p, :]))
        marginal[p] = np.array([ev((S[p, :] == n).astype(float), 'marginal of place %d' % p)
                                for n in range(nmax + 1)])
    marginal[p0] = dist

    tput = np.array([ev(E['trate'][:, t], 'firing rate of transition %d' % t) for t in range(T)])

    reward = []
    for j, f in enumerate(opt['rewards']):
        rv = np.array([float(f(S[:, s].copy())) for s in range(S.shape[1])])
        reward.append(ev(rv, 'reward %d' % j))

    return {
        'K': K, 'L': nL, 'A0': A0, 'A1': A1, 'A2': A2, 'R': Rm, 'B': B,
        'x': x, 'levelmarkings': [S[:, lv[i]].copy() for i in range(K + 1)],
        'drift': np.array([up, down]), 'spR': spR,
        'meanmarking': meanmarking, 'varlevel': varlevel,
        'leveldist': dist, 'leveltail': leveltail, 'marginal': marginal,
        'tput': tput, 'reward': np.array(reward), 'ntangible': S.shape[1], 'nvanishing': E['nvan'],
    }


def spn_ispn_covered(C) -> np.ndarray:
    """
    Places covered by a non-negative S-invariant (P-semiflow) y' C = 0.

    Args:
        C: P x T incidence matrix POST - PRE

    Returns:
        boolean array of length P, True where some semiflow has y(p) > 0

    References:
        Original MATLAB: matlab/src/api/spn/spn_ispn_covered.m
    """
    C = np.atleast_2d(np.asarray(C, dtype=float))
    P, T = C.shape
    D = np.hstack([C, np.eye(P)])
    for t in range(T):
        keep = D[np.abs(D[:, t]) < 1e-12, :]
        pos = np.nonzero(D[:, t] > 1e-12)[0]
        neg = np.nonzero(D[:, t] < -1e-12)[0]
        add = []
        for a in pos:
            for b in neg:
                row = -D[b, t] * D[a, :] + D[a, t] * D[b, :]
                g = 0
                for vv in np.round(row):
                    if vv != 0:
                        g = gcd(g, int(abs(vv)))
                if g > 1:
                    row = row / g
                add.append(row)
        D = np.vstack([keep] + ([np.array(add)] if add else []))
        D = _minimal(D, T, P)
    if D.shape[0] == 0:
        return np.zeros(P, dtype=bool)
    return np.any(D[:, T:] > 1e-12, axis=0)


def _minimal(D, T, P):
    n = D.shape[0]
    if n <= 1:
        return D
    supp = D[:, T:T + P] > 1e-12
    drop = np.zeros(n, dtype=bool)
    for i in range(n):
        if drop[i]:
            continue
        for j in range(n):
            if i == j or drop[j]:
                continue
            if np.all(supp[j] <= supp[i]) and (np.any(supp[j] < supp[i]) or j < i):
                drop[i] = True
                break
    return D[~drop, :]

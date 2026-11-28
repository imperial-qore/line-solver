"""
Exact normalizing-constant analysis of a MIXED (open and closed) queueing
network of order-independent (OI) and BCMP product-form stations (native
Python port of matlab/src/solvers/NC/solver_nc_oi_mixed.m).

OI queues are quasi-reversible (Berezner, Kriel, Krzesinski 1995), so the
joint law is a product of station factors f_i(c_i, o_i) over closed counts c
and open counts o. Summing each factor over its open counts gives a
closed-lattice station table W_i(c) = sum_o f_i(c, o), after which the closed
chains are analyzed by the lattice convolution G = conv_i W_i over
0 <= c <= N:
  - OI station: pfqn_oi_mixed (open coordinates summed exactly by the
    saturation recursion, closed coordinates kept on the lattice);
  - INF: the open classes are independent Poisson counts, so the closed table
    is the multinomial delay factor prod_r Z_r^{c_r}/c_r!;
  - c-server BCMP queue (PS, LCFS-PR, class-independent FCFS/SIRO): the
    load-dependent factor (|c|+|o|)!/(prod c_r! prod o_s!) D^c rho^o /
    prod_{j<=|c|+|o|} min(j, c_srv), summed over o in closed form per |o|; the
    series is geometric with ratio rho_open/c_srv beyond c_srv and is summed to
    machine precision.
Per-class means follow from the station's mean-weight tables H_i and the
complement G_{-i} = conv_{j != i} W_j:
    E[n_ir] = sum_c H_ir(c) G_{-i}(N - c) / G(N),
for closed and open classes alike, and closed throughputs are
X_r = G(N - e_r)/G(N). Open throughputs are lambda_s V_is.
"""

import time
from math import lgamma, log, exp

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError


def _sched_name(sn, ist):
    sched = sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]
    return getattr(sched, 'name', None)


def solver_nc_oi_mixed(sn, options):
    """Return (Q, U, R, T, C, X, lG, runtime, iter, method)."""
    from ...api.pfqn import pfqn_oi_mixed
    from ...api.sn.network_struct import NodeType
    from .solver_nc_oi_analyzer import nc_oi_refusal
    from .solver_oi_open_analyzer import _oi_microstate_rate

    tstart = time.time()
    oi_reason = nc_oi_refusal(sn, 'oi')
    if oi_reason:
        raise LineUnsupportedError(oi_reason, error_id='LINE:unsupported:Structure')
    M = sn.nstations
    K = sn.nclasses
    Nfull = np.asarray(sn.njobs, dtype=float).ravel()
    isOpen = np.isinf(Nfull)
    closedIdx = np.flatnonzero(~isOpen)
    Nc = np.round(Nfull[closedIdx]).astype(int)
    dimsC = Nc + 1
    ncl = int(np.prod(dimsC))
    strC = np.ones(closedIdx.size, dtype=int)
    for a in range(1, closedIdx.size):
        strC[a] = strC[a - 1] * dimsC[a - 1]
    lin0 = np.arange(ncl)
    cnt = np.zeros((ncl, closedIdx.size), dtype=int)
    for a in range(closedIdx.size):
        cnt[:, a] = (lin0 // strC[a]) % dimsC[a]

    # ---- visits normalized to each class's reference station; open lambda --
    rates = np.asarray(sn.rates, dtype=float)
    chains = np.asarray(sn.chains)
    V = np.zeros((M, K))
    lam = np.zeros(K)
    for r in range(K):
        ref = int(sn.refstat[r])
        c = int(np.flatnonzero(chains[:, r])[0])
        vis = np.asarray(sn.visits[c], dtype=float)
        for ist in range(M):
            V[ist, r] = vis[int(sn.stationToStateful[ist]), r]
        if V[ref, r] > 0:
            V[:, r] = V[:, r] / V[ref, r]
        if isOpen[r]:
            lam[r] = rates[ref, r]
            if not np.isfinite(lam[r]) or lam[r] < 0:
                lam[r] = 0.0
    with np.errstate(divide='ignore', invalid='ignore'):
        ST = 1.0 / rates
    ST[~np.isfinite(ST)] = 0.0
    nservers = np.asarray(sn.nservers, dtype=float).ravel()

    # ---- station tables over the closed lattice -----------------------------
    Wt = [None] * M
    Ht = [None] * M
    St = [None] * M
    kind = np.zeros(M, dtype=int)     # 0 source, 1 INF, 2 OI, 3 BCMP queue
    methods = []
    any_unstable = False
    unstable_at = np.zeros(M, dtype=bool)
    for ist in range(M):
        ind = int(sn.stationToNode[ist])
        name = _sched_name(sn, ist)
        if int(sn.nodetype[ind]) == int(NodeType.SOURCE):
            kind[ist] = 0
            Wt[ist] = _oi_unit(ncl)
        elif name == 'INF':
            kind[ist] = 1
            Z = V[ist, closedIdx] * ST[ist, closedIdx]
            Wt[ist] = _oi_delay_table(Z, cnt)
        elif name in ('OI', 'PAS'):
            kind[ist] = 2
            w = V[ist, :].copy()
            w[isOpen] = lam[isOpen] * V[ist, isOpen]
            fun = sn.nodeparam[ind]['svcRateFun']
            Wi, Hi, Si, stable, _, meth = pfqn_oi_mixed(w, Nfull, _oi_microstate_rate(fun), options)
            methods.append(meth)
            if not stable:
                any_unstable = True
                unstable_at[ist] = True
                Wt[ist] = _oi_unit(ncl)
            else:
                Wt[ist] = Wi
                Ht[ist] = Hi
                St[ist] = Si
        else:
            kind[ist] = 3
            csrv = nservers[ist]
            if not np.isfinite(csrv) or csrv <= 0:
                csrv = 1.0
            D = V[ist, closedIdx] * ST[ist, closedIdx]
            rhoO = np.zeros(K)
            rhoO[isOpen] = lam[isOpen] * V[ist, isOpen] * ST[ist, isOpen]
            Wi, Hi, stable = _oi_bcmp_mixed_table(D, rhoO, csrv, cnt, closedIdx, K)
            if not stable:
                any_unstable = True
                unstable_at[ist] = True
                Wt[ist] = _oi_unit(ncl)
            else:
                Wt[ist] = Wi
                Ht[ist] = Hi

    # ---- network normalizing constant and closed throughputs ---------------
    Nmax = cnt[ncl - 1, :]
    Gfull = _oi_unit(ncl)
    for ist in range(M):
        Gfull = _oi_conv(Gfull, Wt[ist], cnt, strC, Nmax)
    G = float(Gfull[ncl - 1])
    X = np.zeros(K)
    X[isOpen] = lam[isOpen]
    for a in range(closedIdx.size):
        if Nc[a] > 0:
            X[closedIdx[a]] = Gfull[ncl - 1 - strC[a]] / G

    # ---- per-station means via the complement convolution ------------------
    QN = np.zeros((M, K))
    UN = np.zeros((M, K))
    TN = V * X[np.newaxis, :]
    for ist in range(M):
        if kind[ist] == 0:
            continue
        if unstable_at[ist]:
            load = TN[ist, :] * ST[ist, :]
            QN[ist, isOpen & (TN[ist, :] > 0)] = np.inf
            if np.sum(load) > 0:
                UN[ist, :] = load / np.sum(load)
            continue
        if kind[ist] == 1:
            QN[ist, :] = TN[ist, :] * ST[ist, :]
            UN[ist, :] = QN[ist, :]
            continue
        Gm = _oi_unit(ncl)
        for j in range(M):
            if j != ist:
                Gm = _oi_conv(Gm, Wt[j], cnt, strC, Nmax)
        Gflip = Gm[::-1]                 # Gflip[lin(c)] = G_{-i}(N - c)
        QN[ist, :] = (Ht[ist].T @ Gflip) / G
        csrv = nservers[ist]
        if not np.isfinite(csrv) or csrv <= 0:
            csrv = 1.0
        if kind[ist] == 2:
            UN[ist, :] = (St[ist].T @ Gflip) / G / csrv
        else:
            UN[ist, :] = TN[ist, :] * ST[ist, :] / csrv
    RN = np.zeros((M, K))
    for ist in range(M):
        for r in range(K):
            if TN[ist, r] > 0:
                RN[ist, r] = QN[ist, r] / TN[ist, r]
    CN = RN.copy()
    XN = X
    lG = log(G) if G > 0 else -np.inf
    if any_unstable:
        lG = np.inf
    runtime = time.time() - tstart
    method = 'oi.trunc' if 'oi.trunc' in methods else 'oi'
    return QN, UN, RN, TN, CN, XN, lG, runtime, 1, method


def _oi_unit(ncl):
    u = np.zeros(ncl)
    u[0] = 1.0
    return u


def _oi_delay_table(Z, cnt):
    ncl = cnt.shape[0]
    W = np.zeros(ncl)
    for k in range(ncl):
        c = cnt[k, :]
        pos = c > 0
        if np.all(Z[pos] > 0):
            W[k] = exp(float(np.sum(c[pos] * np.log(Z[pos]))
                             - sum(lgamma(int(x) + 1) for x in c[pos])))
    return W


def _oi_bcmp_mixed_table(D, rhoO, csrv, cnt, closedIdx, K):
    """Closed-lattice table of a c-server BCMP queue carrying open load rhoO."""
    ncl = cnt.shape[0]
    W = np.zeros(ncl)
    H = np.zeros((ncl, K))
    ro = float(np.sum(rhoO))
    stable = ro < csrv
    if not stable:
        return W, H, stable
    tiny = np.finfo(float).tiny
    for k in range(ncl):
        c = cnt[k, :]
        n = int(np.sum(c))
        pos = c > 0
        if np.any(pos & (D <= 0)):
            continue
        logb = lgamma(n + 1) + float(np.sum(c[pos] * np.log(D[pos]))) \
            - sum(lgamma(int(x) + 1) for x in c[pos])
        for j in range(1, n + 1):
            logb -= log(min(j, csrv))
        # series over the open total kk:
        # t_kk = C(n+kk,kk) ro^kk / prod_{j=n+1}^{n+kk} min(j,csrv)
        s0 = 1.0
        s1 = 0.0
        t = 1.0
        kk = 0
        if ro > 0:
            while True:
                t = t * (n + kk + 1) / (kk + 1) * ro / min(n + kk + 1, csrv)
                kk += 1
                s0 += t
                s1 += kk * t
                if kk > csrv and t < 1e-17 * s0 and kk * t < 1e-17 * max(s1, tiny):
                    break
        base = exp(logb)
        W[k] = base * s0
        H[k, closedIdx] = c * W[k]
        if ro > 0:
            H[k, :] = H[k, :] + base * s1 * rhoO / ro * (rhoO > 0)
    return W, H, stable


def _oi_conv(Av, Bv, cnt, strC, Nmax):
    """Lattice convolution Cv(m) = sum_{0<=a<=m} Av(a) Bv(m-a) over the closed
    box."""
    ncl = cnt.shape[0]
    Cv = np.zeros(ncl)
    for i in range(ncl):
        if Av[i] == 0:
            continue
        a = cnt[i, :]
        for j in range(ncl):
            if Bv[j] == 0:
                continue
            m = a + cnt[j, :]
            if np.all(m <= Nmax):
                idx = int(np.sum(m * strC))
                Cv[idx] += Av[i] * Bv[j]
    return Cv

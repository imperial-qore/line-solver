"""
Isolated FCFS parallel-server system with job-server compatibilities under
Assign Longest Idle Server (ALIS).

Native Python port of matlab/src/api/qsys/qsys_fcfs_alis.m.
"""

import numpy as np

from line_solver.api.io.errors import LineInputError


def qsys_fcfs_alis(lambda_val, mu, compat):
    """Exact steady-state means of an isolated FCFS-ALIS skill-based pool.

    C job classes arrive as Poisson streams at rates LAMBDA, M servers serve at
    rates MU that depend on the server only (exponential, noncollaborative: one
    server per job), a class-c job may only be served by the servers m with
    COMPAT[c, m] true, a server that frees up takes the OLDEST waiting job it
    is compatible with, and an arriving job that finds compatible idle servers
    starts on the one that has been idle longest.

    PRODUCT FORM. With the partially aggregated state of Adan and Weiss
    (Gardner, Righter 2020, Thm 5.2): the idle servers s in the order they
    became idle, the busy servers b in the arrival order of the jobs they
    serve, and n_j the number of waiting jobs between the j-th and (j+1)-th
    job in service,

        pi(s, b, n) = G * prod_j alpha_j^{n_j} / mu(b_1..b_j) * prod_j 1/lambda(C(s_1..s_j)),

    alpha_j = lambda(R(b_1..b_j)) / mu(b_1..b_j), where R(B) are the classes
    whose compatible servers all lie in B and C(S) the classes compatible with
    some server of S. Given (s, b) the n_j are independent geometric, and each
    job of segment j is class c in R(b_1..b_j) with probability
    lambda_c / lambda(R(b_1..b_j)), which gives the mean waiting counts QW.

    PER-CLASS MEANS. The classes of the jobs in service are not part of that
    state, so the in-service means come from the matching rates X[c, m], the
    rate at which class-c jobs start service at server m (a completion at b_j
    hands the server to the first compatible waiting job, scanning the
    segments i >= j in order; an arrival that finds compatible idle servers
    starts at the first of them in s). Then E[in service, class c] =
    sum_m X[c, m] / mu_m and Q = QW plus that.

    The system is exact only IN ISOLATION: the noncollaborative ALIS pool has
    no balance function independent of lambda, so it does not compose into a
    product-form network. This is the textbook ALIS that orders individual
    SERVERS by idle time, NOT HeteroSchedPolicy.ALIS, so no solver route uses
    it.

    Cost: one visit per ordered busy set and per ordered idle set, about
    e * M! of each, so M is limited to 9 servers with traffic.

    Args:
        lambda_val: (C,) arrival rates (>= 0).
        mu: (M,) server rates (> 0).
        compat: (C, M) boolean compatibility matrix. A class with zero
            traffic and a server no class with traffic can use are left out
            (the server stays idle).

    Returns:
        (Q, Qw, X, U, P0, stable): Q the (C,) mean number of class-c jobs in
        the system, Qw the (C,) mean number waiting, X the (C, M) matching
        rates, U the (M,) probability that server m is busy, P0 the
        probability that the system is empty, and stable False when
        lambda(A) >= mu(S(A)) for some class subset A (then Q, Qw are inf for
        the classes with traffic and X, U, P0 are NaN).

    References:
        Adan, Weiss (2014). A skill based parallel service system under
        FCFS-ALIS: steady state, overloads, and abandonments. Stochastic
        Systems 4(1):250-299.
        Gardner, Righter (2020). Product forms for FCFS queueing models with
        arbitrary server-job compatibilities: an overview. Queueing Systems
        96:3-51, Sec. 3.2 and 5.1.
    """
    lam_all = np.asarray(lambda_val, dtype=float).ravel()
    mu_all = np.asarray(mu, dtype=float).ravel()
    C = lam_all.size
    M = mu_all.size
    compat = np.asarray(compat)
    if compat.ndim == 1 and C == 1:
        compat = compat.reshape(1, -1)
    compat = compat.astype(bool)
    if compat.shape != (C, M):
        raise LineInputError('qsys_fcfs_alis: compat must be %d x %d (classes x servers).' % (C, M),
                             error_id='LINE:input:Value')
    if np.any(~np.isfinite(lam_all)) or np.any(lam_all < 0):
        raise LineInputError('qsys_fcfs_alis: lambda must be finite and nonnegative.',
                             error_id='LINE:input:Value')
    if np.any(~np.isfinite(mu_all)) or np.any(mu_all <= 0):
        raise LineInputError('qsys_fcfs_alis: mu must be finite and positive.',
                             error_id='LINE:input:Value')
    Q = np.zeros(C)
    Qw = np.zeros(C)
    X = np.zeros((C, M))
    U = np.zeros(M)
    P0 = 1.0
    cls = np.flatnonzero(lam_all > 0)
    if cls.size == 0:
        return Q, Qw, X, U, P0, True
    if np.any(~np.any(compat[cls, :], axis=1)):
        raise LineInputError('qsys_fcfs_alis: every class with traffic needs at least one compatible server.',
                             error_id='LINE:input:Value')
    srv = np.flatnonzero(np.any(compat[cls, :], axis=0))
    if srv.size > 9:
        raise LineInputError('qsys_fcfs_alis: at most 9 servers with traffic are supported (got %d): '
                             'the cost grows as M!.' % srv.size, error_id='LINE:input:Value')
    lam = lam_all[cls]
    mus = mu_all[srv]
    A = compat[np.ix_(cls, srv)]          # reduced compatibility, Cr x Mr
    Cr = cls.size
    Mr = srv.size
    nmask = 1 << Mr
    smask = [sum(1 << m for m in range(Mr) if A[c, m]) for c in range(Cr)]
    # rate of the servers in each mask, and classes covered / contained
    mu_of = np.zeros(nmask)
    for msk in range(nmask):
        mu_of[msk] = sum(mus[m] for m in range(Mr) if (msk >> m) & 1)

    # ---- busy orderings ---------------------------------------------------
    WB = np.zeros(nmask)                  # sum over orderings of the busy weight
    WBq = np.zeros((nmask, Cr))           # ... times the mean waiting count per class
    RBq = np.zeros((nmask, Cr, Mr))       # ... times the queue-start rate X(c,m)
    WB[0] = 1.0
    state = {'stable': True}

    def busy_dfs(b, bmask, wb, seg):
        l = len(b)
        if l > 0:
            WB[bmask] += wb
            qv = np.zeros(Cr)
            for (Rj, lr, a) in seg:
                if lr > 0:
                    qv[Rj] += lam[Rj] / lr * a / (1.0 - a)
            WBq[bmask, :] += wb * qv
            rv = np.zeros((Cr, Mr))
            for j in range(l):
                m = b[j]
                surv = 1.0
                for i in range(j, l):
                    Ri, lr, a = seg[i]
                    if lr <= 0:
                        continue
                    comp = Ri[A[Ri, m]]
                    if comp.size == 0:
                        continue
                    lc = float(np.sum(lam[comp]))
                    q = 1.0 - lc / lr
                    pnone = (1.0 - a) / (1.0 - a * q)
                    rv[comp, m] += mus[m] * surv * (1.0 - pnone) * lam[comp] / lc
                    surv *= pnone
            RBq[bmask, :, :] += wb * rv
        for m in range(Mr):
            bit = 1 << m
            if bmask & bit:
                continue
            nm = bmask + bit
            Rj = np.array([c for c in range(Cr) if (smask[c] & nm) == smask[c]], dtype=int)
            muj = mu_of[nm]
            lr = float(np.sum(lam[Rj])) if Rj.size else 0.0
            a = lr / muj
            if a >= 1.0 - 1e-14:
                state['stable'] = False
                return
            busy_dfs(b + [m], nm, wb / (muj * (1.0 - a)), seg + [(Rj, lr, a)])
            if not state['stable']:
                return

    busy_dfs([], 0, 1.0, [])
    if not state['stable']:
        Q = np.full(C, np.inf)
        Q[lam_all <= 0] = 0.0
        return Q, Q.copy(), np.full((C, M), np.nan), np.full(M, np.nan), np.nan, False

    # ---- idle orderings ---------------------------------------------------
    WI = np.zeros(nmask)
    RIa = np.zeros((nmask, Cr, Mr))       # ... times the arrival-start rate X(c,m)
    WI[0] = 1.0
    cover_of = np.zeros(nmask)
    for msk in range(nmask):
        cover_of[msk] = sum(lam[c] for c in range(Cr) if smask[c] & msk)

    def idle_dfs(s, smk, wi):
        if s:
            WI[smk] += wi
            rv = np.zeros((Cr, Mr))
            for c in range(Cr):
                for srvm in s:
                    if A[c, srvm]:
                        rv[c, srvm] = lam[c]
                        break
            RIa[smk, :, :] += wi * rv
        for m in range(Mr):
            bit = 1 << m
            if smk & bit:
                continue
            nm = smk + bit
            idle_dfs(s + [m], nm, wi / cover_of[nm])

    idle_dfs([], 0, 1.0)

    # ---- join the complementary halves -------------------------------------
    full = nmask - 1
    W = 0.0
    Wq = np.zeros(Cr)
    Rm = np.zeros((Cr, Mr))
    for bm in range(full + 1):
        im = full - bm
        if WB[bm] == 0 or WI[im] == 0:
            continue
        W += WB[bm] * WI[im]
        Wq += WBq[bm, :] * WI[im]
        Rm += RBq[bm, :, :] * WI[im] + WB[bm] * RIa[im, :, :]
    Xr = Rm / W
    Qwr = Wq / W
    Qr = Qwr + np.sum(Xr / mus[np.newaxis, :], axis=1)
    Q[cls] = Qr
    Qw[cls] = Qwr
    X[np.ix_(cls, srv)] = Xr
    U[srv] = np.sum(Xr, axis=0) / mus
    P0 = WI[full] / W                     # every server idle
    return Q, Qw, X, U, P0, True

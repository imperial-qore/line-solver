"""
Memory-bounded exact MVA for closed networks with multiserver stations.

Reiser (1981), "Mean-value analysis and convolution method for queue-dependent
servers in closed queueing networks", Performance Evaluation 1, 7-18.

The recursion of Sec. 4 restricted to limited queue-dependent servers
(Sec. 6.4): a station with c servers keeps only its marginals
p_i(j|n), j = 0..c-1, while single-server and delay stations keep none.
The population lattice is swept by total population level and only two
levels are held in memory. The empty-station probability p_i(0|n) is never
obtained by subtraction (Reiser eq. 24, unstable when the station is a
bottleneck, Chandy-Sauer); it follows from the complement-system relation
(Reiser eq. 27), in its multichain form

    p_i(0|n) = p_i(0|n-1_r) X_r(n) / X_r^[i](n),   any r with n_r > 0,

which holds because p_i(0|n) = G^[i](n)/G(n) and X_r(n) = G(n-1_r)/G(n).
Every multiserver complement is itself solved in the same sweep, so the
networks carried are all the sub-networks obtained by removing copies of
multiserver stations; see pfqn_mvams_closed for the cost and memory bound.

Original MATLAB: matlab/src/api/pfqn/pfqn_mvams_closed.m
"""

import numpy as np
from typing import Optional

from line_solver.api.io.errors import LineInputError


def _count_tables(N: np.ndarray):
    """cnt[r, s]: vectors over the first r classes with sum s; C its prefix sum."""
    R = len(N)
    Nt = int(N.sum())
    cnt = np.zeros((R + 1, Nt + 1), dtype=np.int64)
    cnt[0, 0] = 1
    for r in range(1, R + 1):
        for s in range(Nt + 1):
            lo = max(0, s - int(N[r - 1]))
            cnt[r, s] = cnt[r - 1, lo:s + 1].sum()
    C = np.cumsum(cnt, axis=1)
    return cnt, C


def _rank(P: np.ndarray, C: np.ndarray) -> np.ndarray:
    """0-based rank of each row of P within its population level.

    Rows are ordered lexicographically on (n_R, n_{R-1}, ..., n_2); the rank
    is sum_{r>=2} [C(r-1, S_r) - C(r-1, S_r - n_r)], S_r = n_1 + ... + n_r.
    """
    R = P.shape[1]
    S = np.cumsum(P, axis=1)
    rk = np.zeros(P.shape[0], dtype=np.int64)
    for r in range(1, R):
        rk += C[r, S[:, r]] - C[r, S[:, r] - P[:, r]]
    return rk


def _is_degenerate(L, N, Z, mult):
    """A class with jobs, no think time and no demand at any present station."""
    load = (L * mult[:, None]).sum(axis=0) if L.shape[0] > 0 else np.zeros(len(N))
    return np.any((N > 0) & (Z <= 0) & (load <= 0))


def _kernel(L, N, Z, mi, S, want_p0):
    M, R = L.shape
    Nt = int(N.sum())
    XN = np.zeros((1, R))
    QN = np.zeros((M, R))
    CN = np.zeros((M, R))
    P0 = np.ones(M)
    if Nt == 0:
        for r in range(R):
            CN[:, r] = L[:, r] * mi
        return XN, QN, np.zeros(M), CN, 0.0, P0

    # station roles at this population
    cc = np.where(np.isinf(S), np.inf, S)
    isdelay = np.isinf(cc) | ((cc > 1) & (cc >= Nt))   # never more jobs than servers
    isss = (~isdelay) & (cc == 1)
    ms = np.where((~isdelay) & (cc > 1) & (mi > 0))[0]
    ss = np.where(isss)[0]
    dl = np.where(isdelay)[0]
    cms = {int(m): int(cc[m]) for m in ms}

    # sub-networks: number of copies kept of each multiserver station
    K = len(ms)
    radix = np.array([int(mi[m]) + 1 for m in ms], dtype=np.int64)
    stride = np.ones(K, dtype=np.int64)
    for k in range(1, K):
        stride[k] = stride[k - 1] * radix[k - 1]
    NB = int(np.prod(radix)) if K > 0 else 1
    copies = np.zeros((NB, K), dtype=np.int64)
    for b in range(NB):
        rem = b
        for k in range(K):
            copies[b, k] = rem % radix[k]
            rem //= radix[k]
    btop = NB - 1

    if _is_degenerate(L, N, Z, mi):
        raise LineInputError(
            "pfqn_mvams_closed: a class with jobs has neither think time nor demand at any station.",
            error_id='LINE:input:Argument')

    cnt, C = _count_tables(N)

    # level 0
    Pprev = np.zeros((1, R), dtype=np.int64)
    Qprev = [np.zeros((1, M)) for _ in range(NB)]
    pprev = []
    for b in range(NB):
        d = {}
        for k, m in enumerate(ms):
            if copies[b, k] > 0:
                arr = np.zeros((1, cms[int(m)]))
                arr[0, 0] = 1.0
                d[int(m)] = arr
        pprev.append(d)

    # class order of the log-G path, as in pfqn_mvald
    cumN = np.cumsum(N)
    lG = 0.0
    Wtop = None
    jw = {int(m): np.arange(cms[int(m)] - 1, 0, -1, dtype=float) for m in ms}  # c-1-j, j=0..c-2

    for lev in range(1, Nt + 1):
        # enumerate the level from the previous one
        cand = []
        for r in range(R):
            ok = Pprev[:, r] < N[r]
            if np.any(ok):
                Pc = Pprev[ok].copy()
                Pc[:, r] += 1
                cand.append(Pc)
        cand = np.vstack(cand)
        nL = int(cnt[R, lev])
        P = np.zeros((nL, R), dtype=np.int64)
        P[_rank(cand, C)] = cand
        idxPrev = np.full((nL, R), -1, dtype=np.int64)
        for r in range(R):
            ok = P[:, r] > 0
            Pm = P[ok].copy()
            Pm[:, r] -= 1
            idxPrev[ok, r] = _rank(Pm, C)

        Xlev = [None] * NB
        Qcur = [None] * NB
        pcur = [None] * NB
        for b in range(NB):
            mult = mi.astype(float).copy()
            present = []
            for k, m in enumerate(ms):
                mult[m] = copies[b, k]
                if copies[b, k] > 0:
                    present.append((k, int(m)))
            X = np.zeros((nL, R))
            Qn = np.zeros((nL, M))
            Wkeep = np.zeros((nL, M, R)) if (b == btop and lev == Nt) else None
            for r in range(R):
                ok = P[:, r] > 0
                if not np.any(ok):
                    continue
                pr = idxPrev[ok, r]
                W = np.zeros((pr.size, M))
                if ss.size:
                    W[:, ss] = L[ss, r][None, :] * (1.0 + Qprev[b][pr][:, ss])
                if dl.size:
                    W[:, dl] = L[dl, r][None, :]
                for k, m in present:
                    c = cms[m]
                    tail = (pprev[b][m][pr, :c - 1] * jw[m][None, :]).sum(axis=1)
                    W[:, m] = (L[m, r] / c) * (1.0 + Qprev[b][pr, m] + tail)
                denom = Z[r] + (np.where(mult[None, :] > 0, W, 0.0) * mult[None, :]).sum(axis=1)
                with np.errstate(divide='ignore'):
                    xr = P[ok, r] / denom
                X[ok, r] = xr
                # a class with no demand in a complement sub-network has
                # X = inf there and contributes nothing to any queue; a
                # station with no copies holds nothing
                contrib = np.zeros_like(W)
                np.multiply(xr[:, None], W, out=contrib, where=(W > 0) & (mult[None, :] > 0))
                Qn[ok] += contrib
                if Wkeep is not None:
                    Wkeep[ok, :, r] = W
            pnew = {}
            for k, m in present:
                c = cms[m]
                pm = np.zeros((nL, c))
                pp = pprev[b][m]
                for r in range(R):
                    if L[m, r] <= 0:
                        continue
                    ok = P[:, r] > 0
                    if not np.any(ok):
                        continue
                    pr = idxPrev[ok, r]
                    pm[ok, 1:] += (L[m, r] * X[ok, r])[:, None] * pp[pr, :c - 1]
                pm[:, 1:] /= np.arange(1, c, dtype=float)[None, :]
                # complement-system relation (Reiser eq. 27), multichain form
                Xc = Xlev[b - int(stride[k])]
                Xsel = np.where(P > 0, Xc, -np.inf)
                rs = np.argmax(Xsel, axis=1)
                rows = np.arange(nL)
                xr = X[rows, rs]
                xc = Xc[rows, rs]
                with np.errstate(divide='ignore', invalid='ignore'):
                    ratio = np.where(np.isinf(xc), 0.0, xr / xc)
                pm[:, 0] = pp[idxPrev[rows, rs], 0] * ratio
                pnew[m] = pm
            Xlev[b] = X
            Qcur[b] = Qn
            pcur[b] = pnew
            if Wkeep is not None:
                Wtop = Wkeep

        # log G along the path that fills class 1, then class 2, ...
        q = int(np.searchsorted(cumN, lev))
        path = np.minimum(N, np.maximum(0, lev - np.concatenate(([0], cumN[:-1]))))
        prow = int(_rank(path[None, :].astype(np.int64), C)[0])
        lG -= np.log(Xlev[btop][prow, q])

        Pprev, Qprev, pprev = P, Qcur, pcur

    X = Xlev[btop][0]
    W = Wtop[0]                      # (M, R) per-copy residence at N
    multtop = mi.astype(float)
    XN[0, :] = X
    for r in range(R):
        if N[r] > 0:
            CN[:, r] = multtop * W[:, r]
            QN[:, r] = X[r] * CN[:, r]
        else:
            CN[:, r] = L[:, r] * mi
    UN = np.zeros(M)
    # single server: busy probability = utilization of one copy
    UN[ss] = L[ss, :] @ X
    for m in ms:
        UN[m] = 1.0 - pprev[btop][int(m)][0, 0]
        P0[m] = pprev[btop][int(m)][0, 0]
    # stations whose p_i(0|N) needs its own complement: delays always (UN),
    # single servers only when P0 is requested
    need = list(dl) + (list(ss) if want_p0 else [])
    for i in need:
        if mi[i] <= 0:
            P0[i] = 1.0
            UN[i] = 0.0
            continue
        if (not isdelay[i]) and mi[i] < 1:
            # a fraction of one single-server copy has no complement: its
            # empty probability is 1 - U, the only quantity defined there
            P0[i] = 1.0 - UN[i]
            continue
        mic = mi.astype(float).copy()
        mic[i] -= 1
        if _is_degenerate(L, N, Z, mic):
            p0 = 0.0
        else:
            lGc = _kernel(L, N, Z, mic, S, False)[4]
            p0 = float(np.exp(lGc - lG))
        P0[i] = p0
        if isdelay[i]:
            UN[i] = 1.0 - p0
    UN[mi <= 0] = 0.0
    return XN, QN, UN, CN, lG, P0


def pfqn_mvams_closed(
    L: np.ndarray,
    N: np.ndarray,
    Z: Optional[np.ndarray] = None,
    mi: Optional[np.ndarray] = None,
    S: Optional[np.ndarray] = None,
    return_p0: bool = False,
):
    """
    Exact MVA for closed product-form networks with multiserver stations.

    Reiser (1981) limited queue-dependent servers: a c-server station keeps the
    marginals p_i(j|n) for j = 0..c-1 only, and the residence time of a class-r
    job is

        W_ir(n) = D_ir/c (1 + Q_i(n-1_r) + sum_{j=0}^{c-2} (c-1-j) p_i(j|n-1_r)),
        p_i(j|n) = (1/j) sum_r D_ir X_r(n) p_i(j-1|n-1_r),  j = 1..c-1.

    p_i(0|n) comes from the complement-system relation (Reiser eq. 27) and never
    from 1 - sum_j p_i(j|n), so every quantity is computed by additions and
    multiplications of non-negative numbers.

    Memory: the lattice is swept by total population level and two levels are
    kept, so the state is O(B * maxlev * (R + M + sum_i c_i)) numbers, where
    maxlev is the size of the largest level {n : |n| = l, 0 <= n <= N} and
    B = prod_i (mi_i + 1) over the multiserver stations (1 < c_i < sum(N)) is
    the number of complement sub-networks carried along (2^K for K multiserver
    stations without replicas). pfqn_mvald stores M (sum(N)+1) prod(N+1).

    Args:
        L: Service demand matrix (M x R).
        N: Closed population vector (R,), non-negative integers.
        Z: Think time vector (R,) (default zeros).
        mi: Replication factors (M,) (default ones), with the pfqn_mva meaning:
            station i is mi_i identical copies with per-copy demand L(i,:), and
            QN, CN aggregate over the copies. Must be integer at any station
            with more than one server.
        S: Number of servers per station (M,), positive integers or inf
            (default ones). A station with S >= sum(N) never queues.
        return_p0: also return P0.

    Returns:
        (XN, QN, UN, CN, lG) or (XN, QN, UN, CN, lG, P0)::

            XN: Class throughputs (1 x R).
            QN: Mean queue lengths (M x R), aggregated over copies.
            UN: Per-station busy probability 1 - p_i(0|N) of one copy (M,),
                the convention of pfqn_mvald and of the pfqn_mvams closed
                multiserver branch. For a single server it is the utilization.
            CN: Residence times (M x R), aggregated over copies.
            lG: Log normalizing constant, -sum log X along the path that fills
                class 1, then class 2, ..., as pfqn_mvald.
            P0: p_i(0|N) per station (M,), computed without subtraction.

    References:
        M. Reiser, Performance Evaluation 1 (1981) 7-18, Secs. 4, 6.4, eq. (27).
    """
    L = np.atleast_2d(np.asarray(L, dtype=float))
    M, R = L.shape
    N = np.asarray(N, dtype=float).ravel()
    if np.any(~np.isfinite(N)) or np.any(N < 0) or np.any(N != np.round(N)):
        raise LineInputError("pfqn_mvams_closed: N must be a vector of non-negative integers.",
                             error_id='LINE:input:Argument')
    N = N.astype(np.int64)
    if Z is None or np.asarray(Z).size == 0:
        Z = np.zeros(R)
    else:
        Z = np.atleast_2d(np.asarray(Z, dtype=float))
        Z = Z.sum(axis=0) if Z.shape[0] > 1 else Z.ravel()
    mi = np.ones(M) if mi is None else np.asarray(mi, dtype=float).ravel()
    S = np.ones(M) if S is None else np.asarray(S, dtype=float).ravel()
    if np.any(S < 1) or np.any(np.isfinite(S) & (S != np.round(S))):
        raise LineInputError("pfqn_mvams_closed: S must hold positive integers or inf.",
                             error_id='LINE:input:Argument')
    multi = S > 1
    if np.any(mi < 0) or np.any(multi & (mi != np.round(mi))):
        raise LineInputError(
            "pfqn_mvams_closed: replication factors must be non-negative, and integer "
            "at stations with more than one server.", error_id='LINE:input:Argument')
    out = _kernel(L, N, Z, mi, S, return_p0)
    return out if return_p0 else out[:5]


__all__ = ['pfqn_mvams_closed']

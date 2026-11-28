"""
Exact higher queue-length moments (up to order three) of mixed open/closed
product-form queueing networks with limited load dependence.

Native Python implementation (no JPype / JVM dependency). Mirrors the MATLAB
reference ``pfqn_sens_momldmx.m``.

References:
    I. F. Akyildiz and J. C. Strelen, "Moment Analysis for Load-Dependent Mixed
    Product Form Queueing Networks", IEEE Trans. Communications 39(6):828-832,
    1991, Theorem 1 and equations (12)-(33).
"""

from typing import Optional
import numpy as np

from .schmidt import pprod, hashpop
from .utils import oner
from .sens_mvaldmx import pfqn_sens_ldmx_ec
from .sens_mom import PfqnSensMom, _pack

_EPS = np.finfo(float).eps


def pfqn_sens_momldmx(lam: np.ndarray, D: np.ndarray, N: np.ndarray,
                      Z: np.ndarray, mu: Optional[np.ndarray] = None,
                      S: Optional[np.ndarray] = None,
                      groups: Optional[np.ndarray] = None) -> PfqnSensMom:
    """Exact moments ``E[Q]``, ``E[Q^2]``, ``E[Q^3]``, variances, skewness and
    covariances of the queue lengths of a mixed open/closed product-form network
    with limited load-dependent service rates.

    This is the load-dependent and mixed counterpart of :func:`pfqn_sens_mom`
    and the higher-order counterpart of :func:`pfqn_sens_mvaldmx`. By Theorem 1
    of Akyildiz and Strelen, with ``m = E[Q_(j,T)]`` and ``y_j`` scaling the
    demands of the classes in ``T`` at station ``j``::

        Var[Q_jT] = dm/dy_j
        E[Q_jT^3] = d^2m/dy_j^2 + (1 + 3m) dm/dy_j + m^3
        Cov[Q_iT, Q_jT'] = dm_iT/dy_(j,T')

    The derivatives are obtained by second-order forward-mode differentiation of
    the Bruell-Balbo-Afshari mixed load-dependent MVA (the recursion of
    :func:`pfqn_mvaldmx`).

    Parameters
    ----------
    lam : (R,) array
        Arrival rate vector. Must be zero on closed classes.
    D : (M, R) array
        Service demand matrix.
    N : (R,) array
        Population vector. ``inf`` entries denote open classes.
    Z : (R,) array
        Think time vector.
    mu : (M, max(1, sum(N_closed))) array, optional
        Load-dependent rate matrix, limited load dependence (default ones).
    S : (M,) array, optional
        Accepted for signature compatibility with :func:`pfqn_mvaldmx`; unused.
    groups : (R,) array, optional
        Class-to-group map, labels 1..G (1-based, as in MATLAB) with no empty
        group. Default ``ones(R)`` (per-station totals); ``1..R`` gives
        per-class moments. Groups may mix open and closed classes.

    Returns
    -------
    PfqnSensMom
        Same container as :func:`pfqn_sens_mom` (fields collapsed along the
        group axis when ``G == 1``).

    Notes
    -----
    Purely open networks are supported: the closed lattice reduces to the empty
    population and equation (33) applies directly.
    """
    D = np.atleast_2d(np.asarray(D, dtype=float))
    N = np.asarray(N, dtype=float).flatten()
    Z = np.asarray(Z, dtype=float).flatten()
    lam = np.asarray(lam, dtype=float).flatten()
    M, R = D.shape

    if groups is None:
        groups = np.ones(R, dtype=int)
    groups = np.round(np.asarray(groups, dtype=float).flatten()).astype(int)
    if groups.size != R or np.any(groups < 1):
        raise ValueError("groups must be a (R,) vector of group labels starting at 1")
    G = int(np.max(groups)) if R > 0 else 0
    if not np.array_equal(np.unique(groups), np.arange(1, G + 1)):
        raise ValueError("groups must label the classes consecutively from 1 to "
                         "max(groups), with no empty group")
    g0 = groups - 1

    NCtot_all = int(np.sum(N[np.isfinite(N)]))
    if mu is None:
        mu = np.ones((M, max(1, NCtot_all)))
    mu = np.atleast_2d(np.asarray(mu, dtype=float))
    if mu.shape[1] < max(1, NCtot_all):
        raise ValueError("pfqn_sens_momldmx requires to specify the load-dependent "
                         "rates with one job more than the maximum closed "
                         "population.")
    nz = np.where(lam != 0)[0]
    if np.any((N[nz] > 0) & np.isfinite(N[nz])):
        raise ValueError("Arrival rate cannot be specified on closed classes.")

    openClasses = np.where(np.isinf(N))[0]
    closedClasses = np.array([r for r in range(R) if r not in openClasses],
                             dtype=int)
    C = len(closedClasses)

    mu = np.hstack([mu, mu[:, -1:]])
    ec = pfqn_sens_ldmx_ec(lam, D, mu, order=2)
    EC, E, Eprime, dEC, d2EC = ec[0], ec[1], ec[2], ec[4], ec[7]

    Dc = D[:, closedClasses]
    Nc = N[closedClasses].astype(int)
    Zc = Z[closedClasses]
    NCtot = int(np.sum(Nc))

    # ---- parameter list: y(h,g) multiplies D(h,r) for every r in group g ---
    P = M * G
    pidx = np.zeros((M, G), dtype=int)
    pj = np.zeros(P, dtype=int)
    pg = np.zeros(P, dtype=int)
    p = 0
    for j in range(M):
        for g in range(G):
            pidx[j, g] = p
            pj[p] = j
            pg[p] = g
            p += 1
    # eq. (21): Lo is linear in the open demands, so d2Lo = 0
    dLo = np.zeros((M, P))
    for q in range(P):
        for o in openClasses:
            if g0[o] == pg[q]:
                dLo[pj[q], q] += lam[o] * D[pj[q], o]
    dLo2 = dLo ** 2

    # indicator I[ist, g, q] = 1 when parameter q scales group g at station ist
    Ind = np.zeros((M, G, P))
    for q in range(P):
        Ind[pj[q], pg[q], q] = 1.0

    # ---- population recursion ---------------------------------------------
    if C > 0:
        prods = np.zeros(C, dtype=int)
        for r in range(C):
            prods[r] = int(np.prod(Nc[:r] + 1))
        NT = int(np.prod(1 + Nc))
    else:
        prods = np.zeros(0, dtype=int)
        NT = 1
    Pc = np.zeros((M, 1 + NCtot, NT))
    dPc = np.zeros((M, 1 + NCtot, NT, P))
    d2Pc = np.zeros((M, 1 + NCtot, NT, P))
    x = np.zeros((C, NT))
    dx = np.zeros((C, NT, P))
    d2x = np.zeros((C, NT, P))
    w = np.zeros((M, C, NT))
    dw = np.zeros((M, C, NT, P))
    d2w = np.zeros((M, C, NT, P))

    if C == 0:
        Pc[:, 0, 0] = 1.0
    else:
        nvec = pprod(Nc)
        h0 = hashpop(nvec, Nc, C, prods) - 1
        Pc[:, 0, h0] = 1.0                                    # eq. (16)
        while np.all(nvec >= 0):
            hnvec = hashpop(nvec, Nc, C, prods) - 1
            nc = int(np.sum(nvec))

            # ---- residence times, eq. (12)-(13) --------------------------
            for ist in range(M):
                for c in range(C):
                    if nvec[c] > 0:
                        hnvec_c = hashpop(oner(nvec, c), Nc, C, prods) - 1
                        I = Ind[ist, g0[closedClasses[c]], :]
                        acc = 0.0
                        dacc = np.zeros(P)
                        d2acc = np.zeros(P)
                        for n in range(1, nc + 1):
                            Pp = Pc[ist, n - 1, hnvec_c]
                            dPp = dPc[ist, n - 1, hnvec_c, :]
                            acc += n * EC[ist, n - 1] * Pp
                            dacc += n * (dEC[ist, n - 1] * dLo[ist, :] * Pp
                                         + EC[ist, n - 1] * dPp)
                            d2acc += n * (d2EC[ist, n - 1] * dLo2[ist, :] * Pp
                                          + 2.0 * dEC[ist, n - 1] * dLo[ist, :] * dPp
                                          + EC[ist, n - 1] * d2Pc[ist, n - 1, hnvec_c, :])
                        w[ist, c, hnvec] = Dc[ist, c] * acc
                        dw[ist, c, hnvec, :] = Dc[ist, c] * (dacc + I * acc)
                        d2w[ist, c, hnvec, :] = Dc[ist, c] * (d2acc + 2.0 * I * dacc)

            # ---- throughputs, eq. (18) ------------------------------------
            for c in range(C):
                den = Zc[c] + np.sum(w[:, c, hnvec])
                x[c, hnvec] = nvec[c] / den if den > 0 else 0.0
                if nvec[c] > 0 and den > 0:
                    dden = np.sum(dw[:, c, hnvec, :], axis=0)
                    d2den = np.sum(d2w[:, c, hnvec, :], axis=0)
                    dx[c, hnvec, :] = -nvec[c] * dden / den ** 2
                    d2x[c, hnvec, :] = (-nvec[c] * d2den / den ** 2
                                        + 2.0 * nvec[c] * dden ** 2 / den ** 3)

            # ---- conditional marginal probabilities, eq. (14)-(17) --------
            for ist in range(M):
                for n in range(1, nc + 1):
                    for c in range(C):
                        if nvec[c] > 0:
                            hnvec_c = hashpop(oner(nvec, c), Nc, C, prods) - 1
                            I = Ind[ist, g0[closedClasses[c]], :]
                            Pp = Pc[ist, n - 1, hnvec_c]
                            dPp = dPc[ist, n - 1, hnvec_c, :]
                            xc = x[c, hnvec]
                            dxc = dx[c, hnvec, :]
                            ecn = EC[ist, n - 1]
                            dE1 = dEC[ist, n - 1] * dLo[ist, :]
                            d2E1 = d2EC[ist, n - 1] * dLo2[ist, :]
                            t = ecn * xc * Pp
                            dt = dE1 * xc * Pp + ecn * dxc * Pp + ecn * xc * dPp
                            d2t = (d2E1 * xc * Pp + ecn * d2x[c, hnvec, :] * Pp
                                   + ecn * xc * d2Pc[ist, n - 1, hnvec_c, :]
                                   + 2.0 * (dE1 * dxc * Pp + dE1 * xc * dPp
                                            + ecn * dxc * dPp))
                            Pc[ist, n, hnvec] += Dc[ist, c] * t
                            dPc[ist, n, hnvec, :] += Dc[ist, c] * (dt + I * t)
                            d2Pc[ist, n, hnvec, :] += Dc[ist, c] * (d2t + 2.0 * I * dt)
                # eq. (17): primal floor as in pfqn_mvaldmx, exact derivatives
                Pc[ist, 0, hnvec] = max(_EPS, 1.0 - np.sum(Pc[ist, 1:nc + 1, hnvec]))
                dPc[ist, 0, hnvec, :] = -np.sum(dPc[ist, 1:nc + 1, hnvec, :], axis=0)
                d2Pc[ist, 0, hnvec, :] = -np.sum(d2Pc[ist, 1:nc + 1, hnvec, :], axis=0)

            nvec = pprod(nvec, Nc)

    # ---- measures and their derivatives at the full population -------------
    hnvec = hashpop(Nc, Nc, C, prods) - 1 if C > 0 else 0
    XN = np.zeros(R)
    QN = np.zeros((M, R))
    UN = np.zeros((M, R))
    CN = np.zeros((M, R))
    dQN = np.zeros((M, R, P))
    d2QN = np.zeros((M, R, P))

    # closed classes, eq. (32)
    for c in range(C):
        cls = closedClasses[c]
        XN[cls] = x[c, hnvec]
        hnvec_c = hashpop(oner(Nc, c), Nc, C, prods) - 1
        for ist in range(M):
            CN[ist, cls] = w[ist, c, hnvec]
            QN[ist, cls] = XN[cls] * CN[ist, cls]
            dQN[ist, cls, :] = (dx[c, hnvec, :] * w[ist, c, hnvec]
                                + x[c, hnvec] * dw[ist, c, hnvec, :])
            d2QN[ist, cls, :] = (d2x[c, hnvec, :] * w[ist, c, hnvec]
                                 + 2.0 * dx[c, hnvec, :] * dw[ist, c, hnvec, :]
                                 + x[c, hnvec] * d2w[ist, c, hnvec, :])
            if Nc[c] > 0:
                uacc = 0.0
                for n in range(1, NCtot + 1):
                    uacc += Dc[ist, c] * x[c, hnvec] * Eprime[ist, n - 1] \
                        / E[ist, n - 1] * Pc[ist, n - 1, hnvec_c]
                UN[ist, cls] = uacc

    # open classes, eq. (33)
    for r in openClasses:
        XN[r] = lam[r]
        for ist in range(M):
            I = Ind[ist, g0[r], :]
            acc = 0.0
            dacc = np.zeros(P)
            d2acc = np.zeros(P)
            for n in range(NCtot + 1):
                Pn = Pc[ist, n, hnvec]
                dPn = dPc[ist, n, hnvec, :]
                acc += (n + 1) * EC[ist, n] * Pn
                dacc += (n + 1) * (dEC[ist, n] * dLo[ist, :] * Pn + EC[ist, n] * dPn)
                d2acc += (n + 1) * (d2EC[ist, n] * dLo2[ist, :] * Pn
                                    + 2.0 * dEC[ist, n] * dLo[ist, :] * dPn
                                    + EC[ist, n] * d2Pc[ist, n, hnvec, :])
            QN[ist, r] = lam[r] * D[ist, r] * acc
            CN[ist, r] = QN[ist, r] / lam[r] if lam[r] > 0 else 0.0
            dQN[ist, r, :] = lam[r] * D[ist, r] * (dacc + I * acc)
            d2QN[ist, r, :] = lam[r] * D[ist, r] * (d2acc + 2.0 * I * dacc)
            uacc = 0.0
            for n in range(NCtot + 1):
                uacc += lam[r] * Eprime[ist, n + 1] / E[ist, n + 1] \
                    * Pc[ist, n, hnvec]
            UN[ist, r] = uacc

    # ---- group moments ------------------------------------------------------
    m = np.zeros((M, G))
    dm = np.zeros((M, G, M, G))
    d2m = np.zeros((M, G))
    for i in range(M):
        for r in range(R):
            g = g0[r]
            m[i, g] += QN[i, r]
            for j in range(M):
                for g2 in range(G):
                    dm[i, g, j, g2] += dQN[i, r, pidx[j, g2]]
            d2m[i, g] += d2QN[i, r, pidx[i, g]]

    return _pack(XN.reshape(1, R), QN, UN, CN, m, dm, d2m, G)


__all__ = ['pfqn_sens_momldmx']

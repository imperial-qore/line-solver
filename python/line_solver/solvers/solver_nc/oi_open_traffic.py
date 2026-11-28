"""
Station traffic of an OPEN network (native Python port of
matlab/src/solvers/NC/oi_open_traffic.m), shared by solver_oi_open_analyzer
and solver_oi_open_cdfrespt.
"""

import numpy as np


def oi_open_traffic(sn):
    """Return (L, lam): lam[r] the class-r arrival rate at its Source and
    L[i, r] = lam[r] * V[i, r] the class-r traffic offered to station i, with
    the visits normalized to the Source."""
    M = sn.nstations
    K = sn.nclasses
    rates = np.asarray(sn.rates, dtype=float)
    chains = np.asarray(sn.chains)
    lam = np.zeros(K)
    V = np.zeros((M, K))
    for r in range(K):
        ref = int(sn.refstat[r])
        lam[r] = rates[ref, r]
        if not np.isfinite(lam[r]) or lam[r] < 0:
            lam[r] = 0.0
        c = int(np.flatnonzero(chains[:, r])[0])
        vis = np.asarray(sn.visits[c], dtype=float)
        for ist in range(M):
            V[ist, r] = vis[int(sn.stationToStateful[ist]), r]
        vref = V[ref, r]
        if vref > 0:
            V[:, r] = V[:, r] / vref
    L = V * lam[np.newaxis, :]
    return L, lam

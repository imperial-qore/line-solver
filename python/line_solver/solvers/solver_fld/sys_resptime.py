"""System response time of every class, as the fluid analyzers report it.

Port of matlab/src/solvers/FLD/fluid_sys_resptime.m.

A CLOSED class keeps the cycle time N(k)/X(k), with X(k) its throughput at its
reference station.

An OPEN class reports the SUM OF ITS RESIDENCE TIMES over the stations, as the
other solvers report the system response time of an open class (dividing the
infinite population by the throughput, as every fluid analyzer did before
2026-12-05, reported Inf whatever the model). The residence time is the one
sn_get_residt_from_respt defines and the solver reports as WN: the per-visit
response time weighted by the station's visits and normalized by the visits of
the class's CHAIN at its reference station,

    CN(k) = sum_{i != refstat(k)} RN(i,k) * V(i,k) / sum_s V(refstat(k), s)

with s the chain's reference class when it names one, else every class of the
chain. Summed over the classes of an open chain this is the chain system
response time getAvgSys returns. A class with no reference station reports 0.
"""

import numpy as np


def _station_visits(sn):
    """Station-indexed visits, aggregated over the chains as MATLAB does."""
    M = int(sn.nstations)
    K = int(sn.nclasses)
    V = np.zeros((M, K))
    visits = sn.visits
    mats = list(visits.values()) if isinstance(visits, dict) else list(visits)
    s2s = np.asarray(sn.statefulToStation, dtype=float).ravel()
    for Vc in mats:
        if Vc is None:
            continue
        Vc = np.asarray(Vc, dtype=float)
        if Vc.ndim == 1:
            Vc = Vc.reshape(-1, 1)
        for sf in range(min(Vc.shape[0], s2s.size)):
            if np.isnan(s2s[sf]):
                continue
            ist = int(s2s[sf])
            if 0 <= ist < M:
                cols = min(Vc.shape[1], K)
                V[ist, :cols] += Vc[sf, :cols]
    return V


def fluid_sys_resptime(sn, RN, XN):
    """Return the (1, K) system response times.

    Parameters
    ----------
    sn : NetworkStruct
        The structure the means were computed on.
    RN : ndarray (M, K)
        Per-visit response times.
    XN : ndarray (1, K) or (K,)
        Class throughputs at the reference stations.
    """
    M = int(sn.nstations)
    K = int(sn.nclasses)
    RN = np.asarray(RN, dtype=float)
    XN = np.asarray(XN, dtype=float).ravel()
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    # a class the struct names no reference station for (refstat < 0, or a
    # struct built by hand without refstat) has no system response time
    refstat = np.full(K, -1, dtype=int)
    if getattr(sn, 'refstat', None) is not None:
        rs = np.asarray(sn.refstat).ravel()
        refstat[:min(K, rs.size)] = rs[:K].astype(int)
    chains = np.asarray(sn.chains)
    refclass = np.asarray(sn.refclass).ravel() if sn.refclass is not None else np.array([])
    CN = np.zeros((1, K))
    V = None
    for k in range(K):
        ist0 = int(refstat[k])
        if ist0 < 0:
            continue
        if np.isfinite(njobs[k]):
            with np.errstate(divide='ignore', invalid='ignore'):
                CN[0, k] = njobs[k] / XN[k]
            continue
        if V is None:
            V = _station_visits(sn)
        c = int(np.flatnonzero(chains[:, k])[0])
        rc = int(refclass[c]) if c < refclass.size else -1
        if rc >= 0:
            vref = V[ist0, rc]
        else:
            vref = float(np.sum(V[ist0, np.asarray(sn.inchain[c], dtype=int).ravel()]))
        if not vref > 0:
            # a chain with no arrivals at its reference station has no
            # residence time per arrival to report
            continue
        cn = 0.0
        for ist in range(M):
            if ist != ist0 and V[ist, k] > 0:
                cn += RN[ist, k] * V[ist, k] / vref
        CN[0, k] = cn
    return CN

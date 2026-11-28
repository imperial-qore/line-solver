"""Report an overloaded open station as non-stationary.

Twin of matlab/src/solvers/FLD/fluid_mark_overloaded.m.

A steady-state fluid solve integrates the drift to a finite horizon. At an open
station whose offered load exceeds its capacity there is no fixed point to
reach: the queue grows for as long as the integration runs, so the value at the
end of the horizon is a property of the horizon and of the ODE solver's step
control, not of the model.

The test is the solve's own flow balance, read after the fact: a finite-server
station that is saturated (total utilization within CoarseTol of 1) and at which
an OPEN class departs more slowly than it arrives is not stationary. Such an
entry gets QLen = RespT = ResidT = inf, the marker SolverMVA and SolverNC use
for an unstable open station, and the system response time of its chain
follows. Util and Tput (the saturated departure rate) do not depend on the
horizon and are left as computed.

Reading the balance rather than the traffic equations is deliberate: a station
downstream of a saturated one is fed at the saturated station's departure rate,
and may well be stable.
"""

import numpy as np

_COARSE_TOL = 1e-3


def fluid_mark_overloaded(sn, QN, UN, RN, TN, AN, CN=None, WN=None):
    """Mark overloaded open station-class entries in place.

    Returns the (M, K) boolean mask of marked entries.
    """
    from ...api.sn.network_struct import NodeType

    M = int(sn.nstations)
    K = int(sn.nclasses)
    marked = np.zeros((M, K), dtype=bool)
    if QN is None or UN is None or TN is None or AN is None:
        return marked
    QN = np.asarray(QN)
    UN = np.asarray(UN)
    TN = np.asarray(TN)
    AN = np.asarray(AN)
    if QN.shape != (M, K) or TN.shape != (M, K) or AN.shape != (M, K) or UN.shape != (M, K):
        return marked
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    station_to_node = np.asarray(sn.stationToNode).ravel()
    chains = np.asarray(sn.chains) if getattr(sn, 'chains', None) is not None else None
    for ist in range(M):
        ind = int(station_to_node[ist])
        if sn.nodetype[ind] == NodeType.SOURCE or np.isinf(nservers[ist]):
            continue
        if np.nansum(UN[ist, :]) < 1.0 - _COARSE_TOL:
            continue
        for r in range(K):
            if not np.isinf(njobs[r]):
                continue
            if AN[ist, r] > 0 and TN[ist, r] < AN[ist, r] * (1.0 - _COARSE_TOL):
                marked[ist, r] = True
                QN[ist, r] = np.inf
                if RN is not None:
                    RN[ist, r] = np.inf
                if WN is not None and np.shape(WN) == (M, K):
                    WN[ist, r] = np.inf
                if CN is not None:
                    cn = np.asarray(CN)
                    flat = cn.reshape(-1)
                    if flat.size == K:
                        flat[r] = np.inf
                    elif chains is not None:
                        cs = np.flatnonzero(chains[:, r])
                        if cs.size and cs[0] < flat.size:
                            flat[cs[0]] = np.inf
    return marked

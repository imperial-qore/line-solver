"""
Closed chains trapped at a zero-capacity station.

Port of MATLAB matlab/src/api/sn/sn_zero_capacity.m.
"""

from typing import Tuple

import numpy as np


def sn_zero_capacity(sn) -> Tuple[np.ndarray, str]:
    """Find the closed chains trapped at a zero-capacity station.

    A station with zero servers never completes a job, nor does one that serves
    a class at rate zero (an infinite mean service time, which is how a layer
    above a zero-capacity LQN element sees it). A closed chain that visits one
    therefore ends, in steady state, with its whole population parked there:
    zero throughput everywhere, an infinite response time at that station, and
    no load on any other. The remaining chains are unaffected, since a trapped
    job holds no other resource, so a model with such chains is solved as the
    model without them. A rate-zero class at a finite-server station shared
    with a live chain would hold servers forever, so that case is refused.

    Args:
        sn: NetworkStruct

    Returns:
        (deadstat, reason): deadstat is an int array of length nchains holding
        the 0-based zero-capacity station trapping chain c, or -1 if none;
        reason is non-empty when the model has no steady state of this form (an
        open class reaches a zero-capacity station, a chain visits two of them,
        or a rate-zero finite-server station is shared with a live chain).
    """
    nchains = int(sn.nchains)
    deadstat = np.full(nchains, -1, dtype=int)
    reason = ''
    M = int(sn.nstations)
    K = int(sn.nclasses)
    rates = np.asarray(sn.rates, dtype=float).reshape(M, K)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    chains = np.asarray(sn.chains, dtype=bool).reshape(nchains, K)
    st2sf = np.asarray(sn.stationToStateful, dtype=int).ravel()
    st2node = np.asarray(sn.stationToNode, dtype=int).ravel()
    names = list(sn.nodenames)
    stalled = (rates == 0) | np.tile((nservers == 0)[:, None], (1, K))  # M x K
    if not np.any(stalled):
        return deadstat, reason
    for c in range(nchains):
        inchain = np.flatnonzero(chains[c, :])
        V = np.asarray(sn.visits[c], dtype=float)[np.ix_(st2sf, inchain)] > 0
        hit = np.flatnonzero(np.any(V & stalled[:, inchain], axis=1))
        if hit.size == 0:
            continue
        if np.any(np.isinf(njobs[inchain])):
            reason = ('Station %s has zero capacity and is visited by an open class, which '
                      'accumulates there without bound: the model has no steady state.'
                      % names[st2node[hit[0]]])
            return deadstat, reason
        if hit.size > 1:
            reason = ('Chain %d visits %d stations with zero capacity (%s): its jobs are trapped '
                      'at all of them and how they divide depends on the initial state.'
                      % (c + 1, hit.size, ', '.join(names[st2node[i]] for i in hit)))
            return deadstat, reason
        deadstat[c] = hit[0]
    for i in np.unique(deadstat[deadstat >= 0]):
        if nservers[i] == 0 or np.isinf(nservers[i]):
            continue
        for c in np.flatnonzero(deadstat != i):
            inchain = np.flatnonzero(chains[c, :])
            if np.any(np.asarray(sn.visits[c], dtype=float)[st2sf[i], inchain] > 0):
                reason = ('Station %s serves a class at rate zero and is shared with a chain '
                          'that is not trapped there: the stalled jobs would hold its servers forever.'
                          % names[st2node[i]])
                return deadstat, reason
    return deadstat, reason

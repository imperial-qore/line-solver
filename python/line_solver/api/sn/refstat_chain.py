"""
Visit-normalization anchor station of each chain.

Native Python port of MATLAB sn_get_refstat_chain.m.
"""

import numpy as np


def sn_get_refstat_chain(sn, inchain=None) -> np.ndarray:
    """
    Return the visit-normalization anchor station of each chain.

    Classes within a chain may each declare their own reference station
    (``sn.refstat[k]``): the station at which that class's throughput X(k)
    and cycle time C(k) are observed. Chain-level quantities, by contrast,
    need a single station to gauge the chain visit ratios against, because
    Vchain is defined only up to a scale factor. This function fixes that
    gauge, so that every consumer of Vchain, Lchain and Xchain agrees on
    where the chain is being measured.

    The anchor is the reference class's station when the chain declares a
    reference class (``sn.refclass[c] >= 0``, -1 meaning none), and
    otherwise the station of the chain's first class. Per-station metrics
    (Q, U, R, T) are invariant to this choice; the chain system throughput
    Xchain and cycle time Cchain are reported at it.

    Args:
        sn: NetworkStruct.
        inchain: optional mapping/sequence chain -> class indices; defaults
            to ``sn.inchain``.

    Returns:
        (nchains,) int array of 0-based anchor STATION indices, -1 for an
        empty chain (MATLAB returns 0 there).
    """
    if inchain is None:
        inchain = sn.inchain
    if inchain is None:
        return np.zeros(0, dtype=int)
    if isinstance(inchain, dict):
        C = int(sn.nchains) if getattr(sn, 'nchains', None) is not None else len(inchain)
        chains = [inchain.get(c) for c in range(C)]
    else:
        chains = list(inchain)
        C = len(chains)
    refstat = np.asarray(sn.refstat).flatten().astype(int)
    refclass = getattr(sn, 'refclass', None)
    refclass = np.asarray(refclass).flatten().astype(int) if refclass is not None else np.zeros(0, dtype=int)
    refstatchain = -np.ones(C, dtype=int)
    for c in range(C):
        cls = chains[c]
        if cls is None:
            continue
        cls = np.asarray(cls).flatten().astype(int)
        if cls.size == 0:
            continue
        if c < refclass.size and refclass[c] >= 0:
            refstatchain[c] = refstat[refclass[c]]
        else:
            refstatchain[c] = refstat[cls[0]]
    return refstatchain

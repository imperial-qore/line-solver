"""
Minimal siphons of a stochastic Petri net and Commoner's property.

A siphon is a non-empty set S of place levels with pre(S) inside post(S):
every event that puts a token into S also takes one from it, so an empty
siphon stays empty. A trap (spn_traps) is the dual. Commoner's property (STP)
holds when every minimal siphon contains an initially marked trap; trapped[i]
tests it on the largest trap inside siphon i, which contains every trap in it.

ALGORITHM. Branch and bound over (I, O), the levels forced in and out: the
largest siphon S inside levels \\ O is found by the fixpoint that drops every
level fed by an event taking nothing from the set; the node is pruned when S
is empty, misses part of I, or a recorded minimal siphon lies inside I; S is
recorded when no single level can be removed from it leaving a non-empty
siphon; otherwise the search branches on the lowest level q of S \\ I, first
with q out, then with q in (R. Cordone, L. Ferrarini, L. Piroddi, IEEE Trans.
SMC-A 35(6) (2005) 844-854). Each node costs O(n^3 E) for n levels and E
events; the number of minimal siphons, and so the worst case, is exponential
in n (deciding whether a minimal siphon holds a given level is NP-complete,
K. Yamauchi, T. Watanabe, IEICE Trans. E82-A(11) 1999). The result is sorted
by size, then lexicographically.

STRUCTURAL: inhibitor arcs, priorities and immediate precedence are ignored
(spn_structprops lists those present).

Reference: T. Murata, Proc. IEEE 77(4) (1989) 541-580, Sec. VI.

See also: spn_traps, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, Optional, Sequence

import numpy as np

from ._net import _build, _initmarking, _maxsiphon, _minsiphons


def spn_siphons(sn, init: Optional[Sequence[float]] = None) -> Dict[str, object]:
    """Minimal siphons and Commoner's property of a net.

    Parameters
    ----------
    sn : a NetworkStruct of a closed model holding Places and Transitions
    init : initial tokens per place level, place-major; None takes the declared
        Place state, or else the reference station populations

    Returns
    -------
    dict with 'places', 'S' (0/1 int rows, one per minimal siphon), 'trapped'
    (bool per siphon), 'commoner' and 'm0'.
    """
    net = _build(sn, 'spn_siphons')
    m0 = _initmarking(sn, net, init, 'spn_siphons')
    L = _minsiphons(net.Pre, net.Post)
    trapped = np.zeros(L.shape[0], dtype=bool)
    for i in range(L.shape[0]):
        Q = _maxsiphon(net.Post, net.Pre, L[i, :])
        trapped[i] = bool(np.any(m0[Q] > 0))
    return {'places': list(net.places), 'S': L.astype(int), 'trapped': trapped,
            'commoner': bool(np.all(trapped)), 'm0': m0}

"""
Minimal traps of a stochastic Petri net.

A trap is a non-empty set Q of place levels with post(Q) inside pre(Q): every
event that takes a token from Q also puts one back, so a marked trap stays
marked. The minimal traps are the minimal siphons of the reverse net, found by
the branch and bound of spn_siphons (same complexity) with the arcs swapped.

STRUCTURAL: inhibitor arcs, priorities and immediate precedence are ignored.

Reference: T. Murata, Proc. IEEE 77(4) (1989) 541-580, Sec. VI.

See also: spn_siphons, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, Optional, Sequence

import numpy as np

from ._net import _build, _initmarking, _minsiphons


def spn_traps(sn, init: Optional[Sequence[float]] = None) -> Dict[str, object]:
    """Minimal traps of a net.

    Returns
    -------
    dict with 'places', 'Q' (0/1 int rows, one per minimal trap), 'marked'
    (bool per trap, initially marked) and 'm0'.
    """
    net = _build(sn, 'spn_traps')
    m0 = _initmarking(sn, net, init, 'spn_traps')
    L = _minsiphons(net.Post, net.Pre)
    marked = np.array([bool(np.any(m0[L[i, :]] > 0)) for i in range(L.shape[0])], dtype=bool)
    return {'places': list(net.places), 'Q': L.astype(int), 'marked': marked, 'm0': m0}

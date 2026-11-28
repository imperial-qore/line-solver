"""
Minimal-support T-invariants of a stochastic Petri net.

A T-invariant is a non-negative integer vector x over the events (the
(transition, mode) pairs) with C x = 0: a firing count vector that, when
realisable, reproduces the marking. They are computed by the same Farkas
algorithm as spn_sinvariants, on the transposed incidence matrix (J. Martinez,
M. Silva, "A simple and fast algorithm to obtain all invariants of a
generalised Petri net", 1982), so the rows are the minimal supports, each
divided by its gcd.

STRUCTURAL: the incidence matrix ignores inhibitor arcs, priorities and the
precedence of immediate events (spn_structprops lists those present).

Reference: T. Murata, "Petri nets: properties, analysis and applications",
Proc. IEEE 77(4) (1989) 541-580, Sec. VII.

See also: spn_sinvariants, spn_structprops, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict

import numpy as np

from ._net import _build, _farkas


def spn_tinvariants(sn) -> Dict[str, object]:
    """Minimal-support T-invariants of a net.

    Returns
    -------
    dict with 'transitions' (0-based node index per event), 'modes' (0-based
    mode index per event) and 'X' (one row per invariant, one column per
    event, as an int64 array).
    """
    net = _build(sn, 'spn_tinvariants')
    X = _farkas(net.C.T)
    X = np.array(X, dtype=np.int64).reshape(-1, net.E)
    return {'transitions': list(net.transitions), 'modes': list(net.modes), 'X': X}

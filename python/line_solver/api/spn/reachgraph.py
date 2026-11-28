"""
Untimed reachability graph of a generalised stochastic Petri net, over the
markings of the place levels.

Built breadth-first from m0 under the GSPN firing rules of LINE's simulator:
an event is enabled when every input level holds its pre multiplicity and no
inhibitor threshold is reached; when an IMMEDIATE event is enabled only the
enabled immediate events of the highest firing priority may fire (the marking
is vanishing), otherwise every enabled timed event may. Markings are numbered
in discovery order, successors in event order, as in the other codebases.

status is 'complete'; 'unbounded' when a new marking strictly covers a BFS
ancestor in a MONOTONE net (no inhibitor arc, immediate precedence or
priority), which proves the levels where it grows ('unboundedlevels')
unbounded and stops the search; or 'cap' when maxstates markings were stored
and another was found. A queueing place is refused.

References: T. Murata, Proc. IEEE 77(4) (1989), Sec. V-A; B.R. Haverkort,
Performance of Computer Communication Systems, Wiley, 1998, Ch. 14.

See also: spn_reachprops, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, Optional, Sequence

import numpy as np

from ..io.logging import line_error
from ...constants import SchedStrategy
from ._net import _build, _initmarking

DEFAULT_MAXSTATES = 100000


def _check_places(sn, net, caller):
    node_to_station = np.ravel(np.asarray(sn.nodeToStation)).astype(int)
    for node in net.places:
        ist = int(node_to_station[node])
        if ist < 0:
            continue
        sched = sn.sched[ist] if isinstance(sn.sched, dict) else np.ravel(sn.sched)[ist]
        if SchedStrategy(sched) != SchedStrategy.INF:
            line_error(caller, 'place %s is a QUEUEING place (scheduling %s): its embedded '
                       'service is state that the marking does not carry'
                       % (sn.nodenames[node], SchedStrategy(sched).name),
                       error_id='LINE:unsupported:QueueingPlace')


def _explore(net, m0, maxstates):
    n = net.n
    monotone = net.monotone()
    M = [np.array(m0, dtype=np.int64)]
    parent = [-1]
    Ed = []
    key = {tuple(M[0].tolist()): 0}
    status = 'complete'
    unb = np.zeros(n, dtype=bool)
    head = 0
    while head < len(M) and status == 'complete':
        m = M[head]
        f = net.fireable(m)
        for e in np.nonzero(f)[0]:
            e = int(e)
            mp = m - net.Pre[:, e] + net.Post[:, e]
            k = tuple(mp.tolist())
            if k in key:
                Ed.append((head, key[k], e))
                continue
            if len(M) >= maxstates:
                status = 'cap'
                break
            ns = len(M)
            M.append(mp)
            parent.append(head)
            key[k] = ns
            Ed.append((head, ns, e))
            if monotone:
                a = head
                while a >= 0:
                    if np.all(M[a] <= mp) and np.any(M[a] < mp):
                        unb = mp > M[a]
                        status = 'unbounded'
                        break
                    a = parent[a]
                if status != 'complete':
                    break
        head += 1
    Ma = np.array(M, dtype=np.int64).reshape(-1, n)
    Ea = np.array(Ed, dtype=int).reshape(-1, 3)
    tangible = np.array([not np.any(net.fireable(Ma[s]) & net.immediate) for s in range(Ma.shape[0])],
                        dtype=bool)
    return {'places': list(net.places), 'transitions': list(net.transitions), 'modes': list(net.modes),
            'M': Ma, 'E': Ea, 'tangible': tangible, 'status': status,
            'unboundedlevels': unb, 'm0': np.array(m0, dtype=np.int64)}


def spn_reachgraph(sn, init: Optional[Sequence[float]] = None,
                   maxstates: Optional[int] = None) -> Dict[str, object]:
    """Reachability graph of a net.

    Parameters
    ----------
    sn : a NetworkStruct of a closed model holding Places and Transitions
    init : initial tokens per place level, as in spn_siphons
    maxstates : maximum number of stored markings (default 100000)

    Returns
    -------
    dict with 'places', 'transitions', 'modes', 'M' (one marking per row, in
    discovery order, row 0 is m0), 'E' (rows (from, to, event), 0-based),
    'tangible', 'status', 'unboundedlevels' and 'm0'.
    """
    if maxstates is None:
        maxstates = DEFAULT_MAXSTATES
    net = _build(sn, 'spn_reachgraph')
    _check_places(sn, net, 'spn_reachgraph')
    m0 = _initmarking(sn, net, init, 'spn_reachgraph')
    return _explore(net, m0, int(maxstates))

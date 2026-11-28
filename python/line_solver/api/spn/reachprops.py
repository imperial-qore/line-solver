"""
Behavioural properties of a generalised stochastic Petri net, read off its
reachability graph (spn_reachgraph, which honours inhibitor arcs, priorities
and immediate precedence).

Verdicts are tri-state, 1 (holds), 0 (fails) or -1 (undetermined, when the
graph is not complete): bounded, with the per-level 'bound' (inf on a level
proven unbounded, nan where undetermined); deadlockfree, with the dead
markings; live, per event, L4 liveness (the event labels an edge inside every
bottom strongly connected component); dead, per event, never fires; and
reversible, a single bottom component holding m0. A truncated graph still
settles some verdicts: a dead marking makes deadlockfree and every live entry
0, and reversible 0 unless it is m0; an event seen firing is not dead.

Reference: T. Murata, Proc. IEEE 77(4) (1989) 541-580, Secs. IV and V-A.

See also: spn_reachgraph, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, Optional, Sequence

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ._net import _build
from .reachgraph import spn_reachgraph


def spn_reachprops(sn, init: Optional[Sequence[float]] = None,
                   maxstates: Optional[int] = None) -> Dict[str, object]:
    """Behavioural properties of a net.

    Returns
    -------
    dict with 'status', 'nstates', 'bounded', 'bound', 'deadlockfree',
    'deadlocks' (0-based indices into graph['M']), 'deadmarkings', 'live',
    'dead', 'reversible', 'nbscc' and 'graph'.
    """
    g = spn_reachgraph(sn, init, maxstates)
    net = _build(sn, 'spn_reachprops')
    M, Ed = g['M'], g['E']
    ns, E, n = M.shape[0], net.E, net.n
    deadlocks = [s for s in range(ns) if not np.any(net.fireable(M[s]))]
    fired = np.zeros(E, dtype=bool)
    fired[Ed[:, 2]] = True
    if g['status'] == 'complete':
        bounded = 1
        bound = M.max(axis=0).astype(float)
        deadlockfree = 1 if not deadlocks else 0
        if Ed.shape[0] == 0:
            comp = np.arange(ns)
        else:
            A = csr_matrix((np.ones(Ed.shape[0]), (Ed[:, 0], Ed[:, 1])), shape=(ns, ns))
            _, comp = connected_components(A, directed=True, connection='strong')
        nc = int(comp.max()) + 1
        bottom = np.ones(nc, dtype=bool)
        for r in range(Ed.shape[0]):
            if comp[Ed[r, 0]] != comp[Ed[r, 1]]:
                bottom[comp[Ed[r, 0]]] = False
        bs = np.nonzero(bottom)[0]
        live = np.ones(E, dtype=int)
        for b in bs:
            lab = np.zeros(E, dtype=bool)
            lab[Ed[comp[Ed[:, 0]] == b, 2]] = True
            live[~lab] = 0
        dead = (~fired).astype(int)
        reversible = 1 if (bs.size == 1 and comp[0] == bs[0]) else 0
        nbscc = int(bs.size)
    else:
        bounded = 0 if g['status'] == 'unbounded' else -1
        bound = np.full(n, np.nan)
        bound[g['unboundedlevels']] = np.inf
        if not deadlocks:
            deadlockfree = -1
            live = -np.ones(E, dtype=int)
            reversible = -1
        else:
            deadlockfree = 0
            live = np.zeros(E, dtype=int)
            reversible = 0 if any(d != 0 for d in deadlocks) else -1
        dead = -np.ones(E, dtype=int)
        dead[fired] = 0
        nbscc = -1
    return {'status': g['status'], 'nstates': ns, 'bounded': bounded, 'bound': bound,
            'deadlockfree': deadlockfree, 'deadlocks': deadlocks,
            'deadmarkings': M[deadlocks, :].reshape(-1, n), 'live': live, 'dead': dead,
            'reversible': reversible, 'nbscc': nbscc, 'graph': g}

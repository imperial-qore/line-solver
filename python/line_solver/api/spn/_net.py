"""
Shared net model of the Petri-net property functions (spn_tinvariants,
spn_siphons, spn_traps, spn_structprops, spn_reachgraph, spn_reachprops,
spn_properties): the level-by-event arc matrices, the initial marking, Farkas'
algorithm, the siphon enumeration and the GSPN firing rule. Private: the
MATLAB twin is matlab/src/api/spn/private/.

Levels are the (place, class) pairs of spn_sinvariants, place-major
(pp * R + k); events are the (transition, mode) pairs in node order. Per
event, pre = max(0, enabling), post = max(0, firing) and the inhibitor
threshold is inhibiting (inf: no arc).
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from math import gcd
from typing import Dict, List, Optional, Sequence

import numpy as np

from ..io.logging import line_error
from ..sn.network_struct import NodeType
from .lpbnd import _initmarking as _declared_marking
from .lpbnd import _param, _timing_name


class _Net(object):
    """Arc matrices of a net over place levels (rows) and events (columns)."""

    def monotone(self) -> bool:
        return len(self.ignored) == 0

    def enabled(self, m) -> np.ndarray:
        m = np.asarray(m).reshape(-1, 1)
        return np.all(self.Pre <= m, axis=0) & ~np.any(self.Inh <= m, axis=0)

    def fireable(self, m) -> np.ndarray:
        """Events that may fire in m: the enabled immediate events of the
        highest priority when any immediate event is enabled, else all the
        enabled events."""
        en = self.enabled(m)
        imm = en & self.immediate
        if np.any(imm):
            return imm & (self.prio == np.max(self.prio[imm]))
        return en


def _as_integer(x, what, caller):
    r = float(np.floor(x + 0.5))
    if abs(x - r) > 1e-9:
        line_error(caller, '%s is not integral; a fractional arc multiplicity has no '
                   'Petri-net meaning' % what, error_id='LINE:input:Model')
    return int(r)


def _build(sn, caller) -> _Net:
    nodetype = np.ravel(np.asarray(sn.nodetype, dtype=int))
    places = [int(i) for i in np.nonzero(nodetype == int(NodeType.PLACE))[0]]
    transitions = [int(i) for i in np.nonzero(nodetype == int(NodeType.TRANSITION))[0]]
    if not places or not transitions:
        line_error(caller, 'the model holds no Place or no Transition node', error_id='LINE:input:Model')
    R = int(sn.nclasses)
    njobs = np.ravel(np.asarray(sn.njobs, dtype=float))
    for k in range(R):
        if not np.isfinite(njobs[k]):
            line_error(caller, 'class %d is open: its arrivals enter a place through a Source '
                       'routing rather than a transition, so the incidence matrix does not '
                       'describe the token game' % (k + 1), error_id='LINE:unsupported:OpenClass')
    nnodes = int(sn.nnodes)
    P = len(places)
    n = P * R
    evt, evm, pres, posts, inhs, imm, prio, wt = [], [], [], [], [], [], [], []
    for ind in transitions:
        nparam = sn.nodeparam[ind] if sn.nodeparam is not None else None
        nmodes = int(_param(nparam, 'nmodes', 0) or 0)
        enabling = _param(nparam, 'enabling', None) or []
        inhibiting = _param(nparam, 'inhibiting', None) or []
        firing = _param(nparam, 'firing', None) or []
        timing = _param(nparam, 'timingstrategies', None)
        if timing is None:
            timing = _param(nparam, 'timing', None) or []
        fprio = _param(nparam, 'firingprio', None)
        fprio = [] if fprio is None else list(np.ravel(np.asarray(fprio, dtype=float)))
        fw = _param(nparam, 'fireweight', None)
        fw = [] if fw is None else list(np.ravel(np.asarray(fw, dtype=float)))
        for m in range(nmodes):
            def mat(lst, fill):
                if m >= len(lst) or lst[m] is None or np.asarray(lst[m]).size == 0:
                    return np.full((nnodes, R), fill)
                return np.asarray(lst[m], dtype=float).reshape(nnodes, R)
            pre, post, inh = mat(enabling, 0.0), mat(firing, 0.0), mat(inhibiting, np.inf)
            cpre = np.zeros(n, dtype=np.int64)
            cpost = np.zeros(n, dtype=np.int64)
            cinh = np.full(n, np.inf)
            for pp in range(P):
                for k in range(R):
                    l = pp * R + k
                    cpre[l] = _as_integer(max(0.0, pre[places[pp], k]), 'an enabling arc', caller)
                    cpost[l] = _as_integer(max(0.0, post[places[pp], k]), 'a firing arc', caller)
                    cinh[l] = inh[places[pp], k]
            evt.append(ind)
            evm.append(m)
            pres.append(cpre)
            posts.append(cpost)
            inhs.append(cinh)
            imm.append(m < len(timing) and _timing_name(timing[m]) == 'IMMEDIATE')
            prio.append(fprio[m] if m < len(fprio) else 1.0)
            wt.append(fw[m] if m < len(fw) else 1.0)
    if not evt:
        line_error(caller, 'the net has no firing mode', error_id='LINE:input:Model')
    net = _Net()
    net.places = places
    net.R = R
    net.n = n
    net.E = len(evt)
    net.transitions = evt
    net.modes = evm
    net.Pre = np.column_stack(pres)
    net.Post = np.column_stack(posts)
    net.C = net.Post - net.Pre
    net.Inh = np.column_stack(inhs)
    net.immediate = np.array(imm, dtype=bool)
    net.prio = np.array(prio, dtype=float)
    net.weight = np.array(wt, dtype=float)
    ignored = []
    if np.any(np.isfinite(net.Inh)):
        ignored.append('inhibitor')
    if np.any(net.immediate) and np.any(~net.immediate):
        ignored.append('immediate')
    if np.unique(net.prio[net.immediate]).size > 1:
        ignored.append('priority')
    net.ignored = ignored
    return net


def _marking_integer(x, caller):
    r = float(np.floor(x + 0.5))
    if abs(x - r) > 1e-9 or r < 0:
        line_error(caller, 'an initial marking must be a non-negative integer', error_id='LINE:input:Argument')
    return int(r)


def _initmarking(sn, net: _Net, init: Optional[Sequence[float]], caller) -> np.ndarray:
    """init if given, else the declared Place state if any, else the reference
    station populations."""
    n, R, places = net.n, net.R, net.places
    if init is not None:
        iv = np.ravel(np.asarray(init, dtype=float))
        if iv.size != n:
            line_error(caller, 'init must hold one token count per place level', error_id='LINE:input:Argument')
        return np.array([_marking_integer(float(x), caller) for x in iv], dtype=np.int64)
    dec = _declared_marking(sn, places, R)
    if dec is not None:
        return np.array([_marking_integer(float(x), caller) for x in dec], dtype=np.int64)
    m0 = np.zeros(n, dtype=np.int64)
    njobs = np.ravel(np.asarray(sn.njobs, dtype=float))
    refstat = np.ravel(np.asarray(sn.refstat, dtype=int))
    node_to_station = np.ravel(np.asarray(sn.nodeToStation, dtype=int))
    for k in range(R):
        ref = int(refstat[k]) if k < refstat.size else 0
        for pp in range(len(places)):
            if node_to_station[places[pp]] == ref:
                m0[pp * R + k] += _marking_integer(float(njobs[k]), caller)
    return m0


def _farkas(A) -> List[List[int]]:
    """Minimal-support non-negative integer rows x with x' A = 0 (Farkas on
    [A | I], gcd-normalised, support-minimality filter at every step)."""
    A = np.asarray(A, dtype=np.int64)
    nr, nc = A.shape
    rows = []
    for p in range(nr):
        rows.append([int(A[p, c]) for c in range(nc)] + [1 if q == p else 0 for q in range(nr)])
    w = nc + nr
    for c in range(nc):
        nxt = [r for r in rows if r[c] == 0]
        for a in rows:
            if a[c] <= 0:
                continue
            for b in rows:
                if b[c] >= 0:
                    continue
                pa, nb = a[c], -b[c]
                d = gcd(pa, nb)
                combo = [(nb // d) * a[k] + (pa // d) * b[k] for k in range(w)]
                g = 0
                for x in combo:
                    g = gcd(g, abs(x))
                if g > 1:
                    combo = [x // g for x in combo]
                if any(combo[nc + k] != 0 for k in range(nr)):
                    nxt.append(combo)
        supp = [[x != 0 for x in r[nc:]] for r in nxt]
        keep = [True] * len(nxt)
        for r in range(len(nxt)):
            for s in range(len(nxt)):
                if s == r or not keep[r]:
                    continue
                if any(supp[s][k] and not supp[r][k] for k in range(nr)):
                    continue
                if supp[s] != supp[r] or s < r:
                    keep[r] = False
        rows = [nxt[r] for r in range(len(nxt)) if keep[r]]
    X = [r[nc:] for r in rows]
    return [x for x in X if all(v >= 0 for v in x)]


def _maxsiphon(Pre, Post, X) -> np.ndarray:
    """Largest siphon inside the level set X (fixpoint: drop every level fed by
    an event that takes nothing from X)."""
    X = np.array(X, dtype=bool).ravel()
    feeds = Post > 0
    takes = Pre > 0
    while True:
        if not np.any(X):
            return X
        free = ~np.any(takes[X, :], axis=0)
        drop = X & np.any(feeds[:, free], axis=1)
        if not np.any(drop):
            return X
        X[drop] = False


def _isminimal(Pre, Post, S) -> bool:
    for p in np.nonzero(S)[0]:
        X = S.copy()
        X[p] = False
        if np.any(_maxsiphon(Pre, Post, X)):
            return False
    return True


def _minsiphons(Pre, Post) -> np.ndarray:
    """All minimal siphons (logical rows, sorted by size then lexicographically)
    by the branch and bound of spn_siphons."""
    n = Pre.shape[0]
    found: List[np.ndarray] = []
    stack = [(np.zeros(n, dtype=bool), np.zeros(n, dtype=bool))]
    while stack:
        I, O = stack.pop()
        S = _maxsiphon(Pre, Post, ~O)
        if not np.any(S) or np.any(I & ~S):
            continue
        if any(np.any(f) and np.all(~f | I) for f in found):
            continue
        if _isminimal(Pre, Post, S):
            found.append(S)
            continue
        cand = np.nonzero(S & ~I)[0]
        if cand.size == 0:
            continue
        q = int(cand[0])
        Oq = O.copy()
        Oq[q] = True
        Iq = I.copy()
        Iq[q] = True
        stack.append((Iq, O))
        stack.append((I, Oq))
    found.sort(key=lambda s: (int(np.sum(s)), list(np.nonzero(s)[0])))
    if not found:
        return np.zeros((0, n), dtype=bool)
    return np.array(found, dtype=bool)

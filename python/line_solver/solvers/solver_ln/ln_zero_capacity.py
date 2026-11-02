"""
Reference tasks trapped at a zero-capacity element of a layered network.

Port of MATLAB matlab/src/solvers/LN/ln_zero_capacity.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from dataclasses import dataclass

import numpy as np

from ...constants import CallType, LayeredNetworkElement, SchedStrategy


@dataclass
class LnZeroCapacity:
    """Structural answer of ln_zero_capacity; every array has length nidx (0-based element index).

    dead     zero-capacity processors and tasks
    trapped  reference tasks whose users are all trapped
    onroute  elements on a blocked call path
    held     requests each element holds in the trapped state
    ignore   elements no live reference task or open arrival reaches, to drop from the layers
    live     True when some reference task or open arrival is still served
    reason   non-empty when the trapped state is ambiguous or does not exist
    """
    dead: np.ndarray
    trapped: np.ndarray
    onroute: np.ndarray
    held: np.ndarray
    ignore: np.ndarray
    live: bool = True
    reason: str = ''


def _row(x, n, fill):
    """Flatten a per-element field of the lqn struct (array or dict) to length n."""
    out = np.full(n, fill, dtype=float)
    if x is None:
        return out
    if isinstance(x, dict):
        for k, v in x.items():
            if 0 <= int(k) < n and v is not None:
                out[int(k)] = float(v)
        return out
    a = np.asarray(x, dtype=float).ravel()
    m = min(n, a.size)
    out[:m] = a[:m]
    return out


def ln_zero_capacity(lqn) -> LnZeroCapacity:
    """Reference tasks trapped at a zero-capacity element.

    A processor or a non-reference task of multiplicity 0 never serves a request. A reference task that reaches
    one through synchronous calls with positive probability ends, in steady state, with all of its users stuck on
    that call path (nested blocking): every throughput it drives is 0, the response times along the path are Inf,
    and each task, entry and activity on the path holds the requests stuck below it, the dead task holding those
    queued at it. A trapped request holds task threads only, never a processor, so the other reference tasks are
    solved as if the trapped ones were absent.
    """
    nidx = int(lqn.nidx)
    tshift, ntasks = int(lqn.tshift), int(lqn.ntasks)
    eshift, nentries = int(lqn.eshift), int(lqn.nentries)
    ashift, nacts = int(lqn.ashift), int(lqn.nacts)
    nt = tshift + ntasks
    zc = LnZeroCapacity(dead=np.zeros(nidx, dtype=bool), trapped=np.zeros(nidx, dtype=bool),
                        onroute=np.zeros(nidx, dtype=bool), held=np.zeros(nidx),
                        ignore=np.zeros(nidx, dtype=bool))

    mult = _row(lqn.mult, nidx, 0.0)
    isref = _row(lqn.isref, nidx, 0.0) != 0
    sched = _row(lqn.sched, nidx, np.nan)
    repl = _row(getattr(lqn, 'repl', None), nidx, 1.0)
    parent = _row(lqn.parent, nidx, -1.0).astype(int)
    etype = _row(lqn.type, nidx, -1.0).astype(int)
    names = [str(s) for s in np.asarray(lqn.names, dtype=object).ravel()]
    inf_sched = int(SchedStrategy.INF)
    for idx in range(nt):
        zc.dead[idx] = mult[idx] == 0 and sched[idx] != inf_sched and not isref[idx]
    if not np.any(zc.dead):
        return zc

    graph = np.asarray(lqn.graph)[:nidx, :nidx] > 0
    ncalls = int(lqn.ncalls)
    callpair = np.asarray(lqn.callpair, dtype=float).reshape(-1, np.asarray(lqn.callpair).shape[-1]) \
        if ncalls > 0 else np.zeros((0, 3))
    calltype = np.asarray(lqn.calltype).ravel() if ncalls > 0 else np.zeros(0)
    callsrc = [int(callpair[c, 0]) for c in range(ncalls)]
    calltgt = [int(callpair[c, 1]) for c in range(ncalls)]
    callproc = getattr(lqn, 'callproc', None)

    def call_mean(c):
        proc = None
        if isinstance(callproc, dict):
            proc = callproc.get(c)
        elif isinstance(callproc, (list, tuple)) and c < len(callproc):
            proc = callproc[c]
        if proc is not None and hasattr(proc, 'getMean'):
            return float(proc.getMean())
        return float(callpair[c, 2]) if callpair.shape[1] > 2 else 1.0

    def calls_of(a):
        callsof = getattr(lqn, 'callsof', None)
        if isinstance(callsof, dict):
            return list(callsof.get(a, []))
        return [c for c in range(ncalls) if callsrc[c] == a]

    def entries_of(t):
        return [int(e) for e in lqn.entriesof.get(t, [])] if isinstance(lqn.entriesof, dict) else []

    def task_cap(tt):
        """Threads of a task, Inf at an infinite server."""
        if tshift <= tt < nt and sched[tt] != inf_sched:
            return mult[tt]
        return np.inf

    def acts_after(i):
        """Activities that directly follow entry or activity I in its own task."""
        s = np.flatnonzero(graph[i, :])
        return [int(j) for j in s if etype[j] == LayeredNetworkElement.ACTIVITY and parent[j] == parent[i]]

    def act_closure(starts, blocked):
        """Activities reached from STARTS without passing through BLOCKED."""
        seen = []
        stack = [a for a in starts if a not in blocked]
        while stack:
            a = stack.pop()
            if a in seen:
                continue
            seen.append(a)
            stack.extend(b for b in acts_after(a) if b not in seen and b not in blocked)
        return seen

    def reach_from(starts):
        """Elements a request from the tasks or entries in STARTS can visit."""
        seen = np.zeros(nidx, dtype=bool)
        stack = list(starts)
        while stack:
            i = stack.pop()
            if seen[i]:
                continue
            seen[i] = True
            if etype[i] == LayeredNetworkElement.TASK:
                nxt = [parent[i]]
                if isref[i]:
                    nxt += entries_of(i)
            elif etype[i] in (LayeredNetworkElement.ENTRY, LayeredNetworkElement.ACTIVITY):
                nxt = [parent[i]] + [int(j) for j in np.flatnonzero(graph[i, :])]
            else:
                nxt = []
            stack.extend(j for j in nxt if j >= 0 and not seen[j])
        return seen

    # Entries from which a zero-capacity element is reached through synchronous calls. block_act[e] is the
    # activity a request to e is stuck at, nxt_entry[e] the entry it waits on there, -1 when the activity waits
    # for its dead processor; neither is read when e's task is dead.
    state = np.zeros(nidx, dtype=int)  # 0 unvisited, 1 on the stack, 2 done
    reach = np.zeros(nidx, dtype=bool)
    block_act = np.full(nidx, -1, dtype=int)
    nxt_entry = np.full(nidx, -2, dtype=int)

    def entry_route(e):
        """True when a request to entry E is trapped at a zero-capacity element."""
        if state[e] == 2:
            return bool(reach[e])
        if state[e] == 1 or zc.reason:
            return False  # a call cycle cannot reach anything new
        state[e] = 1
        r = False
        tk = parent[e]
        if zc.dead[tk]:
            r = True
        else:
            starts = acts_after(e)
            acts = act_closure(starts, [])
            if zc.dead[parent[tk]]:
                # the first activity never gets the processor
                if len(starts) != 1:
                    zc.reason = ('Entry %s starts %d activities on zero-capacity processor %s: how its requests '
                                 'divide between them depends on the initial state.'
                                 % (names[e], len(starts), names[parent[tk]]))
                else:
                    r = True
                    block_act[e] = starts[0]
                    nxt_entry[e] = -1
            else:
                cand, cand_call = [], []
                for a in acts:
                    dc = [c for c in calls_of(a)
                          if int(calltype[c]) == CallType.SYNC and call_mean(c) > 0 and entry_route(calltgt[c])]
                    if dc:
                        cand.append(a)
                        cand_call.append(dc)
                # an activity behind another blocked one on every path is never reached
                keep = [k for k in range(len(cand))
                        if cand[k] in act_closure(starts, cand[:k] + cand[k + 1:])]
                cand = [cand[k] for k in keep]
                cand_call = [cand_call[k] for k in keep]
                if len(cand) > 1 or (len(cand) == 1 and len(cand_call[0]) > 1):
                    zc.reason = ('Entry %s reaches a zero-capacity element along more than one call path: how its '
                                 'requests divide between them depends on the initial state.' % names[e])
                elif len(cand) == 1:
                    r = True
                    block_act[e] = cand[0]
                    nxt_entry[e] = calltgt[cand_call[0][0]]
        reach[e] = r
        state[e] = 2
        return r

    for e in range(eshift, eshift + nentries):
        entry_route(e)
        if zc.reason:
            return zc

    # Requests that no trapped state can absorb
    for c in range(ncalls):
        if int(calltype[c]) == CallType.FWD and reach[calltgt[c]]:
            zc.reason = ('Entry %s forwards requests to %s, which reaches a zero-capacity element: forwarding into '
                         'a blocked call path is not supported.' % (names[callsrc[c]], names[calltgt[c]]))
            return zc
    arv = np.zeros(nidx, dtype=bool)
    arrival = getattr(lqn, 'arrival', None)
    for e in range(eshift, eshift + nentries):
        if isinstance(arrival, dict):
            arv[e] = arrival.get(e) is not None
        elif isinstance(arrival, (list, tuple)) and e < len(arrival):
            arv[e] = arrival[e] is not None
        if arv[e] and reach[e]:
            zc.reason = ('Entry %s has an open arrival stream and reaches a zero-capacity element, where its '
                         'requests accumulate without bound: the model has no steady state.' % names[e])
            return zc

    # Trapped reference tasks and the requests held along their call paths
    refs = [t for t in range(tshift, nt) if isref[t]]
    incoming = np.zeros(nidx)
    nroutes = np.zeros(nidx, dtype=int)

    def mark(idxs, h):
        for i in idxs:
            zc.onroute[i] = True
            zc.held[i] += h

    for t in refs:
        ents = [e for e in entries_of(t) if reach[e]]
        if not ents:
            continue
        if len(ents) > 1:
            zc.reason = ('Reference task %s reaches a zero-capacity element from %d of its entries: how its users '
                         'divide between the blocked paths depends on the initial state.' % (names[t], len(ents)))
            return zc
        zc.trapped[t] = True
        h = mult[t]
        mark([t], h)
        e = ents[0]
        first = True
        while True:
            tt = parent[e]
            if zc.dead[tt]:
                mark([e, tt], h)  # requests queued at a task with no threads
                break
            if not first:
                incoming[tt] += h
                nroutes[tt] += 1
                h = min(h, task_cap(tt))
                mark([tt], h)
            first = False
            mark([e, block_act[e]], h)
            if nxt_entry[e] < 0:
                zc.onroute[parent[tt]] = True  # its dead processor
                break
            e = nxt_entry[e]
    for tt in range(nidx):
        if nroutes[tt] > 1 and incoming[tt] > task_cap(tt):
            zc.reason = ('Task %s has %g threads and is on the blocked call paths of several reference tasks that '
                         'send it %g requests: which of them hold its threads depends on the initial state.'
                         % (names[tt], mult[tt], incoming[tt]))
            return zc
    for idx in np.flatnonzero(zc.onroute[:nt]):
        if repl[idx] > 1:
            zc.reason = ('%s is replicated and on a call path blocked at a zero-capacity element, which is not '
                         'supported.' % names[idx])
            return zc

    # What the reference tasks that are not trapped, and the open arrivals, still reach
    live_refs = [t for t in refs if not zc.trapped[t]]
    live = reach_from(live_refs + [int(e) for e in np.flatnonzero(arv)])
    for c in range(ncalls):
        tgt = calltgt[c]
        if int(calltype[c]) == CallType.ASYNC and live[callsrc[c]] and (reach[tgt] or zc.dead[parent[tgt]]):
            zc.reason = ('Activity %s calls %s asynchronously, which reaches a zero-capacity element where its '
                         'requests accumulate without bound: the model has no steady state.'
                         % (names[callsrc[c]], names[tgt]))
            return zc
    for idx in np.flatnonzero(live & zc.dead):
        zc.reason = ('%s has zero capacity and is reached by a reference task that is not trapped there, through a '
                     'call that cannot block it.' % names[idx])
        return zc
    for tt in range(tshift, nt):
        if live[tt] and zc.held[tt] > 0 and np.isfinite(task_cap(tt)) and not isref[tt]:
            zc.reason = ('Task %s is reached by a reference task that is not trapped, while %g of its %g threads are '
                         'held forever by requests blocked at a zero-capacity element.'
                         % (names[tt], zc.held[tt], mult[tt]))
            return zc
    zc.live = bool(np.any(live))

    # Drop from the layers the processors and tasks only the trapped part reaches
    drop = (reach_from([int(t) for t in np.flatnonzero(zc.trapped)]) | zc.dead) & ~live
    drop[nt:] = False
    for idx in range(eshift, ashift + nacts):
        drop[idx] = drop[parent[idx]]
    zc.ignore = drop
    return zc

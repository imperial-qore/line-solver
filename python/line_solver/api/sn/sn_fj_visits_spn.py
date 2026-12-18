"""
Fork-join visits from an auxiliary Petri net solved by SolverCTMC.

One net per chain component, carrying ONE parent token, so the net follows a
single job through the fork-join structure and its place throughputs, read
against the reference station, ARE the visits per parent cycle:

  * a Place per (node, class); a routing probability is a mode rate
  * a Fork is a Transition with one mode per fan-out REALISATION (which
    branches fire, how many tasks each link carries); the mode also drops a
    ticket naming the realisation
  * siblings reaching the Join, in whatever class, wait in ONE place; the Join
    consumes the ticket together with every sibling that realisation emitted and
    releases the parent in the class it had at the Fork
  * a quorum join is modelled as waiting for all siblings: the stragglers still
    visit their stations, and a visit count does not depend on when the join
    fires. A realisation emitting fewer siblings than the quorum has no Join
    mode, so the net deadlocks and the chain is reported as such
  * a fork that no join closes: every sibling but one is absorbed at the Sink
  * siblings move ONE AT A TIME under a control place, which keeps the state
    space to a walker plus counters instead of every interleaving
  * a class with a spawn (sn.classspawn) emits, on each departure, a token of
    the spawned class at the same node. The spawned token walks first; the
    trigger's continuation waits in a deferred place until every surplus token
    has died, at the Sink or at a node it cannot leave (the phase-2 end of
    LQN2QN), so the net stays finite while the spawned token stands in for its
    trigger at a Join. A reply signal needs nothing: it is routed in the
    chain of the call it answers

Unlike the mean-flow rule (every visited station carries 1) this is exact under
routing choices, loops and bypasses inside a branch, partial forks, random and
per-link task counts, nesting and class switching.

The construction is specific to LINE. The MATLAB twin is
matlab/src/api/sn/sn_fj_visits_spn.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""
import io
import contextlib
import itertools
import signal
import threading
import warnings

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError, LineNumericalError

SINK, FORK, JOIN = 1, 4, 5
def _param(sn, nd):
    if sn.nodeparam is None: return {}
    p = sn.nodeparam.get(nd) if hasattr(sn.nodeparam, 'get') else sn.nodeparam[nd]
    return p if isinstance(p, dict) else (getattr(p, '__dict__', None) or {})

def _link_dist(sn, f, r, j):
    """[(ntasks, prob)] for the link Fork f -> node j in class r."""
    p = _param(sn, f)
    fl, fp, fd = p.get('fanOutLink'), p.get('fanOutProb'), p.get('fanOutDist')
    d = fd[j][r] if fd is not None else None
    if d is not None:
        base = [(int(round(v)), float(q)) for v, q in zip(d._values, d._probs) if q > 0]
    else:
        n = 1 if fl is None else int(round(float(np.asarray(fl)[j, r])))
        if fl is None and p.get('fanOut') is not None: n = int(round(float(p['fanOut'])))
        base = [(n, 1.0)]
    pr = 1.0 if fp is None else float(np.asarray(fp)[j, r])
    out = {}
    for n, q in base: out[n] = out.get(n, 0.0) + q * pr
    if pr < 1.0: out[0] = out.get(0, 0.0) + (1.0 - pr)
    return sorted(out.items())

class _Timeout(Exception): pass
def _alarm(*a): raise _Timeout()

def _component(sn, rt, nt, fj, K, start, spawn, isst):
    """States a parent token starting at `start`, and the tokens it spawns, can occupy."""
    seen = set(); todo = [start]
    while todo:
        x = todo.pop()
        if x in seen: continue
        seen.add(x); i, r = x
        for y in np.nonzero(rt[i * K + r] > 0)[0]: todo.append((int(y) // K, int(y) % K))
        if spawn[r] >= 0 and isst[i]: todo.append((i, int(spawn[r])))
        if nt[i] == FORK:   # the parent reappears at the paired Join in ITS class
            for jn in np.nonzero(fj[i] > 0)[0]: todo.append((int(jn), r))
    return seen

def _token_game(trans, names, startname, kill, maxstates):
    """Stationary place throughputs of the net, from its MARKING graph.

    The same net SolverCTMC is given, solved on markings alone: SolverCTMC
    carries the enabling state of every transition beside the marking, which
    multiplies the state count many times over for the same answer."""
    idx = {n: k for k, n in enumerate(names)}
    modes = []
    for _, ms in trans:
        for rate, ins, outs, inh in ms:
            if rate <= 0: continue
            modes.append((rate, [(idx[a], n) for a, n in ins], [(idx[b], n) for b, n in outs], inh and kill))
    kidx = idx.get('Kill', -1)
    m0 = [0] * len(names); m0[idx[startname]] = 1; m0 = tuple(m0)
    states = {m0: 0}; order = [m0]; edges = []; h = 0
    while h < len(order):
        mk = order[h]
        for rate, ins, outs, inh in modes:
            if inh and mk[kidx] >= 1: continue
            if any(mk[a] < n for a, n in ins): continue
            nx = list(mk)
            for a, n in ins: nx[a] -= n
            for b, n in outs: nx[b] += n
            nx = tuple(nx)
            if nx not in states:
                if len(order) >= maxstates: return {}, 'more than %d markings (unbounded net?)' % maxstates
                states[nx] = len(order); order.append(nx)
            edges.append((h, states[nx], rate, ins))
        h += 1
    n = len(order)
    Q = np.zeros((n, n))
    for a, b, rate, _ in edges:
        Q[a, b] += rate; Q[a, a] -= rate
    from ..mc import ctmc_solve
    pi = np.asarray(ctmc_solve(Q), dtype=float).ravel()
    tp = {}
    for a, b, rate, ins in edges:
        for pidx, cnt in ins:
            tp[names[pidx]] = tp.get(names[pidx], 0.0) + pi[a] * rate * cnt
    return tp, 'ok'

def _solve(sn, rt, nt, fj, K, start, seen, refstates, spawn, isst, timeout, method='marking', maxstates=10000):
    I = sn.nnodes
    nv = np.zeros((I, K)); dep = np.zeros((I, K))
    from ... import Network, Place, Transition, ClosedClass, Exp, CTMC
    m = Network('fj_spn_aux'); pl = {}
    def place(name):
        if name not in pl: pl[name] = Place(m, name)
        return pl[name]
    inname = lambda i, r: ('A%d_%d' if nt[i] == JOIN else 'N%d_%d') % (i, r)
    outname = lambda i, r: ('O%d_%d' if nt[i] == JOIN else 'N%d_%d') % (i, r)
    for (i, r) in sorted(seen): place(inname(i, r)); place(outname(i, r))
    trans = []; tickets = {}; kill = False; pend = set(); defer = set()
    for (i, r) in sorted(seen):
        dests = [(int(y) // K, int(y) % K, float(rt[i * K + r, y])) for y in np.nonzero(rt[i * K + r] > 0)[0]]
        if nt[i] == JOIN:   # arrival in class r joins the common waiting place
            place('W%d' % i); place('Ctl'); trans.append(('TA%d_%d' % (i, r), [(1.0, [(inname(i, r), 1)], [('W%d' % i, 1), ('Ctl', 1)], False)]))
        if nt[i] != FORK:
            if dests and spawn[r] >= 0 and isst[i]:
                # the spawned token walks; the continuation is deferred until
                # the surplus token it adds (Kill) has died
                sp = inname(i, int(spawn[r])); place('Kill'); kill = True; modes = []
                for j, s, p in dests:
                    dn = 'D' + inname(j, s); place(dn); defer.add((dn, inname(j, s)))
                    modes.append((p, [(outname(i, r), 1)], [(sp, 1), (dn, 1), ('Kill', 1)], False))
                trans.append(('T' + outname(i, r), modes))
            elif dests:
                trans.append(('T' + outname(i, r), [(p, [(outname(i, r), 1)], [(inname(j, s), 1)], nt[i] == SINK) for j, s, p in dests]))
            continue
        jn = [int(x) for x in np.nonzero(fj[i] > 0)[0]]
        if len(jn) > 1: return nv, dep, 'fork with several joins'
        dists = [_link_dist(sn, i, r, j) for j, s, p in dests]; modes = []
        for k, combo in enumerate(itertools.product(*dists)):
            prob = float(np.prod([q for n, q in combo])); ntot = sum(n for n, q in combo)
            # CONTROL: siblings wait in a pending place and move ONE AT A TIME
            # (Ctl + tokens in motion = 1), so the state is a walker plus counts
            # instead of every interleaving of the siblings. Visit counts do not
            # depend on the order.
            outs = []
            for (j, s, p), (n, q) in zip(dests, combo):
                if n <= 0: continue
                pn = 'P' + inname(j, s); place(pn); outs.append((pn, n)); pend.add((pn, inname(j, s)))
            place('Ctl'); outs.append(('Ctl', 1))
            if jn:
                tk = 'K%d_%d_%d' % (i, r, k); place(tk); tickets.setdefault(jn[0], []).append((tk, ntot, r)); outs.append((tk, 1))
            elif ntot > 1:
                place('Kill'); kill = True; outs.append(('Kill', ntot - 1))
            modes.append((prob, [(outname(i, r), 1)], outs, False))
        trans.append(('T' + outname(i, r), modes))
    for jnode, tks in tickets.items():
        p = _param(sn, jnode); modes = []; place('W%d' % jnode)
        for tk, ntot, r in tks:
            req = p.get('joinRequired'); req = -1 if req is None else int(np.asarray(req).ravel()[r])
            if ntot < max(req, 1): continue   # the join can never fire on this realisation
            modes.append((1.0, [(tk, 1), ('Ctl', 1), ('W%d' % jnode, ntot)], [(place('O%d_%d' % (jnode, r)).get_name(), 1)], False))
        trans.append(('TJ%d' % jnode, modes))
    if kill:
        # a surplus token dies at the Sink or at a node it cannot leave
        ends = [(i, r) for (i, r) in sorted(seen) if nt[i] == SINK
                or (nt[i] not in (FORK, JOIN) and rt[i * K + r].sum() <= 0)]
        if not ends: return nv, dep, 'surplus tokens with no Sink or end node to die at'
        place('Ctl')
        trans.append(('TKill', [(1.0, [(outname(i, r), 1), ('Kill', 1)], [('Ctl', 1)], False) for (i, r) in ends]))
    for pn, tgt in sorted(pend):
        trans.append(('TP' + pn, [(1.0, [(pn, 1), ('Ctl', 1)], [(tgt, 1)], False)]))
    for dn, tgt in sorted(defer):
        trans.append(('T' + dn, [(1.0, [(dn, 1), ('Ctl', 1)], [(tgt, 1)], True)]))
    if method != 'ctmc':
        tp, status = _token_game(trans, sorted(pl), outname(*start), kill, maxstates)
        if status != 'ok': return nv, dep, status
        ref = sum(tp.get(outname(i, r), 0.0) for (i, r) in refstates if (i, r) in seen)
        if not np.isfinite(ref) or ref < 1e-12: return nv, dep, 'deadlock'
        for (i, r) in seen:
            nv[i, r] = tp.get(inname(i, r), 0.0) / ref
            dep[i, r] = tp.get(outname(i, r), 0.0) / ref
        return nv, dep, 'ok'
    cls = ClosedClass(m, 'Tok', 1, pl[outname(*start)], 0)
    R = m.init_routing_matrix(); done = set()
    for tname, modes in trans:
        if not modes: continue
        T = Transition(m, tname)
        for k, (rate, ins, outs, inh) in enumerate(modes):
            md = T.add_mode('m%d' % k); T.set_distribution(md, Exp(rate))
            for a, n in ins:
                T.set_enabling_conditions(md, cls, pl[a], n)
                if (a, tname) not in done: R.set(cls, cls, pl[a], T, 1.0); done.add((a, tname))
            if inh and kill:
                T.set_inhibiting_conditions(md, cls, pl['Kill'], 1)
                if ('Kill', tname) not in done: R.set(cls, cls, pl['Kill'], T, 1.0); done.add(('Kill', tname))
            for b, n in outs:
                T.set_firing_outcome(md, cls, pl[b], n)
                if (tname, b) not in done: R.set(cls, cls, T, pl[b], 1.0); done.add((tname, b))
    m.link(R)
    for name, P in pl.items(): P.set_state([1 if name == outname(*start) else 0])
    timed = timeout and threading.current_thread() is threading.main_thread()
    if timed: old = signal.signal(signal.SIGALRM, _alarm); signal.alarm(int(timeout))
    try:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            t = CTMC(m).avg_table()
        tp = {str(row['Station']): float(row['Tput']) for _, row in t.iterrows()}
    except _Timeout:
        return nv, dep, 'timeout (unbounded net?)'
    except (LineUnsupportedError, LineNumericalError) as e:
        if e.identifier == 'LINE:numerical:Timeout':
            raise
        return nv, dep, '%s: %s' % (type(e).__name__, str(e)[:120])
    finally:
        if timed: signal.alarm(0); signal.signal(signal.SIGALRM, old)
    ref = sum(tp.get(outname(i, r), 0.0) for (i, r) in refstates if (i, r) in seen)
    if not np.isfinite(ref) or ref < 1e-12: return nv, dep, 'deadlock'
    for (i, r) in seen:
        nv[i, r] = tp.get(inname(i, r), 0.0) / ref
        dep[i, r] = tp.get(outname(i, r), 0.0) / ref
    return nv, dep, 'ok'

def sn_fj_visits_spn_chains(sn, timeout=60, method='marking'):
    """Per chain: dict(nv, dep, status, ncomp). nv counts ARRIVALS at a node
    (a Join carries its task inflow), dep counts DEPARTURES (a Join releases one
    parent); both are (nnodes x nclasses) per parent cycle of the chain."""
    I, K = sn.nnodes, sn.nclasses
    rt = np.asarray(sn.rtnodes.todense() if hasattr(sn.rtnodes, 'todense') else sn.rtnodes)
    nt = [int(x) for x in sn.nodetype]; fj = np.asarray(sn.fj)
    chains = np.asarray(sn.chains); njobs = np.asarray(sn.njobs, dtype=float).ravel(); out = []
    cs = getattr(sn, 'classspawn', None)
    spawn = [-1] * K if cs is None or np.size(cs) == 0 else [int(x) for x in np.asarray(cs).ravel()]
    # a spawn fires on a SERVICE completion, so only at a station
    isst = [int(x) >= 0 for x in np.asarray(sn.nodeToStation).ravel()]
    from .refstat_chain import sn_get_refstat_chain
    refstatchain = np.asarray(sn_get_refstat_chain(sn, sn.inchain)).ravel()
    for c in range(chains.shape[0]):
        inchain = [r for r in range(K) if chains[c, r] > 0]
        s2n = np.asarray(sn.stationToNode).ravel(); refstat = np.asarray(sn.refstat).ravel()
        # the parent of class r starts at ITS reference station; the chain is
        # normalised on its anchor, see sn_get_refstat_chain
        starts = [(int(s2n[int(refstat[r])]), r) for r in inchain]
        anchor = int(s2n[int(refstatchain[c])])
        refstates = [(anchor, r) for r in inchain]
        res = dict(nv=np.zeros((I, K)), dep=np.zeros((I, K)), status='ok', ncomp=0)
        out.append(res)
        # one net per closed set of parent states: under parent-class release a
        # chain can split into classes that never exchange a parent
        covered = set(); comps = []
        for x in starts:
            if x in covered or rt[x[0] * K + x[1]].sum() <= 0: continue
            seen = _component(sn, rt, nt, fj, K, x, spawn, isst)
            w = sum(njobs[r] for (i, r) in starts if (i, r) in seen and (i, r) not in covered and np.isfinite(njobs[r]))
            covered |= seen; comps.append((x, seen, w))
        if not comps: res['status'] = 'empty'; continue
        if all(np.isfinite(njobs[r]) for r in inchain) and sum(njobs[r] for r in inchain) <= 0:
            # a closed chain with no job of its own (one fed only by
            # classspawn) has no parent to follow; its spawner's net walks it
            res['status'] = 'empty'; continue
        wtot = sum(w for _, _, w in comps)
        for x, seen, w in comps:
            if wtot > 0 and w <= 0: continue   # no job starts here: its share is zero
            nv, dep, status = _solve(sn, rt, nt, fj, K, x, seen, refstates, spawn, isst, timeout, method)
            if status != 'ok': res['status'] = status; break
            share = (w / wtot) if wtot > 0 else 1.0 / len(comps)
            res['nv'] += share * nv; res['dep'] += share * dep
        res['ncomp'] = len(comps)
    return out


def _chain_has_fork(sn, res):
    return any(int(sn.nodetype[i]) == FORK and res['nv'][i].sum() > 0 for i in range(sn.nnodes))


def sn_fj_visits_spn(sn, timeout=60, method='marking'):
    """Node visits per chain, a list of (nnodes x nclasses) arrays of ARRIVALS
    per parent cycle. Raises if the net of some chain cannot be solved."""
    out = sn_fj_visits_spn_chains(sn, timeout, method)
    for c, res in enumerate(out):
        if res['status'] not in ('ok', 'empty'):
            raise RuntimeError('sn_fj_visits_spn: chain %d: %s' % (c, res['status']))
    return [res['nv'] for res in out]


def sn_fj_visits_spn_apply(sn, timeout=60, method='marking'):
    """Overwrite sn.visits of every chain that crosses a Fork with the visits of
    the auxiliary net. A chain whose net cannot be solved keeps the visits it
    had and a warning names the reason. Returns the per-chain status list."""
    if not any(int(t) == FORK for t in sn.nodetype):
        return []
    out = sn_fj_visits_spn_chains(sn, timeout, method)
    sf2n = np.asarray(sn.statefulToNode).ravel().astype(int)
    for c, res in enumerate(out):
        if res['status'] == 'empty':
            continue
        if res['status'] != 'ok':
            warnings.warn('sn_fj_visits_spn: chain %d keeps the mean-flow visits (%s)' % (c, res['status']))
            continue
        if not _chain_has_fork(sn, res) or c not in sn.visits:
            continue
        V = np.array(sn.visits[c], dtype=float, copy=True)
        cols = np.nonzero(np.asarray(sn.chains)[c] > 0)[0]
        for isf in range(V.shape[0]):
            V[isf, cols] = res['dep'][sf2n[isf], cols]
        sn.visits[c] = V
    return [res['status'] for res in out]

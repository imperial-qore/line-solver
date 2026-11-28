"""Lowering of embedded LINE networks to the agents SolverMAM's LAL methods read.

SolverMAM's composition methods (finite and infinite QBDs, Jackson, parallel
QBDs, the source decomposition and marked thinning) recognize a level agent
whose states count the jobs of a queue, and source agents whose states are the
phases of a MAP or MMAP. An embedded ``Network`` is lowered to exactly those
agents when its structure allows it, so that the matrix-analytic methods solve
the network itself rather than its truncated enumeration:

* every station is a ``Queue`` visited by ONE open class, with exponential
  service on ``c`` servers, or phase-type service on one server (a separate
  service clock whose completions are the departures), FCFS, LCFS, SIRO or PS
  scheduling, and an infinite or finite capacity;
* a finite capacity under LINE's ``DROP`` rule loses the arriving job, which is
  a self-event of the full queue; under a blocking rule the arrival is blocked;
* routing is ``sn.rtnodes`` between Queue nodes and to a Sink, with no class
  switching; a ``Source`` contributes its Exp, MAP or marked-MAP arrival
  process, each class going to a single queue;
* hand agents may inject arrivals of a queue's class (a hand MAP or MMAP
  source declared action by action); a hand observer of a node event is not
  lowered.

Lowered actions are presented under LINE's event keys (``Q.DEP[Jobs]``, the
service clock's phase moves as ``Q.PHASE[Jobs]``, a Source's emissions as
``Src.DEP[cls]``), so SolverMAM's action tables read as those of SolverCTMC; the
lowered transitions themselves keep route-specific names (``action_label_map``). A
network outside this structure is refused by name, and SolverCTMC remains the
method for it.
"""
from __future__ import annotations

import numpy as np

from ..api.io.errors import LineUnsupportedError
from ..constants import EventType


def _refuse(message):
    raise LineUnsupportedError(f'SolverMAM cannot lower the embedded network: {message}',
                               error_id='LINE:unsupported:Model')


def _sched_name(sn, ist):
    s = sn.sched[ist] if not isinstance(sn.sched, dict) else sn.sched.get(ist)
    return getattr(s, 'name', str(s))


def lower(composition):
    """Return a Composition of plain agents equivalent to ``composition``, or itself.

    The result carries ``_lal_lowered = True`` and ``_lal_source`` (the
    composition it was lowered from) when anything was lowered.
    """
    from .builder import Composition
    if not composition._embedded:
        return composition
    if composition._ext_syncs:
        _refuse('a hand agent observes or gates a node event; only injected arrivals are lowered.')
    if len(composition._embedded) != 1:
        _refuse('it embeds more than one LINE model.')
    part = next(iter(composition._embedded.values()))
    from .embed import EmbeddedNetwork
    if not isinstance(part, EmbeddedNetwork):
        _refuse(f'a {type(part).__name__} has no queue structure for the matrix-analytic methods.')
    agents, syncs, relabel = _lower_network(part, composition)
    lowered = Composition(*composition._agents, *agents)
    lowered._syncs = [s for s in composition._syncs if not _is_injection(s, part)] + syncs
    lowered._min_syncs = list(composition._min_syncs)
    lowered._hidden = set(composition._hidden)
    lowered._rewards = dict(composition._rewards)
    lowered._lal_lowered = True
    lowered._lal_labels = relabel
    lowered._lal_source = composition
    if hasattr(composition, 'source_truncated'):
        lowered.source_truncated = composition.source_truncated
    return lowered


def _is_injection(sync, part):
    from .core import passive_endpoints
    return any(ep[0] == part.name for ep in passive_endpoints(sync[1]))


def _lower_network(part, composition):
    from ._records import _Records
    from ..lang.nodes import Queue, Sink, Source
    from ..distributions.continuous import Disabled, Exp
    from ..distributions.markovian import MAP, MarkedMAP, MarkedMMPP, PH
    # Marked laws (MarkedMAP and its MPH and BMAP subclasses, MarkedMMPP) carry
    # no getD1 or getInitProb of their own: the inherited Markovian stubs raise
    # NotImplementedError, so they must be classified before any hasattr test.
    marked_laws = (MarkedMAP, MarkedMMPP)
    from .core import Transition, passive_endpoints
    network = part.network
    sn = network.get_struct()
    K = int(sn.nclasses)
    names = list(sn.nodenames)
    cnames = list(sn.classnames)
    nodes = network.get_nodes()
    if np.any(np.isfinite(np.asarray(sn.njobs, dtype=float).ravel())):
        _refuse('it has a closed class.')
    rt = np.asarray(sn.rtnodes, dtype=float)
    queues, sources = {}, {}
    for ind, node in enumerate(nodes):
        if isinstance(node, Queue):
            queues[ind] = node
        elif isinstance(node, Source):
            sources[ind] = node
        elif not isinstance(node, Sink):
            _refuse(f'node {names[ind]} is a {type(node).__name__}; only Source, Queue and Sink are lowered.')
    if not queues:
        _refuse('it has no Queue node.')
    # the class of each queue, from the routing that reaches it
    visits = {q: set() for q in queues}
    for i in range(len(nodes)):
        for r in range(K):
            for j in queues:
                for s in range(K):
                    if rt[i * K + r, j * K + s] > 0:
                        if r != s:
                            _refuse('it switches class.')
                        visits[j].add(s)
    injected = {}
    for active, passive in composition._syncs:
        for ep in passive_endpoints(passive):
            if ep[0] == part.name:
                key = ep[1]
                if key.event != EventType.ARV:
                    _refuse(f'{key.label()} is injected, but only arrivals are.')
                if key.node not in names:
                    _refuse(f'{key.label()} is injected, but {part.name} has no node {key.node}.')
                q = names.index(key.node)
                if q not in queues:
                    _refuse(f'{key.node} is injected, but only queues are lowered.')
                if key.index is None:
                    _refuse(f'{key.label()} is injected without a class; name the class of the arrival.')
                if key.index not in cnames:
                    _refuse(f'{key.label()} is injected, but {part.name} has no class {key.index}.')
                visits.setdefault(q, set()).add(cnames.index(key.index))
                injected.setdefault(q, []).append((active, ep))
    for q, cls in visits.items():
        if len(cls) != 1:
            _refuse(f'queue {names[q]} is visited by {len(cls)} classes; each queue must serve one class.')
    qclass = {q: next(iter(cls)) for q, cls in visits.items()}

    agents, syncs, arrivals, routes_of, relabel = [], [], {q: [] for q in queues}, {}, {}
    for q in queues:
        r = qclass[q]
        out = {}
        for j in range(len(nodes)):
            p = rt[q * K + r, j * K + r]
            if p <= 0:
                continue
            if j in queues:
                out[f'to_{names[j]}'] = (p, j)
                arrivals[j].append(f'from_{names[q]}')
            elif isinstance(nodes[j], Sink):
                out['out'] = (out.get('out', (0.0, None))[0] + p, None)
            else:
                _refuse(f'queue {names[q]} routes to {names[j]}.')
        if not out:
            out['out'] = (1.0, None)
        routes_of[q] = out
    for q, pairs in injected.items():
        for k, _ in enumerate(pairs):
            arrivals[q].append(f'in{k}')
    def emits(node, r):
        """True when the Source releases class r (a live arrival law or a mark)."""
        cls = network.get_classes()[r]
        if getattr(node, '_marked_process', None) is not None:
            return cls in list(node._marked_classes)
        dist = getattr(node, '_arrival_process', {}).get(cls)
        return dist is not None and not isinstance(dist, Disabled)

    for s, node in sources.items():
        for r in range(K):
            dests = [j for j in queues if rt[s * K + r, j * K + r] > 0]
            if not dests or not emits(node, r):
                continue
            if len(dests) != 1 or abs(rt[s * K + r, dests[0] * K + r] - 1.0) > 1e-12:
                _refuse(f'source {names[s]} splits class {cnames[r]} over several queues.')
            arrivals[dests[0]].append(f'src_{names[s]}_{cnames[r]}')

    for q, node in queues.items():
        r, ist = qclass[q], int(sn.nodeToStation[q])
        qname, cname = names[q], cnames[r]
        sched = _sched_name(sn, ist)
        if sched not in ('FCFS', 'LCFS', 'SIRO', 'PS'):
            _refuse(f'queue {qname} uses {sched} scheduling.')
        servers = float(np.asarray(sn.nservers, dtype=float).ravel()[ist])
        if not np.isfinite(servers):
            _refuse(f'queue {qname} has infinitely many servers.')
        servers = int(servers)
        cap = float(np.asarray(sn.cap, dtype=float).ravel()[ist])
        capacity = None if not np.isfinite(cap) else int(cap)
        dist = node._service_process.get(network.get_classes()[r])
        isf_q = int(sn.nodeToStateful[q])
        if sn.state is None:
            state = None
        elif hasattr(sn.state, 'get'):
            state = sn.state.get(isf_q)
        else:
            state = sn.state[isf_q] if isf_q < len(sn.state) else None
        initial = 0
        if state is not None:
            from ..api.state.marginal import toMarginal
            initial = int(round(float(np.atleast_1d(toMarginal(sn, q, np.atleast_2d(state))[0])[0])))
        route_probs = {a: p for a, (p, _) in routes_of[q].items()}
        dep = f'{qname}.DEP[{cname}]'
        if isinstance(dist, Exp):
            agent = _Records.queue(qname, capacity=capacity, service_rate=dist.getRate(), servers=servers,
                                   arrivals=arrivals[q], departures=route_probs, initial=initial)
        elif not isinstance(dist, marked_laws) and (isinstance(dist, PH) or hasattr(dist, 'getInitProb')):
            if servers != 1:
                _refuse(f'queue {qname} has phase-type service on {servers} servers.')
            alpha = np.asarray(dist.getInitProb(), dtype=float).ravel()
            T = np.asarray(dist.getD0(), dtype=float)
            clock = _Records.ph_service(f'{qname}_service', alpha, T, completion=route_probs)
            inputs = [f'svc_{a}' for a in route_probs]
            phase = '_phase' if any(t.action == '_phase' for t in clock._transitions) else None
            agent = _Records.queue(qname, capacity=capacity, service_rate=None, arrivals=arrivals[q],
                                   initial=initial, service_inputs=inputs,
                                   service_phase='svc_phase' if phase else None)
            for t in clock._transitions:
                relabel[f'{clock.name}.{t.action}'] = dep if t.action in route_probs else f'{qname}.PHASE[{cname}]'
            agents.append(clock)
            for a in route_probs:
                dest = routes_of[q][a][1]
                syncs.append(((clock.name, a), _pack([(qname, f'svc_{a}')] + (
                    [(names[dest], f'from_{qname}')] if dest is not None else []))))
            if phase:
                syncs.append(((clock.name, '_phase'), (qname, 'svc_phase')))
        else:
            _refuse(f'queue {qname} has a {type(dist).__name__} service.')
        drop = None
        if node._drop_rule:
            drop = next(iter(node._drop_rule.values()))
        if capacity is not None and (drop is None or getattr(drop, 'name', str(drop)) == 'DROP'):
            # LINE loses a job that finds the queue full: a self-event of n_K
            full = f'n_{capacity}'
            agent._transitions += [Transition(full, a, 'passive', 1.0, full) for a in arrivals[q]]
        for t in agent._transitions:
            if t.role == 'active' and t.action in route_probs:
                relabel[f'{qname}.{t.action}'] = dep
        if hasattr(agent, '_queue_template'):
            agent._queue_template = (agent._states, agent._initial, tuple(agent._transitions))
        if hasattr(agent, '_unbounded_template'):
            agent._unbounded_template = (agent._states, agent._initial, tuple(agent._transitions))
        agents.append(agent)
        if isinstance(dist, Exp):
            for a, (p, dest) in routes_of[q].items():
                if dest is not None:
                    syncs.append(((qname, a), (names[dest], f'from_{qname}')))
        for k, (active, ep) in enumerate(injected.get(q, [])):
            syncs.append((active, (qname, f'in{k}')))

    for s, node in sources.items():
        sname = names[s]
        routed = {r: next(j for j in queues if rt[s * K + r, j * K + r] > 0)
                  for r in range(K) if any(rt[s * K + r, j * K + r] > 0 for j in queues)}
        process = getattr(node, '_marked_process', None)
        if process is not None:
            classes = list(node._marked_classes)
            labels = [f'm{k}' for k in range(len(classes))]
            agent = _Records.from_marked_map(sname, process, labels)
            ordered = [network.get_classes().index(c) for c in classes]
            for t in agent._transitions:
                relabel[f'{sname}.{t.action}'] = (f'{sname}.DEP[{cnames[ordered[labels.index(t.action)]]}]'
                                                  if t.action in labels else f'{sname}.PHASE')
            agents.append(agent)
            for k, r in enumerate(ordered):
                if r in routed:
                    syncs.append(((sname, labels[k]), (names[routed[r]], f'src_{sname}_{cnames[r]}')))
            continue
        for r, q in routed.items():
            dist = node._arrival_process.get(network.get_classes()[r]) if hasattr(node, '_arrival_process') else None
            if dist is None or isinstance(dist, Disabled):
                continue
            aname = f'{sname}_{cnames[r]}'
            if isinstance(dist, Exp):
                agent = _Records.mmap(aname, [[-dist.getRate()]], {'arrival': [[dist.getRate()]]})
            elif isinstance(dist, marked_laws):
                _refuse(f'source {sname} declares a marked process per class; use set_marked_arrival.')
            elif isinstance(dist, (MAP, PH)) or hasattr(dist, 'getD1'):
                agent = _Records.mmap(aname, np.asarray(dist.getD0(), float), {'arrival': np.asarray(dist.getD1(), float)})
            else:
                _refuse(f'source {sname} has a {type(dist).__name__} arrival process.')
            for t in agent._transitions:
                relabel[f'{aname}.{t.action}'] = (f'{sname}.DEP[{cnames[r]}]' if t.action == 'arrival'
                                                  else f'{sname}.PHASE[{cnames[r]}]')
            agents.append(agent)
            syncs.append(((aname, 'arrival'), (names[q], f'src_{sname}_{cnames[r]}')))
    return agents, syncs, relabel


def _pack(partners):
    return partners[0] if len(partners) == 1 else tuple(partners)


def action_label_map(lowered):
    """``{'agent.action': node-event label}`` of a lowered composition.

    The lowered transitions keep route-specific names (``Q.to_Q2``,
    ``Q.out``), so the solvers' raw rows stay distinct per route, which
    ``getQueueTable`` needs; the mapping is applied only to the presented
    action table, where the routes of one node event are summed.
    """
    return dict(getattr(lowered, '_lal_labels', {}))


def relabel_action_table(table, mapping):
    """Rename lowered action rows to their node-event labels, summing rows that share one."""
    import pandas as pd
    if table is None or not mapping:
        return table
    values, order = {}, []
    for label, value in zip(table['Action'], table['Throughput']):
        key = mapping.get(str(label), str(label))
        if key not in values:
            order.append(key)
            values[key] = float(value)
        else:
            values[key] += float(value)
    out = pd.DataFrame([(k, values[k]) for k in order], columns=['Action', 'Throughput'])
    out.attrs.update(table.attrs)
    return out

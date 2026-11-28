"""Embedding of LINE model objects into a LAL composition.

An embedded ``Network`` contributes ONE AGENT PER NODE. Its joint behaviour is
not re-derived here: SolverCTMC's own state-space preparation and sync-action
generator builder run on the network (``_ctmc_sync_space`` and
``_build_generator_sync`` in ``api/solvers/ctmc/handler.py``), and their
per-event arcs are collected before any solve. The embedded agents therefore
reproduce LINE's generator exactly, including vanishing states, true BAS
blocking, Petri-net mode firings (``sn.gsync``) and fork firings (``sn.fjsync``).

Node actions are named with LINE's own event vocabulary. A key is the triple a
``SyncEvent``/``ModeEvent`` carries, ``(node, EventType, jobclass | mode)``,
rendered for tables as ``'Node.EVENT[index]'``. Each event of the network
carries the keys of ALL its participants, so ``getAct*`` reports a departure at
its source node and the matching arrival at its destination as two rows of the
same rate.

Hand-declared agents interact with the embedded nodes in two ways only:

* injection -- a hand active action drives a node's passive ``ARV`` for an open
  class, resolved by the node's own state handler (``after_event_hashed``);
* extension -- hand passives join every network event that carries a node key,
  so a hand agent can observe or gate it; a disabled hand passive blocks it.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..api.io.errors import LineInputError, LineUnsupportedError
from ..constants import EventType


@dataclass(frozen=True)
class NodeEvent:
    """Key of an embedded node action: ``(node, EventType, class | mode)``.

    ``model`` is the embedding prefix ('' when none was given); ``index`` is a
    class name, a Petri-net mode name, or ``None`` for an event with no class.
    """
    model: str
    node: str
    event: EventType
    index: str | None = None

    def label(self) -> str:
        prefix = f'{self.model}.' if self.model else ''
        suffix = '' if self.index is None else f'[{self.index}]'
        return f'{prefix}{self.node}.{self.event.name}{suffix}'

    def __str__(self) -> str:
        return self.label()


def _name_of(obj):
    if isinstance(obj, str):
        return obj
    for attr in ('get_name', 'getName'):
        fn = getattr(obj, attr, None)
        if callable(fn):
            return fn()
    name = getattr(obj, 'name', None)
    if isinstance(name, str):
        return name
    raise ValueError(f'cannot resolve the name of {obj!r}')


def _as_event(event) -> EventType:
    if isinstance(event, EventType):
        return event
    if isinstance(event, str) and event.upper() in EventType.__members__:
        return EventType[event.upper()]
    raise ValueError(f'expected an EventType member, got {event!r}')


class EmbeddedNetwork:
    """A LINE ``Network`` embedded as one agent per node.

    The agent record seen by the LAL core holds the network's global states
    (indices into LINE's enumerated space); node agents are projections of it
    used for the state table and for injection.
    """

    def __init__(self, network, *, prefix='', cutoff=None):
        from .markov import check_network
        check_network(network)
        self.network = network
        self.prefix = prefix or ''
        self.name = self.prefix or _name_of(network)
        self.cutoff = cutoff
        self._built = False

    # Attributes produced by _build. They are computed on first use, so a
    # method that reads the network structure directly (SolverMAM on an
    # unbounded queue) never pays for, or is limited by, the enumeration.
    _LAZY = frozenset({'sn', 'hashed', 'nstates', 'vanishing', 'initial', 'global_hash', 'hash_maps',
                       'node_names', 'class_names', 'stateful_nodes', 'arcs', 'labels', '_rtnodes'})

    def __getattr__(self, name):
        if name in EmbeddedNetwork._LAZY and not self.__dict__.get('_built', True):
            self._build()
            return self.__dict__[name]
        raise AttributeError(name)

    # ------------------------------------------------------------------ build
    def _build(self):
        from ..api.solvers.ctmc.handler import CollectedForLAL
        from ..solvers.solver_ctmc.solver_ctmc import SolverCTMC
        kwargs = {} if self.cutoff is None else {'cutoff': int(self.cutoff)}
        network, placeholders = self._enumeration_network()
        solver = SolverCTMC(network, **kwargs)
        collect = {'stop': True}
        solver._lal_collect = collect
        try:
            solver.runAnalyzer()
        except CollectedForLAL:
            pass
        if 'events' not in collect:
            raise LineUnsupportedError(
                f'LAL could not embed network {self.name}: SolverCTMC did not build its '
                'generator through the sync-action builder for this model.',
                error_id='LINE:unsupported:Model')
        sn = collect['sn']
        self.sn = sn
        self._built = True
        self.hashed = np.asarray(collect['state_space_hashed'], dtype=int)
        self.nstates = self.hashed.shape[0]
        self.vanishing = frozenset(int(v) for v in collect['vanishing'])
        if collect.get('initial_index') is None:
            raise LineInputError(
                f'LAL could not locate the initial state of network {self.name} in its '
                'enumerated state space; check the initial state and the cutoff.',
                error_id='LINE:input:Model')
        self.initial = int(collect['initial_index'])
        self.global_hash = {tuple(row): s for s, row in enumerate(self.hashed)}
        from ..api.state.after_event import build_space_hash
        self.hash_maps = build_space_hash(sn)
        self.node_names = list(sn.nodenames)
        self.class_names = list(sn.classnames)
        # Native fork-join: SolverCTMC solves a tag-augmented struct whose
        # auxiliary sibling classes (A_f1_b0_t0, ...) are copies of an original
        # class. Name each auxiliary class after its original, as SolverCTMC
        # folds its metrics back (sn_fj_foldback), so an action key reads the
        # user's class; the list keeps the augmented length for sn indexing.
        fold = getattr(solver, '_fj_foldback', None)
        if fold is not None:
            fjclassmap = np.asarray(fold[0]).ravel()
            for a, r in enumerate(fjclassmap):
                if int(r) >= 0 and a < len(self.class_names):
                    self.class_names[a] = self.class_names[int(r)]
        self.stateful_nodes = [int(sn.statefulToNode[isf]) for isf in range(int(sn.nstateful))]
        # per-state arcs: (target, keys, rate, immediate)
        arcs = [[] for _ in range(self.nstates)]
        labels = []
        self._rtnodes = None if getattr(sn, 'rtnodes', None) is None else np.asarray(sn.rtnodes, dtype=float)
        for matrix, actives, passives, immediate in collect['events']:
            if (placeholders and len(actives) == 1 and not isinstance(actives[0], dict)
                    and actives[0].event == EventType.DEP
                    and (int(actives[0].node), int(actives[0].job_class)) in placeholders):
                continue   # the placeholder Source emission; the hand agent drives these arrivals
            for fraction, keys in self._split(actives, passives):
                for k in keys:
                    if k not in labels:
                        labels.append(k)
                m = matrix.tocoo()
                for s, ns, rate in zip(m.row, m.col, m.data):
                    if rate > 0:
                        arcs[int(s)].append((int(ns), keys, float(rate) * fraction, bool(immediate)))
        self.arcs = arcs
        self.labels = labels

    def _split(self, actives, passives):
        """Split one event over the routing paths it takes through non-stateful nodes.

        LINE's sync record pairs a departure with the arrival it causes at the
        next STATEFUL node; ClassSwitch, Sink and stateless Router nodes in
        between are folded into ``sn.rt``. ``sn.rtnodes`` keeps them, so a
        DEP/ARV event is split into one sub-event per path, weighted by the
        path's share of the end-to-end probability, and each sub-event carries
        the ARV/DEP keys of the nodes it crosses. A path through a Sink ends
        there: the Source ARV that closes it in ``sn.rt`` is LINE's bookkeeping
        for the job leaving, so its key is dropped.

        Under a finite capacity region an arc can also carry region records
        (``RegionArrival``): a PARKED passive is a job the region refused (WAITQ)
        or destroyed (DROP), which crossed the routing path but arrived nowhere,
        so its own ARV key is dropped as a Sink's is; a RELEASED record is a
        head-of-line job the arc let into the region, whose ARV is appended.

        Returns ``[(fraction, keys)]`` with fractions summing to one.
        """
        released = [r for r in passives if getattr(r, 'released', False)]
        passives = [r for r in passives if not getattr(r, 'released', False)]
        extra = [k for k in (self._key(r) for r in released) if k is not None]
        if len(actives) > 1 and len(actives) == len(passives):
            # A BMAP batch: the Source DEP once per job, each job paired with its
            # own arrival (or parked record) and routed independently, so the
            # split is the product of the per-job splits.
            combos = [(1.0, ())]
            for a, p in zip(actives, passives):
                combos = [(f1 * f2, k1 + k2) for f1, k1 in combos for f2, k2 in self._split([a], [p])]
            return [(f, k + tuple(extra)) for f, k in combos]
        parked = len(passives) == 1 and getattr(passives[0], 'parked', False)
        base = [k for k in (self._key(r) for r in actives) if k is not None]
        if not parked:
            base += [k for k in (self._key(r) for r in passives) if k is not None]
        if (len(actives) != 1 or len(passives) != 1 or isinstance(actives[0], dict)
                or actives[0].event != EventType.DEP or passives[0].event != EventType.ARV
                or self._rtnodes is None):
            return [(1.0, tuple(base + extra))]
        a, p = actives[0], passives[0]
        paths = self._paths(int(a.node), int(a.job_class), int(p.node), int(p.job_class))
        total = sum(w for w, _, _ in paths)
        if not paths or total <= 0:
            return [(1.0, tuple(base + extra))]
        akey, pkey = self._key(a), self._key(p)
        out = []
        for w, hops, via_sink in paths:
            keys = [akey, *hops] + ([] if via_sink or parked else [pkey]) + extra
            out.append((w / total, tuple(k for k in keys if k is not None)))
        return out

    def _paths(self, node_a, class_a, node_p, class_p):
        """Acyclic routing paths from (node_a, class_a) to (node_p, class_p).

        Each path is ``(probability, hop_keys, via_sink)``. A cycle among
        non-stateful nodes has infinitely many paths and is refused, since the
        passage counts would then need visit expectations rather than events.
        """
        from ..constants import NodeType
        sn, K, rt = self.sn, len(self.class_names), self._rtnodes
        sink = int(NodeType.SINK.value)
        out = []

        def walk(node, cls, prob, hops, seen):
            row = rt[node * K + cls]
            for col in np.flatnonzero(row > 0):
                nxt, ncls = divmod(int(col), K)
                q = prob * float(row[col])
                if self.sn.isstateful[nxt]:
                    if hops and self._is_sink_hop(hops):
                        if nxt == node_p and ncls == class_p:
                            out.append((q, list(hops), True))
                        continue
                    if nxt == node_p and ncls == class_p:
                        out.append((q, self._close(hops, ncls), False))
                    continue
                if (nxt, ncls) in seen:
                    raise LineUnsupportedError(
                        f'LAL cannot embed network {self.name}: the routing cycles among '
                        f'non-stateful nodes through {self.node_names[nxt]}.',
                        error_id='LINE:unsupported:Model')
                hop = self._close(hops, ncls)
                hop.append(NodeEvent(self.prefix, self.node_names[nxt], EventType.ARV, self.class_names[ncls]))
                nt = sn.nodetype[nxt]
                if int(getattr(nt, 'value', nt)) == sink:
                    hop.append(('sink', nxt))
                walk(nxt, ncls, q, hop, seen | {(nxt, ncls)})

        walk(node_a, class_a, 1.0, [], frozenset())
        return [(q, [h for h in hops if isinstance(h, NodeEvent)], via) for q, hops, via in out]

    def _close(self, hops, cls):
        """Append the DEP of the last crossed node, leaving it in class ``cls``."""
        hops = list(hops)
        if hops and isinstance(hops[-1], NodeEvent) and hops[-1].event == EventType.ARV:
            hops.append(NodeEvent(self.prefix, hops[-1].node, EventType.DEP, self.class_names[cls]))
        return hops

    @staticmethod
    def _is_sink_hop(hops):
        return bool(hops) and isinstance(hops[-1], tuple) and hops[-1][0] == 'sink'

    def _enumeration_network(self):
        """The network whose space is enumerated, and the placeholder emissions to drop.

        LINE gives a class whose Source arrival is ``Disabled`` zero visits and
        enumerates no state holding its jobs, so an arrival a hand agent injects
        would have no state to land in. For every injected class with a
        disabled emission, a copy of the network gives the Source a placeholder
        Exp(1) law, which makes LINE enumerate the space it would build if the
        class arrived; the placeholder's own emission events are dropped, and
        the hand agent drives those arrivals instead.
        """
        import copy
        from ..distributions.continuous import Disabled, Exp
        from ..lang.nodes import Source
        classes = sorted(self.__dict__.get('_injected', set()))
        if not classes:
            return self.network, set()
        net = copy.deepcopy(self.network)
        jobclasses = {_name_of(c): c for c in net.get_classes()}
        placeholders = set()
        for ind, node in enumerate(net.get_nodes()):
            if not isinstance(node, Source):
                continue
            for cname in classes:
                jc = jobclasses[cname]
                law = node._arrival_process.get(jc)
                if law is None or isinstance(law, Disabled):
                    node.set_arrival(jc, Exp(1.0))
                    placeholders.add((ind, list(jobclasses).index(cname)))
        if placeholders:
            net.refresh_struct() if hasattr(net, 'refresh_struct') else None
        return net, placeholders

    def set_injected(self, classes):
        """Record the classes hand agents inject (names); a change invalidates the enumeration."""
        classes = set(classes)
        if classes != self.__dict__.get('_injected', set()):
            self.__dict__['_injected'] = classes
            if self.__dict__.get('_built'):
                self.__dict__['_built'] = False
                for attr in EmbeddedNetwork._LAZY:
                    self.__dict__.pop(attr, None)

    def _key(self, record):
        """Translate a SyncEvent, ModeEvent or fjsync entry into a NodeEvent."""
        if isinstance(record, dict):  # fork firing (sn.fjsync)
            node = int(record['fork'])
            return NodeEvent(self.prefix, self.node_names[node], EventType.DEP,
                             self.class_names[int(record['class'])])
        node = int(record.node)
        if node >= len(self.node_names):
            return None
        event = record.event
        if event == EventType.LOCAL:
            return None
        if hasattr(record, 'mode') and event in (EventType.ENABLE, EventType.FIRE):
            return NodeEvent(self.prefix, self.node_names[node], event, self._mode_name(node, int(record.mode)))
        if event == EventType.PHASE and self._is_transition(node):
            return NodeEvent(self.prefix, self.node_names[node], event,
                             self._mode_name(node, int(record.job_class)))
        cls = int(record.job_class)
        index = self.class_names[cls] if 0 <= cls < len(self.class_names) else None
        return NodeEvent(self.prefix, self.node_names[node], event, index)

    def _is_transition(self, node):
        from ..constants import NodeType
        nt = self.sn.nodetype[node]
        return int(getattr(nt, 'value', nt)) == int(NodeType.TRANSITION.value)

    def _mode_name(self, node, mode):
        param = None if self.sn.nodeparam is None else self.sn.nodeparam.get(node)
        names = getattr(param, 'modenames', None) if param is not None else None
        if names is not None and 0 <= mode < len(names) and names[mode]:
            return str(names[mode])
        return f'mode{mode}'

    # ------------------------------------------------------------ resolution
    def resolve(self, node, event, jobclass=None, mode=None) -> NodeEvent:
        """Return the key of a node action, validating names against the struct."""
        node_names = [_name_of(n) for n in self.network.get_nodes()]
        class_names = [_name_of(c) for c in self.network.get_classes()]
        nname = _name_of(node)
        if nname not in node_names:
            raise ValueError(f'network {self.name} has no node {nname!r}')
        event = _as_event(event)
        if mode is not None and jobclass is not None:
            raise ValueError('give jobclass or mode, not both')
        if mode is not None:
            index = _name_of(mode)
        elif jobclass is not None:
            index = _name_of(jobclass)
            if index not in class_names:
                raise ValueError(f'network {self.name} has no class {index!r}')
        else:
            index = None
        return NodeEvent(self.prefix, nname, event, index)

    def matches(self, key: NodeEvent, pattern: NodeEvent) -> bool:
        """True when ``key`` is ``pattern``, or ``pattern`` leaves the index open."""
        return (key.model == pattern.model and key.node == pattern.node and key.event == pattern.event
                and (pattern.index is None or key.index == pattern.index))

    # -------------------------------------------------------------- dynamics
    def outgoing(self, s):
        """Arcs leaving global state ``s``: ``(target, keys, rate, immediate)``."""
        return self.arcs[s]

    def inject(self, s, key: NodeEvent):
        """Passive response of a node to an injected arrival in global state ``s``.

        Returns ``[(target, probability)]``; an empty list blocks the injection
        (no successor within LINE's enumerated space, e.g. at the cutoff).
        """
        from ..api.state.after_event import after_event_hashed
        node = self.node_names.index(key.node)
        cls = self.class_names.index(key.index)
        isf = int(self.sn.nodeToStateful[node])
        row = int(self.hashed[s, isf])
        out, _, prob, _, _ = after_event_hashed(self.sn, node, row, EventType.ARV, cls, self.hash_maps)
        result = []
        for i, h in enumerate(np.atleast_1d(out)):
            if h < 0:
                continue
            target = self.hashed[s].copy()
            target[isf] = int(h)
            ns = self.global_hash.get(tuple(target))
            p = float(prob[i]) if i < len(prob) else 1.0
            if ns is not None and p > 0:
                result.append((ns, p))
        return result

    def check_injection(self, key: NodeEvent):
        if key.event != EventType.ARV:
            raise ValueError(f'only ARV node actions can be driven by a hand agent, not {key.label()}')
        if key.index is None:
            raise ValueError(f'an injected arrival needs a job class: {key.label()}')
        sn = self.network.get_struct()
        node = list(sn.nodenames).index(key.node)
        if not sn.isstateful[node]:
            raise ValueError(f'{key.node} is not a stateful node and cannot receive an injected arrival')
        cls = list(sn.classnames).index(key.index)
        if np.isfinite(np.asarray(sn.njobs, dtype=float).ravel()[cls]):
            raise LineInputError(
                f'cannot inject arrivals of closed class {key.index} into {key.node}: it would '
                'break the population of the chain LINE enumerates.', error_id='LINE:input:Model')

    # ----------------------------------------------------------- projections
    def node_row(self, s, node):
        """``(sn, node index, state row)`` of a stateful node in global state ``s``."""
        name = _name_of(node)
        ind = self.node_names.index(name)
        isf = int(self.sn.nodeToStateful[ind])
        if isf < 0:
            raise ValueError(f'{name} is not a stateful node')
        return self.sn, ind, np.atleast_2d(self.sn.space[isf])[int(self.hashed[s, isf])]

    def node_states(self):
        """``[(node name, isf)]`` of the stateful node agents."""
        return [(self.node_names[n], isf) for isf, n in enumerate(self.stateful_nodes)]

    def node_state_label(self, s, isf):
        row = int(self.hashed[s, isf])
        space = np.atleast_2d(self.sn.space[isf])
        vec = space[row] if 0 <= row < space.shape[0] else []
        return '[' + ' '.join(f'{v:g}' for v in np.asarray(vec, dtype=float).ravel()) + ']'


def _matrix(m):
    if hasattr(m, 'tolist') and not isinstance(m, np.ndarray):
        m = np.array(m.tolist(), dtype=float)
    return np.asarray(m, dtype=float)


def _identifier_from(name, fallback):
    import re
    if isinstance(name, str) and re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*', name):
        return name
    return fallback


def _markov_process_agent(mp, prefix):
    """One agent for a ``MarkovProcess``: a timed action per generator entry.

    Action ``T_i_j`` carries the label ``<agent>.T[i->j]`` (state names come
    from the state space rows when given). With no initial law on the object,
    the chain starts uniformly over its states, as ``MarkovProcess`` does.
    """
    from .builder import Agent
    from ..api.io.errors import LineUnsupportedError
    q = _matrix(mp.infGen)
    if not getattr(mp, 'isfinite', True):
        raise LineUnsupportedError('LAL embeds finite MarkovProcess objects only.', error_id='LINE:unsupported:Model')
    if q.ndim != 2 or q.shape[0] != q.shape[1] or not np.all(np.isfinite(q)):
        raise LineInputError('MarkovProcess generator must be a finite square matrix.', error_id='LINE:input:Model')
    name = prefix or _identifier_from(getattr(mp, 'name', None), 'MarkovProcess')
    n = q.shape[0]
    states = [f's{i}' for i in range(n)]
    agent = Agent(name, states=states, initial=states[0])
    agent._initial_distribution = tuple([1.0 / n] * n)
    tags = _state_tags(getattr(mp, 'stateSpace', None), n)
    for i in range(n):
        for j in range(n):
            if i != j and q[i, j] > 0:
                agent.active(states[i], f'T_{i}_{j}', rate=float(q[i, j]), target=states[j],
                             label=f'{name}.T[{tags[i]}->{tags[j]}]')
    return agent


def _state_tags(space, n):
    if space is None:
        return [str(i) for i in range(n)]
    rows = np.atleast_2d(np.asarray(space))
    if rows.shape[0] != n:
        return [str(i) for i in range(n)]
    return ['(' + ','.join(f'{v:g}' if isinstance(v, (int, float, np.number)) else str(v) for v in r) + ')'
            for r in rows]


def _markov_chain_agent(mc, prefix):
    """One discrete-time agent for a ``MarkovChain``.

    Transition probabilities become per-step weights, self-steps included as
    observable self-events. A DTMC with matrix P has the stationary law of the
    CTMC with generator P - I, so the CTMC solver returns its stationary
    distribution exactly and action throughputs read as per-step frequencies;
    every method with a time semantics (SSA, transient) refuses it.
    """
    from .builder import Agent
    p = _matrix(mc.getTransMat() if hasattr(mc, 'getTransMat') else mc.transMat)
    if p.ndim != 2 or p.shape[0] != p.shape[1] or np.any(p < 0) or not np.allclose(p.sum(axis=1), 1.0):
        raise LineInputError('MarkovChain transition matrix must be square and stochastic.',
                             error_id='LINE:input:Model')
    name = prefix or _identifier_from(getattr(mc, 'name', None), 'MarkovChain')
    n = p.shape[0]
    states = [f's{i}' for i in range(n)]
    agent = Agent(name, states=states, initial=states[0])
    agent._initial_distribution = tuple([1.0 / n] * n)
    agent._discrete = True
    tags = _state_tags(getattr(mc, 'stateSpace', None), n)
    for i in range(n):
        for j in range(n):
            if p[i, j] > 0:
                agent.active(states[i], f'T_{i}_{j}', rate=float(p[i, j]), target=states[j],
                             label=f'{name}.T[{tags[i]}->{tags[j]}]')
    return agent


class _LPH:
    """A labelled absorbing phase-type automaton, for the Workflow embedding.

    ``internal`` holds ``(i, j, rate, labels, immediate)`` moves and ``exits``
    ``(i, rate, labels, immediate)`` absorptions; an immediate move carries a
    weight. ``immediate[i]`` marks a zero-time state.
    """

    def __init__(self, n, alpha, internal, exits, immediate):
        self.n, self.alpha, self.internal, self.exits, self.immediate = n, alpha, internal, exits, immediate

    @staticmethod
    def leaf(label, alpha, T, zero_time):
        alpha = np.asarray(alpha, dtype=float).ravel()
        T = np.asarray(T, dtype=float)
        n = T.shape[0]
        if zero_time:
            return _LPH(1, np.array([1.0]), [], [(0, 1.0, (label,), True)], [True])
        internal = [(i, j, float(T[i, j]), (), False) for i in range(n) for j in range(n) if i != j and T[i, j] > 0]
        exit_rates = -T.sum(axis=1)
        exits = [(i, float(exit_rates[i]), (label,), False) for i in range(n) if exit_rates[i] > 0]
        return _LPH(n, alpha / alpha.sum(), internal, exits, [False] * n)

    @staticmethod
    def skip():
        return _LPH(1, np.array([1.0]), [], [(0, 1.0, (), True)], [True])

    def shifted(self, k):
        return ([(i + k, j + k, r, l, im) for i, j, r, l, im in self.internal],
                [(i + k, r, l, im) for i, r, l, im in self.exits])

    def serial(self, other):
        n = self.n
        internal, _ = self.shifted(0)
        oi, oe = other.shifted(n)
        for i, r, l, im in self.exits:
            for j in np.flatnonzero(other.alpha > 0):
                internal.append((i, n + int(j), r * float(other.alpha[j]), l, im))
        return _LPH(n + other.n, np.r_[self.alpha, np.zeros(other.n)], internal + oi, oe,
                    self.immediate + other.immediate)

    def parallel(self, other):
        n1, n2 = self.n, other.n
        both = lambda i, j: i * n2 + j
        only1 = lambda i: n1 * n2 + i
        only2 = lambda j: n1 * n2 + n1 + j
        internal, exits = [], []
        for i, i2, r, l, im in self.internal:
            for j in range(n2):
                internal.append((both(i, j), both(i2, j), r, l, im))
            internal.append((only1(i), only1(i2), r, l, im))
        for j, j2, r, l, im in other.internal:
            for i in range(n1):
                internal.append((both(i, j), both(i, j2), r, l, im))
            internal.append((only2(j), only2(j2), r, l, im))
        for i, r, l, im in self.exits:
            for j in range(n2):
                internal.append((both(i, j), only2(j), r, l, im))
            exits.append((only1(i), r, l, im))
        for j, r, l, im in other.exits:
            for i in range(n1):
                internal.append((both(i, j), only1(i), r, l, im))
            exits.append((only2(j), r, l, im))
        alpha = np.zeros(n1 * n2 + n1 + n2)
        alpha[:n1 * n2] = np.kron(self.alpha, other.alpha)
        immediate = ([self.immediate[i] or other.immediate[j] for i in range(n1) for j in range(n2)]
                     + self.immediate + other.immediate)
        return _LPH(len(alpha), alpha, internal, exits, immediate)

    @staticmethod
    def mixture(kids, probs):
        internal, exits, immediate, alpha, k = [], [], [], [], 0
        for kid, p in zip(kids, probs):
            ki, ke = kid.shifted(k)
            internal += ki; exits += ke; immediate += kid.immediate
            alpha.append(float(p) * kid.alpha)
            k += kid.n
        return _LPH(k, np.concatenate(alpha), internal, exits, immediate)

    def loop(self, count):
        """Geometric repetition of mean ``count``, as Workflow._composeLoopGeometric."""
        if count <= 0:
            return _LPH.skip()
        if count < 1:
            return _LPH.mixture([self, _LPH.skip()], [count, 1.0 - count])
        p = 1.0 - 1.0 / count
        internal, exits = self.shifted(0)
        exits_out = []
        for i, r, l, im in exits:
            for j in np.flatnonzero(self.alpha > 0):
                internal.append((i, int(j), r * p * float(self.alpha[j]), l, im))
            exits_out.append((i, r * (1.0 - p), l, im))
        return _LPH(self.n, self.alpha.copy(), internal, exits_out, list(self.immediate))


def _workflow_agent(wf, prefix):
    """One renewal agent for a ``Workflow``, labelled by activity.

    The series-parallel tree of the workflow (``Workflow.getSPTree``) is
    composed as a labelled automaton with the same operators ``toPH()`` uses
    (serial, AND-parallel, OR-mixture, geometric loop), so its absorption law
    is the workflow's phase-type law. The completion of activity ``A`` is the
    event ``<agent>.A``; the completion of the whole workflow also counts as
    ``<agent>.complete`` and restarts it from its initial law. Zero-time
    activities and skipped loop branches are immediate actions. Every activity
    law must be Markovian.
    """
    from .builder import Agent
    from .core import Transition
    from .markov import check_markovian, object_laws
    from ..constants import GlobalConstants
    wname = getattr(wf, '_name', None) or 'Workflow'
    for activity in getattr(wf, '_activities', []):
        for path, dist in object_laws(activity, f'{wname}.{getattr(activity, "_name", "?")}'):
            check_markovian(dist, path)
    name = prefix or _identifier_from(wname, 'Workflow')
    tree = wf.getSPTree()
    if tree is None:
        # Not series-parallel: LINE's own law for it is the block reduction of
        # Workflow._buildCTMC, whose phases are not attributed to activities, so
        # the agent carries that law with the workflow completion as its event.
        alpha, T = wf.toPH()
        lph = _LPH.leaf(f'{name}.complete', alpha, T, False)
        lph.exits = [(i, r, (), im) for i, r, _, im in lph.exits]
        return _lph_agent(name, lph)

    def build(k):
        kind, kids = tree['type'][k], tree['kids'][k]
        if kind == 'leaf':
            act = wf._activities[tree['act'][k]]
            alpha, T = act.getPHRepresentation()
            zero = act.getHostDemandMean() <= GlobalConstants.FineTol
            return _LPH.leaf(f'{name}.{act.getName()}', alpha, T, zero)
        if kind == 'serial':
            out = build(kids[0])
            for c in kids[1:]:
                out = out.serial(build(c))
            return out
        if kind == 'par':
            out = build(kids[0])
            for c in kids[1:]:
                out = out.parallel(build(c))
            return out
        if kind == 'or':
            return _LPH.mixture([build(c) for c in kids], tree['probs'][k])
        if kind == 'loop':
            return build(kids[0]).loop(float(tree['count'][k]))
        raise LineUnsupportedError(f'unknown workflow node type {kind!r}', error_id='LINE:unsupported:Model')

    return _lph_agent(name, build(tree['root']))


def _lph_agent(name, lph):
    """Renewal agent of a labelled phase-type automaton: absorption restarts it."""
    from .builder import Agent
    from .core import Transition
    states = [f'p{i}' for i in range(lph.n)]
    agent = Agent(name, states=states, initial=states[int(np.argmax(lph.alpha))])
    agent._initial_distribution = tuple(lph.alpha / lph.alpha.sum())
    done = f'{name}.complete'
    trans = []
    for k, (i, j, r, labels, im) in enumerate(lph.internal):
        if r > 0:
            trans.append(Transition(states[i], f'm{k}', 'immediate' if im else 'active', float(r), states[j], 0,
                                    labels if labels else None))
    for k, (i, r, labels, im) in enumerate(lph.exits):
        for j in np.flatnonzero(lph.alpha > 0):
            rate = r * float(lph.alpha[j])
            if rate > 0:
                trans.append(Transition(states[i], 'complete', 'immediate' if im else 'active', rate,
                                        states[int(j)], 0, (done, *labels)))
    agent._transitions = trans
    return agent


def _layered_network(lqn, prefix, cutoff):
    """Embed a ``LayeredNetwork`` through LINE's own ``LQN2QN`` translation."""
    from ..io import LQN2QN
    from .markov import check_layered
    check_layered(lqn)
    network = LQN2QN(lqn)
    name = prefix or _identifier_from(getattr(lqn, 'name', None) or getattr(lqn, '_name', None), 'LQN')
    return EmbeddedNetwork(network, prefix=name, cutoff=cutoff)


def embed_part(model, *, prefix=None, cutoff=None):
    """Turn a LINE model object into a LAL part (an ``Agent`` or an embedded model)."""
    from ..lang.network import Network
    from ..lang.processes import MarkovChain, MarkovProcess
    from ..lang.workflow import Workflow
    from ..environment import Environment
    from ..layered import LayeredNetwork
    from .markov import check_environment
    if isinstance(model, Network):
        part = EmbeddedNetwork(model, prefix=prefix or '', cutoff=cutoff)
        if not prefix:
            part.name = _identifier_from(part.name, part.name)
        return part
    if cutoff is not None and not isinstance(model, (Environment, LayeredNetwork)):
        raise ValueError('cutoff applies to models with open classes')
    if isinstance(model, MarkovProcess):
        return _markov_process_agent(model, prefix)
    if isinstance(model, MarkovChain):
        return _markov_chain_agent(model, prefix)
    if isinstance(model, Workflow):
        return _workflow_agent(model, prefix)
    if isinstance(model, Environment):
        check_environment(model)
        return EmbeddedEnvironment(model, prefix=prefix or '', cutoff=cutoff)
    if isinstance(model, LayeredNetwork):
        return _layered_network(model, prefix, cutoff)
    raise TypeError(f'LAL cannot embed a {type(model).__name__}; expected a Network, Environment, '
                    'LayeredNetwork, MarkovProcess, MarkovChain or Workflow')


class EmbeddedEnvironment:
    """A LINE ``Environment`` embedded as a stage agent plus its stage models.

    The joint state is ``(clock, x)``: ``clock`` is the stage together with the
    phases of its running stage clocks, ``x`` a global state of that stage's
    network. In stage e the network evolves with stage e's own arcs (the
    embedded network of that stage, so the semantics is SolverCTMC's); a stage
    clock ringing moves to the destination stage, starts its clocks afresh,
    and carries the network state across under the arc's reset policy:
    ``'keep'`` matches every node's state row in the destination stage's space;
    a queue-length reset (``'clear'`` or a callable ``q -> f(q)``) moves to the
    destination state with queue lengths f(q), keeping the service phases where
    such a state exists; a ``resetStateFun`` gives the entry law of the exit
    state as the image of its unit vector. Competing arcs are
    racing phase-type clocks; kernel arcs draw the destination on entry and
    then run that arc's sojourn clock. Stage changes carry the key
    ``Env.STAGE[from->to]``.
    """

    def __init__(self, env, *, prefix='', cutoff=None):
        self.env = env
        self.prefix = prefix or _identifier_from(getattr(env, 'name', None), 'Env')
        self.name = self.prefix
        self.cutoff = cutoff
        self._built = False

    _LAZY = frozenset({'stages', 'clocks', 'clock_index', 'arcs', 'labels', 'initial', 'vanishing',
                       'state_list', 'state_index', 'nstates'})

    def __getattr__(self, name):
        if name in EmbeddedEnvironment._LAZY and not self.__dict__.get('_built', True):
            self._build()
            return self.__dict__[name]
        raise AttributeError(name)

    # names shared with EmbeddedNetwork, so the composition treats both alike
    def resolve(self, node, event, jobclass=None, mode=None):
        event = _as_event(event)
        if event == EventType.STAGE:
            return NodeEvent(self.prefix, 'Env', EventType.STAGE, None if jobclass is None else str(jobclass))
        return self._stage_nets()[0].resolve(node, event, jobclass, mode)

    def matches(self, key, pattern):
        return (key.model == pattern.model and key.node == pattern.node and key.event == pattern.event
                and (pattern.index is None or key.index == pattern.index))

    def check_injection(self, key):
        raise LineUnsupportedError('injection into an embedded Environment is not supported: its stage '
                                   'models are re-entered with reset policies that an external arrival '
                                   'stream does not carry.', error_id='LINE:unsupported:Synchronization')

    def _stage_nets(self):
        nets = self.__dict__.get('_nets')
        if nets is None:
            nets = [EmbeddedNetwork(m, prefix=self.prefix, cutoff=self.cutoff) for m in self.env.getEnsemble()]
            self.__dict__['_nets'] = nets
        return nets

    def _reset_kind(self, e, h):
        """Classify the reset of arc e->h: ``'keep'``, ``('queues', f)`` or ``('states', f)``.

        A ``resetStateFun`` maps the exit state-probability vector of stage e
        onto the entry vector of stage h (SolverENV statevec); applied to the
        unit vector of the exit state it gives the entry law of that state. A
        queue-length reset ``q -> f(q)`` (the named ``'clear'``, or a callable)
        maps the station-by-class queue lengths of the exit state.
        """
        state_fun = self.env.resetStateFun[e][h] if self.env.resetStateFun else None
        if state_fun is not None:
            return ('states', state_fun)
        fun = self.env.resetFun[e][h] if self.env.resetFun else None
        if fun is None:
            return 'keep'
        net = self._stage_nets()[e]
        M, K = int(net.sn.nstations), int(net.sn.nclasses)
        probe = np.arange(1, M * K + 1, dtype=float).reshape(M, K)
        # the probe has the shape of the queue-length map it stands for, so a
        # Source row reads 0 here as it does in _queue_lengths
        probe[self._source_stations(net)] = 0.0
        out = self._apply_queue_reset(fun, probe)
        if np.array_equal(out, probe):
            return 'keep'
        return ('queues', fun)

    @staticmethod
    def _apply_queue_reset(fun, q):
        """Apply ``q -> f(q)`` to an (M, K) matrix, accepting the column-major vector form too."""
        try:
            out = np.asarray(fun(q.copy()), dtype=float)
            if out.size == q.size:
                return out.reshape(q.shape)
        except (ValueError, TypeError, IndexError):
            pass
        out = np.asarray(fun(q.ravel(order='F').copy()), dtype=float)
        return out.reshape(q.shape, order='F')

    @staticmethod
    def _source_stations(net):
        """Station indices of the Source nodes of a stage network."""
        from ..constants import NodeType
        sn = net.sn
        src = int(NodeType.SOURCE.value)
        out = []
        for ist in range(int(sn.nstations)):
            nt = sn.nodetype[int(sn.stationToNode[ist])]
            if int(getattr(nt, 'value', nt)) == src:
                out.append(ist)
        return out

    def _queue_lengths(self, net, x):
        """Station-by-class queue lengths of global state x of a stage network (memoized).

        This is the q a queue-length reset reads, so it follows LINE's QN
        table and SolverENV, which hand resetFun a Source row of 0: toMarginal
        gives the Source its +Inf sentinel, which no reset can map back. The
        Source's arrival phases are still returned in kir, so a reset keeps
        them as it keeps the service phases.
        """
        from ..api.state.marginal import toMarginal
        memo = self.__dict__.setdefault('_qmemo', {})
        key = (id(net), x)
        if key in memo:
            return memo[key]
        sn = net.sn
        q = np.zeros((int(sn.nstations), int(sn.nclasses)))
        kir = {}
        sources = set(self._source_stations(net))
        for ist in range(int(sn.nstations)):
            ind = int(sn.stationToNode[ist])
            isf = int(sn.nodeToStateful[ind])
            row = np.atleast_2d(sn.space[isf])[int(net.hashed[x, isf])]
            _, nir, _, k = toMarginal(sn, ind, np.atleast_2d(row))
            if ist not in sources:
                q[ist] = np.atleast_2d(nir)[0]
            kir[ist] = np.asarray(k).ravel()
        memo[key] = (q, kir)
        return q, kir

    def _build(self):
        from ..environment import _get_map_representation
        from ..api.mam.map_analysis import map_pie
        env = self.env
        nets = self._stage_nets()
        E = len(nets)
        # stage clocks: per stage, list of (destination, D0, D1, entry law, kernel prob)
        stage_arcs = []
        for e in range(E):
            arcs = []
            kernel = env.is_kernel_stage(e)
            for h in range(E):
                d = env.env[e][h]
                if d is None or not env._is_live_arc(d):
                    continue
                D0, D1 = _get_map_representation(d)
                D0, D1 = np.atleast_2d(np.asarray(D0, float)), np.atleast_2d(np.asarray(D1, float))
                alpha = np.asarray(map_pie(D0, D1), dtype=float).ravel()
                prob = float(env.kernelProb[e, h]) if kernel else None
                arcs.append((h, D0, D1, alpha, prob))
            stage_arcs.append((kernel, arcs))
        # clock states: (stage, phases tuple) for competing; (stage, chosen arc, phase) for kernel
        clocks, entry = [], {}
        for e, (kernel, arcs) in enumerate(stage_arcs):
            if not arcs:
                entry[e] = [((e, ()), 1.0)]
                clocks.append((e, ()))
                continue
            if kernel:
                laws = []
                for k, (_, D0, _, alpha, prob) in enumerate(arcs):
                    for ph in range(D0.shape[0]):
                        clocks.append((e, (k, ph)))
                        if alpha[ph] > 0:
                            laws.append(((e, (k, ph)), prob * alpha[ph]))
                entry[e] = laws
            else:
                from itertools import product as _product
                dims = [range(a[1].shape[0]) for a in arcs]
                laws = []
                for phases in _product(*dims):
                    clocks.append((e, tuple(phases)))
                    w = float(np.prod([arcs[k][3][ph] for k, ph in enumerate(phases)]))
                    if w > 0:
                        laws.append(((e, tuple(phases)), w))
                entry[e] = laws
        clock_index = {c: i for i, c in enumerate(clocks)}
        resets = {}
        stage_key = lambda e, h: NodeEvent(self.prefix, 'Env', EventType.STAGE, f'{e}->{h}')
        labels = []
        for net in nets:
            for k in net.labels:
                if k not in labels:
                    labels.append(k)
        for e, (_, arcs) in enumerate(stage_arcs):
            for a in arcs:
                k = stage_key(e, a[0])
                if k not in labels:
                    labels.append(k)
                resets[(e, a[0])] = self._reset_kind(e, a[0])
        self.stages, self.clocks, self.clock_index = stage_arcs, clocks, clock_index
        self._entry, self._resets, self._stage_key = entry, resets, stage_key
        self.labels = labels
        self.state_list, self.state_index = [], {}
        start_clock, _ = max(entry[0], key=lambda t: t[1])
        self.initial = self._state((clock_index[start_clock], nets[0].initial))
        self.arcs = None
        self.vanishing = _EnvVanishing(self)
        self.nstates = None
        self._built = True

    def _state(self, pair):
        i = self.state_index.get(pair)
        if i is None:
            i = len(self.state_list)
            self.state_index[pair] = i
            self.state_list.append(pair)
        return i

    def _carry(self, x, e, h, kind):
        """Entry law ``[(y, p)]`` in stage h of exit state x of stage e under the reset."""
        src, dst = self._stage_nets()[e], self._stage_nets()[h]
        if kind == 'keep':
            target = []
            for isf in range(int(src.sn.nstateful)):
                row = tuple(np.atleast_2d(src.sn.space[isf])[int(src.hashed[x, isf])])
                idx = dst.hash_maps.get(isf, {}).get(row)
                if idx is None:
                    break
                target.append(idx)
            else:
                y = dst.global_hash.get(tuple(target))
                if y is not None:
                    return [(y, 1.0)]
            raise LineUnsupportedError(
                f'Environment stage {e}->{h}: the network state of stage {e} has no counterpart in the state '
                f'space of stage {h}, so the keep policy cannot carry it.', error_id='LINE:unsupported:Model')
        how, fun = kind
        if how == 'states':
            # the vectors are indexed by the TANGIBLE states, in LINE's order,
            # as SolverENV's statevec analyzer reads them
            src_t = [i for i in range(src.nstates) if i not in src.vanishing]
            dst_t = [i for i in range(dst.nstates) if i not in dst.vanishing]
            if x not in src_t:
                raise LineUnsupportedError(f'Environment arc {e}->{h}: a resetStateFun cannot be applied in a '
                                           'vanishing state.', error_id='LINE:unsupported:Model')
            pex = np.zeros(len(src_t)); pex[src_t.index(x)] = 1.0
            pin = np.asarray(fun(pex), dtype=float).ravel()
            if pin.size != len(dst_t) or np.any(pin < -1e-12) or pin.sum() <= 0:
                raise LineInputError(f'Environment arc {e}->{h}: resetStateFun must return a nonnegative vector '
                                     f'over the {len(dst_t)} states of stage {h}.', error_id='LINE:input:Model')
            pin = np.clip(pin, 0.0, None) / pin.sum()
            return [(dst_t[i], float(pin[i])) for i in np.flatnonzero(pin > 0)]
        # queue-length reset q -> f(q): the destination state with those queue
        # lengths, keeping the service phases of the exit state where it can
        q, kir = self._queue_lengths(src, x)
        target = self._apply_queue_reset(fun, q)
        if np.any(np.abs(target - np.round(target)) > 1e-9) or np.any(target < 0):
            raise LineInputError(f'Environment arc {e}->{h}: the reset function must return nonnegative integer '
                                 'queue lengths.', error_id='LINE:input:Model')
        target = np.round(target)
        fallback = None
        for y in range(dst.nstates):
            qy, ky = self._queue_lengths(dst, y)
            if not np.array_equal(qy, target):
                continue
            if all(np.array_equal(ky[i], kir.get(i)) for i in ky):
                return [(y, 1.0)]
            if fallback is None:
                fallback = y
        if fallback is not None:
            return [(fallback, 1.0)]
        raise LineUnsupportedError(
            f'Environment arc {e}->{h}: stage {h} has no state with the queue lengths the reset produces '
            '(closed populations are conserved, and open classes are bounded by the cutoff).',
            error_id='LINE:unsupported:Model')

    def outgoing(self, s):
        c, x = self.state_list[s]
        e, phases = self.clocks[c]
        net = self._stage_nets()[e]
        out = []
        for ns, keys, rate, imm in net.outgoing(x):
            out.append((self._state((c, ns)), keys, rate, imm))
        kernel, arcs = self.stages[e]
        if not arcs:
            return out

        def fire(h, rate):
            total = sum(v for _, v in self._entry[h])
            for y, py in self._carry(x, e, h, self._resets[(e, h)]):
                for clock, w in self._entry[h]:
                    out.append((self._state((self.clock_index[clock], y)), (self._stage_key(e, h),),
                                rate * py * w / total, False))

        if kernel:
            k, ph = phases
            h, D0, D1, _, _ = arcs[k]
            for j in range(D0.shape[0]):
                if j != ph and D0[ph, j] > 0:
                    out.append((self._state((self.clock_index[(e, (k, j))], x)), (), float(D0[ph, j]), False))
            done = float(D1[ph].sum())
            if done > 0:
                fire(h, done)
            return out
        for k, (h, D0, D1, _, _) in enumerate(arcs):
            ph = phases[k]
            for j in range(D0.shape[0]):
                if j != ph and D0[ph, j] > 0:
                    nxt = list(phases); nxt[k] = j
                    out.append((self._state((self.clock_index[(e, tuple(nxt))], x)), (), float(D0[ph, j]), False))
            done = float(D1[ph].sum())
            if done > 0:
                fire(h, done)
        return out

    def node_states(self):
        return self._stage_nets()[0].node_states()

    def node_row(self, s, node):
        c, x = self.state_list[s]
        return self._stage_nets()[self.clocks[c][0]].node_row(x, node)

    def node_state_label(self, s, isf):
        c, x = self.state_list[s]
        e = self.clocks[c][0]
        return self._stage_nets()[e].node_state_label(x, isf)

    def stage_of(self, s):
        return self.clocks[self.state_list[s][0]][0]


class _EnvVanishing:
    """Membership view: (clock, x) is vanishing when x is vanishing in its stage."""

    def __init__(self, emb):
        self._emb = emb

    def __contains__(self, s):
        c, x = self._emb.state_list[s]
        e = self._emb.clocks[c][0]
        return x in self._emb._stage_nets()[e].vanishing

    def __bool__(self):
        return any(bool(net.vanishing) for net in self._emb._stage_nets())

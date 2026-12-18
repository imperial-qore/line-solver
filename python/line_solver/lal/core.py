"""Small LAL parser and labelled finite CTMC compiler.

A synchronised active transition is blocked when any passive partner has no
matching transition. Passive alternatives use positive weights, normalised
within each partner's current state. Unsynchronised active actions are local.

Immediate actions fire in zero time with maximal progress: in a state where any
immediate event is enabled only the immediate events of the highest priority
fire, chosen in proportion to their weights, and such VANISHING states are
eliminated by stochastic complementation in ``compile_model``. Rates and
weights may be callables of the joint state (functional rates). Agents may be
embedded LINE models (``embed.py``), whose events carry ``NodeEvent`` keys.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
import math
import re

import numpy as np

_TOKEN = re.compile(r'\s+|\#[^\n]*|->|-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z_][A-Za-z_0-9]*|[{}\[\]():;,=.<>]')


class StateSpaceLimitError(ValueError):
    """Finite-state compilation exceeded a configured resource limit."""

@dataclass(frozen=True)
class Transition:
    source: object
    action: str
    role: str            # 'active' (rate), 'passive' (weight) or 'immediate' (weight)
    value: object        # float, or a callable of the joint-state view
    target: object
    priority: int = 0    # immediate actions only: higher fires first
    label: str | None = None  # user alias of the event label

@dataclass
class Agent:
    name: str
    states: list
    initial: str
    transitions: list
    initial_distribution: tuple | None = None
    unbounded_queue: bool = False
    unbounded_initial: int | None = None
    queue_info: dict | None = None
    embedded: object | None = None   # an embed.EmbeddedNetwork, whose states are global state indices
    discrete: bool = False           # a discrete-time agent (an embedded MarkovChain)

@dataclass
class Model:
    agents: dict
    syncs: list
    min_syncs: list = field(default_factory=list)
    # (embedded agent name, NodeEvent pattern, passive endpoints): hand passives
    # joining every event of that embedded agent that carries a matching key
    ext_syncs: list = field(default_factory=list)
    hidden: frozenset = frozenset()          # labels removed from the action tables
    rewards: dict = field(default_factory=dict)  # name -> callable of the joint-state view

@dataclass
class Compiled:
    states: list
    initial: int
    generator: np.ndarray
    events: dict
    initial_distribution: np.ndarray | None = None
    vanishing_eliminated: int = 0


@dataclass(frozen=True)
class Event:
    """One enabled joint event: successor, labels, rate (weight if immediate)."""
    target: tuple
    labels: tuple
    rate: float
    immediate: bool = False
    priority: int = 0


class StateView:
    """Read-only mapping from agent name to its local state, for functional rates.

    An embedded agent maps to its global state index; ``view.node(agent, name)``
    returns the state row of one of its node agents.
    """
    __slots__ = ('_index', '_state', '_model')

    def __init__(self, index, state, model):
        self._index, self._state, self._model = index, state, model

    def __getitem__(self, name):
        return self._state[self._index[name]]

    def __contains__(self, name):
        return name in self._index

    def node(self, agent, node):
        """State row of a node of an embedded LINE model, as in LINE's state space."""
        emb = self._model.agents[agent].embedded
        sn, ind, row = emb.node_row(self._state[self._index[agent]], node)
        return row

    def jobs(self, agent, node, jobclass=None):
        """Jobs at a node of an embedded LINE model: total, or of one class (object or name)."""
        from ..api.state.marginal import toMarginal
        emb = self._model.agents[agent].embedded
        sn, ind, row = emb.node_row(self._state[self._index[agent]], node)
        _, nir, _, _ = toMarginal(sn, ind, np.atleast_2d(row))
        nir = np.atleast_2d(nir)[0]
        if jobclass is None:
            return float(nir.sum())
        name = jobclass if isinstance(jobclass, str) else (
            jobclass.get_name() if hasattr(jobclass, 'get_name') else jobclass.name)
        return float(nir[list(sn.classnames).index(name)])

class Parser:
    def __init__(self, source):
        self.tokens = []
        pos = 0
        while pos < len(source):
            m = _TOKEN.match(source, pos)
            if not m:
                line = source.count('\n', 0, pos) + 1
                raise ValueError(f'Unexpected character at line {line}: {source[pos]!r}')
            s = m.group()
            if not s.isspace() and not s.startswith('#'):
                self.tokens.append((s, source.count('\n', 0, pos) + 1))
            pos = m.end()
        self.i = 0
        self.params = {}

    def peek(self):
        return self.tokens[self.i][0] if self.i < len(self.tokens) else None

    def take(self, expected=None):
        if self.i == len(self.tokens):
            raise ValueError(f'Unexpected end of input; expected {expected or "token"}')
        tok, line = self.tokens[self.i]
        if expected is not None and tok != expected:
            raise ValueError(f'Line {line}: expected {expected!r}, got {tok!r}')
        self.i += 1
        return tok

    def name(self):
        value = self.take()
        if not re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*', value):
            raise ValueError(f'Expected identifier, got {value!r}')
        return value

    def number(self):
        value = self.take()
        try:
            n = float(value)
        except ValueError:
            if value not in self.params:
                raise ValueError(f'Unknown parameter {value!r}') from None
            n = self.params[value]
        if not math.isfinite(n) or n <= 0:
            raise ValueError('Rates and weights must be finite and positive')
        return n

    def endpoint(self):
        a = self.name(); self.take('.'); return a, self.name()

    def parse(self):
        agents, syncs, min_syncs = {}, [], []
        while self.peek() is not None:
            kind = self.take()
            if kind == 'param':
                name = self.name(); self.take('='); value = self.number(); self.take(';')
                if name in self.params: raise ValueError(f'Duplicate parameter {name}')
                self.params[name] = value
            elif kind == 'agent':
                name = self.name(); self.take('{')
                self.take('state')
                states = [self.name()]
                while self.peek() == ',': self.take(','); states.append(self.name())
                self.take(';'); self.take('initial')
                distribution = None
                if self.peek() == '[':
                    # initial [p_0, ..., p_n]: a distribution over the declared states, in order
                    self.take('['); distribution = []
                    while True:
                        distribution.append(float(self.take()))
                        if self.peek() != ',': break
                        self.take(',')
                    self.take(']')
                    if len(distribution) != len(states):
                        raise ValueError(f'initial distribution of {name} needs one probability per state')
                    initial = states[next((i for i, p in enumerate(distribution) if p > 0), 0)]
                else:
                    initial = self.name()
                self.take(';')
                transitions = []
                while self.peek() != '}':
                    source = self.name(); self.take(':'); self.take('('); action = self.name(); self.take(',')
                    role = self.take()
                    priority = 0
                    if role == 'rate': self.take('='); value = self.number(); role = 'active'
                    elif role == 'passive':
                        value = 1.0
                        if self.peek() == ',': self.take(','); self.take('weight'); self.take('='); value = self.number()
                    elif role == 'immediate':
                        # s: (a, immediate[, weight = w][, priority = p]) -> t;
                        value = 1.0
                        while self.peek() == ',':
                            self.take(',')
                            key = self.take()
                            self.take('=')
                            if key == 'weight':
                                value = self.number()
                            elif key == 'priority':
                                raw = self.take()
                                if not re.fullmatch(r'-?\d+', raw):
                                    raise ValueError('priority must be an integer')
                                priority = int(raw)
                            else:
                                raise ValueError(f'Unknown immediate attribute {key!r}')
                    else: raise ValueError(f'Unknown action role {role!r}')
                    self.take(')'); self.take('->'); target = self.name(); self.take(';')
                    transitions.append(Transition(source, action, role, value, target, priority))
                self.take('}')
                if name in agents: raise ValueError(f'Duplicate agent {name}')
                if len(set(states)) != len(states) or initial not in states: raise ValueError(f'Invalid states or initial state in {name}')
                if any(t.source not in states or t.target not in states for t in transitions): raise ValueError(f'Unknown state in {name}')
                agents[name] = Agent(name, states, initial, transitions,
                                     None if distribution is None else tuple(distribution))
            elif kind == 'system':
                self.take('{')
                while self.peek() != '}':
                    kind = self.take()
                    if kind == 'synchronize_min':
                        active = [self.endpoint()]
                        while self.peek() == ',':
                            self.take(','); active.append(self.endpoint())
                        partners = []
                        if self.peek() == '->':
                            self.take('->'); partners.append(self.endpoint())
                            while self.peek() == ',':
                                self.take(','); partners.append(self.endpoint())
                        self.take(';')
                        min_syncs.append((tuple(active), tuple(partners)))
                        continue
                    if kind != 'synchronize':
                        raise ValueError(f'Unknown synchronization {kind!r}')
                    a = self.endpoint(); self.take('->')
                    partners = [self.endpoint()]
                    while self.peek() == ',':
                        self.take(','); partners.append(self.endpoint())
                    self.take(';')
                    syncs.append((a, partners[0] if len(partners) == 1 else tuple(partners)))
                self.take('}')
            else: raise ValueError(f'Unknown declaration {kind!r}')
        model = Model(agents, syncs, min_syncs)
        validate_model(model, allow_unbounded=True)
        return model

def _is_node_event(action):
    return not isinstance(action, str)


def _endpoint_name(ep):
    agent, action = ep
    return f'{agent}.{action}' if isinstance(action, str) else str(action)


def _transition_label(agent_name, t):
    """Primary label of a transition (its first label when it carries several)."""
    if isinstance(t.label, tuple):
        return t.label[0]
    return t.label or f'{agent_name}.{t.action}'


def _transition_labels(agent_name, t):
    """All labels of a transition: a tuple label credits one firing to each."""
    if isinstance(t.label, tuple):
        return t.label
    return (t.label or f'{agent_name}.{t.action}',)


def validate_model(model, *, allow_unbounded=False):
    """Validate the common agent model used by both frontends."""
    agents, syncs = model.agents, model.syncs
    if not agents: raise ValueError('At least one agent is required')
    for name, agent in agents.items():
        if agent.embedded is not None:
            if name != agent.name:
                raise ValueError(f'Invalid embedded agent name {name}')
            continue
        if agent.unbounded_queue and not allow_unbounded:
            from ..api.io.errors import LineUnsupportedError
            raise LineUnsupportedError('This method requires finite agents; the composition contains an unbounded queue.',
                                       error_id='LINE:unsupported:Model')
        if name != agent.name or not agent.states or len(set(agent.states)) != len(agent.states) or agent.initial not in agent.states:
            raise ValueError(f'Invalid states or initial state in {name}')
        if agent.initial_distribution is not None:
            p = np.asarray(agent.initial_distribution, dtype=float)
            if (p.shape != (len(agent.states),) or not np.all(np.isfinite(p)) or
                    np.any(p < 0) or not np.isclose(p.sum(), 1.0, rtol=0, atol=1e-12)):
                raise ValueError(f'Invalid initial distribution in {name}')
        for t in agent.transitions:
            if t.source not in agent.states or t.target not in agent.states:
                raise ValueError(f'Unknown state in {name}')
            if t.role not in ('active', 'passive', 'immediate'):
                raise ValueError(f'Unknown action role {t.role!r}')
            if callable(t.value):
                continue
            if (not math.isfinite(t.value) or t.value < 0 or
                    (t.role in ('passive', 'immediate') and t.value == 0)):
                raise ValueError('Rates must be finite and nonnegative; passive and immediate weights must be positive')

    def roles(ep):
        agent = agents[ep[0]]
        if agent.embedded is not None:
            return None
        return {t.role for t in agent.transitions if t.action == ep[1]}

    if any(a.discrete for a in agents.values()):
        if len(agents) != 1 or syncs or model.min_syncs or model.ext_syncs:
            from ..api.io.errors import LineUnsupportedError
            raise LineUnsupportedError('a discrete-time agent (MarkovChain) must be the only part of its '
                                       'composition: LINE has no composition of DTMCs.',
                                       error_id='LINE:unsupported:Model')
    used_active, used_passive = set(), set()
    for a, passive in syncs:
        partners = passive_endpoints(passive)
        endpoints = [a, *partners]
        if (not partners or any(ep[0] not in agents for ep in endpoints) or
                len({ep[0] for ep in endpoints}) != len(endpoints)):
            raise ValueError('Synchronization requires distinct known agents')
        if a in used_active or a in used_passive or any(p in used_active for p in partners):
            raise ValueError('An endpoint can participate in only one synchronization')
        used_active.add(a)
        used_passive.update(partners)
        r = roles(a)
        if r is None:
            raise ValueError(f'{_endpoint_name(a)}: an embedded node action cannot drive a hand-agent '
                             'synchronization; synchronize the node key with hand passives instead')
        if not r or not r <= {'active', 'immediate'} or len(r) != 1:
            raise ValueError(f'{a} must have only active transitions')
        for b in partners:
            rb = roles(b)
            if rb is None:
                if not _is_node_event(b[1]):
                    raise ValueError(f'{b} is not an action of the embedded agent {b[0]}')
                agents[b[0]].embedded.check_injection(b[1])
                continue
            if not rb or rb != {'passive'}:
                raise ValueError(f'{b} must have only passive transitions')
    for active, passive in model.min_syncs:
        endpoints = [*active, *passive]
        if len(active) < 2:
            raise ValueError('minimum synchronization requires at least two active endpoints')
        if any(ep in used_active or ep in used_passive for ep in endpoints) or len(set(endpoints)) != len(endpoints):
            raise ValueError('An endpoint can participate in only one synchronization')
        if any(ep[0] not in agents for ep in endpoints) or len({ep[0] for ep in endpoints}) != len(endpoints):
            raise ValueError('Synchronization requires distinct known agents')
        if any(agents[ep[0]].embedded is not None for ep in endpoints):
            from ..api.io.errors import LineUnsupportedError
            raise LineUnsupportedError('synchronize_min cannot take an embedded node action: it would retime '
                                       "LINE's own event.", error_id='LINE:unsupported:Synchronization')
        used_active.update(active)
        used_passive.update(passive)
        for ep, role in [*((a, 'active') for a in active), *((p, 'passive') for p in passive)]:
            ts = [t for t in agents[ep[0]].transitions if t.action == ep[1]]
            if not ts or any(t.role != role for t in ts):
                raise ValueError(f'{ep} must have only {role} transitions')
    for agent_name, pattern, partners in model.ext_syncs:
        if agent_name not in agents or agents[agent_name].embedded is None:
            raise ValueError(f'{agent_name} is not an embedded agent')
        if not partners or any(p[0] not in agents for p in partners) or \
                len({agent_name, *(p[0] for p in partners)}) != len(partners) + 1:
            raise ValueError('Synchronization requires distinct known agents')
        for b in partners:
            if roles(b) != {'passive'}:
                raise ValueError(f'{b} must have only passive transitions')
        used_passive.update(partners)
    for agent in agents.values():
        if agent.embedded is not None:
            continue
        for t in agent.transitions:
            if t.role == 'passive' and (agent.name, t.action) not in used_passive:
                raise ValueError(f'Unconnected passive action {agent.name}.{t.action}')

def passive_endpoints(value):
    """Normalize a legacy pairwise endpoint or a tuple of passive endpoints."""
    if len(value) == 2 and isinstance(value[0], str):
        return (value,)
    return tuple(value)

def parse(source):
    """Parse LAL source, raising ValueError on invalid input."""
    return Parser(source).parse()

def _value(value, view):
    return float(value(view)) if callable(value) else value


def model_features(model):
    """Features of a model that only the extended kernel interprets."""
    features = set()
    for agent in model.agents.values():
        if agent.embedded is not None:
            features.add('embedded')
            continue
        for t in agent.transitions:
            if t.role == 'immediate':
                features.add('immediate')
            if callable(t.value):
                features.add('functional')
            if isinstance(t.label, tuple):
                features.add('multilabel')
    if model.ext_syncs:
        features.add('embedded')
    return features


def event_labels(model):
    """Ordered event labels: hand active/immediate labels, then embedded node keys."""
    min_members = {ep for active, _ in model.min_syncs for ep in active}
    min_heads = {active[0] for active, _ in model.min_syncs}
    labels = []
    injected = [ep[1] for _, p in model.syncs for ep in passive_endpoints(p) if _is_node_event(ep[1])]
    for name, agent in model.agents.items():
        if agent.embedded is not None:
            labels.extend(agent.embedded.labels)
            labels.extend(k for k in injected if k.model == agent.embedded.prefix)
            continue
        for t in agent.transitions:
            if t.role in ('active', 'immediate') and ((name, t.action) not in min_members or (name, t.action) in min_heads):
                labels.extend(_transition_labels(name, t))
    return list(dict.fromkeys(labels))


def events(model):
    """Return event labels and a lazy iterator of enabled ``Event`` records."""
    validate_model(model)
    names = list(model.agents)
    indices = {name: i for i, name in enumerate(names)}
    sync = {a: passive_endpoints(b) for a, b in model.syncs}
    min_members = {ep for active, _ in model.min_syncs for ep in active}
    labels = event_labels(model)
    ext = {}
    for agent_name, pattern, partners in model.ext_syncs:
        ext.setdefault(agent_name, []).append((pattern, tuple(partners)))

    def passive_choices(state, view, partners):
        out = []
        for other, action in partners:
            pi = indices[other]
            emb = model.agents[other].embedded
            if emb is not None:
                out.append([(pi, ns, p) for ns, p in emb.inject(state[pi], action)])
                continue
            candidates = [(p, _value(p.value, view)) for p in model.agents[other].transitions
                          if p.role == 'passive' and p.action == action and p.source == state[pi]]
            candidates = [(p, w) for p, w in candidates if w > 0]
            total = sum(w for _, w in candidates)
            out.append([(pi, p.target, w / total) for p, w in candidates] if total else [])
        return out

    def outgoing(state):
        view = StateView(indices, state, model)
        for name, agent in model.agents.items():
            ai = indices[name]
            if agent.embedded is not None:
                emb = agent.embedded
                joins = ext.get(name, ())
                for ns, keys, rate, immediate in emb.outgoing(state[ai]):
                    partners = [ep for pattern, eps in joins if any(emb.matches(k, pattern) for k in keys)
                                for ep in eps]
                    for choice in product(*passive_choices(state, view, partners)):
                        target = list(state); target[ai] = ns
                        for pi, after, _ in choice:
                            target[pi] = after
                        yield Event(tuple(target), keys, rate * math.prod(c[2] for c in choice), immediate, 0)
                continue
            timed = []   # (priority, events) of this agent's timed actions, for the priority rule
            for t in agent.transitions:
                if t.role not in ('active', 'immediate') or t.source != state[ai]:
                    continue
                endpoint = (name, t.action)
                if endpoint in min_members:
                    continue
                rate = _value(t.value, view)
                if rate <= 0:
                    continue
                choices = product(*passive_choices(state, view, sync[endpoint])) if endpoint in sync else [()]
                tlabels = _transition_labels(name, t)
                if endpoint in sync:
                    # an injected arrival is also the node's own ARV event
                    tlabels = tlabels + tuple(ep[1] for ep in sync[endpoint] if _is_node_event(ep[1]))
                evs = []
                for choice in choices:
                    target = list(state); target[ai] = t.target
                    for pi, after, _ in choice:
                        target[pi] = after
                    evs.append(Event(tuple(target), tlabels, rate * math.prod(c[2] for c in choice),
                                     t.role == 'immediate', t.priority))
                if t.role == 'immediate':
                    yield from evs
                elif evs:
                    timed.append((t.priority, evs))
            # Priorities on timed actions: a timed action of an agent is disabled
            # while a timed action of the same agent with a higher priority is
            # enabled (e.g. preemptive priority service of one server).
            if timed:
                top = max(p for p, _ in timed)
                for p, evs in timed:
                    if p == top:
                        yield from evs
        for active, passive in model.min_syncs:
            choices, totals = [], []
            for other, action in (*active, *passive):
                pi = indices[other]
                role = 'active' if (other, action) in active else 'passive'
                candidates = [(p, _value(p.value, view)) for p in model.agents[other].transitions
                              if p.role == role and p.action == action and p.source == state[pi]]
                candidates = [(p, w) for p, w in candidates if w > 0]
                total = sum(w for _, w in candidates)
                if role == 'active':
                    totals.append(total)
                choices.append([(pi, p.target, w / total) for p, w in candidates] if total else [])
            rate = min(totals)
            if rate == 0:
                continue
            head = model.agents[active[0][0]]
            head_t = next(t for t in head.transitions if t.action == active[0][1])
            label = _transition_label(active[0][0], head_t)
            for choice in product(*choices):
                target = list(state)
                for pi, after, _ in choice:
                    target[pi] = after
                yield Event(tuple(target), (label,), rate * math.prod(c[2] for c in choice))

    return labels, outgoing


def selected(events_list, vanishing=False):
    """Apply maximal progress and immediate priorities to the enabled events."""
    imm = [e for e in events_list if e.immediate]
    if not imm:
        return events_list
    top = max(e.priority for e in imm)
    return [e for e in imm if e.priority == top]


def event_kernel(model):
    """Return event labels and a lazy joint-state transition iterator.

    The legacy interface of the timed finite kernel, yielding
    ``(target, label, rate)``. Models with immediate actions or embedded LINE
    objects need the extended ``events`` interface and are refused here, so a
    solver path built on this kernel cannot silently misread them.
    """
    features = model_features(model) & {'immediate', 'embedded', 'multilabel'}
    if features:
        from ..api.io.errors import LineUnsupportedError
        raise LineUnsupportedError(
            f'this LAL method supports only timed hand-declared agents; the composition uses '
            f'{", ".join(sorted(features))} actions.', error_id='LINE:unsupported:Model')
    labels, outgoing_full = events(model)

    def outgoing(state, include=None):
        for e in outgoing_full(state):
            if include is not None and e.labels[0] not in include:
                continue
            yield e.target, e.labels[0], e.rate

    return labels, outgoing


def compile_model(model, *, reachable_only=False, max_states=None, max_dense_bytes=None):
    """Compile the finite state space and labelled event matrices.

    Matrices contain nonnegative event rates, including observable self-events.
    The generator excludes those self-events, as they do not change CTMC state.
    Vanishing states (an immediate event enabled, or a vanishing state of an
    embedded LINE model) are eliminated by stochastic complementation: the
    generator and the label matrices are returned over the tangible states, and
    each label matrix credits the firings made inside vanishing excursions to
    the tangible state the excursion started from and the one it ends in.
    """
    validate_model(model)
    labels, outgoing = events(model)
    features = model_features(model)
    if 'embedded' in features and not reachable_only:
        reachable_only = True
    limit_note = ''
    if reachable_only and max_dense_bytes is not None:
        # Enumeration stops at the largest space whose dense matrices fit, so
        # the byte limit refuses a model before, not after, enumerating it.
        dense_cap = max(1, math.isqrt(int(max_dense_bytes // (8 * (len(labels) + 4)))))
        if max_states is None or dense_cap < max_states:
            max_states = dense_cap
            limit_note = f' (set by the dense matrix storage limit of {max_dense_bytes} bytes)'
    names = list(model.agents)
    choices = []
    for name in names:
        agent = model.agents[name]
        if agent.embedded is not None:
            choices.append([(agent.embedded.initial, 1.0)])
        elif agent.initial_distribution is None:
            choices.append([(agent.initial, 1.0)])
        else:
            choices.append([(state, float(p)) for state, p in zip(agent.states, agent.initial_distribution) if p > 0])
    if reachable_only and max_states is not None and math.prod(map(len, choices)) > max_states:
        raise StateSpaceLimitError(f'initial support exceeds reachable state space limit {max_states}{limit_note}')
    initial_states = [(tuple(x[0] for x in item), math.prod(x[1] for x in item)) for item in product(*choices)]

    vanishing_parts = [(i, model.agents[n].embedded.vanishing) for i, n in enumerate(names)
                       if model.agents[n].embedded is not None and model.agents[n].embedded.vanishing]

    def enabled(state):
        evs = [e for e in outgoing(state) if e.rate > 0]
        is_vanishing = any(e.immediate for e in evs) or any(state[i] in v for i, v in vanishing_parts)
        return (selected(evs) if is_vanishing else evs), is_vanishing

    if reachable_only:
        if max_states is not None and len(initial_states) > max_states:
            raise StateSpaceLimitError(f'reachable state space exceeds limit {max_states}{limit_note}')
        states = [state for state, _ in initial_states]
        lookup = {state: i for i, state in enumerate(states)}
        out, vanish = [], []
        k = 0
        while k < len(states):
            evs, is_v = enabled(states[k])
            out.append(evs); vanish.append(is_v)
            for e in evs:
                if e.target not in lookup:
                    if max_states is not None and len(states) >= max_states:
                        raise StateSpaceLimitError(f'reachable state space exceeds limit {max_states}{limit_note}')
                    lookup[e.target] = len(states)
                    states.append(e.target)
            k += 1
    else:
        states = list(product(*(model.agents[n].states for n in names)))
        lookup = {s: i for i, s in enumerate(states)}
        out, vanish = [], []
        for state in states:
            evs, is_v = enabled(state)
            out.append(evs); vanish.append(is_v)
    n = len(states)
    estimate = n * n * 8 * (len(labels) + 4)
    if max_dense_bytes is not None and estimate > max_dense_bytes:
        raise StateSpaceLimitError(f'estimated dense matrix storage is {estimate} bytes; limit is {max_dense_bytes}')
    initial_distribution = np.zeros(n)
    for state, probability in initial_states:
        initial_distribution[lookup[state]] += probability
    # Retain declared labels even when an action is disabled in every state.
    ev = {label: np.zeros((n, n)) for label in labels}
    allrates = np.zeros((n, n))
    for i in range(n):
        for e in out[i]:
            j = lookup[e.target]
            allrates[i, j] += e.rate
            for label in e.labels:
                ev[label][i, j] += e.rate
    vanish = np.asarray(vanish, dtype=bool)
    if not vanish.any():
        q = allrates.copy()
        np.fill_diagonal(q, 0.0)
        np.fill_diagonal(q, -q.sum(axis=1))
        return Compiled(states, lookup[initial_states[0][0]], q, ev, initial_distribution)
    return _complement(states, ev, allrates, vanish, initial_distribution)


def _complement(states, ev, allrates, vanish, initial_distribution):
    """Eliminate the vanishing states by stochastic complementation."""
    T = np.flatnonzero(~vanish)
    V = np.flatnonzero(vanish)
    if T.size == 0:
        from ..api.io.errors import LineUnsupportedError
        raise LineUnsupportedError('every reachable state is vanishing: the immediate actions never let time advance.',
                                   error_id='LINE:unsupported:Model')
    off = allrates.copy()
    np.fill_diagonal(off, 0.0)
    qvv = off[np.ix_(V, V)] - np.diag(off[V].sum(axis=1))
    try:
        absorb = np.linalg.solve(-qvv, off[np.ix_(V, T)])          # N Q_VT: exit law into T
        entry = np.linalg.solve(-qvv.T, off[np.ix_(T, V)].T).T     # Q_TV N
    except np.linalg.LinAlgError:
        absorb = None
    if absorb is None or not np.allclose(absorb.sum(axis=1), 1.0, atol=1e-8):
        from ..api.io.errors import LineUnsupportedError
        raise LineUnsupportedError('the immediate actions form a cycle that never returns to a tangible state.',
                                   error_id='LINE:unsupported:Model')
    q = off[np.ix_(T, T)] + off[np.ix_(T, V)] @ absorb
    np.fill_diagonal(q, 0.0)
    np.fill_diagonal(q, -q.sum(axis=1))
    events = {}
    for label, r in ev.items():
        events[label] = (r[np.ix_(T, T)] + r[np.ix_(T, V)] @ absorb + entry @ r[np.ix_(V, T)]
                         + entry @ r[np.ix_(V, V)] @ absorb)
    p0 = initial_distribution[T] + initial_distribution[V] @ absorb
    tangible = [states[i] for i in T]
    initial = int(np.flatnonzero(p0 > 0)[0])
    return Compiled(tangible, initial, q, events, p0, int(V.size))

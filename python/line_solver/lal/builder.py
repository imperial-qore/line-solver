"""Programmatic construction of LAL agents and their composition.

Finite agents share the event semantics of the file parser. Structured
unbounded queues are analyzed by compatible methods such as SolverMAM; they
are not represented as finite NetworkStruct objects.
"""
from dataclasses import dataclass
import math
import re

import numpy as np

from .core import Agent as _AgentRecord, Model, Transition, compile_model, parse, validate_model, passive_endpoints


def _identifier(value, kind):
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*', value):
        raise ValueError(f'{kind} must be a valid LAL identifier')
    return value


@dataclass(frozen=True)
class ActionRef:
    """A named action belonging to a particular agent instance."""
    agent: 'Agent'
    name: str


@dataclass(frozen=True)
class NodeRef:
    """An action of a node of an embedded LINE model.

    ``key`` is the ``embed.NodeEvent`` ``(node, EventType, class | mode)``;
    ``part`` is the name of the embedded agent that owns the node.
    """
    part: str
    key: object


class Agent:
    """An agent with active, weighted passive and immediate transitions.

    Declare its states either by name (``states=[...]``, ``initial=...``) and
    add transitions with ``active``/``passive``/``immediate``, or by typed
    variables (``vars={'n': range(0, 6), ...}``, ``initial={'n': 0, ...}``) and
    add guarded commands with ``command``; the local state is then the tuple of
    variable values, enumerated from the initial valuation.
    """

    def __init__(self, name, *, states=None, initial, vars=None):
        self.name = _identifier(name, 'agent name')
        if vars is not None:
            if states is not None:
                raise ValueError('declare states or vars, not both')
            self._init_vars(vars, initial)
            return
        if states is None:
            raise ValueError('declare the agent states or its vars')
        if isinstance(states, (str, bytes)):
            raise ValueError('states must be a collection of state names')
        self._states = tuple(_identifier(s, 'state name') for s in states)
        if not self._states or len(set(self._states)) != len(self._states):
            raise ValueError('states must be nonempty and unique')
        if initial not in self._states:
            raise ValueError('initial state must belong to the agent')
        self._initial = initial
        self._initial_distribution = None
        self._transitions = []

    def _add(self, source, action, value, target, role, priority=0, label=None):
        _identifier(action, 'action name')
        if source not in self._states or target not in self._states:
            raise ValueError(f'Unknown state in {self.name}')
        if label is not None and (not isinstance(label, str) or not label):
            raise ValueError('an action label must be a nonempty string')
        if callable(value):
            # functional rate or weight: a callable of the joint-state view
            # (core.StateView); its values are checked where it is evaluated
            pass
        else:
            try:
                value = float(value)
            except (TypeError, ValueError) as exc:
                raise ValueError('Rates and weights must be finite and positive') from exc
            if not math.isfinite(value) or value <= 0:
                raise ValueError('Rates and weights must be finite and positive')
        if not isinstance(priority, (int, np.integer)) or isinstance(priority, bool):
            raise ValueError('priority must be an integer')
        self._transitions.append(Transition(source, action, role, value, target, int(priority), label))
        return self

    def active(self, source, action, *, rate, target, label=None, priority=0):
        """Add a timed action at ``rate`` (a number, or a callable of the joint state).

        ``priority`` orders the timed actions of this agent: an action is
        disabled while one of the same agent with a higher priority is enabled.
        """
        return self._add(source, action, rate, target, 'active', priority=priority, label=label)

    def passive(self, source, action, *, target, weight=1.0):
        """Add a passive reaction, chosen in proportion to ``weight`` among the enabled ones."""
        return self._add(source, action, weight, target, 'passive')

    def immediate(self, source, action, *, target, weight=1.0, priority=0, label=None):
        """Add a zero-time action.

        Immediate actions have maximal progress: in a state where any is
        enabled, only those of the highest ``priority`` fire, chosen in
        proportion to ``weight``, and timed actions wait. The vanishing states
        this creates are eliminated by the solvers.
        """
        return self._add(source, action, weight, target, 'immediate', priority=priority, label=label)

    def action(self, name):
        _identifier(name, 'action name')
        if not any(t.action == name for t in self._transitions) and \
                not any(c[0] == name for c in getattr(self, '_commands', ())):
            raise ValueError(f'Unknown action {self.name}.{name}')
        return ActionRef(self, name)

    def set_initial_distribution(self, distribution):
        """Start the agent from a law over its states: a dict ``{state: p}`` or a vector in state order."""
        if getattr(self, '_vars', None) is not None:
            raise ValueError('a typed-variable agent starts from its initial valuation')
        if isinstance(distribution, dict):
            if set(distribution) - set(self._states):
                raise ValueError(f'unknown state in the initial distribution of {self.name}')
            distribution = [float(distribution.get(s, 0.0)) for s in self._states]
        p = np.asarray(distribution, dtype=float).ravel()
        if (p.shape != (len(self._states),) or not np.all(np.isfinite(p)) or np.any(p < 0)
                or not np.isclose(p.sum(), 1.0, rtol=0, atol=1e-12)):
            raise ValueError(f'the initial distribution of {self.name} must be a probability vector over its states')
        self._initial_distribution = tuple(float(x) for x in p)
        self._initial = self._states[int(np.flatnonzero(p > 0)[0])]
        return self

    # --------------------------------------------------- typed variables
    def _init_vars(self, variables, initial):
        if not isinstance(variables, dict) or not variables:
            raise ValueError('vars must map variable names to finite domains')
        self._vars = []
        for var, domain in variables.items():
            _identifier(var, 'variable name')
            values = tuple(domain)
            if not values or len(set(values)) != len(values):
                raise ValueError(f'variable {var} needs a nonempty domain of distinct values')
            try:
                hash(values)
            except TypeError:
                raise ValueError(f'the values of variable {var} must be hashable') from None
            self._vars.append((var, values))
        if not isinstance(initial, dict) or set(initial) != {v for v, _ in self._vars}:
            raise ValueError('initial must give a value to every variable')
        for var, values in self._vars:
            if initial[var] not in values:
                raise ValueError(f'initial value of {var} is outside its domain')
        self._initial_vars = tuple(initial[v] for v, _ in self._vars)
        self._commands = []
        self._states = None
        self._initial = None
        self._initial_distribution = None
        self._transitions = []

    def command(self, action, *, role='active', rate=None, weight=None, guard=None, update=None,
                priority=0, label=None):
        """Add a guarded command to a typed-variable agent.

        ``guard(v)`` and ``update(v)`` take the dict of the agent's variables;
        ``update`` returns the variables it changes (a dict). A command is
        disabled where its guard is false or its update leaves a domain. The
        rate (role ``active``) or weight (``passive``/``immediate``) is a
        number, a callable ``f(v)`` of the local variables, or a callable
        ``f(v, view)`` that also reads other agents through the joint-state
        view (a functional rate).
        """
        if getattr(self, '_vars', None) is None:
            raise ValueError('command() applies to agents declared with vars; use active/passive/immediate')
        _identifier(action, 'action name')
        if role not in ('active', 'passive', 'immediate'):
            raise ValueError("role must be 'active', 'passive' or 'immediate'")
        value = rate if role == 'active' else weight
        if value is None:
            value = 1.0 if role != 'active' else None
        if value is None:
            raise ValueError('an active command needs a rate')
        self._commands.append((action, role, value, guard, update, int(priority), label))
        return self

    def _expand_vars(self):
        """Enumerate the reachable valuations and expand commands into transitions."""
        import inspect
        names = [v for v, _ in self._vars]
        domains = {v: set(values) for v, values in self._vars}

        def as_dict(state):
            return dict(zip(names, state))

        def successors(state):
            v = as_dict(state)
            for action, role, value, guard, update, priority, label in self._commands:
                if guard is not None and not guard(dict(v)):
                    continue
                changes = update(dict(v)) if update is not None else {}
                if changes is None:
                    changes = {}
                if not isinstance(changes, dict) or set(changes) - set(names):
                    raise ValueError(f'the update of {self.name}.{action} must return a dict of its variables')
                nxt = dict(v); nxt.update(changes)
                if any(nxt[n] not in domains[n] for n in names):
                    continue
                if callable(value):
                    nargs = len(inspect.signature(value).parameters)
                    if nargs >= 2:
                        local = dict(v)
                        val = (lambda f, loc: (lambda view: f(loc, view)))(value, local)
                    else:
                        val = float(value(dict(v)))
                        if not math.isfinite(val) or val < 0:
                            raise ValueError(f'{self.name}.{action}: rates and weights must be finite and nonnegative')
                        if val == 0:
                            continue
                else:
                    val = float(value)
                yield Transition(state, action, role, val, tuple(nxt[n] for n in names), priority, label)

        states, seen, transitions = [self._initial_vars], {self._initial_vars}, []
        k = 0
        while k < len(states):
            for t in successors(states[k]):
                transitions.append(t)
                if t.target not in seen:
                    seen.add(t.target)
                    states.append(t.target)
            k += 1
        return states, transitions

    @classmethod
    def array(cls, prototype, n):
        """Return ``n`` copies of ``prototype`` named ``<name>_0`` ... ``<name>_{n-1}``."""
        import copy
        if not isinstance(prototype, Agent):
            raise ValueError('array() replicates an Agent')
        if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
            raise ValueError('n must be a positive integer')
        copies = []
        for i in range(int(n)):
            clone = copy.deepcopy(prototype)
            clone.name = _identifier(f'{prototype.name}_{i}', 'agent name')
            clone._transitions = [Transition(t.source, t.action, t.role, t.value, t.target, t.priority,
                                             None if t.label is None else f'{t.label}[{i}]')
                                  for t in clone._transitions]
            if getattr(clone, '_commands', None):
                clone._commands = [c[:6] + (None if c[6] is None else f'{c[6]}[{i}]',) for c in clone._commands]
            copies.append(clone)
        return copies

    def _record(self):
        if getattr(self, '_vars', None) is not None:
            states, transitions = self._expand_vars()
            return _AgentRecord(self.name, states, self._initial_vars, transitions)
        unbounded = bool(getattr(self, '_unbounded_queue', False))
        if unbounded and (self._states, self._initial, tuple(self._transitions)) != self._unbounded_template:
            raise ValueError('Unbounded queue transitions cannot be modified directly.')
        queue_info = (dict(self._queue_info) if hasattr(self, '_queue_info') and
                      (self._states, self._initial, tuple(self._transitions)) == self._queue_template else None)
        return _AgentRecord(self.name, list(self._states), self._initial, list(self._transitions),
                            self._initial_distribution, unbounded,
                            getattr(self, '_unbounded_initial', None), queue_info,
                            discrete=bool(getattr(self, '_discrete', False)))


class Composition:
    """A collection of finite agents with atomic synchronizations.

    Agent changes are reflected on the next call to ``get_struct``; no derived
    matrices are cached. SolverAG can analyze bounded finite compositions using
    its explicit CTMC path.
    """

    def __init__(self, *parts, name='LAL'):
        from ..lang.network import Network
        if parts and isinstance(parts[0], str):
            if name != 'LAL':
                raise ValueError('specify the composition name only once')
            name, parts = parts[0], parts[1:]
        agents = [p for p in parts if isinstance(p, Agent)]
        if len({a.name for a in agents}) != len(agents):
            raise ValueError('Agent names must be unique within a composition')
        self._agents = tuple(agents)
        self.network = Network(name)
        self._syncs = []
        self._min_syncs = []
        self._ext_syncs = []
        self._embedded = {}
        self._hidden = set()
        self._rewards = {}
        for part in parts:
            if not isinstance(part, Agent):
                self.add(part)

    # ------------------------------------------------------------ embedding
    def add(self, model, *, prefix=None, cutoff=None):
        """Embed a LINE model; each of its nodes becomes an agent of the composition.

        ``model`` is a ``Network``, ``MarkovProcess``, ``MarkovChain``,
        ``Workflow``, ``Environment`` or ``LayeredNetwork``, or a LAL ``Agent``.
        Node actions are then named by ``action(node, EventType.X, jobclass)``.
        ``prefix`` names the embedded part (required when two parts would share
        node names); ``cutoff`` bounds open classes as in SolverCTMC. The model
        must be Markovian (``LINE:unsupported:NonMarkovian`` otherwise).
        """
        from .embed import embed_part
        if isinstance(model, Composition):
            if prefix is not None or cutoff is not None:
                raise ValueError('prefix and cutoff apply to embedded LINE models, not to compositions')
            names = {a.name for a in self._agents} | set(self._embedded)
            theirs = {a.name for a in model._agents} | set(model._embedded)
            if names & theirs:
                raise ValueError(f'nested composition repeats part names: {sorted(names & theirs)}')
            if self._embedded and model._embedded and (any(not p.prefix for p in self._embedded.values())
                                                       or any(not p.prefix for p in model._embedded.values())):
                raise ValueError('several embedded models need distinct prefix= values')
            self._agents += model._agents
            self._embedded.update(model._embedded)
            self._syncs += model._syncs
            self._min_syncs += model._min_syncs
            self._ext_syncs += model._ext_syncs
            self._hidden |= model._hidden
            self._rewards.update(model._rewards)
            return self
        if isinstance(model, Agent):
            if prefix is not None or cutoff is not None:
                raise ValueError('prefix and cutoff apply to embedded LINE models, not to agents')
            if any(a.name == model.name for a in self._agents) or model.name in self._embedded:
                raise ValueError('Agent names must be unique within a composition')
            self._agents += (model,)
            return self
        part = embed_part(model, prefix=prefix, cutoff=cutoff)
        if isinstance(part, Agent):
            if any(a.name == part.name for a in self._agents) or part.name in self._embedded:
                raise ValueError(f'a part named {part.name} is already in the composition; give a prefix')
            self._agents += (part,)
            return self
        _identifier(part.name, 'embedded model name (give prefix= when the model name is not an identifier)')
        if part.name in self._embedded or any(a.name == part.name for a in self._agents):
            raise ValueError(f'a part named {part.name} is already in the composition; give a distinct prefix')
        if self._embedded and not part.prefix:
            raise ValueError('several embedded models need distinct prefix= values')
        if self._embedded and any(not p.prefix for p in self._embedded.values()):
            raise ValueError('several embedded models need distinct prefix= values')
        self._embedded[part.name] = part
        return self

    def hide(self, *actions):
        """Make actions internal: they still occur, but leave the action tables.

        Each action is named as in ``getAvgAct`` (label, ``agent.action``,
        ``composition.action``); an open class hides the whole family.
        """
        from .tables import resolve_labels
        for action in actions:
            args = action if isinstance(action, tuple) else (action,)
            label, family = resolve_labels(self, *args)
            self._hidden.add(label + '[*]' if family else label)
        return self

    def setReward(self, name, fn):
        """Declare a state reward ``fn(view)``, read back with ``solver.getAvgReward()``.

        ``view[agent]`` is an agent's local state; ``view.node(part, node)`` is
        the state row of a node of an embedded LINE model.
        """
        if not isinstance(name, str) or not name:
            raise ValueError('a reward needs a nonempty name')
        if not callable(fn):
            raise ValueError('a reward is a callable of the joint-state view')
        self._rewards[name] = fn
        return self

    set_reward = setReward

    def refresh(self):
        """Re-read every embedded LINE model after it was changed."""
        for part in self._embedded.values():
            part.__dict__['_built'] = False
            part.__dict__.pop('_nets', None)
            part.__dict__.pop('_qmemo', None)
            for attr in type(part)._LAZY:
                part.__dict__.pop(attr, None)
        return self

    def action(self, node, event, jobclass=None, *, mode=None, part=None):
        """Return a reference to a node action of an embedded LINE model.

        ``node`` is the LINE node object or its name, ``event`` an
        ``EventType`` member (``ARV``, ``DEP``, ``PHASE``, ``READ``,
        ``ENABLE``, ``FIRE``, ``PRE``, ``POST``, ``RENEGE``, ``RETRY``,
        ``SWITCH``, ``FAILURE``, ``REPAIR``, ``STAGE``), ``jobclass`` a class
        object or name, and ``mode`` a Petri-net mode for ``ENABLE``/``FIRE``.
        Leaving the class out matches every class.
        """
        if not self._embedded:
            raise ValueError('the composition embeds no LINE model')
        if part is None:
            if len(self._embedded) > 1:
                raise ValueError('several embedded models: give part=<prefix>')
            part = next(iter(self._embedded))
        if part not in self._embedded:
            raise ValueError(f'no embedded model named {part}')
        return NodeRef(part, self._embedded[part].resolve(node, event, jobclass, mode))

    def synchronize(self, active, *passives):
        """Synchronize one active action with one or more passive ones.

        * ``synchronize(agent.action(a), other.action(p), ...)`` -- hand agents;
        * ``synchronize(agent.action(a), comp.action(node, EventType.ARV, cls))``
          -- the hand action injects an arrival of an open class at the node;
        * ``synchronize(comp.action(node, event, cls), agent.action(p), ...)``
          -- the hand passives join every network event carrying that node key,
          and block it while they are disabled.
        """
        if not passives:
            raise ValueError('Synchronization requires at least one passive endpoint')
        if isinstance(active, NodeRef):
            if any(not isinstance(p, ActionRef) for p in passives):
                raise ValueError('a node action can be synchronized only with hand-agent passive actions')
            if any(p.agent not in self._agents for p in passives):
                raise ValueError('Synchronization endpoints must belong to the composition')
            partners = tuple((p.agent.name, p.name) for p in passives)
            entry = (active.part, active.key, partners)
            self._model(ext_syncs=self._ext_syncs + [entry])
            self._ext_syncs.append(entry)
            return self
        if not isinstance(active, ActionRef) or any(not isinstance(p, (ActionRef, NodeRef)) for p in passives):
            raise ValueError('Synchronization endpoints must be agent or node action references')
        if active.agent not in self._agents or any(isinstance(p, ActionRef) and p.agent not in self._agents
                                                   for p in passives):
            raise ValueError('Synchronization endpoints must belong to the composition')
        active_endpoint = (active.agent.name, active.name)
        partners = tuple((p.agent.name, p.name) if isinstance(p, ActionRef) else (p.part, p.key)
                         for p in passives)
        sync = (active_endpoint, partners[0] if len(partners) == 1 else partners)
        endpoints = (active_endpoint, *partners)
        if len({ep[0] for ep in endpoints}) != len(endpoints):
            raise ValueError('Synchronization requires distinct agents')
        used_active = {a for a, _ in self._syncs}
        used_active.update(ep for active_eps, _ in self._min_syncs for ep in active_eps)
        used_passive = {ep for _, p in self._syncs for ep in passive_endpoints(p)}
        if active_endpoint in used_active or active_endpoint in used_passive or \
                any(p in used_active for p in partners):
            raise ValueError('An endpoint can participate in only one synchronization')
        # validate_model checks roles; other passive actions may be connected
        # later, so the unconnected-passive rule waits for the full composition
        try:
            self._model(syncs=self._syncs + [sync])
        except ValueError as exc:
            if 'Unconnected passive action' not in str(exc):
                raise
        self._syncs.append(sync)
        return self

    def synchronize_min(self, *actives, passives=()):
        """Synchronize active actions at the minimum enabled total rate.

        Each participant's enabled transition is sampled proportionally to its
        local rate or passive weight. All updates occur atomically; any disabled
        participant blocks the event. The first active action names the event.
        """
        passives = tuple(passives)
        refs = (*actives, *passives)
        if len(actives) < 2 or any(not isinstance(ref, ActionRef) for ref in refs):
            raise ValueError('minimum synchronization requires at least two active action references')
        if any(ref.agent not in self._agents for ref in refs):
            raise ValueError('Synchronization endpoints must belong to the composition')
        active = tuple((ref.agent.name, ref.name) for ref in actives)
        passive = tuple((ref.agent.name, ref.name) for ref in passives)
        endpoints = (*active, *passive)
        if len({ep[0] for ep in endpoints}) != len(endpoints):
            raise ValueError('Synchronization requires distinct agents')
        used = {ep for a, p in self._syncs for ep in (a, *passive_endpoints(p))}
        used.update(ep for aa, pp in self._min_syncs for ep in (*aa, *pp))
        if any(ep in used for ep in endpoints):
            raise ValueError('An endpoint can participate in only one synchronization')
        candidate = self._model()
        for ep, role in [*((a, 'active') for a in active), *((p, 'passive') for p in passive)]:
            ts = [t for t in candidate.agents[ep[0]].transitions if t.action == ep[1]]
            if not ts or any(t.role != role for t in ts):
                raise ValueError(f'{ep} must have only {role} transitions')
        self._min_syncs.append((active, passive))
        return self

    def _model(self, syncs=None, ext_syncs=None):
        if not self._agents and not self._embedded:
            raise ValueError('Composition requires one or more agents')
        names = [_identifier(a.name, 'agent name') for a in self._agents]
        if len(set(names)) != len(names):
            raise ValueError('Agent names must be unique within a composition')
        records = {a.name: a._record() for a in self._agents}
        from .core import passive_endpoints as _pe
        for part_name, part in self._embedded.items():
            if hasattr(part, 'set_injected'):
                part.set_injected({ep[1].index for _, p in (self._syncs if syncs is None else syncs)
                                   for ep in _pe(p) if ep[0] == part_name})
        for part_name, part in self._embedded.items():
            records[part_name] = _AgentRecord(part_name, [], None, [], embedded=part)
        model = Model(records, list(self._syncs if syncs is None else syncs), list(self._min_syncs),
                      list(self._ext_syncs if ext_syncs is None else ext_syncs),
                      frozenset(self._hidden), dict(self._rewards))
        if syncs is not None or ext_syncs is not None:
            try:
                validate_model(model, allow_unbounded=True)
            except ValueError as exc:
                if 'Unconnected passive action' not in str(exc):
                    raise
        return model

    def get_struct(self):
        """Return finite CTMC states, generator and labelled event matrices."""
        model = self._model()
        validate_model(model)
        return compile_model(model)

    @classmethod
    def from_string(cls, source):
        """Parse a finite-agent LAL declaration into a programmatic model."""
        record = parse(source)
        agents = {}
        for name, value in record.agents.items():
            agent = Agent(name, states=value.states, initial=value.initial)
            agent._transitions = list(value.transitions)
            agent._initial_distribution = value.initial_distribution
            if value.unbounded_queue:
                agent._unbounded_queue = True
                agent._unbounded_initial = value.unbounded_initial
                agent._unbounded_template = (agent._states, agent._initial, tuple(agent._transitions))
            if value.queue_info is not None:
                agent._queue_info = dict(value.queue_info)
                agent._queue_template = (agent._states, agent._initial, tuple(agent._transitions))
            agents[name] = agent
        result = cls(*agents.values())
        for (active_agent, active_action), partners in record.syncs:
            result.synchronize(agents[active_agent].action(active_action),
                               *(agents[a].action(label) for a, label in passive_endpoints(partners)))
        for active, passive in record.min_syncs:
            result.synchronize_min(*(agents[a].action(label) for a, label in active),
                                   passives=[agents[a].action(label) for a, label in passive])
        return result

    @classmethod
    def from_file(cls, path):
        """Load a finite-agent LAL declaration from a UTF-8 text file."""
        from pathlib import Path
        return cls.from_string(Path(path).read_text(encoding='utf-8'))

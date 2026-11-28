"""Finite LAL test agents declared action by action through the public API.

The LAL factory methods (``Agent.queue``, ``Agent.mmap``, ``Agent.ph_service``,
``Agent.from_map``, ``Agent.from_marked_map``, ``Agent.from_network_process``,
``Agent.from_generator``) were removed from the public API on 2026-11-15. The
tests still need the same finite agents, so each function here declares the
agent the factory used to build -- the same state names, actions, rates,
targets and initial state -- with ``Agent(...)``, ``.active`` and ``.passive``
only, and validates its arguments with the factory's own messages.

What they cannot reproduce:

* an ALL-ZERO mark or event matrix: the factory kept it as a zero-rate
  placeholder transition, and the public API refuses a zero rate, so these
  functions raise ``ValueError`` instead;
* the private ``_queue_info`` metadata of a factory queue, so SolverMAM's
  queue table (``getQueueTable``) and its network recognizers do not see a
  queue declared here as a queue family;
* an UNBOUNDED queue (``capacity=None``), which only an embedded LINE
  ``Network`` provides now.

A random initial phase (``initial`` given as a probability vector) uses the
public ``Agent.set_initial_distribution``.
"""
import math

import numpy as np

from line_solver.lal import Agent


def _set_initial_distribution(agent, distribution):
    if distribution is not None:
        agent.set_initial_distribution(distribution)
    return agent


def queue(name, *, capacity, service_rate, arrivals, departures=None,
          servers=1, initial=0, service_input=None, service_inputs=None, service_phase=None):
    """A finite single-class queue with states ``n_0 .. n_capacity``.

    ``arrivals`` names passive inputs (disabled at a full queue, so a
    synchronized arrival is blocked there). ``departures`` maps active output
    names to routing probabilities (default ``{'departure': 1.0}``); each
    output fires at ``min(n, servers) * service_rate * p``. For an external
    service clock set ``service_rate=None`` and name ``service_input`` (or
    ``service_inputs``) and optionally ``service_phase``: passive actions
    enabled only while the queue is nonempty.
    """
    if capacity is None:
        raise ValueError('an unbounded queue cannot be declared action by action; embed a LINE Network')
    for value, field, minimum in ((capacity, 'capacity', 1), (servers, 'servers', 1),
                                  (initial, 'initial', 0)):
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool) or value < minimum:
            raise ValueError(f'{field} must be an integer >= {minimum}')
    if initial > capacity:
        raise ValueError('initial cannot exceed capacity')
    if service_inputs is not None and service_input is not None:
        raise ValueError('specify service_input or service_inputs, not both')
    if service_inputs is not None:
        if isinstance(service_inputs, (str, bytes)):
            raise ValueError('service_inputs must be a collection of action names')
        service_inputs = tuple(service_inputs)
        if not service_inputs:
            raise ValueError('service_inputs must be nonempty')
    else:
        service_inputs = () if service_input is None else (service_input,)
    if not service_inputs:
        if service_phase is not None:
            raise ValueError('service_phase requires service_input')
        try:
            service_rate = float(service_rate)
        except (TypeError, ValueError):
            raise ValueError('service_rate must be finite and positive') from None
        if not math.isfinite(service_rate) or service_rate <= 0:
            raise ValueError('service_rate must be finite and positive')
    elif service_rate is not None or departures is not None or servers != 1:
        raise ValueError('passive service requires service_rate=None, no departures and one server')
    if isinstance(arrivals, (str, bytes)):
        raise ValueError('arrivals must be a collection of distinct action names')
    arrivals = tuple(arrivals)
    if len(set(arrivals)) != len(arrivals):
        raise ValueError('arrivals must contain distinct action names')
    if departures is None and not service_inputs:
        departures = {'departure': 1.0}
    if not service_inputs and (not isinstance(departures, dict) or not departures):
        raise ValueError('departures must map action names to routing probabilities')
    routes = {}
    for label, probability in (departures or {}).items():
        try:
            probability = float(probability)
        except (TypeError, ValueError):
            raise ValueError('routing probabilities must be finite and positive') from None
        if not math.isfinite(probability) or probability <= 0:
            raise ValueError('routing probabilities must be finite and positive')
        routes[label] = probability
    passive_service = list(service_inputs) + ([service_phase] if service_phase is not None else [])
    if len(set(passive_service)) != len(passive_service) or set(arrivals) & (set(routes) | set(passive_service)):
        raise ValueError('arrival and departure action names must be distinct')
    if not service_inputs and not math.isclose(sum(routes.values()), 1.0, rel_tol=0, abs_tol=1e-12):
        raise ValueError('routing probabilities must sum to one')
    states = [f'n_{n}' for n in range(capacity + 1)]
    agent = Agent(name, states=states, initial=states[initial])
    for n in range(capacity):
        for label in arrivals:
            agent.passive(states[n], label, target=states[n + 1])
    for n in range(1, capacity + 1):
        if service_inputs:
            for action in service_inputs:
                agent.passive(states[n], action, target=states[n - 1])
            if service_phase is not None:
                agent.passive(states[n], service_phase, target=states[n])
        for label, probability in routes.items():
            agent.active(states[n], label, rate=min(n, servers) * service_rate * probability,
                         target=states[n - 1])
    return agent


def _initial_choice(initial, n, what):
    """Return (index, distribution or None) as the factory resolved ``initial``."""
    if isinstance(initial, (int, np.integer)) and not isinstance(initial, bool):
        if not 0 <= initial < n:
            raise ValueError(f'initial must be a valid zero-based {what} index')
        return int(initial), None
    distribution = np.asarray(initial, dtype=float)
    if (distribution.shape != (n,) or not np.all(np.isfinite(distribution)) or
            np.any(distribution < 0) or not np.isclose(distribution.sum(), 1.0, rtol=0, atol=1e-12)):
        raise ValueError('initial must be a valid probability vector')
    return int(np.flatnonzero(distribution > 0)[0]), distribution


def mmap(name, D0, marks, *, initial=0):
    """A finite agent of an MMAP: states ``phase_0 ..``, action ``_phase`` for
    the off-diagonal of ``D0`` and one active action per named mark matrix.

    ``initial`` is a zero-based phase index or an initial probability vector.
    """
    d0 = np.asarray(D0, dtype=float)
    if d0.ndim != 2 or d0.shape[0] == 0 or d0.shape[0] != d0.shape[1]:
        raise ValueError('D0 must be a nonempty square matrix')
    if not np.all(np.isfinite(d0)):
        raise ValueError('D0 must be finite')
    n = d0.shape[0]
    initial_index, initial_distribution = _initial_choice(initial, n, 'phase')
    if not isinstance(marks, dict) or not marks:
        raise ValueError('marks must be a nonempty mapping of names to matrices')
    off = d0.copy()
    np.fill_diagonal(off, 0)
    if np.any(off < 0) or np.any(np.diag(d0) > 0):
        raise ValueError('D0 requires nonnegative off-diagonals and nonpositive diagonals')
    matrices = {}
    for label, value in marks.items():
        if label == '_phase':
            raise ValueError('mark name _phase is reserved for internal phase changes')
        block = np.asarray(value, dtype=float)
        if block.shape != d0.shape or not np.all(np.isfinite(block)) or np.any(block < 0):
            raise ValueError(f'mark {label} must be a finite nonnegative matrix of D0 order')
        matrices[label] = block
    total = d0 + sum(matrices.values(), np.zeros_like(d0))
    scale = max(np.finfo(float).tiny, float(np.max(np.abs(total))), float(np.max(np.abs(d0))))
    if not np.all(np.abs(total.sum(axis=1)) <= 1e-12 * scale):
        raise ValueError('D0 plus mark matrices must have zero row sums')
    for label, block in matrices.items():
        if not np.any(block):
            raise ValueError(f'mark {label} is all zero; a zero-rate action cannot be declared '
                             'through the public API')
    states = [f'phase_{i}' for i in range(n)]
    agent = Agent(name, states=states, initial=states[initial_index])
    _set_initial_distribution(agent, initial_distribution)
    for i, j in zip(*np.nonzero(off)):
        agent.active(states[i], '_phase', rate=off[i, j], target=states[j])
    for label, block in matrices.items():
        for i, j in zip(*np.nonzero(block)):
            agent.active(states[i], label, rate=block[i, j], target=states[j])
    return agent


def ph_service(name, alpha, T, *, completion='complete'):
    """A PH service clock: the MMAP ``(T, {completion: exit * alpha})``.

    ``completion`` is an action name or a mapping of action names to routing
    probabilities summing to one. The initial phase distribution is ``alpha``.
    """
    initial = np.asarray(alpha, dtype=float).ravel()
    subgenerator = np.asarray(T, dtype=float)
    n = initial.size
    if (n == 0 or subgenerator.shape != (n, n) or not np.all(np.isfinite(subgenerator))
            or not np.all(np.isfinite(initial)) or np.any(initial < 0)
            or not np.isclose(initial.sum(), 1, rtol=0, atol=1e-12)):
        raise ValueError('alpha and T must define a finite PH distribution')
    off = subgenerator.copy()
    np.fill_diagonal(off, 0)
    exit_rates = -subgenerator.sum(axis=1)
    scale = max(np.finfo(float).tiny, float(np.max(np.abs(subgenerator))))
    if (np.any(off < 0) or np.any(np.diag(subgenerator) >= 0) or np.any(exit_rates < -1e-12 * scale)
            or np.max(np.real(np.linalg.eigvals(subgenerator / scale))) >= -1e-12):
        raise ValueError('T must be a transient PH subgenerator')
    exit_rates = np.maximum(exit_rates, 0)
    routes = {completion: 1.0} if isinstance(completion, str) else completion
    if not isinstance(routes, dict) or not routes:
        raise ValueError('completion must be an action name or routing-probability mapping')
    probabilities = {}
    for label, probability in routes.items():
        try:
            probability = float(probability)
        except (TypeError, ValueError):
            raise ValueError('completion routing probabilities must be finite and positive') from None
        if not math.isfinite(probability) or probability <= 0:
            raise ValueError('completion routing probabilities must be finite and positive')
        probabilities[label] = probability
    if not math.isclose(sum(probabilities.values()), 1.0, rel_tol=0, abs_tol=1e-12):
        raise ValueError('completion routing probabilities must sum to one')
    base = np.outer(exit_rates, initial)
    return mmap(name, subgenerator, {label: base * p for label, p in probabilities.items()}, initial=initial)


def from_marked_map(name, process, labels, *, initial=0):
    """The agent of a stationary LINE MarkedMAP: one action per mark (M3A blocks 2..)."""
    from line_solver.distributions.markovian import MarkedMAP
    if not isinstance(process, MarkedMAP):
        raise TypeError('process must be a stationary LINE MarkedMAP')
    if isinstance(labels, (str, bytes)):
        raise ValueError('labels must contain one name per mark')
    labels = list(labels)
    blocks = process.to_m3a()
    if len(labels) != len(blocks) - 2 or len(set(labels)) != len(labels):
        raise ValueError('labels must contain one distinct name per mark')
    return mmap(name, blocks[0], dict(zip(labels, blocks[2:])), initial=initial)


def from_map(name, process, action='arrival', *, initial=0):
    """The agent of a stationary LINE MAP (or MMPP2): one action for ``D1``."""
    from line_solver.distributions.markovian import MAP
    if not isinstance(process, MAP):
        raise TypeError('process must be a stationary LINE MAP or MMPP2')
    return mmap(name, process.getD0(), {action: process.getD1()}, initial=initial)


def from_network_process(name, sn, station, jobclass, *, labels=None, initial=0):
    """The agent of one stationary MAP/MMAP process of a LINE network struct.

    ``station`` and ``jobclass`` are zero-based; a marked source is read from
    its first-mark carrier with one label per mark.
    """
    from line_solver.constants import ProcessType
    for value, field in ((station, 'station'), (jobclass, 'jobclass')):
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool) or value < 0:
            raise ValueError(f'{field} must be a zero-based integer')
    try:
        declared = sn.procid[station, jobclass]
        matrices = sn.proc[station][jobclass]
    except (IndexError, TypeError, AttributeError) as exc:
        raise ValueError('station or jobclass is absent from the network struct') from exc
    try:
        kind = declared.name if hasattr(declared, 'name') else ProcessType(int(declared)).name
    except (ValueError, TypeError) as exc:
        raise ValueError('unknown network process type') from exc
    if kind not in ('MAP', 'MMPP2', 'MMAP', 'MPH'):
        raise ValueError(f'unsupported network process type {kind}; expected stationary MAP or MMAP')
    if not isinstance(matrices, (list, tuple)) or len(matrices) < 2:
        raise ValueError('network process has no stationary matrix representation')
    if kind in ('MMAP', 'MPH'):
        markidx = getattr(sn, 'markidx', None)
        if markidx is not None and np.asarray(markidx).size:
            mark = int(np.asarray(markidx)[station, jobclass])
            if mark > 1:
                raise ValueError('import a marked source from its first-mark carrier')
        blocks = matrices[2:]
        if not blocks or not np.allclose(matrices[1], sum(blocks), rtol=1e-12, atol=1e-12):
            raise ValueError('invalid M3A aggregate or missing mark matrices')
        if labels is None or isinstance(labels, (str, bytes)):
            raise ValueError('labels must contain one distinct name per mark')
        labels = list(labels)
        if len(labels) != len(blocks) or len(set(labels)) != len(labels):
            raise ValueError('labels must contain one distinct name per mark')
        return mmap(name, matrices[0], dict(zip(labels, blocks)), initial=initial)
    if labels is None:
        labels = ['arrival']
    if isinstance(labels, (str, bytes)):
        labels = [labels]
    if len(labels) != 1:
        raise ValueError('a MAP requires exactly one action label')
    return mmap(name, matrices[0], {labels[0]: matrices[1]}, initial=initial)


def from_generator(name, generator, *, events=None, initial=0):
    """One finite agent of a CTMC generator, states ``state_0 ..``.

    ``events`` maps action names to nonnegative rate matrices (diagonal
    entries are self-events); the unlabelled off-diagonal remainder is the
    action ``_internal``. ``initial`` is a state index or probability vector.
    """
    from scipy.sparse import issparse

    def dense(value):
        return np.asarray(value.toarray() if issparse(value) else value, dtype=float)
    q = dense(generator)
    if q.ndim != 2 or q.shape[0] == 0 or q.shape[0] != q.shape[1] or not np.all(np.isfinite(q)):
        raise ValueError('generator must be a finite nonempty square matrix')
    n = len(q)
    scale = max(np.finfo(float).tiny, float(np.max(np.abs(q))))
    tolerance = 1e-12 * scale
    off = q.copy()
    np.fill_diagonal(off, 0.0)
    if np.any(off < -tolerance) or np.any(np.diag(q) > tolerance) or np.any(np.abs(q.sum(axis=1)) > tolerance):
        raise ValueError('generator must have nonnegative off-diagonals and zero row sums')
    off = np.maximum(off, 0.0)
    if events is None:
        events = {}
    if not isinstance(events, dict):
        raise ValueError('events must map action names to rate matrices')
    blocks = {}
    for label, raw in events.items():
        if label == '_internal':
            raise ValueError('action name _internal is reserved')
        block = dense(raw)
        if block.shape != q.shape or not np.all(np.isfinite(block)) or np.any(block < 0):
            raise ValueError(f'event {label} must be a finite nonnegative matrix of generator order')
        blocks[label] = block
    labelled = sum(blocks.values(), np.zeros_like(q))
    np.fill_diagonal(labelled, 0.0)
    remainder = off - labelled
    if np.any(remainder < -tolerance):
        raise ValueError('event filters exceed the generator; filters may overlap')
    remainder = np.maximum(remainder, 0.0)
    initial_index, initial_distribution = _initial_choice(initial, n, 'state')
    for label, block in blocks.items():
        if not np.any(block):
            raise ValueError(f'event {label} is all zero; a zero-rate action cannot be declared '
                             'through the public API')
    states = [f'state_{i}' for i in range(n)]
    agent = Agent(name, states=states, initial=states[initial_index])
    _set_initial_distribution(agent, initial_distribution)
    if np.any(remainder):
        blocks['_internal'] = remainder
    for label, block in blocks.items():
        for i, j in zip(*np.nonzero(block)):
            agent.active(states[i], label, rate=block[i, j], target=states[j])
    return agent


def open_network(stations, routes, *, name='net'):
    """An open LINE Network of FCFS Queues whose class is fed by hand agents.

    ``stations`` lists ``(name, service[, servers[, capacity]])`` in node
    order, ``service`` being a LINE distribution (``Exp``, ``PH``, ...);
    a finite ``capacity`` blocks arrivals at a full queue (``DropStrategy.BAS``)
    rather than losing them. ``routes`` maps ``(from, to)`` station names,
    or ``'Sink'``, to routing probabilities. The network has one open class
    ``Jobs`` whose Source arrival is ``Disabled``: arrivals come only from hand
    agents injecting ``EventType.ARV`` at a queue. The Source is routed to the
    first station, as LINE requires every open class to leave its Source.

    Returns ``(network, nodes by name, Jobs)``.
    """
    from line_solver import (Disabled, DropStrategy, Network, OpenClass, Queue, SchedStrategy,
                             Sink, Source)
    net = Network(name)
    source = Source(net, 'Source')
    nodes = {'Source': source}
    for spec in stations:
        nodes[spec[0]] = Queue(net, spec[0], SchedStrategy.FCFS)
    nodes['Sink'] = Sink(net, 'Sink')
    jobs = OpenClass(net, 'Jobs')
    source.set_arrival(jobs, Disabled())
    for spec in stations:
        node, service = nodes[spec[0]], spec[1]
        servers = spec[2] if len(spec) > 2 else 1
        capacity = spec[3] if len(spec) > 3 else None
        node.set_service(jobs, service)
        if servers != 1:
            node.set_number_of_servers(servers)
        if capacity is not None:
            node.set_capacity(capacity)
            node.set_drop_rule(jobs, DropStrategy.BAS)
    routing = net.init_routing_matrix()
    routing.set(jobs, jobs, source, nodes[stations[0][0]], 1.0)
    for (origin, destination), probability in routes.items():
        routing.set(jobs, jobs, nodes[origin], nodes[destination], probability)
    net.link(routing)
    return net, nodes, jobs


def network_ctmc(network, *, cutoff=None, allow_truncation=False, initial=None, max_states=1000):
    """LINE's finite CTMC of ``network`` and its event filters as one flattened agent.

    The removed ``Composition.from_network_ctmc``, declared through the public
    API: one agent ``Network`` built by ``from_generator`` with actions
    ``event_0, ...`` in LINE's filter order. Open classes need an explicit
    ``cutoff`` and ``allow_truncation=True``. The returned Composition carries
    ``source_state_space``, ``source_event_order``, ``source_sync`` and
    ``source_truncated`` as the factory set them (SolverAG and SolverMAM read
    ``source_truncated``).
    """
    from line_solver.lal import Composition
    from line_solver.constants import ProcessType
    from line_solver.lang.sync import refresh_sync
    from line_solver.solvers.solver_ctmc.solver_ctmc import SolverCTMC
    if not isinstance(max_states, int) or isinstance(max_states, bool) or max_states <= 0:
        raise ValueError('max_states must be a positive integer')
    sn = network.get_struct()
    populations = np.asarray(sn.njobs, dtype=float).ravel()
    has_open = bool(np.any(np.isinf(populations)))
    if has_open and (not allow_truncation or cutoff is None):
        raise ValueError('open networks require cutoff and allow_truncation=True')
    if cutoff is not None and not allow_truncation:
        raise ValueError('an explicit cutoff requires allow_truncation=True')
    allowed = {'EXP', 'ERLANG', 'HYPEREXP', 'APH', 'COXIAN', 'PH', 'MAP',
               'MMPP2', 'MMAP', 'MPH', 'IMMEDIATE', 'DISABLED'}
    for procid in np.asarray(sn.procid, dtype=object).ravel():
        if procid is None:
            continue
        kind = getattr(procid, 'name', None)
        if kind is None:
            try:
                if np.isnan(float(procid)):
                    continue
                kind = ProcessType(int(procid)).name
            except (ValueError, TypeError):
                raise ValueError(f'unknown network process type {procid!r}') from None
        if kind not in allowed:
            raise ValueError(f'network CTMC import does not implicitly fit {kind}')
    options = {'cutoff': cutoff} if cutoff is not None else {}
    solver = SolverCTMC(network, **options)
    generator, filters = solver.getGenerator()
    state_space, _ = solver.getStateSpace()
    if len(state_space) > max_states:
        raise ValueError(f'LINE CTMC has {len(state_space)} states, exceeding max_states={max_states}')
    if not filters:
        raise ValueError('LINE CTMC did not provide event filters')
    if initial is None:
        initial = solver._network_init_distribution()
    events = {f'event_{i}': matrix for i, matrix in enumerate(filters) if matrix is not None}
    composition = Composition(from_generator('Network', generator, events=events, initial=initial))
    composition.source_state_space = np.asarray(state_space).copy()
    composition.source_event_order = tuple(events)
    sync = refresh_sync(solver._sn)
    composition.source_sync = tuple(sync) if len(sync) == len(filters) else None
    composition.source_truncated = has_open or cutoff is not None
    return composition

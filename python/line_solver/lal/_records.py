"""Private record constructors of LAL agents (not part of the public API).

LAL agents are declared action by action, or obtained by embedding LINE model
objects. These constructors build the same finite agents for LAL's own
internal use: SolverMAM's lowering of embedded Queue and Source nodes into the
level and source agents its recognizers read (``mam_lowering.py``), and the
synthetic marked stream that its traffic fitting substitutes for a source
(``solvers/solver_mam/lal_traffic.py``). They were public ``Agent`` class
methods until 2026-11-15.
"""
import math

import numpy as np

from .builder import Agent, _identifier
from .core import Transition


class _Records(Agent):
    """Agent subclass carrying the private constructors."""

    @classmethod
    def queue(cls, name, *, capacity, service_rate, arrivals, departures=None,
              servers=1, initial=0, service_input=None, service_inputs=None, service_phase=None):
        """Create a single-class queue; capacity=None is unbounded.

        ``arrivals`` names separate passive inputs. ``departures`` maps active
        output names to fixed routing probabilities, which must sum to one.
        A full queue disables its inputs, and a blocked output blocks that
        particular routed departure. An unconnected output leaves the model.
        For an external service clock, set ``service_rate=None`` and provide
        ``service_input`` and, if needed, ``service_phase``; both are passive
        actions enabled only when the queue is nonempty. This mode has one server.
        """
        unbounded = capacity is None
        unbounded_initial = None
        if unbounded:
            if not isinstance(servers, (int, np.integer)) or isinstance(servers, bool) or servers < 1:
                raise ValueError('servers must be an integer >= 1')
            if servers > 1000:
                raise ValueError('an unbounded queue supports at most 1000 servers')
            capacity = int(servers) + 1
            if not isinstance(initial, (int, np.integer)) or isinstance(initial, bool) or initial < 0:
                raise ValueError('initial must be an integer >= 0')
            unbounded_initial = int(initial)
            initial = min(unbounded_initial, capacity)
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
        for label in arrivals:
            _identifier(label, 'arrival action')
        if departures is None and not service_inputs:
            departures = {'departure': 1.0}
        if not service_inputs and (not isinstance(departures, dict) or not departures):
            raise ValueError('departures must map action names to routing probabilities')
        routes = {}
        for label, probability in (departures or {}).items():
            _identifier(label, 'departure action')
            try:
                probability = float(probability)
            except (TypeError, ValueError):
                raise ValueError('routing probabilities must be finite and positive') from None
            if not math.isfinite(probability) or probability <= 0:
                raise ValueError('routing probabilities must be finite and positive')
            routes[label] = probability
        passive_service = list(service_inputs) + ([service_phase] if service_phase is not None else [])
        for label in passive_service:
            _identifier(label, 'service action')
        if len(set(passive_service)) != len(passive_service) or set(arrivals) & (set(routes) | set(passive_service)):
            raise ValueError('arrival and departure action names must be distinct')
        if not service_inputs and not math.isclose(sum(routes.values()), 1.0, rel_tol=0, abs_tol=1e-12):
            raise ValueError('routing probabilities must sum to one')
        states = [f'n_{n}' for n in range(capacity + 1)]
        agent = cls(name, states=states, initial=states[initial])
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
                agent.active(states[n], label,
                             rate=min(n, servers) * service_rate * probability,
                             target=states[n - 1])
        agent._queue_info = {'capacity': None if unbounded else int(capacity), 'servers': int(servers),
                             'arrivals': tuple(arrivals), 'departures': tuple(routes),
                             'service_input': service_input, 'service_inputs': service_inputs, 'service_phase': service_phase,
                             'service_rate': service_rate, 'routes': dict(routes)}
        agent._queue_template = (agent._states, agent._initial, tuple(agent._transitions))
        if unbounded:
            agent._unbounded_queue = True
            agent._unbounded_initial = unbounded_initial
            agent._unbounded_template = (agent._states, agent._initial, tuple(agent._transitions))
        return agent

    @classmethod
    def mmap(cls, name, D0, marks, *, initial=0):
        """Create a finite agent from an MMAP and its named mark matrices.

        ``initial`` is a zero-based phase index or an initial probability
        vector. The phase process is shared by every mark, including marked
        transitions which retain the same phase.
        """
        d0 = np.asarray(D0, dtype=float)
        if d0.ndim != 2 or d0.shape[0] == 0 or d0.shape[0] != d0.shape[1]:
            raise ValueError('D0 must be a nonempty square matrix')
        if not np.all(np.isfinite(d0)):
            raise ValueError('D0 must be finite')
        n = d0.shape[0]
        initial_distribution = None
        if isinstance(initial, (int, np.integer)) and not isinstance(initial, bool):
            if not 0 <= initial < n:
                raise ValueError('initial must be a valid zero-based phase index')
            initial_index = int(initial)
        else:
            initial_distribution = np.asarray(initial, dtype=float)
            if (initial_distribution.shape != (n,) or not np.all(np.isfinite(initial_distribution)) or
                    np.any(initial_distribution < 0) or not np.isclose(initial_distribution.sum(), 1.0, rtol=0, atol=1e-12)):
                raise ValueError('initial must be a valid probability vector')
            initial_index = int(np.flatnonzero(initial_distribution > 0)[0])
        if not isinstance(marks, dict) or not marks:
            raise ValueError('marks must be a nonempty mapping of names to matrices')
        off = d0.copy()
        np.fill_diagonal(off, 0)
        if np.any(off < 0) or np.any(np.diag(d0) > 0):
            raise ValueError('D0 requires nonnegative off-diagonals and nonpositive diagonals')
        matrices = {}
        for label, value in marks.items():
            _identifier(label, 'mark name')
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
        states = [f'phase_{i}' for i in range(n)]
        agent = cls(name, states=states, initial=states[initial_index])
        if initial_distribution is not None:
            agent._initial_distribution = tuple(float(x) for x in initial_distribution)
        for i, j in zip(*np.nonzero(off)):
            agent.active(states[i], '_phase', rate=off[i, j], target=states[j])
        for label, block in matrices.items():
            if not np.any(block):
                # Keep a valid all-zero mark observable and synchronizable.
                agent._transitions.append(Transition(states[0], label, 'active', 0.0, states[0]))
            for i, j in zip(*np.nonzero(block)):
                agent.active(states[i], label, rate=block[i, j], target=states[j])
        return agent

    @classmethod
    def buffered_join(cls, name, *, left_rate, right_rate, capacity, output='complete'):
        """Two independent Poisson inputs paired through bounded unmatched buffers.

        Each side can hold at most ``capacity`` unmatched arrivals. An arrival
        at a full side is blocked. A matching arrival consumes one unmatched
        item and emits ``output`` atomically; this is not an instantaneous
        minimum of the input rates. Individual input arrivals are internal to
        the returned process and are not separately observable.
        """
        try:
            left, right = float(left_rate), float(right_rate)
        except (TypeError, ValueError):
            raise ValueError('input rates must be finite and positive') from None
        if not math.isfinite(left) or not math.isfinite(right) or left <= 0 or right <= 0:
            raise ValueError('input rates must be finite and positive')
        return cls.buffered_map_join(name, [np.array([[-left]]), np.array([[left]])],
                                     [np.array([[-right]]), np.array([[right]])],
                                     capacity=capacity, output=output)

    @classmethod
    def buffered_map_join(cls, name, left, right, *, capacity, output='complete'):
        """Pair two MAP streams, freezing a whole input at its full buffer.

        Inputs are ``(D0, D1)`` pairs. This declares the policy implemented by
        ``mmap_max``: on a full side its phase transitions as well as arrivals
        freeze until an opposite-side event consumes an unmatched item. Input
        events and phase states are internal, and job identities are not kept.
        """
        from ..api.mam.mmap_ops import mmap_max
        if not isinstance(capacity, (int, np.integer)) or isinstance(capacity, bool) or capacity < 1:
            raise ValueError('capacity must be a positive integer')
        if not isinstance(left, (list, tuple)) or len(left) != 2 or not isinstance(right, (list, tuple)) or len(right) != 2:
            raise ValueError('left and right must be (D0, D1) MAP pairs')
        if np.asarray(left[0]).ndim != 2 or np.asarray(right[0]).ndim != 2:
            raise ValueError('left and right D0 matrices must be two-dimensional')
        order = np.asarray(left[0]).shape[0] * np.asarray(right[0]).shape[0] * (2 * capacity + 1)
        if order > 512:
            raise ValueError('buffered MAP join exceeds 512 phases')
        # The ordinary MMAP constructor performs the complete MAP validation.
        cls.mmap('_LeftValidation', left[0], {'arrival': left[1]})
        cls.mmap('_RightValidation', right[0], {'arrival': right[1]})
        blocks = mmap_max(list(left), list(right), capacity)
        return cls.mmap(name, blocks[0], {output: blocks[1]})

    @classmethod
    def buffered_mmap_join(cls, name, left, right, *, capacity, labels):
        """Pair two MMAP streams and mark each completion by its later arrival.

        Inputs use the LINE M3A layout ``[D0, D1, D1_1, ...]`` and must have
        the same number of marks. A full input freezes its entire phase process.
        Early-arrival marks and individual input events are not retained; this
        does not match classes or track identities across the paired inputs.
        """
        from ..api.mam.mmap_ops import mmap_max
        if not isinstance(capacity, (int, np.integer)) or isinstance(capacity, bool) or capacity < 1:
            raise ValueError('capacity must be a positive integer')
        if (not isinstance(left, (list, tuple)) or not isinstance(right, (list, tuple)) or
                len(left) < 3 or len(left) != len(right)):
            raise ValueError('inputs must be M3A lists with matching mark counts')
        if isinstance(labels, (str, bytes)):
            raise ValueError('labels must be a collection of distinct mark names')
        labels = tuple(labels)
        if len(labels) != len(left) - 2 or len(set(labels)) != len(labels):
            raise ValueError('labels must contain one distinct name per mark')
        if np.asarray(left[0]).ndim != 2 or np.asarray(right[0]).ndim != 2:
            raise ValueError('left and right D0 matrices must be two-dimensional')
        order = np.asarray(left[0]).shape[0] * np.asarray(right[0]).shape[0] * (2 * capacity + 1)
        if order > 512:
            raise ValueError('buffered MMAP join exceeds 512 phases')
        for value in (left, right):
            marks = dict(zip(labels, value[2:]))
            cls.mmap('_JoinValidation', value[0], marks)
            if not np.allclose(np.asarray(value[1], dtype=float),
                               sum((np.asarray(x, dtype=float) for x in value[2:])), rtol=1e-12, atol=1e-12):
                raise ValueError('the aggregate mark matrix must equal the sum of the mark matrices')
        blocks = mmap_max(list(left), list(right), capacity)
        return cls.mmap(name, blocks[0], dict(zip(labels, blocks[2:])))

    @classmethod
    def ph_service(cls, name, alpha, T, *, completion='complete'):
        """Build a PH service clock; synchronize its actions with a queue.

        Connect ``completion`` to the queue's ``service_input`` and, when the
        clock has internal transitions, ``_phase`` to its ``service_phase``.
        Those inputs are enabled only while the queue is nonempty, so a new
        independent PH service starts after each completion and idles frozen.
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
        if (np.any(off < 0) or np.any(np.diag(subgenerator) >= 0) or np.any(exit_rates < -1e-12*scale)
                or np.max(np.real(np.linalg.eigvals(subgenerator/scale))) >= -1e-12):
            raise ValueError('T must be a transient PH subgenerator')
        exit_rates = np.maximum(exit_rates, 0)
        routes = {completion: 1.0} if isinstance(completion, str) else completion
        if not isinstance(routes, dict) or not routes:
            raise ValueError('completion must be an action name or routing-probability mapping')
        probabilities = {}
        for label, probability in routes.items():
            _identifier(label, 'completion action')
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
        return cls.mmap(name, subgenerator, {label: base*probability for label, probability in probabilities.items()}, initial=initial)

    @classmethod
    def from_marked_map(cls, name, process, labels, *, initial=0):
        """Construct from LINE's stationary MarkedMAP and mark names.

        LINE's M3A aggregate matrix is not a separate event: only the
        per-mark matrices at positions 2 onward are used.
        """
        from ..distributions.markovian import MarkedMAP
        if not isinstance(process, MarkedMAP):
            raise TypeError('process must be a stationary LINE MarkedMAP')
        if isinstance(labels, (str, bytes)):
            raise ValueError('labels must contain one name per mark')
        labels = list(labels)
        blocks = process.to_m3a()
        if len(labels) != len(blocks) - 2 or len(set(labels)) != len(labels):
            raise ValueError('labels must contain one distinct name per mark')
        return cls.mmap(name, blocks[0], dict(zip(labels, blocks[2:])), initial=initial)

    @classmethod
    def from_map(cls, name, process, action='arrival', *, initial=0):
        """Construct from a stationary LINE MAP, including its MMPP2 subtype."""
        from ..distributions.markovian import MAP
        if not isinstance(process, MAP):
            raise TypeError('process must be a stationary LINE MAP or MMPP2')
        return cls.mmap(name, process.getD0(), {action: process.getD1()}, initial=initial)

    @classmethod
    def from_network_process(cls, name, sn, station, jobclass, *, labels=None, initial=0):
        """Import one stationary MAP/MMAP process from a LINE network struct.

        ``station`` and ``jobclass`` are zero-based. A marked source must be
        imported from its first-mark carrier and supplied one label per mark.
        This imports only the process, not the network's event or routing rules.
        """
        from ..constants import ProcessType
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
            return cls.mmap(name, matrices[0], dict(zip(labels, blocks)), initial=initial)
        if labels is None:
            labels = ['arrival']
        if isinstance(labels, (str, bytes)):
            labels = [labels]
        if len(labels) != 1:
            raise ValueError('a MAP requires exactly one action label')
        return cls.mmap(name, matrices[0], {labels[0]: matrices[1]}, initial=initial)

    @classmethod
    def from_generator(cls, name, generator, *, events=None, initial=0):
        """Construct one finite agent from a CTMC and optional event filters.

        Event matrices contain nonnegative rates and may include diagonal
        events. Unlabelled off-diagonal generator rates become `_internal`.
        ``initial`` is a zero-based state index or probability vector.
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
        off = q.copy(); np.fill_diagonal(off, 0.0)
        if np.any(off < -tolerance) or np.any(np.diag(q) > tolerance) or np.any(np.abs(q.sum(axis=1)) > tolerance):
            raise ValueError('generator must have nonnegative off-diagonals and zero row sums')
        off = np.maximum(off, 0.0)
        if events is None:
            events = {}
        if not isinstance(events, dict):
            raise ValueError('events must map action names to rate matrices')
        blocks = {}
        for label, raw in events.items():
            _identifier(label, 'action name')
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
        states = [f'state_{i}' for i in range(n)]
        if isinstance(initial, (int, np.integer)) and not isinstance(initial, bool):
            if not 0 <= initial < n:
                raise ValueError('initial must be a valid zero-based state index')
            initial_index, initial_distribution = int(initial), None
        else:
            initial_distribution = np.asarray(initial, dtype=float)
            if (initial_distribution.shape != (n,) or not np.all(np.isfinite(initial_distribution)) or
                    np.any(initial_distribution < 0) or not np.isclose(initial_distribution.sum(), 1.0, rtol=0, atol=1e-12)):
                raise ValueError('initial must be a valid probability vector')
            initial_index = int(np.flatnonzero(initial_distribution > 0)[0])
        agent = cls(name, states=states, initial=states[initial_index])
        if initial_distribution is not None:
            agent._initial_distribution = tuple(float(v) for v in initial_distribution)
        if np.any(remainder):
            blocks['_internal'] = remainder
        for label, block in blocks.items():
            if not np.any(block):
                agent._transitions.append(Transition(states[0], label, 'active', 0.0, states[0]))
            for i, j in zip(*np.nonzero(block)):
                agent.active(states[i], label, rate=block[i, j], target=states[j])
        return agent


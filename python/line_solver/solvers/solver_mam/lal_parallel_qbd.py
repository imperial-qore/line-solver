"""Exact marginal QBDs for independent stations with shared marked sources."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ...api.io.errors import LineUnsupportedError
from ...lal.builder import Composition
from ...lal.core import passive_endpoints, validate_model
from .lal_map_network import recognize as recognize_map


@dataclass
class LALParallelQBDResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    queue_measures: pd.DataFrame
    residual: float
    truncated: bool
    exact: bool
    traffic: object = None
    method: str = 'parallelqbd'
    fallback_reason: str | None = None


def recognize(snapshot):
    match, reason = recognize_map(snapshot, allow_split=True)
    if match is None:
        # Outside the MAP-network form the parallel lowering takes exponential
        # (possibly multiserver) queues only, so it names its own constraint.
        queues = [a for a in snapshot.agents.values() if a.queue_info is not None]
        if len(queues) < 2 or any(q.queue_info['capacity'] is not None for q in queues):
            return None, 'Parallel QBD requires at least two unbounded queues.'
        clocked = sorted(q.name for q in queues if q.queue_info['service_inputs'])
        if clocked:
            return None, ('Parallel QBD supports a queue driven by a PH service clock only in the '
                          'MAP-network form, which requires unbounded queues, single-server PH clocks '
                          'and no minimum synchronizations; PH-clocked queue(s): ' + ', '.join(clocked) +
                          f'. MAP-network form refused: {reason}')
        queue_names = {q.name for q in queues}
        sources = [a for a in snapshot.agents.values() if a.name not in queue_names]
        if not sources or any(a.unbounded_queue for a in sources):
            return None, 'Parallel QBD requires finite autonomous background agents.'
        for active, passive in snapshot.syncs:
            if active[0] in queue_names:
                return None, 'Parallel QBD requires no synchronized queue departures.'
            if any(name in queue_names and action not in snapshot.agents[name].queue_info['arrivals']
                   for name, action in passive_endpoints(passive)):
                return None, 'Parallel QBD can only synchronize queue arrivals.'
        for active, passive in snapshot.min_syncs:
            if any(name in queue_names for name, _ in active):
                return None, 'Parallel QBD requires autonomous active background agents.'
            if any(name in queue_names and action not in snapshot.agents[name].queue_info['arrivals']
                   for name, action in passive):
                return None, 'Parallel QBD can only synchronize queue arrivals.'
        return (queues, sources, {}, {}, None, {}), ''
    queues, sources, marks, sync, target, clocks = match
    for q in queues:
        if q.name in clocks:
            if any(route['target'] is not None for route in clocks[q.name]['routes'].values()):
                return None, 'Parallel QBD requires no routing between queues.'
        elif any((q.name, action) in sync for action in q.queue_info['routes']):
            return None, 'Parallel QBD requires no routing between queues.'
    return match, ''


def solve_composition(model, *, max_phases=64, max_states=50000, max_iter=100, tol=1e-4):
    snapshot = model._model()
    validate_model(snapshot, allow_unbounded=True)
    match, reason = recognize(snapshot)
    if match is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    queues, sources, marks, sync, target, clocks = match
    if len(queues) > 100:
        raise LineUnsupportedError('Parallel QBD exceeds 100 queues.', error_id='LINE:unsupported:StateSpace')
    builders = {agent.name: agent for agent in model._agents}
    from . import SolverMAM
    state_frames, action_values, queue_frames = {}, {}, []
    residual = 0.0
    for queue in queues:
        names = {a.name for a in sources} | {queue.name}
        if queue.name in clocks:
            names.add(clocks[queue.name]['agent'].name)
        local = Composition(*(builders[name] for name in snapshot.agents if name in names))
        for active, passive in snapshot.syncs:
            partners = tuple(endpoint for endpoint in passive_endpoints(passive) if endpoint[0] in names)
            if active[0] in names and partners:
                local.synchronize(builders[active[0]].action(active[1]),
                                  *(builders[a].action(action) for a, action in partners))
        for active, passive in snapshot.min_syncs:
            if all(endpoint[0] in names for endpoint in active):
                partners = [builders[a].action(action) for a, action in passive if a in names]
                local.synchronize_min(*(builders[a].action(action) for a, action in active), passives=partners)
        solver = SolverMAM(local, method='infiniteqbd', lal_traffic_method='exact',
                           lal_max_phases=max_phases, lal_max_states=max_states,
                           max_iter=max_iter, tol=tol)
        result = solver.getMAMResult()
        residual = max(residual, result.residual)
        for name, group in result.state_table.groupby('Agent', sort=False):
            if name not in state_frames:
                state_frames[name] = group.copy()
            elif not np.allclose(state_frames[name].Probability, group.Probability, rtol=1e-8, atol=1e-10):
                raise LineUnsupportedError('Shared source marginals disagree across QBDs.', error_id='LINE:unsupported:Numerical')
        for row in result.action_table.itertuples(index=False):
            if row.Action in action_values and not np.isclose(action_values[row.Action], row.Throughput, rtol=1e-8, atol=1e-10):
                raise LineUnsupportedError('Shared source rates disagree across QBDs.', error_id='LINE:unsupported:Numerical')
            action_values[row.Action] = row.Throughput
        queue_frames.append(solver.getQueueTable())
    state_table = pd.concat([state_frames[name] for name in snapshot.agents], ignore_index=True)
    from dataclasses import replace
    from ...lal.core import Model, event_kernel
    template = {name: replace(agent, unbounded_queue=False) for name, agent in snapshot.agents.items()}
    labels, _ = event_kernel(Model(template, snapshot.syncs, snapshot.min_syncs))
    action_table = pd.DataFrame([(label, action_values[label]) for label in labels], columns=['Action', 'Throughput'])
    queue_table = pd.concat(queue_frames, ignore_index=True)
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (state_table, action_table, queue_table):
        table.attrs.update(method='parallelqbd', exact=not truncated, truncated=truncated,
                           joint_queue_distribution='unavailable')
    result = LALParallelQBDResult(state_table, action_table, queue_table, residual, truncated, not truncated)
    result.unavailable = ['joint queue-state distribution']
    result.number_of_qbds = len(queues)
    return result

"""Lower a restricted open MAP/exponential network to native MAM decomposition."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...api.io.errors import LineUnsupportedError
from ...lal.core import passive_endpoints, validate_model
from .lal_qbd import stationary_generator


@dataclass
class LALMAPNetworkResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    queue_measures: pd.DataFrame
    residual: float
    truncated: bool
    exact: bool = False
    method: str = 'dec.source'
    traffic: object = None
    fallback_reason: str | None = None


def recognize(snapshot, *, allow_split=False):
    if snapshot.min_syncs:
        return None, 'MAP network lowering does not support minimum synchronizations.'
    queues = [a for a in snapshot.agents.values() if a.queue_info is not None]
    if len(queues) < 2 or any(q.queue_info['capacity'] is not None for q in queues):
        return None, 'MAP network lowering requires at least two unbounded queues.'
    if any(q.queue_info['service_inputs'] and q.queue_info['servers'] != 1 for q in queues):
        return None, 'MAP network PH-service lowering requires a single server per PH station.'
    if len(queues) > 100:
        return None, 'MAP network lowering supports at most 100 queues.'
    queue_names = {q.name for q in queues}
    syncs = [(active, passive_endpoints(passive)) for active, passive in snapshot.syncs]
    passive_bindings = {endpoint: (active, partners) for active, partners in syncs for endpoint in partners}
    clocks = {}
    clock_names = set()
    for q in queues:
        info = q.queue_info
        inputs = info['service_inputs']
        if not inputs:
            continue
        bindings = [(action, passive_bindings.get((q.name, action))) for action in inputs]
        if any(binding is None for _, binding in bindings):
            return None, 'PH service completions must synchronize with their queue.'
        names = {binding[0][0] for _, binding in bindings}
        if len(names) != 1:
            return None, 'Each PH queue needs one service clock agent.'
        name = names.pop()
        if name in queue_names or name in clock_names or name not in snapshot.agents:
            return None, 'Each PH queue needs its own service clock agent.'
        clock = snapshot.agents[name]
        if (list(clock.states) != [f'phase_{i}' for i in range(len(clock.states))] or
                any(t.role != 'active' for t in clock.transitions)):
            return None, 'PH service clocks must be matrix-valued phase agents.'
        marks = {t.action for t in clock.transitions if t.action != '_phase'}
        actions = {binding[0][1] for _, binding in bindings}
        if marks != actions or len(actions) != len(bindings):
            return None, 'Every PH completion mark must have one queue service input.'
        routes = {}
        for input_name, (active, partners) in bindings:
            arrivals = [endpoint for endpoint in partners if endpoint != (q.name, input_name)]
            if len(arrivals) > 1 or any(name_ not in queue_names or
                                       action not in snapshot.agents[name_].queue_info['arrivals']
                                       for name_, action in arrivals):
                return None, 'A PH completion may route to at most one queue.'
            routes[active[1]] = {'input': input_name, 'partners': partners,
                                 'target': arrivals[0][0] if arrivals else None}
        progress = info['service_phase']
        has_phase = any(t.action == '_phase' and t.value > 0 for t in clock.transitions)
        if has_phase and (progress is None or passive_bindings.get((q.name, progress)) != ((name, '_phase'), ((q.name, progress),))):
            return None, 'PH service phase transitions must be enabled only while its queue is busy.'
        n = len(clock.states)
        if n > 256:
            return None, 'PH service clock exceeds the 256-phase inspection limit.'
        index = {state: i for i, state in enumerate(clock.states)}
        T = np.zeros((n, n))
        marked = {action: np.zeros((n, n)) for action in routes}
        for t in clock.transitions:
            i, j = index[t.source], index[t.target]
            if t.action == '_phase':
                if i != j:
                    T[i, j] += t.value
            else:
                marked[t.action][i, j] += t.value
        D1 = sum(marked.values(), np.zeros_like(T))
        exits = D1.sum(axis=1)
        T[np.diag_indices(n)] = -(T.sum(axis=1) + exits)
        if not np.any(exits > 0):
            return None, 'PH service must eventually complete.'
        try:
            embedded = np.linalg.solve(-T, D1)
            if (not np.all(np.isfinite(embedded)) or np.min(embedded) < -1e-10 or
                    not np.allclose(embedded.sum(axis=1), 1, rtol=0, atol=1e-10)):
                return None, 'Service completion phase transitions must form a stochastic matrix.'
            embedded = np.maximum(embedded, 0)
            embedded /= embedded.sum(axis=1, keepdims=True)
            from .lal_qbd import unique_closed_class
            graph = np.maximum(embedded, 0)
            np.fill_diagonal(graph, 0)
            if not unique_closed_class(csr_matrix(graph)):
                return None, 'The service completion phase chain must have one closed class.'
            alpha = stationary_generator(embedded - np.eye(n))
            if not np.all(np.isfinite(alpha)) or np.min(alpha) < -1e-10 or alpha.sum() <= 0:
                return None, 'Service completion phase probabilities are invalid.'
            alpha = np.maximum(alpha, 0)
            alpha /= alpha.sum()
            visits = np.linalg.solve(-T.T, alpha)
        except np.linalg.LinAlgError:
            return None, 'PH service subgenerator must be transient.'
        mean = float(visits.sum())
        if not np.isfinite(mean) or mean <= 0 or np.any(visits < -1e-10):
            return None, 'PH service subgenerator must be transient.'
        phase_dependent = False
        marking_scale = max(float(np.max(np.abs(D1))), np.finfo(float).tiny)
        for action, matrix in marked.items():
            probability = float(visits @ matrix @ np.ones(n))
            if probability < -1e-10 or probability > 1+1e-10:
                return None, 'PH completion routing probabilities are invalid.'
            routes[action]['probability'] = max(0.0, min(1.0, probability))
            if np.max(np.abs(matrix - probability*D1)) > 1e-10*marking_scale:
                phase_dependent = True
        clocks[q.name] = {'agent': clock, 'routes': routes, 'T': T, 'alpha': alpha,
                          'mean': mean, 'busy_phases': visits/mean, 'phase_dependent_routing': phase_dependent,
                          'correlated_reset': np.max(np.abs(D1 - np.outer(exits, alpha))) > 1e-10*marking_scale}
        clock_names.add(name)
    sources = [a for a in snapshot.agents.values() if a.name not in queue_names | clock_names]
    if not sources:
        return None, 'MAP network lowering requires independent MAP or MMAP sources.'
    marks = {}
    for source in sources:
        if (list(source.states) != [f'phase_{i}' for i in range(len(source.states))] or
                any(t.role != 'active' for t in source.transitions)):
            return None, 'MAP network lowering requires MAP or MMAP source agents.'
        marks[source.name] = list(dict.fromkeys(t.action for t in source.transitions if t.action != '_phase'))
        if not marks[source.name]:
            return None, 'Every MAP network source must have a mark.'
    sync = {}
    for active, partners in syncs:
        if active[0] in clock_names:
            clock_entry = next(c for c in clocks.values() if c['agent'].name == active[0])
            qname = next(name for name, c in clocks.items() if c is clock_entry)
            qinfo = snapshot.agents[qname].queue_info
            if active[1] in clock_entry['routes']:
                route = clock_entry['routes'][active[1]]
                if partners != route['partners']:
                    return None, 'Unsupported PH completion synchronization.'
                if route['target'] is not None:
                    sync[active] = route['target']
            elif active[1] == '_phase':
                if qinfo['service_phase'] is None or partners != ((qname, qinfo['service_phase']),):
                    return None, 'Unsupported PH progress synchronization.'
            else:
                return None, 'Unsupported PH clock action.'
            continue
        if len(partners) != 1 or partners[0][0] not in queue_names:
            return None, 'MAP network routing requires one queue input per synchronized event.'
        target, action = partners[0]
        if action not in snapshot.agents[target].queue_info['arrivals']:
            return None, 'MAP network routing can only target queue arrivals.'
        if active[0] in marks:
            if active[1] not in marks[active[0]]:
                return None, 'The MAP phase action must not be synchronized.'
        elif active[0] in queue_names:
            if active[1] not in snapshot.agents[active[0]].queue_info['routes']:
                return None, 'MAP network routing must use declared queue departures.'
        else:
            return None, 'Unsupported MAP network synchronization.'
        sync[active] = target
    endpoints = [(source.name, mark) for source in sources for mark in marks[source.name]]
    if any(endpoint not in sync for endpoint in endpoints):
        return None, 'Every MAP source mark must feed a queue.'
    targets = {sync[endpoint] for endpoint in endpoints}
    if len(targets) != 1 and not allow_split:
        return None, 'All source marks must feed the same queue to preserve their shared phases.'
    return (queues, sources, marks, sync, next(iter(targets)) if len(targets) == 1 else None, clocks), ''


def solve_composition(model, *, tol=1e-4, max_iter=100, verbose=False, max_phases=64,
                      traffic_method='auto', compress_method='exponential', fit_time=1.0, fit_tolerance=.05):
    snapshot = model._model()
    validate_model(snapshot, allow_unbounded=True)
    match, reason = recognize(snapshot)
    if match is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    queues, sources, marks, sync, target_queue, clocks = match
    import math
    phase_order = math.prod(len(source.states) for source in sources)
    mark_count = sum(len(marks[source.name]) for source in sources)
    local_bytes = sum(len(source.states)**2 * (len(marks[source.name]) + 2) * 8 for source in sources)
    if len(queues) > 100 or mark_count > 64 or local_bytes > 32 * 1024 * 1024:
        raise LineUnsupportedError('MAP network exceeds its queue, mark or source-storage limit.', error_id='LINE:unsupported:StateSpace')
    streams, source_distributions, action_rates = [], {}, {}
    offered = 0.0
    for source in sources:
        nphase = len(source.states)
        phase_index = {s: i for i, s in enumerate(source.states)}
        d0 = np.zeros((nphase, nphase))
        marked = {name: np.zeros((nphase, nphase)) for name in marks[source.name]}
        phase_reward = np.zeros(nphase)
        for transition in source.transitions:
            i, j = phase_index[transition.source], phase_index[transition.target]
            if transition.action == '_phase':
                phase_reward[i] += transition.value
                if i != j:
                    d0[i, j] += transition.value
            else:
                marked[transition.action][i, j] += transition.value
        d1 = sum(marked.values(), np.zeros_like(d0))
        d0[np.diag_indices(nphase)] = -(d0.sum(axis=1) + d1.sum(axis=1))
        graph = d0 + d1
        graph = graph.copy()
        np.fill_diagonal(graph, 0)
        if connected_components(csr_matrix(graph > 0), directed=True, connection='strong')[0] != 1:
            raise LineUnsupportedError('MAP network source phase processes must be irreducible.', error_id='LINE:unsupported:Model')
        pi = stationary_generator(d0 + d1)
        source_distributions[source.name] = pi
        action_rates[f'{source.name}._phase'] = float(pi @ phase_reward)
        for name, matrix in marked.items():
            rate = float(pi @ matrix @ np.ones(nphase))
            action_rates[f'{source.name}.{name}'] = rate
            offered += rate
        streams.append([d0, d1, *marked.values()])
    if offered <= 0:
        raise LineUnsupportedError('MAP network decomposition requires a positive offered arrival rate.',
                                   error_id='LINE:unsupported:Model')
    from ...api.mam.mmap_ops import mmap_super
    fitted_diagnostics = None
    selected_traffic = traffic_method
    if selected_traffic == 'auto':
        selected_traffic = ('exact' if phase_order <= min(64, max_phases) else
                            'interpos' if len(streams) > 1 else 'compress')
    materialize = phase_order * phase_order * (mark_count + 2) * 8 <= 32 * 1024 * 1024
    if selected_traffic == 'exact' and phase_order > min(64, max_phases):
        raise LineUnsupportedError('MAP network exceeds the exact source phase limit.', error_id='LINE:unsupported:StateSpace')
    aggregate = None
    if materialize:
        aggregate = streams[0]
        for stream in streams[1:]:
            aggregate = mmap_super(aggregate, stream, opt='default')
    if selected_traffic != 'exact':
        from .lal_traffic import fit_traffic
        traffic_description = {'streams': streams, 'marks': tuple(f'{s.name}.{mark}' for s in sources for mark in marks[s.name])}
        fitted, before_rate, after_rate, before_cov, after_cov, rate_error, covariance_error = fit_traffic(
            traffic_description, aggregate, method=selected_traffic, compress_method=compress_method,
            fit_time=fit_time, fit_tolerance=fit_tolerance)
        fitted_diagnostics = {'kind': 'offered', 'method': selected_traffic, 'exact': False, 'feasible': True,
                              'marks': traffic_description['marks'], 'original_streams': tuple(streams),
                              'original_matrices': None if aggregate is None else tuple(aggregate),
                              'fitted_matrices': tuple(fitted), 'fit_time': fit_time, 'fit_tolerance': fit_tolerance,
                              'original_rates': before_rate, 'fitted_rates': after_rate,
                              'original_count_covariance': before_cov, 'fitted_count_covariance': after_cov,
                              'rate_error': rate_error, 'count_covariance_error': covariance_error}
        if traffic_method == 'auto':
            fitted_diagnostics['fallback_reason'] = f'Exact source superposition has {phase_order} phases.'
        aggregate = fitted
    if aggregate is None or aggregate[0].shape[0] > max_phases:
        raise LineUnsupportedError('MAP network traffic exceeds the configured phase limit.', error_id='LINE:unsupported:StateSpace')
    if any(aggregate[0].shape[0] * len(clock['agent'].states) > max_phases for clock in clocks.values()):
        raise LineUnsupportedError('MAP/PH station exceeds the configured phase limit.', error_id='LINE:unsupported:StateSpace')
    d0, d1 = aggregate[:2]
    queue_index = {q.name: i for i, q in enumerate(queues)}
    routing = np.zeros((len(queues), len(queues)))
    for i, q in enumerate(queues):
        if q.name in clocks:
            for route in clocks[q.name]['routes'].values():
                if route['target'] is not None:
                    routing[i, queue_index[route['target']]] += route['probability']
        else:
            for action, probability in q.queue_info['routes'].items():
                if (q.name, action) in sync:
                    routing[i, queue_index[sync[(q.name, action)]]] += probability
    if max(abs(np.linalg.eigvals(routing))) >= 1-1e-12:
        raise LineUnsupportedError('MAP network routing must be open.', error_id='LINE:unsupported:Stability')
    external = np.zeros(len(queues))
    external[queue_index[target_queue]] = offered
    try:
        traffic = np.linalg.solve(np.eye(len(queues)) - routing.T, external)
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('MAP network traffic equations are singular.', error_id='LINE:unsupported:Numerical') from exc
    if not np.all(np.isfinite(traffic)) or np.any(traffic < -1e-10):
        raise LineUnsupportedError('MAP network traffic equations produced invalid rates.', error_id='LINE:unsupported:Numerical')
    traffic = np.maximum(traffic, 0)
    if any(traffic[i] <= 0 and q.name in clocks for i, q in enumerate(queues)):
        raise LineUnsupportedError('A PH station with no arrivals can retain an initial-dependent idle phase.',
                                   error_id='LINE:unsupported:Initial')
    service_means = [clocks[q.name]['mean'] if q.name in clocks else 1/q.queue_info['service_rate'] for q in queues]
    if any(traffic[i] * service_means[i] >= q.queue_info['servers']*(1-1e-12) for i, q in enumerate(queues)):
        raise LineUnsupportedError('A MAP network queue is unstable or critically loaded.', error_id='LINE:unsupported:Stability')
    if fitted_diagnostics is not None and offered > 0:
        fitted_total = float(np.sum(fitted_diagnostics['fitted_rates']))
        fitted_traffic = traffic * (fitted_total / offered)
        if any(fitted_traffic[i] * service_means[i] >= q.queue_info['servers']*(1-1e-12)
               for i, q in enumerate(queues)):
            raise LineUnsupportedError('Traffic fitting makes a MAP network queue unstable.', error_id='LINE:unsupported:Stability')
    from ... import Network, Source, Queue, Sink, OpenClass, MAP, PH, Exp, SchedStrategy
    from . import SolverMAM
    native_scale = max(float(np.max(np.abs(d0))), float(np.max(np.abs(d1))),
                       *(float(np.max(np.abs(clocks[q.name]['T']))) if q.name in clocks
                         else float(q.queue_info['service_rate']) for q in queues))
    if not np.isfinite(native_scale) or native_scale <= 0:
        raise LineUnsupportedError('MAP network has an invalid time scale.', error_id='LINE:unsupported:Numerical')
    network = Network('LAL_MAP_Network')
    native_source = Source(network, 'LALSource')
    native_queues = [Queue(network, f'LALQueue{i}', SchedStrategy.FCFS) for i in range(len(queues))]
    sink = Sink(network, 'LALSink')
    job = OpenClass(network, 'LALClass')
    native_source.set_arrival(job, MAP(d0/native_scale, d1/native_scale))
    for node, queue in zip(native_queues, queues):
        node.set_number_of_servers(queue.queue_info['servers'])
        if queue.name in clocks:
            clock = clocks[queue.name]
            node.set_service(job, PH(clock['alpha'], clock['T']/native_scale))
        else:
            node.set_service(job, Exp(queue.queue_info['service_rate']/native_scale))
    route = network.initRoutingMatrix()
    route.set(job, job, native_source, native_queues[queue_index[target_queue]], 1.0)
    for i, queue in enumerate(queues):
        exit_probability = 1.0 - routing[i].sum()
        for j, probability in enumerate(routing[i]):
            if probability:
                route.set(job, job, native_queues[i], native_queues[j], float(probability))
        if exit_probability > 1e-14:
            route.set(job, job, native_queues[i], sink, float(exit_probability))
    network.link(route)
    native = SolverMAM(network, method='dec.source', tol=tol, max_iter=max_iter, verbose=verbose,
                       space_max=max_phases)
    table = native.getAvgTable().set_index('Station')
    measures = []
    for i, queue in enumerate(queues):
        row = table.loc[f'LALQueue{i}']
        qlen = float(row['QLen'])
        if not np.isfinite(qlen) or qlen < 0:
            raise LineUnsupportedError('Native MAM decomposition returned an invalid queue length.', error_id='LINE:unsupported:Numerical')
        native_throughput = float(row['Tput']) * native_scale
        expected_throughput = (float(fitted_traffic[i]) if fitted_diagnostics is not None and offered > 0
                               else float(traffic[i]))
        throughput_scale = max(abs(expected_throughput), np.finfo(float).tiny)
        if (not np.isfinite(native_throughput) or
                abs(native_throughput - expected_throughput) > 1e-6*throughput_scale):
            raise LineUnsupportedError('Native MAM decomposition did not preserve the station traffic rate.',
                                       error_id='LINE:unsupported:Numerical')
        # The flow rates and mean busy fraction follow exactly from conservation
        # and exponential service, independently of the queue approximation.
        utilization = float(traffic[i] * service_means[i] / queue.queue_info['servers'])
        busy = utilization if queue.queue_info['servers'] == 1 else np.nan
        response = qlen/traffic[i] if traffic[i] > 0 else np.nan
        measures.append((queue.name, qlen, busy, utilization, float(traffic[i]), float(traffic[i]), float(response)))
    queue_table = pd.DataFrame(measures, columns=['Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'])
    state_rows = []
    for name, agent in snapshot.agents.items():
        if name in source_distributions:
            state_rows.extend((name, state, float(source_distributions[name][i])) for i, state in enumerate(agent.states))
        elif name not in {clock['agent'].name for clock in clocks.values()}:
            state_rows.append((name, 'unavailable', np.nan))
        else:
            qname = next(qname for qname, clock in clocks.items() if clock['agent'].name == name)
            clock = clocks[qname]
            utilization = traffic[queue_index[qname]] * clock['mean']
            probabilities = (np.full(len(agent.states), np.nan) if clock['correlated_reset'] or clock['phase_dependent_routing'] else
                             (1-utilization)*clock['alpha'] + utilization*clock['busy_phases'])
            state_rows.extend((name, state, float(probabilities[i])) for i, state in enumerate(agent.states))
    for i, queue in enumerate(queues):
        if queue.name in clocks:
            clock = clocks[queue.name]
            for action, route in clock['routes'].items():
                action_rates[f"{clock['agent'].name}.{action}"] = float(traffic[i]*route['probability'])
            phase_reward = np.zeros(len(clock['agent'].states))
            index = {state: j for j, state in enumerate(clock['agent'].states)}
            for t in clock['agent'].transitions:
                if t.action == '_phase':
                    phase_reward[index[t.source]] += t.value
            action_rates[f"{clock['agent'].name}._phase"] = float(
                traffic[i]*clock['mean'] * clock['busy_phases'] @ phase_reward)
        else:
            for action, probability in queue.queue_info['routes'].items():
                action_rates[f'{queue.name}.{action}'] = float(traffic[i]*probability)
    labels = list(dict.fromkeys(f'{name}.{t.action}' for name, agent in snapshot.agents.items()
                                for t in agent.transitions if t.role == 'active'))
    state_table = pd.DataFrame(state_rows, columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, action_rates[label]) for label in labels], columns=['Action', 'Throughput'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for result_table in (state_table, action_table, queue_table):
        result_table.attrs.update(method='dec.source', exact=False, truncated=truncated)
    residual = float(np.linalg.norm(traffic - external - routing.T @ traffic, ord=np.inf))
    result = LALMAPNetworkResult(state_table, action_table, queue_table, residual, truncated)
    result.traffic = (fitted_diagnostics if fitted_diagnostics is not None else
                      {'kind': 'offered', 'method': 'mmap_super', 'exact': True,
                       'marks': tuple(f'{s.name}.{mark}' for s in sources for mark in marks[s.name]),
                       'original_streams': tuple(streams), 'matrices': tuple(aggregate)})
    result.fallback_reason = None if fitted_diagnostics is None else fitted_diagnostics.get('fallback_reason')
    result.native_method = 'dec.source'
    result.native_time_scale = native_scale
    result.residual_kind = 'traffic_balance'
    result.approximation = 'Native MAM network decomposition; queue-state distributions unavailable.'
    result.phase_dependent_routing = tuple(name for name, clock in clocks.items() if clock['phase_dependent_routing'])
    result.correlated_service_reset = tuple(name for name, clock in clocks.items() if clock['correlated_reset'])
    result.unavailable_clock_phases = tuple(clock['agent'].name for clock in clocks.values()
                                            if clock['correlated_reset'] or clock['phase_dependent_routing'])
    result.unavailable_busy_probabilities = tuple(q.name for q in queues if q.queue_info['servers'] > 1)
    if result.phase_dependent_routing:
        result.approximation += ' Service-phase-dependent routing is replaced by its mean probabilities.'
    if result.correlated_service_reset:
        result.approximation += ' Correlated service resets are replaced by independent PH services.'
    result.converged = None  # The native analyzer does not expose a convergence certificate.
    result.native_internal_fitting = 'not exposed by native dec.source'
    result.tolerance = tol
    result.max_iterations = max_iter
    result.source_matrices = (d0, d1)
    result.source_marks = tuple(f'{s.name}.{mark}' for s in sources for mark in marks[s.name])
    result.routing = routing
    result.queue_rates = traffic
    return result

"""Marked-source network decomposition with explicit visit thinning."""
import math
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...api.io.errors import LineUnsupportedError
from ...lal.core import validate_model
from .lal_qbd import stationary_generator
from .lal_map_network import LALMAPNetworkResult, recognize


def solve_composition(model, *, tol=1e-4, max_iter=100, verbose=False, max_phases=64,
                      traffic_method='auto', compress_method='exponential', fit_time=1., fit_tolerance=.05):
    snapshot = model._model()
    validate_model(snapshot, allow_unbounded=True)
    match, reason = recognize(snapshot, allow_split=True)
    if match is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    queues, sources, marks, sync, _, clocks = match
    source_bytes = sum(len(s.states)**2 * (len(marks[s.name])+2)*8 for s in sources)
    if len(queues) > 100 or sum(len(marks[s.name]) for s in sources) > 64 or source_bytes > 32*1024*1024:
        raise LineUnsupportedError('Marked network exceeds its queue or mark limit.', error_id='LINE:unsupported:StateSpace')
    queue_index = {q.name: i for i, q in enumerate(queues)}
    count = len(queues)
    routing = np.zeros((count, count))
    for i, queue in enumerate(queues):
        if queue.name in clocks:
            for route in clocks[queue.name]['routes'].values():
                if route['target'] is not None:
                    routing[i, queue_index[route['target']]] += route['probability']
        else:
            for action, probability in queue.queue_info['routes'].items():
                if (queue.name, action) in sync:
                    routing[i, queue_index[sync[(queue.name, action)]]] += probability
    if max(abs(np.linalg.eigvals(routing))) >= 1-1e-12:
        raise LineUnsupportedError('Marked network routing must be open.', error_id='LINE:unsupported:Stability')
    try:
        visits = np.linalg.solve(np.eye(count)-routing, np.eye(count))
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('Marked network visit equations are singular.', error_id='LINE:unsupported:Numerical') from exc
    streams, distributions, action_rates = [], {}, {}
    for source in sources:
        n = len(source.states)
        if n*n*(len(marks[source.name])+2)*8 > 32*1024*1024:
            raise LineUnsupportedError('Marked source exceeds the storage limit.', error_id='LINE:unsupported:StateSpace')
        index = {state: i for i, state in enumerate(source.states)}
        d0 = np.zeros((n, n))
        marked = {mark: np.zeros((n, n)) for mark in marks[source.name]}
        phase_reward = np.zeros(n)
        for t in source.transitions:
            i, j = index[t.source], index[t.target]
            if t.action == '_phase':
                phase_reward[i] += t.value
                if i != j:
                    d0[i, j] += t.value
            else:
                marked[t.action][i, j] += t.value
        aggregate = sum(marked.values(), np.zeros_like(d0))
        d0[np.diag_indices(n)] = -(d0.sum(axis=1)+aggregate.sum(axis=1))
        generator = d0 + aggregate
        graph = generator.copy()
        np.fill_diagonal(graph, 0)
        if connected_components(csr_matrix(graph > 0), directed=True, connection='strong')[0] != 1:
            raise LineUnsupportedError('Marked source phases must be irreducible.', error_id='LINE:unsupported:Model')
        pi = stationary_generator(generator)
        distributions[source.name] = pi
        action_rates[f'{source.name}._phase'] = float(pi @ phase_reward)
        for mark, matrix in marked.items():
            action_rates[f'{source.name}.{mark}'] = float(pi @ matrix @ np.ones(n))
        streams.append((source, d0, marked))
    external = np.zeros(count)
    for source, _, marked in streams:
        for mark in marked:
            external[queue_index[sync[(source.name, mark)]]] += action_rates[f'{source.name}.{mark}']
    rates = visits.T @ external
    if not np.all(np.isfinite(rates)) or np.any(rates < -1e-10):
        raise LineUnsupportedError('Marked network traffic equations produced invalid rates.', error_id='LINE:unsupported:Numerical')
    rates = np.maximum(rates, 0)
    if any(rates[i] <= 0 and q.name in clocks for i, q in enumerate(queues)):
        raise LineUnsupportedError('A PH station with no arrivals can retain an initial-dependent idle phase.',
                                   error_id='LINE:unsupported:Initial')
    means = [clocks[q.name]['mean'] if q.name in clocks else 1/q.queue_info['service_rate'] for q in queues]
    if any(rates[i]*means[i] >= q.queue_info['servers']*(1-1e-12) for i, q in enumerate(queues)):
        raise LineUnsupportedError('A marked network queue is unstable or critically loaded.', error_id='LINE:unsupported:Stability')
    from ... import Network, Source, Queue, Sink, OpenClass, MAP, PH, Exp, SchedStrategy
    from ...api.mam.mmap_ops import mmap_super
    from .lal_traffic import fit_traffic
    from . import SolverMAM
    measures, station_fits, feedback_rates, native_scales = [], [], [], []
    for j, queue in enumerate(queues):
        inputs, labels, station_feedback = [], [], {}
        for source, d0, marked in streams:
            probabilities = {mark: float(visits[queue_index[sync[(source.name, mark)]], j]) for mark in marked}
            if any(p < -1e-10 for p in probabilities.values()):
                raise LineUnsupportedError('Marked network produced a negative visit count.', error_id='LINE:unsupported:Numerical')
            excess = {mark: max(0., probabilities[mark]-1)*action_rates[f'{source.name}.{mark}'] for mark in marked}
            station_feedback.update({f'{source.name}.{mark}': rate for mark, rate in excess.items() if rate > 0})
            kept = [max(0., min(1., probabilities[mark]))*matrix + excess[mark]*np.eye(d0.shape[0])
                    for mark, matrix in marked.items()]
            if not any(np.any(matrix > 0) for matrix in kept):
                continue
            hidden = sum(((1-max(0., min(1., probabilities[mark])))*matrix for mark, matrix in marked.items()),
                         np.zeros_like(d0))
            visible = sum(kept, np.zeros_like(d0))
            inputs.append([d0+hidden-sum(excess.values())*np.eye(d0.shape[0]), visible, *kept])
            labels.extend(f'{source.name}.{mark}' for mark in marked)
        feedback_rates.append(station_feedback)
        if not inputs or rates[j] <= 0:
            qlen = 0.0
            station_fits.append(None)
            native_scales.append(None)
        else:
            order = math.prod(stream[0].shape[0] for stream in inputs)
            selected = traffic_method
            if selected == 'auto':
                selected = 'exact' if order <= min(64, max_phases) else ('interpos' if len(inputs) > 1 else 'compress')
            materialize = order*order*(len(labels)+2)*8 <= 32*1024*1024
            aggregate = None
            if materialize:
                aggregate = inputs[0]
                for stream in inputs[1:]:
                    aggregate = mmap_super(aggregate, stream, opt='default')
            fit = None
            if selected != 'exact':
                description = {'streams': inputs, 'marks': labels}
                fitted, br, ar, bc, ac, re, ce = fit_traffic(description, aggregate, method=selected,
                                                               compress_method=compress_method,
                                                               fit_time=fit_time, fit_tolerance=fit_tolerance)
                fit = {'method': selected, 'marks': tuple(labels), 'original_rates': br, 'fitted_rates': ar,
                       'original_count_covariance': bc, 'fitted_count_covariance': ac,
                       'rate_error': re, 'count_covariance_error': ce,
                       'fit_time': fit_time, 'fit_tolerance': fit_tolerance}
                aggregate = fitted
            if aggregate is None or aggregate[0].shape[0] > max_phases:
                raise LineUnsupportedError('A marked station exceeds the phase limit.', error_id='LINE:unsupported:StateSpace')
            if queue.name in clocks and aggregate[0].shape[0] * len(clocks[queue.name]['agent'].states) > max_phases:
                raise LineUnsupportedError('A marked MAP/PH station exceeds the phase limit.', error_id='LINE:unsupported:StateSpace')
            fitted_rate = float(np.sum(fit['fitted_rates'])) if fit else float(rates[j])
            if fitted_rate*means[j] >= queue.queue_info['servers']*(1-1e-12):
                raise LineUnsupportedError('A fitted marked station is unstable.', error_id='LINE:unsupported:Stability')
            service_scale = (float(np.max(np.abs(clocks[queue.name]['T']))) if queue.name in clocks
                             else float(queue.queue_info['service_rate']))
            native_scale = max(float(np.max(np.abs(aggregate[0]))),
                               float(np.max(np.abs(aggregate[1]))), service_scale)
            if not np.isfinite(native_scale) or native_scale <= 0:
                raise LineUnsupportedError('Marked station has an invalid time scale.', error_id='LINE:unsupported:Numerical')
            native_scales.append(native_scale)
            network = Network('LAL_Marked_Station')
            src, node, sink = Source(network, 'Source'), Queue(network, 'Queue', SchedStrategy.FCFS), Sink(network, 'Sink')
            node.set_number_of_servers(queue.queue_info['servers'])
            job = OpenClass(network, 'Class')
            src.set_arrival(job, MAP(aggregate[0]/native_scale, aggregate[1]/native_scale))
            if queue.name in clocks:
                clock = clocks[queue.name]
                node.set_service(job, PH(clock['alpha'], clock['T']/native_scale))
            else:
                node.set_service(job, Exp(queue.queue_info['service_rate']/native_scale))
            network.link(Network.serial_routing(src, node, sink))
            native = SolverMAM(network, method='dec.source', tol=tol, max_iter=max_iter,
                               verbose=verbose, space_max=max_phases)
            native_row = native.getAvgTable().set_index('Station').loc['Queue']
            qlen = float(native_row['QLen'])
            if not np.isfinite(qlen) or qlen < 0:
                raise LineUnsupportedError('Marked station decomposition returned invalid queue length.',
                                           error_id='LINE:unsupported:Numerical')
            native_throughput = float(native_row['Tput']) * native_scale
            throughput_scale = max(abs(fitted_rate), np.finfo(float).tiny)
            if (not np.isfinite(native_throughput) or
                    abs(native_throughput - fitted_rate) > 1e-6*throughput_scale):
                raise LineUnsupportedError('Native MAM station did not preserve the fitted traffic rate.',
                                           error_id='LINE:unsupported:Numerical')
            station_fits.append(fit)
        util = float(rates[j]*means[j]/queue.queue_info['servers'])
        busy = util if queue.queue_info['servers'] == 1 else np.nan
        response = qlen/rates[j] if rates[j] > 0 else np.nan
        measures.append((queue.name, qlen, busy, util, float(rates[j]), float(rates[j]), float(response)))
    state_rows = []
    for name, agent in snapshot.agents.items():
        if name in distributions:
            state_rows.extend((name, state, float(distributions[name][i])) for i, state in enumerate(agent.states))
        elif name in queue_index:
            state_rows.append((name, 'unavailable', np.nan))
        else:
            qname = next(qname for qname, clock in clocks.items() if clock['agent'].name == name)
            clock = clocks[qname]
            utilization = rates[queue_index[qname]]*clock['mean']
            p = (np.full(len(agent.states), np.nan) if clock['correlated_reset'] or clock['phase_dependent_routing'] else
                 (1-utilization)*clock['alpha'] + utilization*clock['busy_phases'])
            state_rows.extend((name, state, float(p[i])) for i, state in enumerate(agent.states))
    for j, queue in enumerate(queues):
        if queue.name in clocks:
            clock = clocks[queue.name]
            for action, route in clock['routes'].items():
                action_rates[f"{clock['agent'].name}.{action}"] = float(rates[j]*route['probability'])
            reward = np.zeros(len(clock['agent'].states))
            index = {state: i for i, state in enumerate(clock['agent'].states)}
            for t in clock['agent'].transitions:
                if t.action == '_phase':
                    reward[index[t.source]] += t.value
            action_rates[f"{clock['agent'].name}._phase"] = float(rates[j]*means[j]*clock['busy_phases'] @ reward)
        else:
            for action, probability in queue.queue_info['routes'].items():
                action_rates[f'{queue.name}.{action}'] = float(rates[j]*probability)
    labels = list(dict.fromkeys(f'{name}.{t.action}' for name, agent in snapshot.agents.items()
                                for t in agent.transitions if t.role == 'active'))
    state_table = pd.DataFrame(state_rows, columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, action_rates[label]) for label in labels], columns=['Action', 'Throughput'])
    queue_table = pd.DataFrame(measures, columns=['Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (state_table, action_table, queue_table):
        table.attrs.update(method='marked.thinning', exact=False, truncated=truncated)
    residual = float(np.linalg.norm(rates-external-routing.T@rates, ord=np.inf))
    result = LALMAPNetworkResult(state_table, action_table, queue_table, residual, truncated, method='marked.thinning')
    result.approximation = ('Visit thinning ignores queue-induced changes to source correlations and network delays; '
                            'visits beyond the first are approximated as independent Poisson events.')
    result.phase_dependent_routing = tuple(name for name, clock in clocks.items() if clock['phase_dependent_routing'])
    result.correlated_service_reset = tuple(name for name, clock in clocks.items() if clock['correlated_reset'])
    result.unavailable_clock_phases = tuple(clock['agent'].name for clock in clocks.values()
                                            if clock['correlated_reset'] or clock['phase_dependent_routing'])
    result.unavailable_busy_probabilities = tuple(q.name for q in queues if q.queue_info['servers'] > 1)
    if result.phase_dependent_routing:
        result.approximation += ' Service-phase-dependent routing is replaced by its mean probabilities.'
    if result.correlated_service_reset:
        result.approximation += ' Correlated service resets are replaced by independent PH services.'
    # Expected visits of a mark beyond the first are clipped from the marked
    # stream and re-injected as independent Poisson traffic (the rate below).
    # Name it explicitly so the fidelity report shows how much of each
    # station's input lost its source correlation, not only that some did.
    result.poissonised_visit_excess = {q.name: dict(feedback_rates[j]) for j, q in enumerate(queues)
                                       if feedback_rates[j]}
    if result.poissonised_visit_excess:
        total = sum(sum(rates_by_mark.values()) for rates_by_mark in result.poissonised_visit_excess.values())
        result.approximation += (f' Poissonised visit excess (rate {total:.6g} in total) at: '
                                 + ', '.join(result.poissonised_visit_excess) + '.')
    result.residual_kind = 'traffic_balance'
    result.converged = None
    result.native_internal_fitting = 'not exposed by native dec.source'
    result.routing = routing
    result.queue_rates = rates
    result.native_time_scales = dict(zip((q.name for q in queues), native_scales))
    result.traffic = {'method': 'marked.thinning', 'exact': False, 'visits': visits,
                      'stations': tuple(q.name for q in queues),
                      'station_fits': station_fits, 'feedback_poisson_rates': feedback_rates,
                      'poissonised_visit_excess': result.poissonised_visit_excess}
    return result

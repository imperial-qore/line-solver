"""Lossless lowering of open exponential LAL networks to scalar QBD factors."""
from dataclasses import dataclass
import math

import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp

from ...api.io.errors import LineUnsupportedError
from ...lal.core import passive_endpoints, validate_model


@dataclass
class LALJacksonResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    queue_means: dict
    residual: float
    truncated: bool
    exact: bool
    traffic: object = None
    method: str = 'jackson'
    fallback_reason: str | None = None


def recognize(snapshot):
    """Conservatively recognize independent Poisson inputs and open M/M/c routing."""
    if snapshot.min_syncs:
        return None, 'Jackson lowering does not support minimum synchronizations.'
    queues = [agent for agent in snapshot.agents.values() if agent.queue_info is not None]
    if not queues or any(q.queue_info['capacity'] is not None or q.queue_info['service_inputs'] for q in queues):
        return None, 'Jackson lowering requires unbounded exponential queue declarations.'
    names = {q.name for q in queues}
    sources = [agent for agent in snapshot.agents.values() if agent.name not in names]
    if any(len(a.states) != 1 or any(t.role != 'active' or t.source != t.target for t in a.transitions)
           for a in sources):
        return None, 'Jackson lowering requires independent one-phase Poisson source agents.'
    sync = {}
    for active, passive in snapshot.syncs:
        partners = passive_endpoints(passive)
        if len(partners) != 1 or partners[0][0] not in names:
            return None, 'Jackson routing requires one unbounded queue input per synchronized event.'
        target, action = partners[0]
        queue = snapshot.agents[target]
        if action not in queue.queue_info['arrivals']:
            return None, 'Jackson routing can only target declared queue arrivals.'
        if active[0] in names and active[1] not in snapshot.agents[active[0]].queue_info['routes']:
            return None, 'Jackson routing can only synchronize declared queue departures.'
        sync[active] = target
    return (queues, sources, sync), ''


def solve_composition(model, *, max_states=50000):
    snapshot = model._model()
    validate_model(snapshot, allow_unbounded=True)
    recognized, reason = recognize(snapshot)
    if recognized is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    if not isinstance(max_states, int) or isinstance(max_states, bool) or max_states <= 0:
        raise ValueError('lal_max_states must be a positive integer')
    queues, sources, sync = recognized
    index = {q.name: i for i, q in enumerate(queues)}
    n = len(queues)
    if n > 512:
        raise LineUnsupportedError('Jackson traffic system exceeds 512 queues.', error_id='LINE:unsupported:StateSpace')
    external = np.zeros(n)
    source_rates = {}
    for agent in sources:
        for t in agent.transitions:
            endpoint = (agent.name, t.action)
            source_rates[endpoint] = source_rates.get(endpoint, 0.0) + t.value
    for endpoint, rate in source_rates.items():
        if endpoint in sync:
            external[index[sync[endpoint]]] += rate
    routing = np.zeros((n, n))
    for i, q in enumerate(queues):
        for action, probability in q.queue_info['routes'].items():
            target = sync.get((q.name, action))
            if target is not None:
                routing[i, index[target]] += probability
    if float(max(abs(np.linalg.eigvals(routing)))) >= 1 - 1e-12:
        raise LineUnsupportedError('Jackson routing must be open, with every job eventually departing.',
                                   error_id='LINE:unsupported:Stability')
    try:
        rates = np.linalg.solve(np.eye(n) - routing.T, external)
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('Jackson traffic equations are singular.', error_id='LINE:unsupported:Numerical') from exc
    residual = float(np.linalg.norm(rates - external - routing.T @ rates, ord=np.inf))
    if not np.all(np.isfinite(rates)) or np.min(rates) < -1e-10 or residual > 1e-8*max(1., float(np.max(rates))):
        raise LineUnsupportedError('Jackson traffic equations produced invalid rates.', error_id='LINE:unsupported:Numerical')
    rates = np.maximum(rates, 0)
    states, queue_means = [], {}
    distributions = {}
    for i, q in enumerate(queues):
        rate, mu, servers = float(rates[i]), float(q.queue_info['service_rate']), q.queue_info['servers']
        rho = rate/(servers*mu)
        if rho >= 1 - 1e-12:
            raise LineUnsupportedError(f'Jackson queue {q.name} is unstable or critically loaded (utilization {rho:g}).',
                                       error_id='LINE:unsupported:Stability')
        if max_states < servers+1:
            raise LineUnsupportedError('Jackson display limit must exceed the number of servers.', error_id='LINE:unsupported:StateSpace')
        if rate == 0:
            probabilities, tail, mean = [1.0], 0.0, 0.0
        else:
            a = rate/mu
            levels = np.arange(servers + 1, dtype=float)
            log_weights = levels*np.log(a) - gammaln(levels+1)
            log_norm = logsumexp(np.r_[log_weights[:-1], log_weights[-1] - np.log1p(-rho)])
            p_c = math.exp(log_weights[-1] - log_norm)
            erlang_c = p_c/(1-rho)
            mean = a + erlang_c*rho/(1-rho)
            probabilities = []
            display_limit = min(max_states, max(1000, servers+1))
            for k in range(display_limit):
                probability = (math.exp(log_weights[k] - log_norm) if k <= servers else
                               p_c * rho**(k-servers))
                probabilities.append(probability)
                if k >= servers and probabilities[-1]*rho/(1-rho) < 1e-10:
                    break
            tail = probabilities[-1]*rho/(1-rho)
        distributions[q.name] = (probabilities, tail)
        queue_means[q.name] = mean
    for name, agent in snapshot.agents.items():
        if name in index:
            probabilities, tail = distributions[name]
            states.extend((name, f'n_{k}', float(probability)) for k, probability in enumerate(probabilities))
            states.append((name, f'n_ge_{len(probabilities)}', float(tail)))
        else:
            states.append((name, agent.states[0], 1.0))
    action_rates = {f'{name}.{action}': rate for (name, action), rate in source_rates.items()}
    for i, q in enumerate(queues):
        for action, probability in q.queue_info['routes'].items():
            action_rates[f'{q.name}.{action}'] = float(rates[i] * probability)
    labels = list(dict.fromkeys(f'{name}.{t.action}' for name, agent in snapshot.agents.items()
                                for t in agent.transitions if t.role == 'active'))
    actions = [(label, action_rates[label]) for label in labels]
    state_table = pd.DataFrame(states, columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame(actions, columns=['Action', 'Throughput'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (state_table, action_table):
        table.attrs.update(method='jackson', exact=not truncated, truncated=truncated)
    result = LALJacksonResult(state_table, action_table, queue_means, residual, truncated, not truncated)
    result.routing = routing
    result.residual_kind = 'traffic_balance'
    result.external_rates = external
    result.queue_rates = rates
    return result

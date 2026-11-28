"""Finite LAL mean-field approximation for general atomic synchronizations.

Joint agent states are approximated by independent local marginals. Event
rates are averaged over the other participants, retaining local state
dependence and the declared minimum rule. This is not an RCAT certificate.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...api.io.errors import LineUnsupportedError
from ...api.mc import ctmc_solve
from ...lal.core import event_kernel, passive_endpoints, validate_model


@dataclass
class LALMeanFieldResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    iterations: int
    converged: bool
    residual: float
    diagnostics: dict
    method: str = 'meanfield'
    exact: bool = False


def expected_min(distributions, cutoff=None):
    """Expectation of a minimum using products of discrete survival laws."""
    if cutoff is not None and cutoff <= 0:
        return 0.0
    if not distributions:
        return float(cutoff) if cutoff is not None else 0.0
    values = {float(x) for rates, _ in distributions for x in rates if x > 0}
    if cutoff is not None:
        values = {value for value in values if value < cutoff}
        values.add(float(cutoff))
    points = sorted(values)
    last = 0.0
    total = 0.0
    for point in points:
        probability = np.prod([float(np.sum(pi[rates >= point])) for rates, pi in distributions])
        total += (point - last) * probability
        last = point
    return float(total)


def solve_composition(model, *, tol=1e-4, max_iter=100, damping=.5):
    snapshot = model._model()
    validate_model(snapshot)
    if not np.isfinite(tol) or tol <= 0 or int(max_iter) != max_iter or max_iter <= 0:
        raise ValueError('Mean-field tolerance and maximum iterations must be positive')
    agents = list(snapshot.agents.values())
    names = {agent.name: i for i, agent in enumerate(agents)}
    indexes = [{s: i for i, s in enumerate(agent.states)} for agent in agents]
    labels, _ = event_kernel(snapshot)
    ordinary = {a: passive_endpoints(p) for a, p in snapshot.syncs}
    min_members = {endpoint for active, _ in snapshot.min_syncs for endpoint in active}
    events = {}

    def matrix(endpoint, role):
        i = names[endpoint[0]]
        block = np.zeros((len(agents[i].states), len(agents[i].states)))
        for t in agents[i].transitions:
            if t.role == role and t.action == endpoint[1]:
                block[indexes[i][t.source], indexes[i][t.target]] += t.value
        totals = block.sum(axis=1)
        probability = np.divide(block, totals[:, None], out=np.zeros_like(block), where=totals[:, None] > 0)
        return i, totals, probability

    for i, agent in enumerate(agents):
        for action in dict.fromkeys(t.action for t in agent.transitions if t.role == 'active'):
            endpoint = (agent.name, action)
            if endpoint in min_members:
                continue
            label = f'{agent.name}.{action}'
            events[label] = ([matrix(endpoint, 'active')],
                             [matrix(p, 'passive') for p in ordinary.get(endpoint, ())])
    for active, passive in snapshot.min_syncs:
        label = f'{active[0][0]}.{active[0][1]}'
        events[label] = ([matrix(endpoint, 'active') for endpoint in active],
                         [matrix(endpoint, 'passive') for endpoint in passive])

    def local_solve(marginals):
        blocks = [np.zeros((len(agent.states), len(agent.states))) for agent in agents]
        throughputs = {}
        for label in labels:
            active, passive = events[label]
            distributions = [(totals, marginals[i]) for i, totals, _ in active]
            active_rate = expected_min(distributions)
            enabled = [float(np.sum(marginals[i][totals > 0])) for i, totals, _ in passive]
            throughputs[label] = active_rate * float(np.prod(enabled))
            for active_index, (i, totals, probability) in enumerate(active):
                others = distributions[:active_index] + distributions[active_index + 1:]
                factors = np.array([expected_min(others, cutoff=value) for value in totals])
                blocks[i] += factors[:, None] * float(np.prod(enabled)) * probability
            for pindex, (i, totals, probability) in enumerate(passive):
                other_enabled = float(np.prod(enabled[:pindex] + enabled[pindex + 1:]))
                factors = (totals > 0).astype(float) * active_rate * other_enabled
                blocks[i] += factors[:, None] * probability
        updated = []
        for i, off in enumerate(blocks):
            np.fill_diagonal(off, 0.0)
            if connected_components(csr_matrix(off), directed=True, connection='strong')[0] != 1:
                raise LineUnsupportedError(
                    f'Mean-field local chain for {agents[i].name} is reducible; '
                    'the stationary approximation is not uniquely determined.',
                    error_id='LINE:unsupported:ReducibleCTMC')
            q = off - np.diag(off.sum(axis=1))
            updated.append(np.asarray(ctmc_solve(q), dtype=float).ravel())
        return updated, throughputs

    marginals = [np.full(len(agent.states), 1 / len(agent.states)) for agent in agents]
    converged = False
    residual = float('inf')
    for iteration in range(1, int(max_iter) + 1):
        updated, _ = local_solve(marginals)
        residual = max(float(np.sum(np.abs(a - b))) for a, b in zip(updated, marginals))
        if residual <= tol:
            converged = True
            break
        marginals = [(1 - damping) * old + damping * new for old, new in zip(marginals, updated)]
    _, throughputs = local_solve(marginals)
    state_table = pd.DataFrame([(agent.name, state, float(marginals[i][j]))
                                for i, agent in enumerate(agents) for j, state in enumerate(agent.states)],
                               columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, throughputs[label]) for label in labels],
                                columns=['Action', 'Throughput'])
    attrs = {'method': 'meanfield', 'exact': False, 'converged': converged,
             'fixed_point_residual': residual, 'product_form_certified': False}
    state_table.attrs.update(attrs)
    action_table.attrs.update(attrs)
    diagnostics = {'product_form_certified': False, 'fixed_point_residual': residual,
                   'approximation': 'independent local marginals', 'damping': damping,
                   'certificate_reason': 'Mean-field independence is an approximation, not an RCAT proof.'}
    return LALMeanFieldResult(state_table, action_table, iteration, converged, residual, diagnostics)

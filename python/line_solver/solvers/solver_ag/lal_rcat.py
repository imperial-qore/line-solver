"""Finite-agent RCAT fixed-point approximations for LAL compositions.

The result is an approximation unless the additional product-form conditions
are established. Passive actions must be enabled in every local state.
"""
from dataclasses import dataclass, field
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...api.mc import ctmc_solve
from ...api.io.errors import LineUnsupportedError
from ...lal.core import validate_model, passive_endpoints


@dataclass
class LALRCATResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    reversed_rates: np.ndarray
    rcat_residual: float
    iterations: int
    converged: bool
    method: str = 'inaprc'
    exact: bool = False
    diagnostics: dict = field(default_factory=dict)


def _lower_minimum(snapshot):
    """Lower a provably dominated minimum without changing its event law."""
    from copy import deepcopy
    from dataclasses import replace
    from fractions import Fraction
    lowered = deepcopy(snapshot)
    transformations = []
    for active, passive in snapshot.min_syncs:
        rates = []
        for name, label in active:
            agent = snapshot.agents[name]
            totals = [sum(Fraction.from_float(t.value) for t in agent.transitions
                          if t.role == 'active' and t.action == label and t.source == state)
                      for state in agent.states]
            if any(value <= 0 for value in totals):
                return None, 'AG minimum-rate lowering requires each supplier to be enabled in every state.'
            rates.append(totals)
        bottleneck = next((i for i, local in enumerate(rates)
                           if all(max(local) <= min(other) for j, other in enumerate(rates) if j != i)), None)
        if bottleneck is None:
            return None, ('AG minimum-rate lowering requires one supplier to be the bottleneck '
                          'in every combination of local states.')
        trigger = active[bottleneck]
        others = tuple(endpoint for i, endpoint in enumerate(active) if i != bottleneck)
        for name, label in others:
            agent = lowered.agents[name]
            agent.transitions = [replace(t, role='passive') if t.action == label and t.role == 'active' else t
                                 for t in agent.transitions if not (t.action == label and t.role == 'active' and t.value == 0)]
        lowered.syncs.append((trigger, tuple((*others, *passive))))
        transformations.append({'type': 'dominated_minimum', 'active': trigger,
                                'event_label': active[0], 'other_suppliers': others})
    lowered.min_syncs = []
    return lowered, transformations


def structural_support(snapshot, method='inaprc'):
    """Check decomposition constraints without building a global state space."""
    validate_model(snapshot)
    snapshot, reason = _lower_minimum(snapshot)
    if snapshot is None:
        return False, reason
    for (_, _), passive in snapshot.syncs:
        partners = passive_endpoints(passive)
        for pname, plabel in partners:
            agent = snapshot.agents[pname]
            enabled = {t.source for t in agent.transitions if t.role == 'passive' and t.action == plabel and t.value > 0}
            if any(state not in enabled for state in agent.states):
                return False, (f'SolverAG LAL {method} requires {pname}.{plabel} to be enabled in every state; '
                               'use the finite CTMC path for blocking interactions.')
    for agent in snapshot.agents.values():
        index = {state: i for i, state in enumerate(agent.states)}
        graph = np.zeros((len(agent.states), len(agent.states)))
        for t in agent.transitions:
            if t.value > 0 and t.source != t.target:
                graph[index[t.source], index[t.target]] = 1
        if connected_components(csr_matrix(graph), directed=True, connection='strong')[0] != 1:
            return False, (f'SolverAG LAL {method} requires an irreducible isolated agent; '
                           f'{agent.name} is structurally reducible.')
    return True, None


def certificate_support(snapshot):
    """Check the certificate's conservative structural prerequisites."""
    snapshot, reason = _lower_minimum(snapshot)
    if snapshot is None:
        return False, reason
    agents = list(snapshot.agents.values())
    if len(snapshot.syncs) > 12 or any(len(a.states) > 12 for a in agents):
        return False, 'Certificate supports at most 12 actions and 12 states per finite agent.'
    synced = {endpoint for endpoint, _ in snapshot.syncs}
    for agent in agents:
        index = {state: i for i, state in enumerate(agent.states)}
        graph = np.zeros((len(agent.states), len(agent.states)))
        for t in agent.transitions:
            if t.role == 'active' and (agent.name, t.action) not in synced and t.source != t.target and t.value > 0:
                graph[index[t.source], index[t.target]] = 1
        if connected_components(csr_matrix(graph), directed=True, connection='strong')[0] != 1:
            from math import prod
            if prod(len(a.states) for a in agents) > 10000:
                return False, ('Autonomous transitions are not irreducible and full reachability '
                               'exceeds the 10000-state certificate limit.')
    return True, None


def compare_with_ctmc(model, result, max_states=None):
    """Numerically compare the product of agent marginals with the exact finite CTMC.

    The errors ``max_probability_error``, ``total_variation`` and
    ``generator_residual`` compare the product CONDITIONED on the reachable
    states. Conditioning can hide product mass on states the CTMC never
    reaches, so that mass is reported separately as
    ``unreachable_product_mass``, and ``unconditioned_total_variation``
    compares the raw product, counting the unreachable mass as error.
    """
    if max_states is not None and (not isinstance(max_states, int) or isinstance(max_states, bool)
                                   or max_states <= 0):
        raise ValueError('max_states must be None or a positive integer')
    from ...lal.ctmc import solve_composition as solve_ctmc
    exact = solve_ctmc(model, max_states=max_states)
    agents = list(model._model().agents)
    marginals = result.state_table.set_index(['Agent', 'State'])['Probability']
    groups = result.diagnostics.get('group_distributions')
    if groups is not None:
        index = {name: i for i, name in enumerate(agents)}
        group_lookup = [(tuple(index[name] for name in group['agents']),
                         dict(zip(group['states'], group['probabilities']))) for group in groups]
        product = np.asarray([np.prod([lookup.get(tuple(state[i] for i in positions), 0.0)
                                       for positions, lookup in group_lookup]) for state in exact.states], dtype=float)
    else:
        product = np.asarray([np.prod([marginals.loc[(name, value)] for name, value in zip(agents, state)])
                              for state in exact.states], dtype=float)
    mass = float(product.sum())
    if not np.isfinite(mass):
        raise ValueError('The product of agent marginals is not finite on the reachable states')
    # The marginals (or group distributions) each sum to one, so the product
    # has unit mass over the full product space; what is missing here sits on
    # unreachable states.
    unreachable = max(0.0, 1.0 - mass)
    unconditioned_tv = float((np.sum(np.abs(product - exact.probabilities)) + unreachable) / 2)
    if mass <= 0:
        raise ValueError('The product of agent marginals has no mass on the reachable states')
    product = product / mass
    difference = product - exact.probabilities
    q = exact.compiled.generator
    exact_marginals = exact.state_table.set_index(['Agent', 'State'])['Probability']
    marginal_error = (marginals - exact_marginals).abs().max()
    approximate_actions = result.action_table.set_index('Action')['Throughput']
    exact_actions = exact.action_table.set_index('Action')['Throughput']
    action_error = (approximate_actions - exact_actions).abs().max()
    return {'states': len(exact.states), 'reachable_product_mass': mass,
            'unreachable_product_mass': unreachable,
            'unconditioned_total_variation': unconditioned_tv,
            'max_probability_error': float(np.max(np.abs(difference))),
            'max_marginal_error': float(marginal_error),
            'max_action_throughput_error': float(action_error) if len(exact_actions) else 0.0,
            'total_variation': float(np.sum(np.abs(difference)) / 2),
            'generator_residual': float(np.linalg.norm(product @ q, ord=1)),
            'numerical_comparison_only': True}


def certify_result(model, result, tol):
    """Replace an approximate solution with an exactly verified RCAT solution."""
    if not result.converged:
        return False, 'The reversed-rate fixed point did not converge.'
    from .lal_certificate import certify
    snapshot, transformations = _lower_minimum(model._model())
    if snapshot is None:
        return False, transformations
    proof, reason = certify(snapshot, result.reversed_rates, tol)
    if proof is None:
        return False, reason
    agents = list(snapshot.agents.values())
    rates, marginals = proof['rates'], proof['marginals']
    result.reversed_rates = np.asarray([float(x) for x in rates])
    result.state_table['Probability'] = [float(value) for marginal in marginals for value in marginal]
    throughputs = {}
    renames = {'.'.join(t['active']): '.'.join(t['event_label'])
               for t in result.diagnostics.get('transformations', [])}
    for k, agent in enumerate(agents):
        index = {state: i for i, state in enumerate(agent.states)}
        for label in dict.fromkeys(t.action for t in agent.transitions if t.role == 'active'):
            from fractions import Fraction
            value = sum(marginals[k][index[t.source]] * Fraction.from_float(t.value)
                        for t in agent.transitions if t.role == 'active' and t.action == label)
            key = f'{agent.name}.{label}'
            throughputs[renames.get(key, key)] = float(value)
    result.action_table['Throughput'] = [throughputs[label] for label in result.action_table['Action']]
    result.rcat_residual = 0.0
    result.exact = True
    result.method = 'rcat'
    result.diagnostics.update(product_form_certified=True, certificate_reason=None,
                              certificate_type='exact rational local balance',
                              irreducibility_proof=proof['irreducibility'],
                              certificate_rates=[str(rate) for rate in rates])
    for action, rate in zip(result.diagnostics['actions'], rates):
        action['effective_rate'] = float(rate)
        action['reversed_rates_by_state'] = np.full_like(action['reversed_rates_by_state'], float(rate))
        action['reversed_rate_residual'] = 0.0
    for table in (result.state_table, result.action_table):
        table.attrs.update(method='rcat', exact=True, product_form_certified=True, rcat_residual=0.0)
    return True, None


def solve_composition(model, tol=1e-4, max_iter=100, method='inaprc'):
    original = model._model()
    validate_model(original)
    if method not in ('inap', 'inaprc'):
        raise ValueError('finite LAL RCAT method must be inap or inaprc')
    ok, reason = structural_support(original, method)
    if not ok:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Synchronization')
    snapshot, transformations = _lower_minimum(original)
    renames = {'.'.join(t['active']): '.'.join(t['event_label']) for t in transformations}
    if not np.isfinite(tol) or tol <= 0 or int(max_iter) != max_iter or max_iter <= 0:
        raise ValueError('RCAT tolerance and maximum iterations must be positive')
    agents = list(snapshot.agents.values())
    names = {a.name: i for i, a in enumerate(agents)}
    indexes = [{state: j for j, state in enumerate(a.states)} for a in agents]
    actions = []
    active_synced = {a for a, _ in snapshot.syncs}
    local = [np.zeros((len(a.states), len(a.states))) for a in agents]
    for k, agent in enumerate(agents):
        for t in agent.transitions:
            if t.role == 'active' and (agent.name, t.action) not in active_synced:
                local[k][indexes[k][t.source], indexes[k][t.target]] += t.value
    for (aname, alabel), passive in snapshot.syncs:
        partners = passive_endpoints(passive)
        ai = names[aname]
        active = np.zeros_like(local[ai])
        for t in agents[ai].transitions:
            if t.role == 'active' and t.action == alabel:
                active[indexes[ai][t.source], indexes[ai][t.target]] += t.value
        passive_matrices = []
        for pname, plabel in partners:
            pi = names[pname]
            matrix = np.zeros_like(local[pi])
            for t in agents[pi].transitions:
                if t.role == 'passive' and t.action == plabel:
                    matrix[indexes[pi][t.source], indexes[pi][t.target]] += t.value
            totals = matrix.sum(axis=1)
            if np.any(totals <= 0):
                raise LineUnsupportedError(f'{pname}.{plabel} must be enabled in every state.',
                                           error_id='LINE:unsupported:Blocking')
            passive_matrices.append((pi, matrix / totals[:, None]))
        label = f'{aname}.{alabel}'
        actions.append((ai, passive_matrices, active, renames.get(label, label)))

    def stationary(rates):
        results = []
        for k, base in enumerate(local):
            off = base.copy()
            for rate, (ai, partners, active, _) in zip(rates, actions):
                if ai == k: off += active
                for pi, passive in partners:
                    if pi == k: off += rate * passive
            np.fill_diagonal(off, 0.0)
            ncomponents = connected_components(csr_matrix(off), directed=True, connection='strong')[0]
            if ncomponents != 1:
                raise LineUnsupportedError(
                    f'SolverAG LAL {method} requires an irreducible isolated agent; {agents[k].name} is reducible.',
                    error_id='LINE:unsupported:ReducibleCTMC')
            q = off - np.diag(off.sum(axis=1))
            results.append(np.asarray(ctmc_solve(q), dtype=float).ravel())
        return results

    rates = np.ones(len(actions))
    converged = not actions
    iterations = 0
    diff = 0.0
    marginals = stationary(rates)
    for iterations in range(1, int(max_iter) + 1) if actions else ():
        new_rates = []
        for ai, _, active, _ in actions:
            incoming = marginals[ai] @ active
            if method == 'inaprc':
                new_rate = float(incoming.sum())
            else:
                valid = (active.sum(axis=0) > 0) & (marginals[ai] > 0) & (incoming > 0)
                new_rate = float(np.mean(incoming[valid] / marginals[ai][valid])) if np.any(valid) else 0.0
            new_rates.append(new_rate)
        new_rates = np.asarray(new_rates)
        next_marginals = stationary(new_rates)
        diff = max(np.max(np.abs(new_rates - rates)),
                   max(float(np.sum(np.abs(a - b))) for a, b in zip(next_marginals, marginals)))
        rates, marginals = new_rates, next_marginals
        if diff <= tol:
            converged = True
            break
    residual = max((float(np.linalg.norm(marginals[ai] @ active - rate * marginals[ai], ord=1))
                    for rate, (ai, _, active, _) in zip(rates, actions)), default=0.0)
    action_diagnostics = []
    for rate, (ai, partners, active, label) in zip(rates, actions):
        incoming = marginals[ai] @ active
        reversed_by_state = np.divide(incoming, marginals[ai], out=np.full_like(incoming, np.nan),
                                      where=marginals[ai] > 0)
        action_diagnostics.append({
            'action': label, 'active_agent': agents[ai].name,
            'passive_agent': agents[partners[0][0]].name if len(partners) == 1 else None,
            'passive_agents': [agents[pi].name for pi, _ in partners],
            'effective_rate': float(rate), 'reversed_rates_by_state': reversed_by_state.copy(),
            'reversed_rate_residual': (float(np.max(np.abs(reversed_by_state - rate)))
                                       if np.all(np.isfinite(reversed_by_state)) else float('inf')),
        })
    autonomous_irreducible = {}
    for k, base in enumerate(local):
        graph = base.copy()
        np.fill_diagonal(graph, 0.0)
        autonomous_irreducible[agents[k].name] = (
            connected_components(csr_matrix(graph), directed=True, connection='strong')[0] == 1)
    diagnostics = {
        'structural_conditions': {'pairwise': all(len(partners) == 1 for _, partners, _, _ in actions),
                                  # Both hold whenever this point is reached: structural_support
                                  # refused the model above otherwise, so they record that gate.
                                  'passive_always_enabled': ok,
                                  'isolated_agents_irreducible': ok},
        'transformations': transformations,
        'autonomous_irreducible': autonomous_irreducible,
        'actions': action_diagnostics,
        'fixed_point_change': float(diff),
        'product_form_certified': False,
        'certificate_reason': ('Numerical residuals alone do not establish all product-form '
                               'conditions or global uniqueness.'),
    }
    state_table = pd.DataFrame([(agent.name, state, marginals[k][j])
                                for k, agent in enumerate(agents) for j, state in enumerate(agent.states)],
                               columns=['Agent', 'State', 'Probability'])
    action_rows = []
    for k, agent in enumerate(agents):
        for label in dict.fromkeys(t.action for t in agent.transitions if t.role == 'active'):
            rate = sum(marginals[k][indexes[k][t.source]] * t.value
                       for t in agent.transitions if t.role == 'active' and t.action == label)
            name = f'{agent.name}.{label}'
            action_rows.append((renames.get(name, name), float(rate)))
    from ...lal.core import event_kernel
    original_labels, _ = event_kernel(original)
    rows_by_label = dict(action_rows)
    action_rows = [(label, rows_by_label[label]) for label in original_labels]
    action_table = pd.DataFrame(action_rows, columns=['Action', 'Throughput'])
    state_table.attrs.update(method=method, exact=False, converged=converged, rcat_residual=residual,
                             product_form_certified=False)
    action_table.attrs.update(state_table.attrs)
    return LALRCATResult(state_table, action_table, rates, residual, iterations, converged,
                         method=method, diagnostics=diagnostics)

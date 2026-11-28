"""Grouped finite LAL decomposition: exact within groups, mean-field across them."""
from dataclasses import dataclass
from itertools import product
import math

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...api.io.errors import LineUnsupportedError
from ...api.mc import ctmc_solve
from ...lal.core import event_kernel, passive_endpoints, validate_model


@dataclass
class LALGroupedResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    iterations: int
    converged: bool
    residual: float
    diagnostics: dict
    method: str = 'grouped'
    exact: bool = False


def group_partition(snapshot, groups, max_states):
    """Validate and complete a user-provided partition without enumeration."""
    if not isinstance(max_states, int) or isinstance(max_states, bool) or max_states <= 0:
        raise ValueError('group_max_states must be a positive integer')
    if not isinstance(groups, (tuple, list)) or not groups:
        raise ValueError('groups must contain one or more lists of agent names')
    names = list(snapshot.agents)
    seen = set()
    partition = []
    for group in groups:
        if not isinstance(group, (tuple, list)) or not group or any(not isinstance(name, str) for name in group):
            raise ValueError('each group must be a nonempty list of agent names')
        if any(name not in snapshot.agents for name in group):
            raise ValueError('group contains an unknown agent')
        if len(set(group)) != len(group) or seen.intersection(group):
            raise ValueError('an agent may belong to only one group')
        seen.update(group)
        partition.append(tuple(group))
    partition.extend((name,) for name in names if name not in seen)
    return partition


def solve_composition(model, groups, *, max_states=256, tol=1e-4, max_iter=100, damping=.5):
    snapshot = model._model()
    validate_model(snapshot)
    if not np.isfinite(tol) or tol <= 0 or int(max_iter) != max_iter or max_iter <= 0:
        raise ValueError('Grouped tolerance and maximum iterations must be positive')
    names = list(snapshot.agents)
    partition = group_partition(snapshot, groups, max_states)
    if len(partition) == 1:
        # One group is the original finite CTMC, including reducible chains and
        # the declared initial distribution. Do not infer a product form.
        from ...lal.ctmc import solve_composition as exact_solve
        result = exact_solve(model, max_states=max_states, snapshot=snapshot)
        exact = not bool(getattr(model, 'source_truncated', False))
        diagnostics = {'groups': partition, 'group_states': [len(result.states)],
                       'group_distributions': [{'agents': tuple(names), 'states': result.states,
                                                'probabilities': result.probabilities.copy()}],
                       'approximation': None, 'product_form_certified': False,
                       'certificate_reason': 'One group was solved by explicit finite CTMC.'}
        for table in (result.state_table, result.action_table):
            table.attrs.update(method='grouped', exact=exact, converged=True, groups=partition,
                               product_form_certified=False)
        return LALGroupedResult(result.state_table, result.action_table, 1, True, 0.0,
                                diagnostics, exact=exact)

    agents = snapshot.agents
    labels, _ = event_kernel(snapshot)
    ordinary = {a: passive_endpoints(p) for a, p in snapshot.syncs}
    min_members = {ep for active, _ in snapshot.min_syncs for ep in active}
    declarations = {}
    for name, agent in agents.items():
        for action in dict.fromkeys(t.action for t in agent.transitions if t.role == 'active'):
            endpoint = (name, action)
            if endpoint not in min_members:
                declarations[f'{name}.{action}'] = ((endpoint,), ordinary.get(endpoint, ()))
    for active, passive in snapshot.min_syncs:
        declarations[f'{active[0][0]}.{active[0][1]}'] = (active, passive)

    def options(name, action, role, state):
        ts = [t for t in agents[name].transitions if t.role == role and t.action == action
              and t.source == state and t.value > 0]
        total = sum(t.value for t in ts)
        return total, [(t.target, t.value / total) for t in ts] if total else []

    group_events = []
    group_states = []
    dense_bytes = 0
    for group in partition:
        positions = {name: i for i, name in enumerate(group)}
        local_events = {}
        for label, (active, passive) in declarations.items():
            participants = [(name, action, 'active') for name, action in active if name in positions]
            participants += [(name, action, 'passive') for name, action in passive if name in positions]
            if participants:
                local_events[label] = participants

        initial_choices = []
        for name in group:
            agent = agents[name]
            initial_choices.append([agent.initial] if agent.initial_distribution is None else
                                   [state for state, p in zip(agent.states, agent.initial_distribution) if p > 0])
        if math.prod(map(len, initial_choices)) > max_states:
            raise LineUnsupportedError('Initial group support exceeds group_max_states.',
                                       error_id='LINE:unsupported:StateSpace')
        states = list(product(*initial_choices))
        lookup = {state: i for i, state in enumerate(states)}

        def transitions(state, participants):
            caps = []
            branches = []
            for name, action, role in participants:
                pos = positions[name]
                total, choices = options(name, action, role, state[pos])
                if total <= 0:
                    return 0.0, []
                if role == 'active':
                    caps.append(total)
                branches.append((pos, choices))
            cap = min(caps) if caps else float('inf')
            choices = []
            if math.prod(len(entry[1]) for entry in branches) > 1000000:
                raise LineUnsupportedError('Grouped event has more than 1000000 local branch combinations.',
                                           error_id='LINE:unsupported:StateSpace')
            for selected in product(*(entry[1] for entry in branches)):
                target = list(state)
                probability = 1.0
                for (pos, _), (dest, weight) in zip(branches, selected):
                    target[pos] = dest
                    probability *= weight
                choices.append((tuple(target), probability))
            return cap, choices

        # Existential projection over the other groups is conservative: it may
        # admit unreachable combinations across groups, but not omit a local
        # transition. Only positive local branches enter the reachability set.
        for state in states:
            for participants in local_events.values():
                _, choices = transitions(state, participants)
                for target, probability in choices:
                    if probability > 0 and target not in lookup:
                        if len(states) >= max_states:
                            raise LineUnsupportedError('Projected group exceeds group_max_states.',
                                                       error_id='LINE:unsupported:StateSpace')
                        lookup[target] = len(states)
                        states.append(target)
        dense_bytes += (len(local_events) + 1) * len(states) ** 2 * 8
        if dense_bytes > 256 * 1024 * 1024:
            raise LineUnsupportedError('Grouped local matrices exceed the 256 MiB memory limit.',
                                       error_id='LINE:unsupported:StateSpace')
        compiled = {}
        for label, participants in local_events.items():
            caps = np.zeros(len(states))
            kernel = np.zeros((len(states), len(states)))
            for i, state in enumerate(states):
                caps[i], choices = transitions(state, participants)
                for target, probability in choices:
                    kernel[i, lookup[target]] += probability
            compiled[label] = (caps, kernel)
        group_events.append(compiled)
        group_states.append(states)

    def expectation(distributions, cutoff=None):
        # A passive-only group has capacity infinity when enabled. Ignore
        # infinity as a breakpoint, but retain it in the survival probabilities.
        if cutoff is not None and cutoff <= 0:
            return 0.0
        points = {float(x) for rates, _ in distributions for x in rates if 0 < x < float('inf')}
        if cutoff is not None and np.isfinite(cutoff):
            points = {x for x in points if x < cutoff}
            points.add(float(cutoff))
        if not points:
            # A finite cutoff is itself a point, so here the cutoff is absent or
            # infinite and no group offers a finite positive rate: the event is
            # disabled wherever some group reports a finite (zero) rate.
            if any(np.any(np.isfinite(rates)) for rates, _ in distributions):
                return 0.0
            raise ValueError('event has no active rate')
        result = last = 0.0
        for point in sorted(points):
            result += (point - last) * np.prod([pi[rates >= point].sum() for rates, pi in distributions])
            last = point
        return float(result)

    def local_solve(marginals):
        blocks = [np.zeros((len(states), len(states))) for states in group_states]
        throughputs = {}
        for label in labels:
            participants = [(i, *group_events[i][label]) for i in range(len(partition))
                            if label in group_events[i]]
            distributions = [(caps, marginals[i]) for i, caps, _ in participants]
            throughputs[label] = expectation(distributions)
            for offset, (i, caps, kernel) in enumerate(participants):
                other = distributions[:offset] + distributions[offset + 1:]
                factors = [expectation(other, cutoff=cap) if np.isfinite(cap) else expectation(other)
                           for cap in caps]
                blocks[i] += np.asarray(factors)[:, None] * kernel
        updated = []
        for i, off in enumerate(blocks):
            np.fill_diagonal(off, 0.0)
            if connected_components(csr_matrix(off), directed=True, connection='strong')[0] != 1:
                raise LineUnsupportedError(f'Grouped local chain {partition[i]} is reducible; '
                                           'its stationary approximation is not unique.',
                                           error_id='LINE:unsupported:ReducibleCTMC')
            q = off - np.diag(off.sum(axis=1))
            updated.append(np.asarray(ctmc_solve(q), dtype=float).ravel())
        return updated, throughputs

    marginals = [np.full(len(states), 1 / len(states)) for states in group_states]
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
    local_prob = {}
    for group, states, pi in zip(partition, group_states, marginals):
        for pos, name in enumerate(group):
            for value in agents[name].states:
                local_prob[(name, value)] = sum(p for state, p in zip(states, pi) if state[pos] == value)
    state_table = pd.DataFrame([(name, value, local_prob[(name, value)])
                                for name in names for value in agents[name].states],
                               columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, throughputs[label]) for label in labels],
                                columns=['Action', 'Throughput'])
    diagnostics = {'groups': partition, 'group_states': [len(s) for s in group_states],
                   'group_distributions': [{'agents': group, 'states': states, 'probabilities': pi.copy()}
                                           for group, states, pi in zip(partition, group_states, marginals)],
                   'approximation': 'independent group marginals', 'damping': damping,
                   'fixed_point_residual': residual, 'product_form_certified': False}
    for table in (state_table, action_table):
        table.attrs.update(method='grouped', exact=False, converged=converged,
                           groups=partition, fixed_point_residual=residual, product_form_certified=False)
    return LALGroupedResult(state_table, action_table, iteration, converged, residual, diagnostics)

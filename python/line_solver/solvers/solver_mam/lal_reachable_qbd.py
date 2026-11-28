"""Finite QBD blocks restricted to states reachable from the LAL initial law."""
from itertools import product
import math

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve

from ...api.io.errors import LineUnsupportedError
from ...lal.core import event_kernel
from .lal_qbd import LALQBDResult, stationary_generator, structure


def solve_composition(model, *, max_phases=64, max_states=50000, level_name=None):
    snapshot = model._model()
    level, reason = structure(snapshot, 10**100, 10**100, level_name)
    if level is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    if any(not isinstance(x, int) or isinstance(x, bool) or x <= 0 for x in (max_phases, max_states)):
        raise ValueError('lal_max_phases and lal_max_states must be positive integers')
    names = list(snapshot.agents)
    position = names.index(level.name)
    level_index = {s: i for i, s in enumerate(level.states)}
    labels, outgoing = event_kernel(snapshot)
    choices = []
    for agent in snapshot.agents.values():
        if agent.initial_distribution is None:
            choices.append([(agent.initial, 1.0)])
        else:
            choices.append([(s, float(p)) for s, p in zip(agent.states, agent.initial_distribution) if p > 0])
    if math.prod(map(len, choices)) > max_states:
        raise LineUnsupportedError('Initial support exceeds the reachable QBD state limit.', error_id='LINE:unsupported:StateSpace')
    initial = list(product(*choices))
    states = [tuple(item[0] for item in joint) for joint in initial]
    initial_probabilities = [math.prod(item[1] for item in joint) for joint in initial]
    lookup = {state: i for i, state in enumerate(states)}
    edges, event_rows = [], []
    event_count = 0
    for state in states:
        row = []
        i = lookup[state]
        for target, label, rate in outgoing(state):
            event_count += 1
            if event_count > 5000000:
                raise LineUnsupportedError('Reachable QBD exceeds the event-branch limit.', error_id='LINE:unsupported:StateSpace')
            if rate <= 0:
                continue
            if abs(level_index[target[position]] - level_index[state[position]]) > 1:
                raise LineUnsupportedError('Reachable QBD requires level jumps of at most one.', error_id='LINE:unsupported:Model')
            if target not in lookup:
                if len(states) >= max_states:
                    raise LineUnsupportedError('Reachable QBD exceeds the state limit.', error_id='LINE:unsupported:StateSpace')
                lookup[target] = len(states)
                states.append(target)
            j = lookup[target]
            row.append((j, label, rate))
            if i != j:
                edges.append((i, j, rate))
        event_rows.append(row)
    graph = coo_matrix((np.ones(len(edges)), ([x[0] for x in edges], [x[1] for x in edges])),
                       shape=(len(states), len(states))).tocsr()
    phase_states = list(dict.fromkeys(s[:position] + s[position+1:] for s in states))
    if len(phase_states) > max_phases:
        raise LineUnsupportedError('Reachable QBD exceeds the phase limit.', error_id='LINE:unsupported:StateSpace')
    phase_index = {s: i for i, s in enumerate(phase_states)}
    count, component = connected_components(graph, directed=True, connection='strong')
    open_class = np.zeros(count, dtype=bool)
    for i, j, _ in edges:
        if component[i] != component[j]:
            open_class[component[i]] = True
    closed = [c for c in range(count) if not open_class[c]]
    recurrent = np.isin(component, closed)
    transient = np.flatnonzero(~recurrent)
    initial_vector = np.zeros(len(states))
    initial_vector[:len(initial_probabilities)] = initial_probabilities
    weights = np.array([initial_vector[component == c].sum() for c in closed])
    if len(transient):
        if len(transient) * len(closed) * 8 > 256 * 1024 * 1024:
            raise LineUnsupportedError('QBD absorption weights exceed the 256 MiB limit.',
                                       error_id='LINE:unsupported:StateSpace')
        rows = [i for i, j, rate in edges]
        cols = [j for i, j, rate in edges]
        vals = [rate for i, j, rate in edges]
        off = coo_matrix((vals, (rows, cols)), shape=(len(states), len(states))).tocsr()
        generator = off - diags(np.asarray(off.sum(axis=1)).ravel())
        trans_q = generator[transient][:, transient]
        for k, c in enumerate(closed):
            members = np.flatnonzero(component == c)
            rates = np.asarray(generator[transient][:, members].sum(axis=1)).ravel()
            probabilities_to_class = np.asarray(spsolve(-trans_q, rates)).ravel()
            if not np.all(np.isfinite(probabilities_to_class)) or np.any(probabilities_to_class < -1e-9) or np.any(probabilities_to_class > 1+1e-9):
                raise LineUnsupportedError('QBD absorption probabilities are numerically invalid.',
                                           error_id='LINE:unsupported:Numerical')
            weights[k] += initial_vector[transient] @ probabilities_to_class
    if not np.all(np.isfinite(weights)) or np.min(weights) < -1e-10 or not np.isclose(weights.sum(), 1, rtol=0, atol=1e-8):
        raise LineUnsupportedError('QBD closed-class weights are numerically invalid.', error_id='LINE:unsupported:Numerical')
    weights = np.maximum(weights, 0)
    weights /= weights.sum()
    joint = np.zeros(len(states))
    residual = 0.0
    for c, weight in zip(closed, weights):
        members = np.flatnonzero(component == c)
        groups = [[] for _ in level.states]
        for i in members:
            groups[level_index[states[i][position]]].append(int(i))
        nonempty = [n for n, group in enumerate(groups) if group]
        low, high = min(nonempty), max(nonempty)
        if any(not groups[n] for n in range(low, high+1)):
            raise LineUnsupportedError('A closed QBD class has noncontiguous levels.', error_id='LINE:unsupported:Model')
        local = {state_index: j for group in groups for j, state_index in enumerate(group)}
        estimate = 8 * (sum(4*len(g)**2 for g in groups) + len(labels)*len(states))
        if estimate > 256 * 1024 * 1024:
            raise LineUnsupportedError('Reachable QBD blocks exceed 256 MiB.', error_id='LINE:unsupported:StateSpace')
        diag = [np.zeros((len(g), len(g))) for g in groups]
        up = [np.zeros((len(groups[n]), len(groups[n+1]))) for n in range(len(groups)-1)]
        down = [np.zeros((len(groups[n]), len(groups[n-1]))) if n else None for n in range(len(groups))]
        for i in members:
            n, x = level_index[states[i][position]], local[i]
            for j, label, rate in event_rows[i]:
                if i == j:
                    continue
                if component[j] != c:
                    raise LineUnsupportedError('Invalid closed QBD class.', error_id='LINE:unsupported:Numerical')
                target_level = level_index[states[j][position]]
                y = local[j]
                if target_level == n:
                    diag[n][x, y] += rate
                elif target_level == n+1:
                    up[n][x, y] += rate
                else:
                    down[n][x, y] += rate
        for n in range(low, high+1):
            exits = diag[n].sum(axis=1)
            if n < high:
                exits += up[n].sum(axis=1)
            if n > low:
                exits += down[n].sum(axis=1)
            np.fill_diagonal(diag[n], -exits)
        schur = [block.copy() for block in diag]
        ratios = [None] * len(groups)
        try:
            for n in range(high-1, low-1, -1):
                ratios[n] = np.linalg.solve(schur[n+1].T, -up[n].T).T
                schur[n] += ratios[n] @ down[n+1]
            probabilities = [np.zeros(len(g)) for g in groups]
            probabilities[low] = stationary_generator(schur[low])
            for n in range(low, high):
                probabilities[n+1] = probabilities[n] @ ratios[n]
        except np.linalg.LinAlgError as exc:
            raise LineUnsupportedError('Reachable QBD block elimination is singular.', error_id='LINE:unsupported:Numerical') from exc
        total = sum(p.sum() for p in probabilities)
        if not np.isfinite(total) or total <= 0 or any(np.any(p < -1e-10) for p in probabilities):
            raise LineUnsupportedError('Reachable QBD produced invalid probabilities.', error_id='LINE:unsupported:Numerical')
        probabilities = [np.maximum(p, 0) for p in probabilities]
        total = sum(p.sum() for p in probabilities)
        probabilities = [p/total for p in probabilities]
        class_residual = 0.0
        for n in range(low, high+1):
            row = probabilities[n] @ diag[n]
            if n > low:
                row += probabilities[n-1] @ up[n-1]
            if n < high:
                row += probabilities[n+1] @ down[n+1]
            class_residual += float(np.abs(row).sum())
        scale = max(np.finfo(float).tiny, *(float(np.max(-np.diag(diag[n]))) for n in range(low, high+1)))
        if class_residual > 1e-8 * scale:
            raise LineUnsupportedError('Reachable QBD residual is too large.', error_id='LINE:unsupported:Numerical')
        residual += weight * class_residual
        for n, group in enumerate(groups):
            for j, i in enumerate(group):
                joint[i] = weight * probabilities[n][j]
    matrix = np.zeros((len(level.states), len(phase_states)))
    for i, state in enumerate(states):
        phase = state[:position] + state[position+1:]
        matrix[level_index[state[position]], phase_index[phase]] = joint[i]
    rewards = {label: np.zeros(len(states)) for label in labels}
    for i, row in enumerate(event_rows):
        for j, label, rate in row:
            rewards[label][i] += rate
    state_table = pd.DataFrame([(name, state, float(sum(joint[i] for i, joint_state in enumerate(states)
                                                            if joint_state[p] == state)))
                                for p, (name, agent) in enumerate(snapshot.agents.items()) for state in agent.states],
                               columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, float(joint @ rewards[label])) for label in labels],
                                columns=['Action', 'Throughput'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (state_table, action_table):
        table.attrs.update(method='reachableqbd', exact=not truncated, truncated=truncated)
    result = LALQBDResult(state_table, action_table, matrix, phase_states, level.name, residual,
                          truncated, not truncated, method='reachableqbd')
    result.reachable_states = len(states)
    result.closed_class_weights = weights
    cartesian_phases = math.prod(len(a.states) for name, a in snapshot.agents.items() if name != level.name)
    if 8 * cartesian_phases * cartesian_phases * (len(labels) + 2) <= 32 * 1024 * 1024:
        from .lal_traffic import offered_traffic
        result.traffic = offered_traffic(snapshot, level.name)
    return result

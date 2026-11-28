"""Exact finite, level-dependent QBD analysis of LAL compositions.

The level agent has states n_0,...,n_K. All other agents form the phase.
Events are taken directly from the LAL kernel, including observable self-events.
"""
from dataclasses import dataclass
from itertools import product
import math

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ...api.io.errors import LineUnsupportedError
from ...lal.core import event_kernel


def stationary_generator(generator):
    """Solve a uniquely stationary generator with scale-free balance rows."""
    matrix = np.asarray(generator, dtype=float)
    scale = float(np.max(np.abs(matrix)))
    n = matrix.shape[0]
    if n == 1:
        return np.ones(1)
    if not np.isfinite(scale) or scale == 0:
        raise LineUnsupportedError('QBD phase generator has no unique stationary solution.',
                                   error_id='LINE:unsupported:Numerical')
    matrix = matrix / scale
    equations = matrix.T.copy()
    row_scales = np.max(np.abs(equations), axis=1)
    nonzero = row_scales > 0
    equations[nonzero] /= row_scales[nonzero, None]
    equations[-1] = 1.0
    rhs = np.zeros(n)
    rhs[-1] = 1.0
    try:
        probabilities = np.linalg.solve(equations, rhs)
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('QBD phase balance equations are singular.',
                                   error_id='LINE:unsupported:Numerical') from exc
    if (not np.all(np.isfinite(probabilities)) or np.min(probabilities) < -1e-10 or
            np.linalg.norm(probabilities @ matrix, ord=1) > 1e-8):
        raise LineUnsupportedError('QBD phase balance equations produced invalid probabilities.',
                                   error_id='LINE:unsupported:Numerical')
    probabilities = np.maximum(probabilities, 0)
    return probabilities / probabilities.sum()


def unique_closed_class(graph):
    """Whether a finite directed graph has exactly one closed communicating class."""
    count, component = connected_components(graph, directed=True, connection='strong')
    if count == 1:
        return True
    coo = graph.tocoo()
    opened = np.zeros(count, dtype=bool)
    cross = component[coo.row] != component[coo.col]
    opened[component[coo.row[cross]]] = True
    return np.count_nonzero(~opened) == 1


@dataclass
class LALQBDResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    level_probabilities: np.ndarray
    phase_states: list
    level_agent: str
    residual: float
    truncated: bool
    exact: bool
    method: str = 'finiteqbd'
    traffic: dict | None = None


def structure(snapshot, max_phases, max_states, level_name=None):
    candidates = [a for a in snapshot.agents.values() if len(a.states) >= 2 and
                  ((level_name is not None and a.name == level_name) or
                   (level_name is None and list(a.states) == [f'n_{i}' for i in range(len(a.states))]))]
    if len(candidates) != 1:
        return None, ('Finite QBD requires one level agent with states n_0,...,n_K (K >= 1); '
                      'set lal_level_agent when several agents qualify.')
    if any(not isinstance(x, int) or isinstance(x, bool) or x <= 0 for x in (max_phases, max_states)):
        return None, 'lal_max_phases and lal_max_states must be positive integers.'
    level = candidates[0]
    phases = math.prod(len(a.states) for a in snapshot.agents.values() if a.name != level.name)
    states = phases * len(level.states)
    if phases > max_phases or states > max_states:
        return None, f'Finite QBD needs {phases} phases and {states} states; limits are {max_phases} and {max_states}.'
    return level, ''


def solve_composition(model, *, max_phases=64, max_states=50000, level_name=None):
    snapshot = model._model()
    level_agent, reason = structure(snapshot, max_phases, max_states, level_name)
    if level_agent is None:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Model')
    names = list(snapshot.agents)
    level_pos = names.index(level_agent.name)
    phase_names = [n for n in names if n != level_agent.name]
    level_index = {state: i for i, state in enumerate(level_agent.states)}
    phases = list(product(*(snapshot.agents[n].states for n in phase_names)))
    index = {s: i for i, s in enumerate(phases)}
    m, levels = len(phases), len(level_agent.states)
    labels, outgoing = event_kernel(snapshot)
    # Blocks, elimination matrices, and labelled rewards; guard before allocation.
    estimated = 8 * (5 * levels * m * m + len(labels) * levels * m)
    if estimated > 256 * 1024 * 1024:
        raise LineUnsupportedError('Finite QBD block storage exceeds 256 MiB.', error_id='LINE:unsupported:StateSpace')
    diag = np.zeros((levels, m, m))
    up = np.zeros_like(diag)
    down = np.zeros_like(diag)
    rewards = {label: np.zeros((levels, m)) for label in labels}
    event_count = 0
    for n in range(levels):
        for i, phase in enumerate(phases):
            state = list(phase)
            state.insert(level_pos, level_agent.states[n])
            for target, label, rate in outgoing(tuple(state)):
                event_count += 1
                if event_count > 5000000:
                    raise LineUnsupportedError('Finite QBD exceeds the event-branch limit.', error_id='LINE:unsupported:StateSpace')
                if rate <= 0:
                    continue
                target_level = level_index[target[level_pos]]
                delta = target_level - n
                if abs(delta) > 1:
                    raise LineUnsupportedError('Finite QBD requires every event to change the level by at most one.',
                                               error_id='LINE:unsupported:Model')
                j = index[target[:level_pos] + target[level_pos + 1:]]
                rewards[label][n, i] += rate
                if delta == 0:
                    if i != j:
                        diag[n, i, j] += rate
                elif delta == 1:
                    up[n, i, j] += rate
                else:
                    down[n, i, j] += rate
        diag[n, np.arange(m), np.arange(m)] = -(diag[n].sum(axis=1) + up[n].sum(axis=1) + down[n].sum(axis=1))
    # One closed class gives a unique stationary distribution even if the
    # Cartesian descriptor also contains transient states.
    rows, cols = [], []
    for n in range(levels):
        for block, target_level in ((diag[n], n), (up[n], n + 1), (down[n], n - 1)):
            if not 0 <= target_level < levels:
                continue
            ii, jj = np.nonzero(block > 0)
            rows.extend((n * m + ii).tolist())
            cols.extend((target_level * m + jj).tolist())
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(levels*m, levels*m)).tocsr()
    if not unique_closed_class(graph):
        raise LineUnsupportedError('Finite QBD requires a unique closed class; use SolverCTMC for reducible models with multiple closed classes.',
                                   error_id='LINE:unsupported:Model')
    schur = diag.copy()
    ratios = np.zeros((levels - 1, m, m))
    try:
        for n in range(levels - 2, -1, -1):
            ratios[n] = np.linalg.solve(schur[n + 1].T, -up[n].T).T
            schur[n] += ratios[n] @ down[n + 1]
        probabilities = np.zeros((levels, m))
        probabilities[0] = stationary_generator(schur[0])
        for n in range(levels - 1):
            probabilities[n + 1] = probabilities[n] @ ratios[n]
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('Finite QBD block elimination failed due to a singular block.',
                                   error_id='LINE:unsupported:Numerical') from exc
    if not np.all(np.isfinite(probabilities)) or probabilities.min() < -1e-10 or probabilities.sum() <= 0:
        raise LineUnsupportedError('Finite QBD produced invalid stationary probabilities.', error_id='LINE:unsupported:Numerical')
    probabilities = np.maximum(probabilities, 0)
    probabilities /= probabilities.sum()
    residual = 0.0
    for n in range(levels):
        r = probabilities[n] @ diag[n]
        if n:
            r += probabilities[n - 1] @ up[n - 1]
        if n + 1 < levels:
            r += probabilities[n + 1] @ down[n + 1]
        residual += np.abs(r).sum()
    scale = max(np.finfo(float).tiny, float(np.max(-np.diagonal(diag, axis1=1, axis2=2))))
    if residual > 1e-8 * scale:
        raise LineUnsupportedError(f'Finite QBD residual {residual:g} is too large.', error_id='LINE:unsupported:Numerical')
    rows = []
    for name, agent in snapshot.agents.items():
        for state in agent.states:
            if name == level_agent.name:
                probability = probabilities[agent.states.index(state)].sum()
            else:
                pos = phase_names.index(name)
                probability = probabilities[:, [i for i, phase in enumerate(phases) if phase[pos] == state]].sum()
            rows.append((name, state, float(probability)))
    state_table = pd.DataFrame(rows, columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame([(label, float(np.sum(probabilities * rewards[label]))) for label in labels],
                                columns=['Action', 'Throughput'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (state_table, action_table):
        table.attrs.update(method='finiteqbd', exact=not truncated, truncated=truncated)
    traffic = None
    if 8 * m * m * (len(labels) + 2) <= 32 * 1024 * 1024:
        from .lal_traffic import offered_traffic
        traffic = offered_traffic(snapshot, level_agent.name)
    return LALQBDResult(state_table, action_table, probabilities, phases, level_agent.name, residual,
                        truncated, not truncated, traffic=traffic)

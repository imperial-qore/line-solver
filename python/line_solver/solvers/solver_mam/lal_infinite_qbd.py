"""Matrix-geometric analysis for one structured unbounded LAL queue."""
from dataclasses import replace
from itertools import product
import math

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix

from ...api.io.errors import LineUnsupportedError
from ...api.mam.qbd import qbd_R_logred
from ...lal.core import Model, event_kernel
from .lal_qbd import LALQBDResult, stationary_generator, unique_closed_class


def solve_composition(model, *, max_phases=64, max_states=50000, level_name=None,
                      max_iter=100, tol=1e-4):
    snapshot = model._model()
    unbounded = [a for a in snapshot.agents.values() if a.unbounded_queue]
    if len(unbounded) != 1 or (level_name is not None and level_name != unbounded[0].name):
        raise LineUnsupportedError('Infinite QBD requires exactly one selected unbounded queue.', error_id='LINE:unsupported:Model')
    queue = unbounded[0]
    names = list(snapshot.agents)
    pos = names.index(queue.name)
    phase_names = [n for n in names if n != queue.name]
    m = math.prod(len(snapshot.agents[n].states) for n in phase_names)
    # The final template state is a finite sentinel; the previous level is
    # homogeneous because all servers are busy from there onwards.
    threshold = len(queue.states) - 2
    if any(not isinstance(x, int) or isinstance(x, bool) or x <= 0 for x in (max_phases, max_states)):
        raise ValueError('lal_max_phases and lal_max_states must be positive integers')
    if not isinstance(max_iter, int) or isinstance(max_iter, bool) or max_iter <= 0 or not np.isfinite(tol) or tol <= 0:
        raise ValueError('max_iter and tol must be positive')
    if m > max_phases or (threshold + 2)*m > max_states:
        raise LineUnsupportedError('Infinite QBD exceeds the phase or boundary-state limit.', error_id='LINE:unsupported:StateSpace')
    if 8 * (threshold + 2) * m * m * 5 > 256 * 1024 * 1024:
        raise LineUnsupportedError('Infinite QBD block storage exceeds 256 MiB.', error_id='LINE:unsupported:StateSpace')
    phases = list(product(*(snapshot.agents[n].states for n in phase_names)))
    phase_index = {x: i for i, x in enumerate(phases)}
    level_index = {x: i for i, x in enumerate(queue.states)}
    template_agents = dict(snapshot.agents)
    template_agents[queue.name] = replace(queue, unbounded_queue=False)
    labels, outgoing = event_kernel(Model(template_agents, snapshot.syncs, snapshot.min_syncs))
    count = threshold + 1
    if 8 * (5 * (count + 1) * m * m + len(labels) * count * m) > 256 * 1024 * 1024:
        raise LineUnsupportedError('Infinite QBD block and reward storage exceeds 256 MiB.',
                                   error_id='LINE:unsupported:StateSpace')
    diag = np.zeros((count, m, m))
    up = np.zeros_like(diag)
    down = np.zeros_like(diag)
    rewards = {label: np.zeros((count, m)) for label in labels}
    edges_from, edges_to = [], []
    event_count = 0
    # Include the blocked sentinel only for a conservative irreducibility test.
    for n in range(count + 1):
        for i, phase in enumerate(phases):
            state = list(phase)
            state.insert(pos, queue.states[n])
            for target, label, rate in outgoing(tuple(state)):
                event_count += 1
                if event_count > 5000000:
                    raise LineUnsupportedError('Infinite QBD exceeds the event-branch limit.', error_id='LINE:unsupported:StateSpace')
                if rate <= 0:
                    continue
                dest = level_index[target[pos]]
                delta = dest - n
                if abs(delta) > 1:
                    raise LineUnsupportedError('Infinite QBD requires level jumps of at most one.', error_id='LINE:unsupported:Model')
                j = phase_index[target[:pos] + target[pos + 1:]]
                if (dest, j) != (n, i):
                    edges_from.append(n*m+i)
                    edges_to.append(dest*m+j)
                if n == count:
                    continue
                rewards[label][n, i] += rate
                if delta == 0:
                    if i != j:
                        diag[n, i, j] += rate
                elif delta == 1:
                    up[n, i, j] += rate
                else:
                    down[n, i, j] += rate
        if n < count:
            diag[n, np.arange(m), np.arange(m)] = -(diag[n].sum(axis=1) + up[n].sum(axis=1) + down[n].sum(axis=1))
    graph = coo_matrix((np.ones(len(edges_from)), (edges_from, edges_to)), shape=((count+1)*m,)*2).tocsr()
    if not unique_closed_class(graph):
        raise LineUnsupportedError('Infinite QBD requires a unique closed boundary/phase class.', error_id='LINE:unsupported:Model')
    B, L, F = down[-1], diag[-1], up[-1]
    phase_generator = B + L + F
    phase_graph = phase_generator.copy()
    np.fill_diagonal(phase_graph, 0)
    if not unique_closed_class(csr_matrix(phase_graph > 0)):
        raise LineUnsupportedError('Infinite QBD requires a unique closed homogeneous phase class.', error_id='LINE:unsupported:Model')
    theta = stationary_generator(phase_generator)
    drift = float(theta @ (F-B) @ np.ones(m))
    rate_scale = max(np.finfo(float).tiny, float(np.max(-np.diag(L))),
                     float(np.linalg.norm(F, np.inf)), float(np.linalg.norm(B, np.inf)))
    if drift >= -1e-12 * rate_scale:
        raise LineUnsupportedError(f'Infinite QBD is unstable or critically loaded (drift {drift:g}).',
                                   error_id='LINE:unsupported:Stability')
    try:
        R = np.asarray(qbd_R_logred(B, L, F, iter_max=max_iter, tol=min(tol, 1e-12)), dtype=float)
        R_residual = float(np.linalg.norm(F + R @ L + R @ R @ B, ord=np.inf))
        rho = float(max(abs(np.linalg.eigvals(R))))
        scale = max(np.finfo(float).tiny, np.linalg.norm(F, np.inf), np.linalg.norm(L, np.inf), np.linalg.norm(B, np.inf))
        if not np.all(np.isfinite(R)) or np.min(R) < -1e-10 or rho >= 1 or R_residual > 1e-8*scale:
            raise LineUnsupportedError('Infinite QBD rate matrix failed stability or residual checks.', error_id='LINE:unsupported:Numerical')
        R = np.maximum(R, 0)
        Z = np.linalg.solve(np.eye(m) - R, np.eye(m))
        schur = diag.copy()
        schur[-1] += R @ B
        ratios = np.zeros((threshold, m, m))
        for n in range(threshold-1, -1, -1):
            ratios[n] = np.linalg.solve(schur[n+1].T, -up[n].T).T
            schur[n] += ratios[n] @ down[n+1]
        boundary = np.zeros((count, m))
        boundary[0] = stationary_generator(schur[0])
        for n in range(threshold):
            boundary[n+1] = boundary[n] @ ratios[n]
        mass = boundary[:-1].sum() + boundary[-1] @ Z @ np.ones(m)
        boundary /= mass
    except np.linalg.LinAlgError as exc:
        raise LineUnsupportedError('Infinite QBD matrix solution is singular.', error_id='LINE:unsupported:Numerical') from exc
    if not np.all(np.isfinite(boundary)) or np.min(boundary) < -1e-10:
        raise LineUnsupportedError('Infinite QBD produced invalid probabilities.', error_id='LINE:unsupported:Numerical')
    boundary = np.maximum(boundary, 0)
    boundary /= boundary[:-1].sum() + boundary[-1] @ Z @ np.ones(m)
    residual = 0.0
    for n in range(count):
        row = boundary[n] @ diag[n]
        if n:
            row += boundary[n-1] @ up[n-1]
        row += (boundary[n+1] if n+1 < count else boundary[n] @ R) @ (down[n+1] if n+1 < count else B)
        residual += float(np.abs(row).sum())
    if residual > 1e-8 * scale:
        raise LineUnsupportedError('Infinite QBD boundary residual is too large.', error_id='LINE:unsupported:Numerical')
    phase_marginal = boundary[:-1].sum(axis=0) + boundary[-1] @ Z
    event_rates = {label: float(np.sum(boundary[:-1] * value[:-1]) + (boundary[-1] @ Z) @ value[-1])
                   for label, value in rewards.items()}
    # Display explicit levels until the remaining exact matrix-geometric tail
    # is tiny, or until the presentation limit is reached.
    vectors = [row.copy() for row in boundary]
    limit = min(1000, max(threshold + 1, max_states // m - 1))
    while len(vectors) < limit:
        next_row = vectors[-1] @ R
        if next_row @ Z @ np.ones(m) < 1e-10:
            break
        vectors.append(next_row)
    tail = float(vectors[-1] @ R @ Z @ np.ones(m))
    rows = []
    for name, agent in snapshot.agents.items():
        if name == queue.name:
            rows.extend((name, f'n_{n}', float(row.sum())) for n, row in enumerate(vectors))
            rows.append((name, f'n_ge_{len(vectors)}', tail))
        else:
            p = phase_names.index(name)
            for state in agent.states:
                rows.append((name, state, float(sum(phase_marginal[i] for i, phase in enumerate(phases) if phase[p] == state))))
    states = pd.DataFrame(rows, columns=['Agent', 'State', 'Probability'])
    actions = pd.DataFrame([(label, event_rates[label]) for label in labels], columns=['Action', 'Throughput'])
    truncated = bool(getattr(model, 'source_truncated', False))
    for table in (states, actions):
        table.attrs.update(method='infiniteqbd', exact=not truncated, truncated=truncated,
                           level_tail=tail)
    result = LALQBDResult(states, actions, np.asarray(vectors), phases, queue.name, residual,
                          truncated, not truncated, method='infiniteqbd')
    result.rate_matrix = R
    result.rate_matrix_residual = R_residual
    result.spectral_radius = rho
    result.drift = drift
    result.tail_probability = tail
    result.mean_level = float(sum(n * row.sum() for n, row in enumerate(boundary[:-1])) +
                              threshold * (boundary[-1] @ Z @ np.ones(m)) +
                              boundary[-1] @ R @ Z @ Z @ np.ones(m))
    if 8 * m * m * (len(labels) + 2) <= 32 * 1024 * 1024:
        from .lal_traffic import offered_traffic
        result.traffic = offered_traffic(snapshot, queue.name)
    return result

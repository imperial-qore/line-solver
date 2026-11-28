"""Recognize independent marked arrival proposals in finite LAL compositions.

These MMAPs describe offered traffic before any queue blocking. They are not
substitutes for the joint queue/phase dynamics of a blocked composition.
"""
import numpy as np

from ...lal.core import passive_endpoints


def offered_traffic(snapshot, level_name, *, materialize=True):
    """Return exact superposed offered MMAP and mark provenance, or None.

    Each non-level agent must be a standalone active phase process whose marks
    synchronize solely with an input of the level agent.  A min-sync, a passive
    source transition or another dependency invalidates this decomposition.
    """
    if snapshot.min_syncs:
        return None
    names = [name for name in snapshot.agents if name != level_name]
    if not names:
        return None
    sync = {active: passive_endpoints(passives) for active, passives in snapshot.syncs}
    streams, labels, targets = [], [], []
    for name in names:
        agent = snapshot.agents[name]
        if list(agent.states) != [f'phase_{i}' for i in range(len(agent.states))]:
            return None
        if any(t.role != 'active' for t in agent.transitions):
            return None
        actions = list(dict.fromkeys(t.action for t in agent.transitions if t.action != '_phase'))
        if not actions or (name, '_phase') in sync:
            return None
        if any(len(sync.get((name, action), ())) != 1 or sync[(name, action)][0][0] != level_name
               for action in actions):
            return None
        n = len(agent.states)
        states = {state: i for i, state in enumerate(agent.states)}
        d0 = np.zeros((n, n))
        marks = {action: np.zeros((n, n)) for action in actions}
        for t in agent.transitions:
            i, j = states[t.source], states[t.target]
            if t.action == '_phase':
                if i != j:
                    d0[i, j] += t.value
            else:
                marks[t.action][i, j] += t.value
        d0[np.diag_indices(n)] = -(d0.sum(axis=1) + sum(m.sum(axis=1) for m in marks.values()))
        blocks = list(marks.values())
        streams.append([d0, sum(blocks, np.zeros_like(d0)), *blocks])
        labels.extend(f'{name}.{action}' for action in actions)
        targets.extend(sync[(name, action)][0][1] for action in actions)
    # Any other synchronization involving a source would introduce dependence.
    for (name, action), partners in sync.items():
        if name == level_name or name not in names or action == '_phase':
            return None
        if len(partners) != 1 or partners[0][0] != level_name:
            return None
    from ...api.mam.mmap_ops import mmap_super, mmap_isfeasible
    if any(not mmap_isfeasible(stream) for stream in streams):
        return None
    combined = None
    if materialize:
        combined = streams[0]
        for stream in streams[1:]:
            combined = mmap_super(combined, stream, opt='default')
        if not mmap_isfeasible(combined):
            return None
    return {'kind': 'offered', 'method': 'mmap_super', 'exact': True,
            'sources': tuple(names), 'marks': tuple(labels),
            'targets': tuple(targets), 'streams': tuple(tuple(s) for s in streams),
            'matrices': (None if combined is None else tuple(np.array(matrix, copy=True) for matrix in combined)),
            'blocking': 'Excluded: accepted traffic depends on queue state.'}


def _count_statistics(stream, duration):
    """Marked count rates and covariance using a scale-free block exponential."""
    from scipy.linalg import expm
    from ...api.io.errors import LineUnsupportedError
    from .lal_qbd import stationary_generator
    matrices = [np.asarray(value, dtype=float) for value in stream]
    q = matrices[0] + matrices[1]
    n, marks = q.shape[0], matrices[2:]
    pi = stationary_generator(q)
    ones = np.ones(n)
    rates = np.array([float(pi @ mark @ ones) for mark in marks])
    generator = np.zeros((3*n, 3*n))
    generator[:n, :n] = q * duration
    generator[:n, n:2*n] = np.eye(n)
    generator[n:2*n, 2*n:] = np.eye(n)
    if not np.all(np.isfinite(generator)):
        raise LineUnsupportedError('Traffic count window exceeds numerical limits.', error_id='LINE:unsupported:Numerical')
    integral = expm(generator)[:n, 2*n:]
    scaled_marks = [mark * duration for mark in marks]
    means = rates * duration
    covariance = np.empty((len(marks), len(marks)))
    for i, left in enumerate(scaled_marks):
        for j, right in enumerate(scaled_marks):
            covariance[i, j] = (float(pi @ left @ integral @ right @ ones) +
                                float(pi @ right @ integral @ left @ ones) - means[i]*means[j] +
                                (means[i] if i == j else 0.0))
    return rates, covariance


def fit_traffic(traffic, original, *, method, compress_method, fit_time, fit_tolerance):
    """Fit offered marked streams and enforce a finite-time counting budget."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    from ...api.io.errors import LineUnsupportedError
    from ...api.mam.mmap_ops import mmap_compress, mmap_isfeasible
    def refuse(message):
        raise LineUnsupportedError(message, error_id='LINE:unsupported:Model')
    if not np.isfinite(fit_time) or fit_time <= 0:
        raise ValueError('lal_fit_time must be finite and positive')
    if not np.isfinite(fit_tolerance) or fit_tolerance < 0:
        raise ValueError('lal_fit_tolerance must be finite and nonnegative')
    if method == 'compress' and original is None:
        refuse('Compression requires the original superposed MMAP within its storage limit.')
    for stream in traffic['streams']:
        generator = stream[0] + stream[1]
        graph = generator.copy()
        np.fill_diagonal(graph, 0)
        if connected_components(csr_matrix(graph > 0), directed=True, connection='strong')[0] != 1:
            refuse('Traffic fitting requires irreducible offered phase processes.')
        if not np.any(stream[1] > 0):
            refuse('Traffic fitting does not support an entirely zero-rate source.')
    largest_rate = max(float(np.max(np.abs(matrix))) for stream in traffic['streams'] for matrix in stream)
    factor = largest_rate if largest_rate < 1e-8 or largest_rate > 1e8 else 1.0
    if not np.isfinite(factor) or factor <= 0 or not np.isfinite(fit_time * factor) or fit_time * factor == 0:
        refuse('Traffic fitting time scale exceeds numerical limits.')
    fitting_streams = [[np.asarray(matrix, dtype=float) / factor for matrix in stream]
                       for stream in traffic['streams']]
    fitting_original = None if original is None else [np.asarray(matrix, dtype=float) / factor for matrix in original]
    fitting_time = fit_time * factor
    if method == 'compress':
        d0, remaining = mmap_compress(fitting_original[0], fitting_original[1:], method=compress_method)
        fitted = [d0, *remaining]
    elif method == 'interpos':
        if len(traffic['streams']) < 2:
            refuse('Interposition requires at least two independent marked sources.')
        from ...lib.m3a import m3pp2m_fitc_theoretical, m3pp2m_interleave
        def fit_source(source):
            # A one- or two-phase M3PP is already in the required family.
            # Avoid an unnecessary, potentially ill-conditioned moment fit.
            def is_diagonal(mark):
                scale = max(np.finfo(float).tiny, float(np.max(np.abs(mark))))
                return np.max(np.abs(mark - np.diag(np.diag(mark)))) <= 1e-12 * scale
            if source[0].shape[0] <= 2 and all(is_diagonal(mark) for mark in source[2:]):
                return list(source)
            source_scale = max(float(np.max(np.abs(matrix))) for matrix in source)
            local_factor = source_scale if source_scale < 1e-8 or source_scale > 1e8 else 1.0
            local_time = fitting_time * local_factor
            if not np.isfinite(local_time) or local_time <= 0:
                refuse('An interposition source has an unsupported time scale.')
            normalized = [np.asarray(matrix, dtype=float)/local_factor for matrix in source]
            fitted_source = m3pp2m_fitc_theoretical(normalized, 'exact_delta', local_time, 1e6)
            return [np.asarray(matrix, dtype=float)*local_factor for matrix in fitted_source]
        fitted_sources = [fit_source(source) for source in fitting_streams]
        if any(source[0].shape[0] not in (1, 2) for source in fitted_sources):
            refuse('Interposition requires one- or two-phase fitted source processes.')
        # Interleaving differences successive upward rates. Order the inputs
        # to make those differences nonnegative where possible, then restore
        # the declared mark order in the result.
        nondegenerate = [i for i, source in enumerate(fitted_sources) if source[0].shape[0] == 2]
        poisson = [i for i, source in enumerate(fitted_sources) if source[0].shape[0] == 1]
        order = sorted(nondegenerate, key=lambda i: fitted_sources[i][0][0, 1], reverse=True)
        # A Poisson flow needs no additional interleaving level: it fires at
        # every phase. Avoid introducing unreachable levels for those flows.
        combined = (m3pp2m_interleave([fitted_sources[i] for i in order]) if order else
                    [np.zeros((1, 1)), np.zeros((1, 1))])
        slices, offset = {}, 2
        for i in order:
            count = len(fitted_sources[i]) - 2
            slices[i] = combined[offset:offset + count]
            offset += count
        n = combined[0].shape[0]
        added_rate = 0.0
        for i in poisson:
            slices[i] = [np.eye(n) * float(mark[0, 0]) for mark in fitted_sources[i][2:]]
            added_rate += sum(float(mark[0, 0]) for mark in fitted_sources[i][2:])
        fitted = [combined[0] - np.eye(n) * added_rate, combined[1] + np.eye(n) * added_rate]
        fitted.extend(block for i in range(len(fitted_sources)) for block in slices[i])
    else:
        raise ValueError('Unknown LAL traffic fitting method')
    fitted = [np.asarray(x, dtype=float) * factor for x in fitted]
    fitted_scale = max(np.finfo(float).tiny, *(float(np.max(np.abs(x))) for x in fitted))
    if (len(fitted) != len(traffic['marks']) + 2 or any(not np.all(np.isfinite(x)) for x in fitted)
            or not mmap_isfeasible(fitted, tol=1e-10*fitted_scale)):
        refuse('The fitted marked process is infeasible or lost mark matrices.')
    off_diagonal = fitted[0].copy()
    np.fill_diagonal(off_diagonal, 0)
    if (np.any(off_diagonal < 0) or np.any(np.diag(fitted[0]) > 0) or
            any(np.any(matrix < 0) for matrix in fitted[1:])):
        refuse('The fitted marked process contains negative transition rates.')
    row_error = np.abs((fitted[0] + fitted[1]).sum(axis=1))
    row_scale = np.maximum(np.sum(np.abs(fitted[0]) + np.abs(fitted[1]), axis=1), np.finfo(float).tiny)
    if np.any(row_error > 1e-10*row_scale):
        refuse('The fitted marked process has invalid generator row sums.')
    mark_sum = sum(fitted[2:], np.zeros_like(fitted[1]))
    mark_scale = np.maximum(np.maximum(np.abs(fitted[1]), np.abs(mark_sum)), np.finfo(float).tiny)
    if np.any(np.abs(fitted[1] - mark_sum) > 1e-10*mark_scale):
        refuse('The fitted aggregate event matrix does not match its marks.')
    fitted_q = fitted[0] + fitted[1]
    graph = fitted_q.copy()
    np.fill_diagonal(graph, 0)
    if connected_components(csr_matrix(graph > 0), directed=True, connection='strong')[0] != 1:
        refuse('The fitted offered phase process is reducible.')
    from scipy.linalg import block_diag
    original_stats = [_count_statistics(stream, fit_time) for stream in traffic['streams']]
    before_rate = np.concatenate([value[0] for value in original_stats])
    before_cov = block_diag(*(value[1] for value in original_stats))
    after_rate, after_cov = _count_statistics(fitted, fit_time)
    if any(not np.all(np.isfinite(x)) for x in (before_rate, after_rate, before_cov, after_cov)):
        refuse('Traffic fit counting statistics are not finite.')
    # Every check is RELATIVE to the magnitude of its reference quantity. A
    # floor of 1 would make the tolerance absolute for low-rate streams, so a
    # bursty MAP with rates << 1 could pass as a Poisson fit whose count
    # covariance is wrong by a large factor. The floor is only there to keep
    # an all-zero reference from dividing by zero.
    tiny = np.finfo(float).tiny
    for covariance in (before_cov, after_cov):
        scale = max(tiny, float(np.max(np.abs(covariance))))
        if (not np.allclose(covariance, covariance.T, rtol=0, atol=1e-8*scale) or
                np.min(np.linalg.eigvalsh((covariance + covariance.T)/2)) < -1e-8*scale):
            refuse('Traffic fit count covariance is numerically invalid.')
    # Check every mark, rather than allowing a large class to mask the loss
    # of a low-rate one. For cross-covariances use the geometric mean of the
    # two reference variances, which is also meaningful when the original
    # cross-covariance is zero.
    rate_floor = max(tiny, float(np.max(np.abs(before_rate))) * 1e-12)
    rate_scale = np.where(np.abs(before_rate) > 0, np.abs(before_rate), rate_floor)
    variances = np.maximum(np.diag(before_cov), 0)
    covariance_floor = max(tiny, float(np.max(np.abs(before_cov))) * 1e-12)
    standard_deviations = np.sqrt(variances)
    covariance_scale = np.outer(standard_deviations, standard_deviations)
    covariance_scale = np.where(covariance_scale > 0, covariance_scale, covariance_floor)
    rate_error = float(np.max(np.abs(after_rate-before_rate) / rate_scale))
    covariance_error = float(np.max(np.abs(after_cov-before_cov) / covariance_scale))
    if max(rate_error, covariance_error) > fit_tolerance:
        refuse(f'Traffic fit error exceeds lal_fit_tolerance: rate={rate_error:g}, count covariance={covariance_error:g}.')
    return fitted, before_rate, after_rate, before_cov, after_cov, rate_error, covariance_error


def solve_reduced(model, *, level_name, method, compress_method, fit_time, fit_tolerance,
                  max_phases, max_states, max_iter=100, tol=1e-4):
    """Explicitly fit independent offered streams, then solve the reduced QBD.

    Original source phase probabilities and internal transition rates have no
    generally valid inverse mapping and are reported as unavailable (NaN):

    * ``state_table`` carries a NaN ``Probability`` on every row of every
      source (non-level) agent; only the level agent's rows are solved.
    * ``action_table`` carries a NaN ``Throughput`` on every ``<source>._phase``
      row (internal phase changes are lost in the fit) and on any other label
      the reduced composition does not fire.

    Callers must treat these NaNs as "not computed", never as zero; the
    ``traffic['unavailable']`` entry of the result names them.
    """
    import pandas as pd
    from ...api.io.errors import LineUnsupportedError
    from ...lal.builder import Composition
    from ...lal._records import _Records

    def refuse(message):
        raise LineUnsupportedError(message, error_id='LINE:unsupported:Model')

    if not np.isfinite(fit_time) or fit_time <= 0:
        raise ValueError('lal_fit_time must be finite and positive')
    if not np.isfinite(fit_tolerance) or fit_tolerance < 0:
        raise ValueError('lal_fit_tolerance must be finite and nonnegative')
    snapshot = model._model()
    agents = snapshot.agents
    import math
    phase_order = math.prod(len(a.states) for name, a in agents.items() if name != level_name)
    label_count = sum(len({t.action for t in a.transitions if t.role == 'active'})
                      for name, a in agents.items() if name != level_name)
    materialize = phase_order * phase_order * (label_count + 2) * 8 <= 32 * 1024 * 1024
    if method == 'compress' and not materialize:
        refuse('The original offered MMAP exceeds the 32 MiB compression diagnostics limit; use interposition.')
    local_bytes = sum(len(a.states)**2 * (2 + len({t.action for t in a.transitions if t.role == 'active'})) * 8
                      for name, a in agents.items() if name != level_name)
    if local_bytes > 32 * 1024 * 1024 or label_count > 64:
        refuse('The individual offered streams or their mark statistics exceed the fit-diagnostics limit.')
    traffic = offered_traffic(snapshot, level_name, materialize=materialize)
    if traffic is None:
        refuse('Traffic fitting requires independent marked sources synchronized only with the chosen level agent.')
    original = list(traffic['matrices']) if materialize else None
    fitted, before_rate, after_rate, before_cov, after_cov, rate_error, covariance_error = fit_traffic(
        traffic, original, method=method, compress_method=compress_method,
        fit_time=fit_time, fit_tolerance=fit_tolerance)
    level_builder = next(a for a in model._agents if a.name == level_name)
    synthetic_name = '_MAMTraffic'
    if synthetic_name in agents:
        refuse('Agent name _MAMTraffic is reserved for reduced traffic analysis.')
    marks = {f'mark_{i}': fitted[i + 2] for i in range(len(traffic['marks']))}
    synthetic = _Records.mmap(synthetic_name, fitted[0], marks)
    reduced = Composition(synthetic, level_builder)
    for i, target in enumerate(traffic['targets']):
        reduced.synchronize(synthetic.action(f'mark_{i}'), level_builder.action(target))
    if getattr(level_builder, '_unbounded_queue', False):
        from .lal_infinite_qbd import solve_composition
        result = solve_composition(reduced, max_phases=max_phases, max_states=max_states,
                                   level_name=level_name, max_iter=max_iter, tol=tol)
    else:
        from .lal_qbd import solve_composition
        result = solve_composition(reduced, max_phases=max_phases, max_states=max_states, level_name=level_name)
    reduced_actions = result.action_table.set_index('Action')['Throughput']
    label_map = {f'{synthetic_name}.mark_{i}': label for i, label in enumerate(traffic['marks'])}
    values = {label_map.get(label, label): value for label, value in reduced_actions.items()
              if label != f'{synthetic_name}._phase'}
    from ...lal.core import event_kernel, Model
    from dataclasses import replace
    if agents[level_name].unbounded_queue:
        template = dict(agents)
        template[level_name] = replace(agents[level_name], unbounded_queue=False)
        labels, _ = event_kernel(Model(template, snapshot.syncs, snapshot.min_syncs))
    else:
        labels, _ = event_kernel(snapshot)
    result.action_table = pd.DataFrame([(label, values.get(label, np.nan)) for label in labels],
                                       columns=['Action', 'Throughput'])
    states = []
    level_rows = result.state_table[result.state_table.Agent == level_name]
    for name, agent in agents.items():
        if name == level_name:
            states.extend(level_rows.itertuples(index=False, name=None))
        else:
            states.extend((name, state, np.nan) for state in agent.states)
    result.state_table = pd.DataFrame(states, columns=['Agent', 'State', 'Probability'])
    result.exact = False
    result.truncated = bool(getattr(model, 'source_truncated', False))
    result.traffic = {'kind': 'offered', 'method': method, 'compression': compress_method if method == 'compress' else None,
                      'feasible': True,
                      'exact': False, 'marks': traffic['marks'], 'original_matrices': None if original is None else tuple(original),
                      'original_streams': traffic['streams'],
                      'fitted_matrices': tuple(fitted), 'fit_time': fit_time, 'fit_tolerance': fit_tolerance,
                      'original_rates': before_rate, 'fitted_rates': after_rate,
                      'original_count_covariance': before_cov, 'fitted_count_covariance': after_cov,
                      'rate_error': rate_error, 'count_covariance_error': covariance_error,
                      'unavailable': 'Original source phase probabilities and internal action throughputs.'}
    for table in (result.state_table, result.action_table):
        table.attrs.update(method=result.method, exact=False, truncated=result.truncated,
                           traffic_method=method, fit_time=fit_time, fit_tolerance=fit_tolerance)
    return result

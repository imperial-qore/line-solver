"""
Passage-time (response time) distribution of the open MMAP[K]/PH[K]/1 queue.

Native twin of MATLAB ``solver_mam_passage_time.m`` (JAR
``Solver_mam_passage_time.java``, C++ ``solver_mam_passage_time.h``): a two
station open model (Source + one queue) is analyzed exactly, FCFS/HOL through
the BuTools MMAPPH1FCFS sojourn-time PH law, PS through the Masuyama-Takine
MAP/M/1-PS sojourn distribution. Any other topology gets a warning and no
result, exactly as the reference.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import warnings

import numpy as np

from ...api.mam.map_analysis import (
    map_cdf,
    map_lambda,
    map_mean,
    map_pie,
    map_scale,
    map_var,
)
from ...api.mam.mmap_ops import mmap_super
from ...api.mam.mapm1ps import map_m1ps_cdf_respt
from ...constants import GlobalConstants
from .algorithms.transient_qbd import _read_map
from line_solver.api.io.errors import LineUnsupportedError


def _sched_name(sn, ist):
    """The scheduling strategy of station ist as an upper-case name string."""
    sched = sn.sched
    if isinstance(sched, dict):
        s = sched.get(ist, None)
    else:
        s = sched[ist] if ist < len(sched) else None
    if s is None:
        return ''
    return s.name if hasattr(s, 'name') else str(s).upper()


def _proc_map(sn, ist, r):
    """(D0, D1) of the service/arrival process of (station, class), from the
    native sn.proc in any of its storage layouts."""
    proc = sn.proc
    entry = None
    if isinstance(proc, list):
        row = proc[ist] if ist < len(proc) else None
        if isinstance(row, (list, tuple)):
            entry = row[r] if r < len(row) else None
        elif isinstance(row, dict):
            entry = row.get(r, None)
        else:
            entry = row
    elif isinstance(proc, dict):
        entry = proc.get((ist, r), None)
        if entry is None:
            row = proc.get(ist, None)
            if isinstance(row, (list, tuple)) and r < len(row):
                entry = row[r]
            elif isinstance(row, dict):
                entry = row.get(r, None)
    if entry is None:
        return None, None
    return _read_map(entry)


def _priority_passage_time(sn, A, pies, S, idx_arv, idx_q, sched_q, prio, n_cdf_pts):
    """Sojourn CDF of the MMAP[K]/PH[K]/1 priority queue, all priorities
    distinct: MMAPPH1PRPR (preemptive resume, FCFSPRPRIO) or MMAPPH1NPPR
    (non-preemptive, HOL).

    Neither vendored analyzer exports 'stDistrPH', so the law is TABULATED: one
    solve for two sojourn moments sizes a shared grid (mean + 10 sigma over the
    classes), a second tabulates the CDF on it. BUTools wants D1=lowest ..
    DK=highest priority where LINE's convention is lower value = higher
    priority, so the class order flips on the way in and the outputs map back.
    """
    from line_solver.lib.thirdparty.butools.queues import MMAPPH1NPPR, MMAPPH1PRPR

    K = int(sn.nclasses)
    # ascending priority VALUE = LINE-highest first; BUTools wants lowest first
    order = np.argsort(prio, kind='stable')[::-1]
    D_marked = [np.matrix(np.asarray(A[0], dtype=float))]
    for c in order:
        D_marked.append(np.matrix(np.asarray(A[2 + int(c)], dtype=float)))
    sigma_in = [np.matrix(np.asarray(pies[int(c)], dtype=float).reshape(1, -1)) for c in order]
    S_in = [np.matrix(S[int(c)]) for c in order]
    solver = MMAPPH1PRPR if sched_q == 'FCFSPRPRIO' else MMAPPH1NPPR

    moms = solver(D_marked, sigma_in, S_in, 'stMoms', 2)
    xmax = 0.0
    for b in range(K):
        mk = np.asarray(moms[b], dtype=float).ravel()
        m1 = float(mk[0])
        sig = np.sqrt(max(float(mk[1]) - m1 ** 2, 0.0))
        xmax = max(xmax, m1 + 10.0 * sig)
    X = np.linspace(0.0, xmax, n_cdf_pts)
    # The Erlangization inside stDistr divides by t, so t = 0 is not evaluable;
    # a sojourn time is strictly positive, so F(0) = 0 exactly and the grid's
    # first point is prepended rather than asked for. A plain list, because the
    # vendored option scan compares every argument against the option names and
    # a numpy array makes that comparison ambiguous.
    dist = solver(D_marked, sigma_in, S_in, 'stDistr', [float(x) for x in X[1:]])

    RD = []
    for b in range(K):
        korig = int(order[b])
        F = np.concatenate([[0.0], np.asarray(dist[b], dtype=float).ravel()])
        RD.append({
            'station': idx_q + 1,
            'class': korig + 1,
            't': X.copy(),
            'p': F,
        })
    RD.sort(key=lambda e: e['class'])
    return RD


def solver_mam_passage_time(sn, options=None):
    """Response time CDF of the open MMAP[K]/PH[K]/1 queue, flat native contract.

    Returns:
        List of dicts with 'station', 'class' (1-based), 't', 'p', one per
        class at the queueing station -- the Source, as in the reference, gets
        no law. An unsupported topology returns [] after a warning.
    """
    M = int(sn.nstations)
    K = int(sn.nclasses)
    njobs = np.asarray(sn.njobs, dtype=float).flatten()

    # The reference's GLOBAL default (MATLAB SolverOptions.m sets
    # options.config.num_cdf_pts = 200, and the C++ MamOptions carries 200);
    # the 100-point fallback inside solver_mam_passage_time.m is dead code
    # there because the option always arrives set
    n_cdf_pts = 200
    config = getattr(options, 'config', None) if options is not None else None
    if isinstance(config, dict):
        n_cdf_pts = int(config.get('num_cdf_pts', n_cdf_pts) or n_cdf_pts)
    elif config is not None and getattr(config, 'num_cdf_pts', None):
        n_cdf_pts = int(config.num_cdf_pts)

    if not (M == 2 and np.all(np.isinf(njobs))):
        warnings.warn('This model is not supported by SolverMAM yet. '
                      'Returning with no result.')
        return []

    nservers = np.asarray(sn.nservers, dtype=float).flatten()

    A = None
    idx_arv = None
    idx_q = None
    is_ps = False
    pies = [None] * K
    S = [None] * K

    for ist in range(M):
        s = _sched_name(sn, ist)
        if s == 'EXT':
            for k in range(K):
                D0k, D1k = _proc_map(sn, ist, k)
                if D0k is None or D1k is None:
                    warnings.warn('This model is not supported by SolverMAM yet. '
                                  'Returning with no result.')
                    return []
                mk = [np.asarray(D0k, dtype=float), np.asarray(D1k, dtype=float),
                      np.asarray(D1k, dtype=float)]
                A = mk if A is None else mmap_super(A, mk)
            idx_arv = ist
        elif s in ('FCFS', 'HOL', 'FCFSPRPRIO'):
            for k in range(K):
                D0k, D1k = _proc_map(sn, ist, k)
                if D0k is None or D1k is None:
                    warnings.warn('This model is not supported by SolverMAM yet. '
                                  'Returning with no result.')
                    return []
                # A c-server station is folded into a c-times-faster server,
                # as the reference scales it
                D0k, D1k = map_scale(np.asarray(D0k, dtype=float),
                                     np.asarray(D1k, dtype=float),
                                     map_mean(np.asarray(D0k, dtype=float),
                                              np.asarray(D1k, dtype=float)) / nservers[ist])
                pies[k] = map_pie(D0k, D1k)
                S[k] = D0k
            idx_q = ist
            is_ps = False
        elif s == 'PS':
            for k in range(K):
                D0k, D1k = _proc_map(sn, ist, k)
                if D0k is None or D1k is None:
                    warnings.warn('This model is not supported by SolverMAM yet. '
                                  'Returning with no result.')
                    return []
                S[k] = np.asarray(D0k, dtype=float)
                pies[k] = map_pie(np.asarray(D0k, dtype=float), np.asarray(D1k, dtype=float))
            idx_q = ist
            is_ps = True
        else:
            raise LineUnsupportedError('Unsupported scheduling strategy', error_id='LINE:unsupported:Scheduling')

    if A is None or idx_q is None:
        warnings.warn('This model is not supported by SolverMAM yet. '
                      'Returning with no result.')
        return []

    sched_q = _sched_name(sn, idx_q)
    classprio = getattr(sn, 'classprio', None)
    if (sched_q in ('HOL', 'FCFSPRPRIO') and classprio is not None
            and np.asarray(classprio).size >= K > 1):
        # Priorities select the law only under a priority DISCIPLINE: a plain
        # FCFS or PS queue serves in arrival or processor order whatever the
        # classprio column says, exactly as the reference gates these analyzers
        prio = np.asarray(classprio, dtype=float).flatten()[:K]
        if np.any(prio != prio[0]):
            if len(np.unique(prio)) != K:
                raise LineUnsupportedError('SolverMAM requires either identical priorities '
                                   'or all distinct priorities', error_id='LINE:unsupported:Priority')
            return _priority_passage_time(sn, A, pies, S, idx_arv, idx_q,
                                          sched_q, prio, n_cdf_pts)

    RD = []

    if is_ps and nservers[idx_q] != 1:
        # Both laws below are those of ONE egalitarian server; a c-server PS
        # station shares min(n,c) servers and is a different queue
        raise LineUnsupportedError('getCdfRespT on a PS queue needs a single server; this station has %d.'
                                   % int(nservers[idx_q]), error_id='LINE:unsupported:Structure')
    ps_poisson = is_ps and np.asarray(A[0]).shape[0] == 1
    ps_mapm1 = is_ps and all(S[k].shape[0] == 1 for k in range(K))
    if ps_mapm1 and K > 1:
        mu_vec = np.array([-S[k][0, 0] for k in range(K)])
        ps_mapm1 = bool(np.all(np.abs(mu_vec - mu_vec[0]) <= GlobalConstants.FineTol))
    if ps_poisson and not ps_mapm1:
        # M/PH/1-PS with a multiclass Poisson stream: one M/G/1-PS queue whose
        # requirement is the rate-weighted mix of the class laws. A job of
        # requirement x has the sojourn V(x) of Ott (1984) whatever its class,
        # and by PASTA its class is independent of the state it finds, so
        # class k's law is V(x) averaged over its OWN requirement law: exact,
        # with general phase-type service and class-dependent rates
        from ...api.qsys.mg1ps import qsys_mg1_ps
        lam_k = np.array([float(np.asarray(A[2 + k], dtype=float).ravel()[0]) for k in range(K)])
        lam = float(lam_k.sum())
        act = [k for k in range(K) if lam_k[k] > 0]
        blocks = {}
        alpha_parts = []
        off = 0
        for k in act:
            nk = S[k].shape[0]
            blocks[k] = (off, off + nk)
            alpha_parts.append((lam_k[k] / lam) * np.asarray(pies[k], dtype=float).ravel())
            off += nk
        alpha_mix = np.concatenate(alpha_parts)
        T_mix = np.zeros((off, off))
        for k in act:
            a0, a1 = blocks[k]
            T_mix[a0:a1, a0:a1] = S[k]
        for k in act:
            talpha = np.zeros(off)
            a0, a1 = blocks[k]
            talpha[a0:a1] = np.asarray(pies[k], dtype=float).ravel()
            mom = qsys_mg1_ps(lam, alpha_mix, T_mix, tag_alpha=talpha)
            # A PS sojourn is far from Gaussian when a service phase is slow,
            # so the support is grown until it holds 1 - FineTol, as the FCFS
            # branch grows its own, from candidate ends mean + n*sigma
            # tabulated in one call
            nsig = 10.0 * 2.0 ** np.arange(8)
            x_end = mom['meanUncond'] + nsig * np.sqrt(max(mom['varUncond'], 0.0))
            tail = np.asarray(qsys_mg1_ps(lam, alpha_mix, T_mix, t=x_end, tag_alpha=talpha)['cdfUncond'],
                              dtype=float).ravel()
            hit = np.nonzero(1.0 - tail <= GlobalConstants.FineTol)[0]
            if hit.size == 0:
                ipos = x_end.size - 1
                warnings.warn('The PS response time CDF of class %d holds only %.6f of its mass on the '
                              'computed support.' % (k + 1, tail[-1]))
            else:
                ipos = int(hit[0])
            x_max = float(x_end[ipos])
            if ipos == 0:
                x_vals = np.linspace(0.0, x_max, n_cdf_pts)
            else:
                # linear over the bulk, logarithmic over the slow tail, so that
                # a long support does not leave the bulk unresolved
                nlin = int(np.ceil(n_cdf_pts / 2.0))
                x_vals = np.concatenate((np.linspace(0.0, x_end[0], nlin),
                                         np.logspace(np.log10(x_end[0]), np.log10(x_max),
                                                     n_cdf_pts - nlin + 1)[1:]))
            res = qsys_mg1_ps(lam, alpha_mix, T_mix, t=x_vals[1:], tag_alpha=talpha)
            F = np.concatenate(([0.0], np.asarray(res['cdfUncond'], dtype=float).ravel()))
            RD.append({
                'station': idx_q + 1,
                'class': k + 1,
                't': x_vals.copy(),
                'p': F,
            })
        return RD

    if is_ps:
        # MAP/M/1-PS: Masuyama-Takine sojourn time distribution, which needs
        # exponential service
        for k in range(K):
            if S[k].shape[0] != 1:
                raise LineUnsupportedError('A PS queue fed by a non-Poisson MAP requires exponential service times; '
                                           'with Poisson arrivals any phase-type service is solved exactly.',
                                           error_id='LINE:unsupported:NonExponential')
        mu_vec = np.array([-S[k][0, 0] for k in range(K)])
        if np.any(np.abs(mu_vec - mu_vec[0]) > GlobalConstants.FineTol):
            raise LineUnsupportedError('A multiclass PS queue fed by a non-Poisson MAP requires identical exponential '
                                       'service rates; with Poisson arrivals class-dependent rates are solved exactly.',
                                       error_id='LINE:unsupported:Structure')
        mu = float(mu_vec[0])

        C_map = np.asarray(A[0], dtype=float)
        if K == 1:
            D_map = np.asarray(A[1], dtype=float)
        else:
            # Aggregate all class arrival streams into a single MAP
            D_map = np.sum(np.stack([np.asarray(A[j], dtype=float)
                                     for j in range(2, len(A))]), axis=0)

        lam = map_lambda(C_map, D_map)
        rho = lam / mu
        approx_mean = 1.0 / (mu * (1.0 - rho))
        x_vals = np.linspace(0.0, approx_mean * 10.0, n_cdf_pts)
        W_bar = map_m1ps_cdf_respt(C_map, D_map, mu, x_vals)
        F = 1.0 - np.asarray(W_bar, dtype=float).ravel()
        for k in range(K):
            RD.append({
                'station': idx_q + 1,
                'class': k + 1,
                't': x_vals.copy(),
                'p': F.copy(),
            })
        return RD

    # FCFS/HOL: MMAPPH1FCFS sojourn time as a PH law per class
    from line_solver.lib.thirdparty.butools.queues import MMAPPH1FCFS

    D_marked = [np.matrix(np.asarray(A[0], dtype=float))]
    for j in range(2, len(A)):
        D_marked.append(np.matrix(np.asarray(A[j], dtype=float)))
    sigma_in = [np.matrix(np.asarray(pies[k], dtype=float).reshape(1, -1)) for k in range(K)]
    S_in = [np.matrix(S[k]) for k in range(K)]

    ret = MMAPPH1FCFS(D_marked, sigma_in, S_in, 'stDistrPH')

    for k in range(K):
        alpha = np.asarray(ret[2 * k], dtype=float).reshape(1, -1)
        D0 = np.asarray(ret[2 * k + 1], dtype=float)
        n_ph = D0.shape[0]
        # The PH law (alpha, D0) as a MAP: D1 = (-D0) 1 alpha
        D1 = (-D0) @ np.ones((n_ph, 1)) @ alpha
        mean_k = map_mean(D0, D1)
        # The PH law is defective on states alpha never starts in; the pie
        # weighting inside map_mean handles it, but the SUPPORT of the CDF grid
        # still has to reach the tail, expanding until it holds 1 - FineTol
        sigma_k = np.sqrt(max(map_var(D0, D1), 0.0))
        n = 5
        while map_cdf(D0, D1, np.array([mean_k + n * sigma_k]))[0] < 1 - GlobalConstants.FineTol:
            n += 1
        X = np.linspace(0.0, mean_k + n * sigma_k, n_cdf_pts)
        F = np.asarray(map_cdf(D0, D1, X), dtype=float).ravel()
        RD.append({
            'station': idx_q + 1,
            'class': k + 1,
            't': X.copy(),
            'p': F.copy(),
        })
    return RD

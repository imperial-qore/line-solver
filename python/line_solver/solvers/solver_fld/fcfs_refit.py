"""
The FCFS non-exponential refit of ``solver_fluid_analyzer.m``.

The fluid drift of an FCFS station IS the PS drift: a continuous mass has no
queueing order. The reference therefore does not integrate an FCFS station at
its declared service process. It solves, reads the utilizations back into
``npfqn_nonexp_approx``, refits each FCFS station-class to
``Coxian.fitMeanAndSCV(1/rate, SCV)`` at its DECLARED SCV, and integrates again
until ``eta`` stops moving, then once more from the clean initial condition.

Native Python had no such loop. On a stable station that costs nothing in the
steady state, which depends on the service law through its mean alone. It is
visible wherever the PHASE REPRESENTATION matters: a transient, and the
saturated throughput of an overloaded open station, where the phase mix is the
growth eigenvector of the drift and not the stationary one (SUS-18: M/MAP/2 at
load 1.5 reported 0.64866 here against the reference's 0.64681).

Only ``matrix``, ``closing``, ``tbi``, ``minnormal``, ``mnrefined`` and ``dae``
refit, which is the reference's own second switch, and a cache model is
excluded as it is there.
"""

import copy

import numpy as np

from ...constants import GlobalConstants, SchedStrategy

_REFIT_METHODS = ('matrix', 'closing', 'tbi', 'minnormal', 'mnrefined', 'dae')


def fluid_method_refits_fcfs(method_key) -> bool:
    """True for the methods whose FCFS drift is the PS drift."""
    m = str(method_key)
    if m.startswith('fld.'):
        m = m[4:]
    return m in _REFIT_METHODS


def _sched_of(sn, i):
    sched = getattr(sn, 'sched', None)
    if sched is None:
        return None
    if isinstance(sched, dict):
        return sched.get(i)
    return sched[i] if i < len(sched) else None


def fluid_has_fcfs(sn) -> bool:
    return any(_sched_of(sn, i) == SchedStrategy.FCFS for i in range(sn.nstations))


def _reciprocal_guarded(A):
    """1./A with the reference's two sentinels: Inf -> Immediate, NaN -> FineTol."""
    A = np.asarray(A, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        B = 1.0 / A
    B[np.isinf(B)] = GlobalConstants.Immediate
    B[np.isnan(B)] = GlobalConstants.FineTol
    return B


def _station_visits(sn):
    """cellsum(sn.visits) at station level, the reference's V argument."""
    M, K = sn.nstations, sn.nclasses
    V = np.zeros((M, K))
    visits = getattr(sn, 'visits', None)
    if not visits:
        return V
    s2sf = np.asarray(sn.stationToStateful).flatten().astype(int)
    vals = visits.values() if isinstance(visits, dict) else visits
    for v in vals:
        if v is None:
            continue
        v = np.asarray(v, dtype=float)
        for i in range(M):
            if s2sf[i] < v.shape[0]:
                V[i, :] += v[s2sf[i], :K]
    return V


def _phase_count(sn, i, r):
    proc = getattr(sn, 'proc', None)
    try:
        p = proc[i][r]
    except (KeyError, IndexError, TypeError):
        return 0
    if isinstance(p, (list, tuple)) and len(p) >= 1 and p[0] is not None:
        return int(np.atleast_2d(np.asarray(p[0])).shape[0])
    return 0


def _put(container, i, r, value):
    """container[i][r] = value on the dict-of-dicts and list-of-lists layouts."""
    if isinstance(container, dict):
        container.setdefault(i, {})[r] = value
    else:
        container[i][r] = value


def _copy_nested(container):
    if container is None:
        return None
    if isinstance(container, dict):
        return {i: (dict(row) if isinstance(row, dict) else
                    (list(row) if row is not None else None))
                for i, row in container.items()}
    return [(dict(row) if isinstance(row, dict) else
             (list(row) if row is not None else None)) for row in container]


def fluid_refit_copy(sn):
    """A struct whose service representation can be refitted without touching SN."""
    out = copy.copy(sn)
    for name in ('proc', 'pie', 'mu', 'phi'):
        if getattr(sn, name, None) is not None:
            setattr(out, name, _copy_nested(getattr(sn, name)))
    for name in ('phases', 'phasessz', 'phaseshift'):
        v = getattr(sn, name, None)
        if v is not None:
            setattr(out, name, np.array(v, copy=True))
    return out


def fluid_refit_fcfs_stations(sn, rates, SCV):
    """Refit every FCFS station-class of SN in place; True when a phase count changed.

    RATES is the rescaled rate matrix of this sweep and SCV the DECLARED one:
    re-reading the SCV off the refitted process would feed the fit its own
    output and freeze the sequence at the first sweep.
    """
    from ...distributions.markovian import Coxian
    M, K = sn.nstations, sn.nclasses
    changed = False
    touched = False
    for i in range(M):
        if _sched_of(sn, i) != SchedStrategy.FCFS:
            continue
        for r in range(K):
            # NaN > 0 is false, as in the reference: a disabled pair is skipped
            if not (rates[i, r] > 0 and SCV[i, r] > 0):
                continue
            cx = Coxian.fit_mean_and_scv(1.0 / rates[i, r], float(SCV[i, r]))
            D0 = np.atleast_2d(np.asarray(cx.getD0(), dtype=float))
            D1 = np.atleast_2d(np.asarray(cx.getD1(), dtype=float))
            n = D0.shape[0]
            if n != _phase_count(sn, i, r):
                changed = True
            _put(sn.proc, i, r, [D0, D1])
            # a Coxian is always entered in phase 1
            pie = np.zeros(n)
            pie[0] = 1.0
            if getattr(sn, 'pie', None) is not None:
                _put(sn.pie, i, r, pie)
            if getattr(sn, 'mu', None) is not None:
                _put(sn.mu, i, r, np.asarray(cx.getMu(), dtype=float).flatten())
            if getattr(sn, 'phi', None) is not None:
                _put(sn.phi, i, r, np.asarray(cx.getPhi(), dtype=float).flatten())
            if getattr(sn, 'phases', None) is not None:
                sn.phases[i, r] = n
            touched = True
    if touched and getattr(sn, 'phases', None) is not None:
        ph = np.asarray(sn.phases)
        sz = np.maximum(ph, 1).astype(int)
        if getattr(sn, 'phasessz', None) is not None:
            sn.phasessz = sz
        if getattr(sn, 'phaseshift', None) is not None:
            sn.phaseshift = np.hstack([np.zeros((ph.shape[0], 1), dtype=int),
                                       np.cumsum(sz, axis=1)])
    return changed


def _eta_gap(eta, eta_1):
    """max(abs(1 - eta./eta_1)) with MATLAB's NaN-skipping max; all-NaN stops the loop."""
    with np.errstate(divide='ignore', invalid='ignore'):
        g = np.abs(1.0 - np.asarray(eta, dtype=float) / np.asarray(eta_1, dtype=float))
    g = g[~np.isnan(g)]
    return float(np.max(g)) if g.size else 0.0


def fluid_fcfs_nonexp_refit(solver, method_key, solve):
    """Run SOLVE(method_key) under the reference's FCFS refit loop.

    SOLVE integrates ``solver.sn`` from ``solver.options.init_sol`` by the named
    method. ``solver.sn`` is left pointing at the REFITTED struct, the
    reference's ``result.solverSpecific.sn``: the reported state vector is laid
    out by its phase counts, and a reader of that vector needs them.

    THE DISCARDED SWEEPS ARE SKIPPED WHEN THEY CANNOT MOVE THE ANSWER. Every
    ``highvar`` other than ``interp`` leaves ``npfqn_nonexp_approx`` a no-op
    (ST = ST0, eta = 1), so the refit is decided by the declared rates and SCV
    alone, the loop closes on its second sweep with the same fit it made on the
    first, and the reported table is the final solve from the clean initial
    condition. That solve is run here directly; the two integrations before it
    produce nothing the reference keeps.
    """
    from ...api.npfqn.nonexp import npfqn_nonexp_approx

    sn0 = solver.sn
    M, K = sn0.nstations, sn0.nclasses
    rates0 = np.asarray(sn0.rates, dtype=float)
    SCV = np.asarray(sn0.scv, dtype=float)
    ST0 = _reciprocal_guarded(rates0)
    config = getattr(solver.options, 'config', None) or {}
    highvar = config.get('highvar', 'default') if isinstance(config, dict) \
        else getattr(config, 'highvar', 'default')
    init0 = solver.options.init_sol

    sn = fluid_refit_copy(sn0)

    if highvar != 'interp':
        changed = fluid_refit_fcfs_stations(sn, _reciprocal_guarded(ST0), SCV)
        solver.sn = sn
        if changed and init0 is not None:
            # laid out by the declared phase counts: let the method rebuild it
            solver.options.init_sol = None
        try:
            return solve(method_key)
        finally:
            solver.options.init_sol = init0

    V = _station_visits(sn0)
    S = np.asarray(sn0.nservers, dtype=float).flatten()
    gamma = np.zeros(M)
    result = solve(method_key)  # the seed, at the declared processes
    eta_1 = np.zeros(M)
    eta = np.full(M, np.inf)
    it = 0
    iter_max = int(getattr(solver.options, 'iter_max', 200) or 200)
    any_change = False
    try:
        while _eta_gap(eta, eta_1) > GlobalConstants.CoarseTol and it <= iter_max:
            it += 1
            eta_1 = eta
            TN = np.nan_to_num(np.asarray(result.TN, dtype=float))
            UN = np.zeros((M, K))
            sd = rates0 > 0
            UN[sd] = TN[sd] / rates0[sd]
            na = npfqn_nonexp_approx(highvar, sn, ST0, V, SCV, TN, UN, gamma, S)
            gamma = np.asarray(na.gamma, dtype=float).flatten()
            eta = np.asarray(na.eta, dtype=float).flatten()
            changed = fluid_refit_fcfs_stations(sn, _reciprocal_guarded(na.ST), SCV)
            any_change = any_change or changed
            solver.sn = sn
            xvec = getattr(result, 'xvec', None)
            prev = solver.options.init_sol
            if not changed and xvec is not None and (
                    prev is None or np.size(xvec) == np.size(prev)):
                solver.options.init_sol = np.asarray(xvec, dtype=float).flatten()
            else:
                solver.options.init_sol = None
            result = solve(method_key)
        # once more from the clean initial condition, so the table is the drift
        # of the converged processes started where the model says it starts
        solver.options.init_sol = None if (any_change and init0 is not None) else init0
        return solve(method_key)
    finally:
        solver.options.init_sol = init0

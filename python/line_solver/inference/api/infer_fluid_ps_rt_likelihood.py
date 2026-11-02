import numpy as np
from scipy.integrate import solve_ivp

from line_solver import SchedStrategy
from line_solver.constants import GlobalConstants
from line_solver.api.io.errors import LineNumericalError, LineUnsupportedError


def _cell(container, i, k):
    """Entry [i][k] of a station x class cell container (nested list or dict), or None."""
    if container is None:
        return None
    try:
        row = container[i]
    except (KeyError, IndexError, TypeError):
        return None
    if row is None:
        return None
    try:
        return row[k]
    except (KeyError, IndexError, TypeError):
        return None


def _service_cells(sn):
    """Per station-class (mu, phi, PH) as MATLAB's sn.mu, sn.phi, sn.proc.

    The native struct may leave sn.mu/sn.phi unset; they are then derived from
    the (D0, D1) pair in sn.proc (mu = -diag(D0), phi = rowsum(D1)/mu), and as
    a last resort from sn.rates as a single exponential phase.
    """
    from line_solver.api.sn.proc_form import proc_to_map

    M = sn.nstations
    K = sn.nclasses
    Mu = [[None] * K for _ in range(M)]
    Phi = [[None] * K for _ in range(M)]
    PH = [[None] * K for _ in range(M)]
    for j in range(M):
        for k in range(K):
            D0 = D1 = None
            proc = _cell(sn.proc, j, k)
            if proc is not None:
                D0m, D1m = proc_to_map(proc)
                if D0m is not None:
                    D0 = np.atleast_2d(np.asarray(D0m, dtype=float))
                    D1 = np.atleast_2d(np.asarray(D1m, dtype=float))
                    if np.any(np.isnan(D0)):
                        D0 = D1 = None
            mu = _cell(sn.mu, j, k)
            phi = _cell(sn.phi, j, k)
            if mu is not None:
                mu = np.atleast_1d(np.asarray(mu, dtype=float)).ravel()
                if mu.size == 0 or np.any(np.isnan(mu)):
                    mu = None
            if mu is None and D0 is not None:
                mu = -np.diag(D0).copy()
                phi = None
            if mu is None:
                rate = sn.rates[j, k] if sn.rates is not None else np.nan
                if np.isfinite(rate) and rate > 0:
                    mu = np.array([float(rate)])
                    phi = np.array([1.0])
                    D0 = np.array([[-float(rate)]])
                    D1 = np.array([[float(rate)]])
            if mu is None:
                continue
            if phi is not None:
                phi = np.atleast_1d(np.asarray(phi, dtype=float)).ravel()
                if phi.size != mu.size:
                    phi = None
            if phi is None:
                if D0 is not None and D0.shape[0] == mu.size:
                    with np.errstate(divide='ignore', invalid='ignore'):
                        phi = np.where(mu != 0, np.sum(D1, axis=1) / mu, 0.0)
                else:
                    phi = np.ones(mu.size)
            if D0 is None or D0.shape[0] != mu.size:
                D0 = -np.diag(mu)
                D1 = np.diag(mu * phi)
            Mu[j][k] = mu
            Phi[j][k] = phi
            PH[j][k] = [D0, D1]
    return Mu, Phi, PH


def _sched_of(sn, i):
    sched = sn.sched
    if isinstance(sched, dict):
        return sched.get(i)
    try:
        return sched[i]
    except (TypeError, IndexError, KeyError):
        return None


def _sched_is(s, member):
    if s is None:
        return False
    return s == member or s == getattr(member, 'value', member) or \
        getattr(s, 'name', None) == member.name


def _project_rate(r, xb, tot):
    """Port of local_project_rate in ode_rates_closing_factors.m (capped case)."""
    r = np.array(r, dtype=float).ravel()
    xb = np.asarray(xb, dtype=float).ravel()
    zt = GlobalConstants.Zero
    if np.all(r >= -zt) and np.all(r <= xb + zt):
        return r
    r = np.minimum(np.maximum(r, 0.0), xb)
    for _ in range(r.size + 1):
        d = tot - np.sum(r)
        if abs(d) <= zt:
            break
        slack = (xb - r) if d > 0 else r
        tsl = np.sum(slack)
        if tsl <= zt:
            break
        r = np.minimum(np.maximum(r + d * slack / tsl, 0.0), xb)
    if abs(np.sum(r) - tot) > zt:
        sx = np.sum(xb)
        if sx > zt:
            r = xb * (tot / sx)
    return r


def _gps_share(xk, wk):
    """Port of fluid_gps_share.m with zero class variances."""
    xk = np.asarray(xk, dtype=float).ravel()
    wk = np.asarray(wk, dtype=float).ravel()
    K = xk.size
    s = np.zeros(K)
    if K > 12:
        raise LineNumericalError('GPS closes its capacity share by enumerating the 2^K backlog patterns '
                           'of a station, and this station carries %d classes. Above 12 the '
                           'enumeration is no longer tractable.' % K, error_id='LINE:numerical:StateSpace')
    sw = np.sum(wk)
    if sw <= 0:
        return s
    wk = wk / sw
    p = (xk > 0).astype(float)
    for mask in range(1, 2 ** K):
        A = np.array([(mask >> k) & 1 == 1 for k in range(K)])
        W = np.sum(wk[A])
        if W <= 0:
            continue
        q = p.copy()
        q[~A] = 1 - p[~A]
        s[A] += np.prod(q) * wk[A] / W
    return s


def _solver_fluid_odes_default(Mu, Phi, PH, P, nservers, sched, schedparam):
    """ODE right-hand side of solver_fluid_odes.m, method 'default': the jump
    matrix of ode_jumps_new.m, the base rates of ode_rate_base.m and the
    state-dependent factors of ode_rates_closing_factors.m (no Gaussian,
    load-dependent or covariance terms, as infer_fluid_ps_rt_likelihood.m
    passes none).

    Returns (ode_h, q_indices) with 0-based q_indices.
    """
    from line_solver.api.mam.map_analysis import map_pie

    M = len(nservers)
    K = len(Mu[0])
    w = np.ones((M, K))
    enabled = np.zeros((M, K), dtype=bool)
    q_indices = np.zeros((M, K), dtype=int)
    Kic = np.zeros((M, K), dtype=int)
    cumsum = 0
    for i in range(M):
        for c in range(K):
            mu_ic = Mu[i][c]
            if mu_ic is None or np.size(mu_ic) == 0 or np.any(np.isnan(mu_ic)):
                numphases = 0
                enabled[i, c] = False
            else:
                numphases = int(np.size(mu_ic))
                enabled[i, c] = True
            q_indices[i, c] = cumsum
            Kic[i, c] = numphases
            cumsum += numphases
    state_dim = cumsum

    for i in range(M):
        if _sched_is(sched[i], SchedStrategy.DPS) or _sched_is(sched[i], SchedStrategy.GPS):
            w[i, :] = schedparam[i, :]

    # ode_jumps_new + ode_rate_base
    jumps = []
    rateBase = []
    eventIdx = []
    for i in range(M):
        for c in range(K):
            if not enabled[i, c]:
                continue
            xic = q_indices[i, c]
            for j in range(M):
                for l in range(K):
                    if P[i * K + c, j * K + l] <= 0:
                        continue
                    xjl = q_indices[j, l]
                    if PH[j][l] is None:
                        pie = np.array([1.0])
                    else:
                        pie = np.asarray(map_pie(PH[j][l][0], PH[j][l][1]), dtype=float).ravel()
                    for ki in range(Kic[i, c]):
                        for kj in range(Kic[j, l]):
                            jump = np.zeros(state_dim)
                            jump[xic + ki] -= 1.0
                            jump[xjl + kj] += 1.0
                            jumps.append(jump)
                            rateBase.append(Phi[i][c][ki] * Mu[i][c][ki] * P[i * K + c, j * K + l] * pie[kj])
                            eventIdx.append(xic + ki)
    for i in range(M):
        for c in range(K):
            if not enabled[i, c]:
                continue
            xic = q_indices[i, c]
            for ki in range(Kic[i, c]):
                for kip in range(Kic[i, c]):
                    if ki != kip:
                        jump = np.zeros(state_dim)
                        jump[xic + ki] -= 1.0
                        jump[xic + kip] += 1.0
                        jumps.append(jump)
                        rateBase.append(PH[i][c][0][ki, kip])
                        eventIdx.append(xic + ki)
    if jumps:
        all_jumps = np.array(jumps).T
    else:
        all_jumps = np.zeros((state_dim, 0))
    rateBase = np.asarray(rateBase, dtype=float)
    eventIdx = np.asarray(eventIdx, dtype=int)

    def blk_of(i):
        lo = q_indices[i, 0]
        hi = q_indices[i, K - 1] + Kic[i, K - 1]
        return lo, hi

    def rates_closing_factors(x):
        rates = x.copy()  # valid for INF and PS with min(ni, nservers) = ni
        for i in range(M):
            s_i = sched[i]
            if _sched_is(s_i, SchedStrategy.INF):
                continue
            elif _sched_is(s_i, SchedStrategy.EXT):
                for k in range(K):
                    if enabled[i, k]:
                        idxIni = q_indices[i, k]
                        idxEnd = q_indices[i, k] + Kic[i, k]
                        rates[idxIni] = 1 - np.sum(x[idxIni + 1:idxEnd])
            elif _sched_is(s_i, SchedStrategy.PS) or _sched_is(s_i, SchedStrategy.FCFS):
                lo, hi = blk_of(i)
                ni = np.sum(x[lo:hi])
                if ni > nservers[i]:
                    rates[lo:hi] = x[lo:hi] / ni * nservers[i]
            elif _sched_is(s_i, SchedStrategy.DPS):
                wi = w[i, :] / np.sum(w[i, :])
                lo, hi = blk_of(i)
                wv = np.zeros(hi - lo)
                for k in range(K):
                    if enabled[i, k]:
                        a = q_indices[i, k] - lo
                        wv[a:a + Kic[i, k]] = wi[k]
                xb = x[lo:hi]
                xi = np.sum(xb)
                if xi > 0 and wv @ xb > 0:
                    psi = min(xi, nservers[i])  # fluid_capacity_closure, s2 = 0, no lld
                    s = (wv * xb) / (wv @ xb)   # fluid_share_closure, no covariance
                    rates[lo:hi] = _project_rate(s * psi, xb, psi)
            elif _sched_is(s_i, SchedStrategy.GPS):
                if nservers[i] > 1:
                    raise LineUnsupportedError('Multi-server GPS stations are not supported yet.', error_id='LINE:unsupported:MultiServer')
                xk = np.zeros(K)
                for k in range(K):
                    if enabled[i, k]:
                        xk[k] = np.sum(x[q_indices[i, k]:q_indices[i, k] + Kic[i, k]])
                sk = _gps_share(xk, w[i, :])
                for k in range(K):
                    if enabled[i, k] and xk[k] > 0:
                        a = q_indices[i, k]
                        rates[a:a + Kic[i, k]] = x[a:a + Kic[i, k]] / xk[k] * sk[k]
        return rates

    def ode_h(t, x):
        x = np.asarray(x, dtype=float).ravel()
        if rateBase.size == 0:
            return np.zeros(state_dim)
        return all_jumps @ (rateBase * rates_closing_factors(x)[eventIdx])

    return ode_h, q_indices


def infer_fluid_ps_rt_likelihood(sn, tagged_class, y0_levels=None, r_sampled=None):
    """Fluid-based response time likelihood.

    Port of matlab/src/api/infer/infer_fluid_ps_rt_likelihood.m: builds the
    augmented model with the tagged class K+1 (a copy of tagged_class whose
    jobs are absorbed into the original classes when they leave the reference
    station), obtains the fluid ODE of solver_fluid_odes (default method,
    phase-type service, the scheduling disciplines of the closing ODE) and,
    when y0_levels and r_sampled are given, integrates it with a terminal
    event on the tagged fluid to evaluate the response-time density.

    Args:
        sn: NetworkStruct (from model.get_struct())
        tagged_class: class index of the tagged job (1-based)
        y0_levels: M x K matrix of fluid levels (optional)
        r_sampled: observed response time (optional)

    Returns:
        ode_h: ODE right-hand side function
        q_indices: M x Kc index matrix (0-based)
        aug_phases: M x Kc phase count matrix
        LIKE: likelihood value (NaN unless y0_levels and r_sampled are given)

    Copyright (c) 2012-2026, Imperial College London
    All rights reserved.
    """
    from line_solver.api.sn.transforms import sn_rt_stations

    M = sn.nstations
    K = sn.nclasses
    N = sn.nclosedjobs if hasattr(sn, 'nclosedjobs') else int(np.sum(sn.njobs[sn.njobs < np.inf]))
    Kc = K + 1

    Lambda, Pi, PH = _service_cells(sn)
    rt_matrix = np.asarray(sn.rt, dtype=float)
    if rt_matrix.shape[0] != M * K:
        rt_matrix = np.asarray(sn_rt_stations(sn)[0], dtype=float)
    S = np.asarray(sn.nservers, dtype=float).ravel().copy()

    # Reference station: the last non-INF station (MATLAB loop); inf servers -> N
    ref_idx = -1
    for i in range(M):
        if not _sched_is(_sched_of(sn, i), SchedStrategy.INF):
            ref_idx = i
        if np.isinf(S[i]):
            S[i] = N

    # Build augmented service processes
    tc = tagged_class - 1  # 0-based
    new_mu = [[None] * Kc for _ in range(M)]
    new_pi = [[None] * Kc for _ in range(M)]
    new_proc = [[None] * Kc for _ in range(M)]
    for j in range(M):
        for k in range(K):
            new_mu[j][k] = Lambda[j][k]
            new_pi[j][k] = Pi[j][k]
            new_proc[j][k] = PH[j][k]
        new_mu[j][Kc - 1] = Lambda[j][tc]
        new_pi[j][Kc - 1] = Pi[j][tc]
        new_proc[j][Kc - 1] = PH[j][tc]

    # Handle NaN/disabled entries
    for j in range(M):
        for c in range(Kc):
            if new_mu[j][c] is not None and np.size(new_mu[j][c]) == 1 and np.isnan(new_mu[j][c]).all():
                new_mu[j][c] = None
                new_pi[j][c] = None

    # Build expanded routing table
    new_rt = np.zeros((M * Kc, M * Kc))
    for l in range(K):
        for m in range(K):
            new_rt[l::Kc, m::Kc] = rt_matrix[l::K, m::K]

    # Tagged class routes like tagged_class
    new_rt[Kc - 1::Kc, Kc - 1::Kc] = rt_matrix[tc::K, tc::K]

    # Absorption at ref_idx: tagged -> original classes of its chain
    chains = np.asarray(sn.chains)
    chain_idx = int(np.where(chains[:, tc] == 1)[0][0])
    classes_in_chain = np.where(chains[chain_idx, :] == 1)[0]
    for l in classes_in_chain:
        for j in range(M):
            new_rt[ref_idx * Kc + (Kc - 1), j * Kc + l] = rt_matrix[ref_idx * K + tc, j * K + l]
    for j in range(M):
        new_rt[ref_idx * Kc + (Kc - 1), j * Kc + (Kc - 1)] = 0

    sched = [_sched_of(sn, i) for i in range(M)]
    schedparam = getattr(sn, 'schedparam', None)
    if schedparam is None:
        schedparam = np.ones((M, K))
    schedparam = np.asarray(schedparam, dtype=float)
    if schedparam.shape != (M, K):
        schedparam = np.ones((M, K))
    schedparam_aug = np.hstack([schedparam, schedparam[:, tc:tc + 1]])

    ode_h, q_indices = _solver_fluid_odes_default(new_mu, new_pi, new_proc, new_rt, S, sched, schedparam_aug)

    aug_phases = np.zeros((M, Kc), dtype=int)
    for i in range(M):
        for c in range(Kc):
            if new_mu[i][c] is not None:
                aug_phases[i, c] = int(np.size(new_mu[i][c]))

    LIKE = np.nan
    if y0_levels is not None and r_sampled is not None:
        new_fluid = 1.0

        total_p = int(np.sum(aug_phases))
        y0 = np.zeros(total_p)

        for i in range(M):
            for k in range(K):
                y0[q_indices[i, k]] = y0_levels[i, k]

        y0[q_indices[ref_idx, tc]] -= new_fluid
        y0[q_indices[ref_idx, Kc - 1]] = new_fluid

        ref_tag_idx = q_indices[ref_idx, Kc - 1]

        def event_fn(t, y):
            return y[ref_tag_idx]
        event_fn.terminal = True
        event_fn.direction = 0

        # ode15s with 'NonNegative': the integrator keeps every state at or
        # above zero; the right-hand side is evaluated on the projected state.
        def ode_nn(t, y):
            return ode_h(t, np.maximum(y, 0.0))

        sol = solve_ivp(ode_nn, [0, r_sampled], y0, method='BDF',
                        events=event_fn, rtol=1e-5, atol=1e-8)

        if r_sampled <= sol.t[-1]:
            last_state = np.maximum(sol.y[:, -1], 0.0)
            last_rates = ode_h(sol.t[-1], last_state)
            LIKE = -last_rates[ref_tag_idx] / new_fluid
        else:
            LIKE = 0.0

    return ode_h, q_indices, aug_phases, LIKE

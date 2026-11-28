"""Fixed-increment (time-stepped) approximate simulation: SolverSSA method 'tstep'.

Port of matlab/src/solvers/SSA/solver_ssa_analyzer_tstep.m,
ssa_tstep_feature_set.m and ssa_tstep_refusal.m.

Reference: T. Wang, Y. Song and L. J. Hong, "Fast approximation to
discrete-event simulation of Markovian queueing networks", Proc. 2023 Winter
Simulation Conference, pp. 3613-3624 (WanSH23), Algorithm 1.

The horizon is cut into steps of length h and the per-(station, class) job
counts are advanced once per step from the events of that step, ignoring
their order. Arrivals (external and routed) are pushed to the END of the step:

  - Delay (INF): d ~ Bin(n, 1-exp(-mu*h)).
  - single-class FCFS/SIRO/PS station with c servers: b = min(n,c),
    m1 ~ Bin(b, p1), m2 ~ Bin(min(m1, n-b), p2), d = m1 + m2, with
    p1 = 1-exp(-x), p2 = (1-exp(-x)(1+x))/(1-exp(-x)), x = mu*h.
  - multiclass PS station (extension): d_r ~ Bin(n_r, 1-exp(-mu_r*min(n,c)/n*h)).
  - Source: a_r ~ Poisson(lambda_r*h).

Departures are routed by a multinomial per (station, class) row of the station
routing matrix (sn_rt_stations), drawn as conditional binomials; mass routed to
the Source station leaves the network. QN averages the counts at step starts
after the warmup, TN counts departures per unit time, UN = QN at Delays and
TN/(mu*c) elsewhere, RN = QN/TN, XN = TN at the reference station, CN = N/XN.

The method is an APPROXIMATION: its bias is O(h) and vanishes as h -> 0.
Random draws use the global numpy stream seeded from options.seed, as the NRM
and serial engines do.
"""

import numpy as np

from ...sn import NodeType
from ...sn.transforms import sn_rt_stations, sn_get_state_aggr
from ....lang.base import SchedStrategy
from line_solver.api.io.errors import LineInputError, LineUnsupportedError
from .handler import SolverSSAOptions, SolverSSAReturn

# Model envelope (twin of ssa_tstep_feature_set.m). The structural rules the
# feature set cannot state are checked by ssa_tstep_refusal.
ALLOWED = set((
    'Source Sink JobSink Queue Delay DelayStation Exp Disabled '
    'ClassSwitch StatelessClassSwitcher Router InfiniteServer SharedServer '
    'Server Buffer Dispatcher RandomSource ServiceTunnel '
    'SchedStrategy_EXT SchedStrategy_INF SchedStrategy_PS '
    'SchedStrategy_FCFS SchedStrategy_SIRO '
    'RoutingStrategy_PROB RoutingStrategy_RAND '
    'OpenClass ClosedClass SelfLoopingClass MultiServer').split())


def ssa_tstep_feature_set():
    """Feature names the 'tstep' method accepts (MATLAB ssa_tstep_feature_set)."""
    return set(ALLOWED)


def _sched(sn, ist):
    return sn.sched.get(ist) if isinstance(sn.sched, dict) else sn.sched[ist]


def _station_info(sn):
    M = int(sn.nstations)
    nodetype = np.asarray(sn.nodetype).ravel()
    st2node = np.asarray(sn.stationToNode, dtype=int).ravel()
    is_src = np.array([nodetype[st2node[i]] == NodeType.SOURCE for i in range(M)], dtype=bool)
    return st2node, is_src


def ssa_tstep_refusal(sn):
    """(ok, reason): structural rules of 'tstep' the feature set cannot express.

    - every non-Source station is INF, PS, FCFS or SIRO (the engine knows no
      other discipline, so a direct call that skipped the featset gate is
      refused here too);
    - an FCFS or SIRO station must serve at most one class (the counts carry no
      queue order);
    - every visited (station, class) pair has exponential (one-phase) service
      and a finite positive rate;
    - FCFS, SIRO and PS stations need a finite server count.
    """
    M = int(sn.nstations)
    rates = np.asarray(sn.rates, dtype=float)
    nservers = np.asarray(sn.nservers, dtype=float).ravel()
    phases = getattr(sn, 'phases', None)
    phases = None if phases is None or np.size(phases) == 0 else np.atleast_2d(np.asarray(phases))
    _, Vst = sn_rt_stations(sn)
    st2node, is_src = _station_info(sn)
    for ist in range(M):
        if is_src[ist]:
            continue
        ind = st2node[ist]
        name = sn.nodenames[ind]
        active = np.flatnonzero(Vst[ist, :] > 0)
        sched = _sched(sn, ist)
        if sched not in (SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.FCFS, SchedStrategy.SIRO):
            return False, ("The 'tstep' method supports INF, PS, FCFS and SIRO stations only; "
                           "station %s uses %s." % (name, getattr(sched, 'name', str(sched))))
        for r in active:
            if phases is not None and phases[ist, r] > 1:
                return False, ("The 'tstep' method needs exponential service; station %s, "
                               "class %s has a %d-phase distribution."
                               % (name, sn.classnames[r], int(phases[ist, r])))
            rate = rates[ist, r]
            if not (np.isfinite(rate) and rate > 0):
                return False, ("The 'tstep' method needs a finite positive exponential rate "
                               "for every visited station and class; station %s, class %s has %g."
                               % (name, sn.classnames[r], rate))
        if sched in (SchedStrategy.FCFS, SchedStrategy.SIRO):
            if active.size > 1:
                return False, ("The 'tstep' method keeps per-class job counts only, so a %s "
                               "station must serve a single class; station %s serves %d classes. "
                               "Use PS or another SSA method."
                               % (getattr(sched, 'name', str(sched)), name, active.size))
            if not np.isfinite(nservers[ist]):
                return False, "The 'tstep' method needs a finite server count at station %s." % name
        elif sched == SchedStrategy.PS:
            if not np.isfinite(nservers[ist]):
                return False, "The 'tstep' method needs a finite server count at station %s." % name
    return True, ''


def _global_generator():
    """A Generator over the global numpy bit generator that np.random.seed seeds.

    The NRM and serial engines draw from the global stream after
    np.random.seed(options.seed); this keeps that stream (and its seeding) and
    only uses the Generator API, whose vector draws are cheaper per call.
    """
    try:
        bg = np.random.get_bit_generator()
    except AttributeError:  # numpy < 1.25
        bg = np.random.mtrand._rand._bit_generator
    return np.random.Generator(bg)


def ssa_tstep_default_step(mu, active, c, is_inf):
    """Default step min(0.1, 1/sqrt(cmax*log(cmax))) / mumax (0.1/mumax if cmax <= 1)."""
    rates = mu[active]
    if rates.size == 0:
        return 0.1
    mumax = float(np.max(rates))
    cq = c[(~is_inf) & np.isfinite(c)]
    cmax = float(max(np.max(cq), 1.0)) if cq.size else 1.0
    scale = min(0.1, 1.0 / np.sqrt(cmax * np.log(cmax))) if cmax > 1 else 0.1
    return scale / mumax


def solver_ssa_tstep(sn, options=None):
    """Run the 'tstep' engine; returns a SolverSSAReturn (method 'tstep')."""
    if options is None:
        options = SolverSSAOptions()
    ok, reason = ssa_tstep_refusal(sn)
    if not ok:
        raise LineUnsupportedError(reason, error_id='LINE:unsupported:Structure')
    seed = getattr(options, 'seed', 0)
    if seed and seed > 0:
        np.random.seed(int(seed))

    M = int(sn.nstations)
    K = int(sn.nclasses)
    MK = M * K
    NK = np.asarray(sn.njobs, dtype=float).ravel()
    c = np.asarray(sn.nservers, dtype=float).ravel().copy()
    rates_raw = np.asarray(sn.rates, dtype=float)
    mu = rates_raw.copy()
    mu[~np.isfinite(mu)] = 0.0
    P, Vst = sn_rt_stations(sn)
    P = np.asarray(P, dtype=float)
    st2node, is_src = _station_info(sn)

    active = Vst > 0
    active[is_src, :] = False
    src_mat = np.repeat(is_src[:, None], K, axis=1)
    mu[(~active) & (~src_mat)] = 0.0

    # ---- station kinds -------------------------------------------------------
    kind_inf = np.zeros(M, dtype=bool)
    kind_alg1 = np.zeros(M, dtype=bool)
    kind_ps = np.zeros(M, dtype=bool)
    for ist in range(M):
        if is_src[ist]:
            continue
        if _sched(sn, ist) == SchedStrategy.INF:
            kind_inf[ist] = True
        elif np.sum(active[ist, :]) <= 1:
            kind_alg1[ist] = True   # FCFS, SIRO or PS serving one class
        else:
            kind_ps[ist] = True     # PS serving several classes

    # ---- time step -------------------------------------------------------------
    h = getattr(options, 'timestep', None)
    if h is not None:
        if not (np.isscalar(h) and np.isfinite(h) and h > 0):
            raise LineInputError("options.timestep must be a finite positive scalar for the 'tstep' method.",
                                 error_id='LINE:input:InvalidOption')
        h = float(h)
    else:
        ns = ~is_src
        h = ssa_tstep_default_step(mu[ns, :], active[ns, :], c[ns], kind_inf[ns])
    nsteps = max(1, int(round(options.samples)))
    wf = getattr(options, 'warmupfrac', None)
    wf = 0.0 if wf is None else min(max(float(wf), 0.0), 0.99)
    nwarm = int(np.floor(wf * nsteps))

    # ---- routing rows (index ist*K + r, as in sn_rt_stations) ------------------
    exit_idx = MK
    is_src_col = np.repeat(is_src, K)
    src_rows = src_mat & np.isfinite(rates_raw) & (rates_raw > 0)
    rows_all = np.flatnonzero((active | src_rows).reshape(-1))
    nr = rows_all.size
    dests, probs = [], []
    for q in range(nr):
        row = P[rows_all[q], :]
        js = np.flatnonzero(row > 0)
        pj = row[js]
        ex = is_src_col[js]
        if np.any(ex):
            dj = np.concatenate([js[~ex], [exit_idx]])
            pj = np.concatenate([pj[~ex], [np.sum(pj[ex])]])
        else:
            dj = js
        if dj.size == 0:   # a row with no routing: everything exits
            dj = np.array([exit_idx])
            pj = np.array([1.0])
        pj = pj / np.sum(pj)
        dests.append(dj)
        probs.append(pj)
    deg = np.array([d.size for d in dests], dtype=int)
    maxdeg = int(max(deg.max() if nr else 1, 1))
    D = np.full((nr, maxdeg), exit_idx, dtype=int)
    Qc = np.zeros((nr, maxdeg))
    for q in range(nr):
        rem = 1.0
        for t in range(deg[q]):
            D[q, t] = dests[q][t]
            Qc[q, t] = 1.0 if t == deg[q] - 1 else min(1.0, max(0.0, probs[q][t] / rem))
            rem -= probs[q][t]
    # rows that still need a draw at column t (deg > t+1); the last column takes the rest
    col_rows = [np.flatnonzero(deg > t + 1) for t in range(maxdeg)]
    last_col = deg - 1

    # ---- per-row service parameters ----------------------------------------------
    row_st = rows_all // K
    row_cl = rows_all % K
    row_mu = mu[row_st, row_cl]
    row_src = is_src[row_st]
    row_inf = kind_inf[row_st]
    row_alg1 = kind_alg1[row_st]
    row_ps = kind_ps[row_st]
    row_c = c[row_st]
    x = row_mu * h
    p1 = -np.expm1(-x)
    p2 = np.zeros(nr)
    pos = x > 0
    p2[pos] = (-np.expm1(-x[pos]) - x[pos] * np.exp(-x[pos])) / p1[pos]
    lamh = row_mu * h

    i_src = np.flatnonzero(row_src)
    i_alg1 = np.flatnonzero(row_alg1)
    i_ps = np.flatnonzero(row_ps)
    ns_rows = np.flatnonzero(~row_src)
    out_idx = rows_all[ns_rows]
    lam_src = lamh[i_src]
    p2_a = p2[i_alg1]
    c_a = np.where(np.isfinite(row_c[i_alg1]), row_c[i_alg1], np.iinfo(np.int64).max).astype(np.int64)
    mu_ps = row_mu[i_ps]
    st_ps = row_st[i_ps]
    cps = c.copy()   # PS stations have finite c (ssa_tstep_refusal)

    # ---- initial state --------------------------------------------------------------
    N = np.zeros((M, K))
    aggr = sn_get_state_aggr(sn)
    st2sf = np.asarray(sn.stationToStateful, dtype=int).ravel()
    for ist in range(M):
        if is_src[ist]:
            continue
        a = aggr.get(int(st2sf[ist]))
        if a is not None and np.size(a) > 0:
            N[ist, :] = np.atleast_2d(a)[0, :K]
    Nv = np.rint(N.reshape(-1)).astype(np.int64)

    # ---- main loop ------------------------------------------------------------------
    # One binomial draw per step serves the Delay, Algorithm-1 (m1) and PS rows
    # together (Source rows carry n = 0 there), then one for m2, one Poisson for
    # the Sources and one per extra routing column: on small vectors the cost is
    # the per-call overhead, not the draw.
    g = _global_generator()
    pb = p1.copy()
    D0 = D[:, 0].copy()
    Dflat = D.reshape(-1)
    X = np.zeros((nr, maxdeg), dtype=np.int64)
    rowsel = np.arange(nr)
    has_src, has_alg1, has_ps = i_src.size > 0, i_alg1.size > 0, i_ps.size > 0
    Qacc = np.zeros(MK, dtype=np.int64)
    Tacc = np.zeros(nr, dtype=np.int64)
    for tau in range(nsteps):
        if tau >= nwarm:
            Qacc += Nv
        n = Nv[rows_all]
        if has_alg1:
            na = n[i_alg1]
            b = np.minimum(na, c_a)
            n[i_alg1] = b
        if has_ps:
            ntot = Nv.reshape(M, K).sum(axis=1)
            share = np.minimum(ntot, cps) / np.maximum(ntot, 1)
            pb[i_ps] = -np.expm1(-mu_ps * share[st_ps] * h)
        d = g.binomial(n, pb)
        if has_alg1:
            m1 = d[i_alg1]
            d[i_alg1] = m1 + g.binomial(np.minimum(m1, na - b), p2_a)
        if has_src:
            d[i_src] = g.poisson(lam_src)
        if tau >= nwarm:
            Tacc += d
        # multinomial routing by conditional binomials
        if maxdeg == 1:
            inflow = np.bincount(D0, weights=d, minlength=exit_idx + 1)
        else:
            rem = d.copy()
            for t in range(maxdeg - 1):
                idx = col_rows[t]
                if idx.size == 0:
                    break
                xt = g.binomial(rem[idx], Qc[idx, t])
                X[idx, t] = xt
                rem[idx] -= xt
            X[rowsel, last_col] = rem
            inflow = np.bincount(Dflat, weights=X.reshape(-1), minlength=exit_idx + 1)
            X.fill(0)
        Nv[out_idx] -= d[ns_rows]
        Nv += inflow[:MK].astype(np.int64)

    # ---- estimators -------------------------------------------------------------------
    nobs = nsteps - nwarm
    Ttot = nobs * h
    QN = (Qacc / nobs).reshape(M, K)
    TN = np.zeros((M, K))
    TN[row_st, row_cl] = Tacc / Ttot
    QN[is_src, :] = 0.0
    UN = np.zeros((M, K))
    RN = np.zeros((M, K))
    for ist in range(M):
        if is_src[ist]:
            continue
        for k in range(K):
            if kind_inf[ist]:
                UN[ist, k] = QN[ist, k]
            elif mu[ist, k] > 0:
                UN[ist, k] = TN[ist, k] / mu[ist, k] / c[ist]
            if TN[ist, k] > 0:
                RN[ist, k] = QN[ist, k] / TN[ist, k]
    refstat = np.asarray(sn.refstat, dtype=int).ravel()
    XN = np.zeros(K)
    CN = np.zeros(K)
    for k in range(K):
        XN[k] = TN[refstat[k], k]
        if XN[k] > 0:
            CN[k] = NK[k] / XN[k]
    for A in (QN, UN, RN, TN, XN, CN):
        A[np.isnan(A)] = 0.0

    ret = SolverSSAReturn()
    ret.Q, ret.U, ret.R, ret.T = QN, UN, RN, TN
    ret.C = CN.reshape(1, K)
    ret.X = XN.reshape(1, K)
    ret.total_time = Ttot
    ret.samples = nsteps
    ret.method = 'tstep'
    return ret


__all__ = ['solver_ssa_tstep', 'ssa_tstep_refusal', 'ssa_tstep_feature_set',
           'ssa_tstep_default_step', 'ALLOWED']

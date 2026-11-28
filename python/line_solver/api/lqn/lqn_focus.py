"""Focused layered performance model by aggregation (FSPT).

Port of MATLAB ``matlab/src/api/lqn/lqn_focus.m``. Reduces a LayeredNetwork
to a focused model (FM) that keeps a set of preserved tasks and hosts
unchanged and replaces every other task by one aggregate task per dependency
group, following Islam, Petriu and Woodside, "Focused Layered Performance
Modelling by Aggregation", ACM TOMPECS 7(2-4), 2022.

The original model (OM) is solved once with SolverLN to obtain the
saturations S = U/m of every task and host. The preserved set is chosen by
the ``sat`` (SATr: reference tasks plus every resource with S > Smax/r),
``acc`` (ACCx: reference tasks plus the i most saturated resources, i grown
until the user throughput error is below x) or ``manual`` (reference tasks,
the most saturated resource and ``preserve``) strategy. A preserved task
preserves its host and a preserved host all of its tasks. Tasks using
features FSPT does not aggregate (priorities, AND forks/joins, second
phases, asynchronous calls, forwarding, open arrivals, replication, fan-in
or fan-out, setup/delay-off and activity think times) are always preserved.

Non-preserved tasks with the same set Pi(T) of preserved tasks depending on
them form a group, replaced by one aggregate task with one entry and one
activity (eqs. 7-11 of the paper). The invocation rate of an aggregate is the
rate of calls entering its group, so its demand per user response equals the
one of the group. A host shared by several groups is split into shadow hosts
of speed s_H (1 - saturation by the other groups) (eq. 15), or preserved when
that capacity is not positive. Aggregate processors have unit speed, the
aggregate speed of eq. 9 being folded into the aggregate demand.
"""

import numpy as np

from ...constants import SchedStrategy, GlobalConstants
from ...distributions import Exp, Immediate
from ...layered import (LayeredNetwork, Processor, Task, Entry, Activity, CacheTask,
                        ItemEntry, ActivityPrecedence, PrecedenceType, _get_dist_mean)
from ...constants import CallType

__all__ = ['lqn_focus']


def _sched_name(s):
    return str(getattr(s, 'name', s)).lower()


def _is_prio(s):
    n = _sched_name(s)
    return 'prio' in n or n == 'hol'


def _is_ref(s):
    return _sched_name(s) == 'ref'


def _dist_mean(d):
    if d is None or isinstance(d, Immediate):
        return 0.0
    return float(_get_dist_mean(d))


def _has_time(d):
    return d is not None and not isinstance(d, Immediate) and _dist_mean(d) > GlobalConstants.FineTol


def _default_solver(m):
    from ...solvers.solver_ln import SolverLN
    return SolverLN(m, verbose=False)


def _inventory(model):
    H, T, E, A = model.processors, model.tasks, model.entries, model.activities
    inv = {'nH': len(H), 'nT': len(T), 'nE': len(E), 'nA': len(A)}
    inv['hName'] = [h.name for h in H]
    inv['tName'] = [t.name for t in T]
    inv['eName'] = [e.name for e in E]
    inv['aName'] = [a.name for a in A]
    for el in list(H) + list(T):
        if (el.lincon_a is not None or len(el.lincon_rows) > 0 or el.lld_scaling is not None
                or el.lcd_scaling is not None or el.ljd_scaling is not None or el.hasServerPools()):
            raise ValueError('Element "%s" uses admission constraints, load-dependent scaling or '
                             'server pools, which lqn_focus does not support.' % el.name)
    nH, nT, nE, nA = inv['nH'], inv['nT'], inv['nE'], inv['nA']
    hpos = {id(h): i for i, h in enumerate(H)}
    tpos = {id(t): i for i, t in enumerate(T)}
    epos = {id(e): i for i, e in enumerate(E)}
    ename = {n: i for i, n in enumerate(inv['eName'])}
    inv['hMult'] = np.array([float(h.multiplicity) for h in H])
    inv['hSpeed'] = np.array([float(h.getSpeedFactor()) for h in H])
    inv['tMult'] = np.array([float(t.multiplicity) for t in T])
    inv['tHost'] = np.zeros(nT, dtype=int)
    inv['tIsRef'] = np.zeros(nT, dtype=bool)
    forcedT = np.zeros(nT, dtype=bool)
    forcedH = np.zeros(nH, dtype=bool)
    for h, ho in enumerate(H):
        if ho.getReplication() > 1 or _is_prio(ho.sched_strategy):
            forcedH[h] = True
    for t, tk in enumerate(T):
        if isinstance(tk, CacheTask):
            raise ValueError('Task "%s" is a cache task, which lqn_focus does not support.' % tk.name)
        if tk.processor is None:
            raise ValueError('Task "%s" has no host.' % tk.name)
        inv['tHost'][t] = hpos[id(tk.processor)]
        inv['tIsRef'][t] = _is_ref(tk.sched_strategy)
        if (inv['tIsRef'][t] or tk.getReplication() > 1 or tk.priority != 0
                or _is_prio(tk.sched_strategy) or _has_time(tk.setup_time)
                or _has_time(tk.delay_off_time) or tk._fan_in or tk._fan_out):
            forcedT[t] = True
        for pr in tk.precedences:
            if pr.prec_type == PrecedenceType.PARALLEL:
                forcedT[t] = True
    inv['eTask'] = np.zeros(nE, dtype=int)
    for e, en in enumerate(E):
        if isinstance(en, ItemEntry):
            raise ValueError('Entry "%s" is not a plain entry, which lqn_focus does not support.' % en.name)
        inv['eTask'][e] = tpos[id(en.task)]
    inv['aTask'] = np.zeros(nA, dtype=int)
    for t, tk in enumerate(T):
        for ac in tk.activities:
            inv['aTask'][inv['aName'].index(ac.name)] = t
    inv['aDem'] = np.array([_dist_mean(a.host_demand) if not isinstance(a.host_demand, (int, float))
                            else float(a.host_demand) for a in A])
    sync, asyn, fwd = [], [], []
    for a, ac in enumerate(A):
        t = inv['aTask'][a]
        if ac.call_groups:
            raise ValueError('Activity "%s" uses call groups, which lqn_focus does not support.' % ac.name)
        if ac.phase > 1 or _has_time(ac.think_time) if not isinstance(ac.think_time, (int, float)) \
                else (ac.phase > 1 or ac.think_time > GlobalConstants.FineTol):
            forcedT[t] = True
        for (dest, mean, ctype) in ac.calls:
            e2 = epos.get(id(dest), ename.get(getattr(dest, 'name', dest)))
            if e2 is None:
                raise ValueError('Call destination "%s" is not an entry of the model.' % getattr(dest, 'name', dest))
            if ctype == CallType.ASYNC:
                asyn.append((a, e2, float(mean)))
                forcedT[t] = True
                forcedT[inv['eTask'][e2]] = True
            else:
                sync.append((a, e2, float(mean)))
    for e, en in enumerate(E):
        if en.getArrival() is not None:
            forcedT[inv['eTask'][e]] = True
        for dn, pb in zip(en.getForwardingDests(), en.getForwardingProbs()):
            e2 = ename.get(getattr(dn, 'name', dn))
            if e2 is None:
                raise ValueError('Forwarding destination "%s" is not an entry of the model.' % dn)
            fwd.append((e, e2, float(pb)))
            forcedT[inv['eTask'][e]] = True
            forcedT[inv['eTask'][e2]] = True
    inv['sync'], inv['async'], inv['fwd'] = sync, asyn, fwd
    inv['forcedT'], inv['forcedH'] = forcedT, forcedH
    C = np.zeros((nT, nT), dtype=bool)
    for (a, e2, _) in sync + asyn:
        C[inv['aTask'][a], inv['eTask'][e2]] = True
    for (e, e2, _) in fwd:
        C[inv['eTask'][e], inv['eTask'][e2]] = True
    R = C.copy()
    for k in range(nT):
        R = R | np.outer(R[:, k], R[k, :])
    if np.any(np.diag(R)):
        raise ValueError('The task call graph has a cycle, which FSPT does not support.')
    inv['reach'] = R
    return inv


def _vec(x):
    v = np.asarray(x, dtype=float).ravel().copy()
    return v


def _solve(model, solver_factory, inv):
    s = solver_factory(model)
    QN, UN, RN, TN = [_vec(x) for x in s.get_avg()[:4]]
    lsn = model.get_struct()
    nH, nT, nE, nA = inv['nH'], inv['nT'], inv['nE'], inv['nA']
    ti = lsn.tshift + np.arange(nT)
    ei = lsn.eshift + np.arange(nE)
    ai = lsn.ashift + np.arange(nA)
    z = lambda v: np.nan_to_num(v, nan=0.0)
    return {'hQ': QN[:nH], 'hU': z(UN[:nH]), 'tQ': z(QN[ti]), 'tU': UN[ti], 'tX': z(TN[ti]),
            'eQ': QN[ei], 'eU': UN[ei], 'eR': RN[ei], 'eX': z(TN[ei]), 'aX': z(TN[ai])}


def _saturation(inv, om):
    SHT = np.zeros((inv['nH'], inv['nT']))
    for a in range(inv['nA']):
        t = inv['aTask'][a]
        h = inv['tHost'][t]
        if np.isfinite(inv['hMult'][h]):
            SHT[h, t] += om['aX'][a] * inv['aDem'][a] / inv['hSpeed'][h] / inv['hMult'][h]
    ST = np.zeros(inv['nT'])
    fin = np.isfinite(inv['tMult']) & ~inv['tIsRef']
    ST[fin] = om['tQ'][fin] / inv['tMult'][fin]
    return {'SHT': SHT, 'SH': SHT.sum(axis=1), 'ST': ST}


def _closure(inv, PT, PH):
    PH = PH.copy()
    PH[inv['tHost'][PT]] = True
    PT = PT | PH[inv['tHost']]
    return PT, PH


def _unique_name(all_names, base):
    nm = base
    while nm in all_names:
        nm = nm + '_'
    all_names.add(nm)
    return nm


def _mapname(g, name, grp, field):
    if g == 0:
        return name
    if g > 0:
        return grp[g - 1][field]
    return ''


def _build(model, inv, om, sat, PT, PH, opt, validate):
    tol = GlobalConstants.CoarseTol
    nH, nT, nE, nA = inv['nH'], inv['nT'], inv['nE'], inv['nA']
    while True:
        PT, PH = _closure(inv, PT, PH)
        pidx = np.flatnonzero(PT)
        gid = np.zeros(nT, dtype=int)
        keys = []
        for t in np.flatnonzero(~PT):
            piv = inv['reach'][pidx, t]
            if not np.any(piv):
                gid[t] = -1
                continue
            key = piv.tobytes()
            if key not in keys:
                keys.append(key)
            gid[t] = keys.index(key) + 1
        ng = len(keys)
        shadow = np.ones((ng + 1, nH))
        changed = False
        for h in np.flatnonzero(~PH):
            th = np.flatnonzero((inv['tHost'] == h) & (gid > 0))
            gs = np.unique(gid[th])
            if len(gs) < 2:
                continue
            for g in gs:
                frac = 1.0 - sat['SHT'][h, th[gid[th] != g]].sum()
                if frac <= tol:
                    PH[h] = True
                    changed = True
                    break
                shadow[g, h] = frac
        if not changed:
            break

    H, T, E, A = model.processors, model.tasks, model.entries, model.activities
    all_names = set(inv['hName'] + inv['tName'] + inv['eName'] + inv['aName'])
    grp = []
    for g in range(1, ng + 1):
        G = np.flatnonzero(gid == g)
        hg = np.unique(inv['tHost'][G])
        d = {'tasks': [inv['tName'][t] for t in G],
             'pi': [inv['tName'][p] for p in pidx[inv['reach'][pidx, G[0]]]],
             'aggTask': _unique_name(all_names, 'AggT%d' % g),
             'aggEntry': _unique_name(all_names, 'AggE%d' % g),
             'aggActivity': _unique_name(all_names, 'AggA%d' % g),
             'aggHost': _unique_name(all_names, 'AggP%d' % g),
             'mult': float(inv['tMult'][G].sum()),
             'hostMult': float(inv['hMult'][hg].sum()),
             'hostSpeed': 1.0, 'demand': 0.0, 'rate': 0.0, 'callDests': [], 'callMeans': []}
        if np.isfinite(d['hostMult']):
            d['hostSpeed'] = float((inv['hSpeed'][hg] * shadow[g, hg] * inv['hMult'][hg]).sum() / d['hostMult'])
        grp.append(d)
    fmEntry = []
    for e in range(nE):
        g = gid[inv['eTask'][e]]
        fmEntry.append(inv['eName'][e] if g == 0 else (grp[g - 1]['aggEntry'] if g > 0 else ''))
    for (a, e, mean) in inv['sync']:
        gs, gd = gid[inv['aTask'][a]], gid[inv['eTask'][e]]
        if gd > 0 and gs != gd and gs >= 0:
            grp[gd - 1]['rate'] += om['aX'][a] * mean
    for g in range(1, ng + 1):
        d = grp[g - 1]
        G = set(np.flatnonzero(gid == g).tolist())
        rateA = max(d['rate'], GlobalConstants.Zero)
        work = 0.0
        time = 0.0
        for a in range(nA):
            if inv['aTask'][a] in G:
                h = inv['tHost'][inv['aTask'][a]]
                w = om['aX'][a] * inv['aDem'][a]
                work += w
                time += w / (inv['hSpeed'][h] * shadow[g, h])
        if np.isfinite(d['hostMult']):
            d['demand'] = work / rateA / d['hostSpeed']
        else:
            d['demand'] = time / rateA
        for (a, e, mean) in inv['sync']:
            if gid[inv['aTask'][a]] == g and gid[inv['eTask'][e]] != g:
                dn = fmEntry[e]
                if dn not in d['callDests']:
                    d['callDests'].append(dn)
                    d['callMeans'].append(0.0)
                d['callMeans'][d['callDests'].index(dn)] += om['aX'][a] * mean / rateA

    fm = LayeredNetwork(model.name + '_focus')
    newH = {}
    for h in np.flatnonzero(PH):
        ho = H[h]
        newH[h] = Processor(fm, ho.name, ho.multiplicity, ho.sched_strategy,
                            ho.getQuantum(), ho.getSpeedFactor())
        if ho.getReplication() > 1:
            newH[h].setReplication(ho.getReplication())
    newE = {}
    newA = {}
    copies = []
    for t in np.flatnonzero(PT):
        to = T[t]
        nt = Task(fm, to.name, to.multiplicity, to.sched_strategy)
        nt.on(newH[inv['tHost'][t]])
        if to.think_time is not None:
            nt.set_think_time(to.think_time)
        if to.getReplication() > 1:
            nt.setReplication(to.getReplication())
        if to.priority != 0:
            nt.set_priority(to.priority)
        if to.setup_time is not None:
            nt.setSetupTime(to.setup_time)
        if to.delay_off_time is not None:
            nt.setDelayOffTime(to.delay_off_time)
        for src, v in to._fan_in.items():
            nt.set_fan_in(src, v)
        for dst, v in to._fan_out.items():
            nt.set_fan_out(dst, v)
        for e in np.flatnonzero(inv['eTask'] == t):
            eo = E[e]
            ne = Entry(fm, eo.name).on(nt)
            if eo.getArrival() is not None:
                ne.set_arrival(eo.getArrival())
            newE[eo.name] = ne
        copies.append((t, nt))
    for g in range(1, ng + 1):
        d = grp[g - 1]
        if np.isfinite(d['hostMult']):
            npr = Processor(fm, d['aggHost'], d['hostMult'], SchedStrategy.PS)
        else:
            npr = Processor(fm, d['aggHost'], np.inf, SchedStrategy.INF)
        if np.isfinite(d['mult']):
            nt = Task(fm, d['aggTask'], d['mult'], SchedStrategy.FCFS).on(npr)
        else:
            nt = Task(fm, d['aggTask'], np.inf, SchedStrategy.INF).on(npr)
        newE[d['aggEntry']] = Entry(fm, d['aggEntry']).on(nt)
        d['_task'] = nt
    for (t, nt) in copies:
        to = T[t]
        for e in np.flatnonzero(inv['eTask'] == t):
            for dn, pb in zip(E[e].getForwardingDests(), E[e].getForwardingProbs()):
                newE[E[e].name].forward(newE[getattr(dn, 'name', dn)], pb)
        for ao in to.activities:
            na = Activity(fm, ao.name, ao.host_demand).on(nt)
            newA[id(ao)] = na
            if ao.bound_entry is not None:
                na.bound_to(newE[ao.bound_entry.name])
            if ao.reply_entry is not None:
                na.replies_to(newE[ao.reply_entry.name])
            if ao.phase > 1:
                na.set_phase(ao.phase)
            if ao.think_time is not None and not (isinstance(ao.think_time, (int, float)) and ao.think_time == 0):
                na.think_time = ao.think_time
            dests, means = [], []
            for (dest, mean, ctype) in ao.calls:
                if ctype == CallType.ASYNC:
                    continue
                dn = fmEntry[inv['eName'].index(dest.name)]
                if dn not in dests:
                    dests.append(dn)
                    means.append(0.0)
                means[dests.index(dn)] += float(mean)
            for dn, mn in zip(dests, means):
                na.synch_call(newE[dn], mn)
            for (dest, mean, ctype) in ao.calls:
                if ctype == CallType.ASYNC:
                    na.asynch_call(newE[dest.name], float(mean))
        mp = lambda lst: [newA[id(x)] if id(x) in newA else x for x in lst]
        for pr in to.precedences:
            nt.add_precedence(ActivityPrecedence(prec_type=pr.prec_type, activities=mp(pr.activities),
                                                 pre_activities=mp(pr.pre_activities),
                                                 post_activities=mp(pr.post_activities),
                                                 probabilities=list(pr.probabilities), count=pr.count,
                                                 pre_params=pr.pre_params))
    for d in grp:
        nt = d.pop('_task')
        dem = Exp.fit_mean(d['demand']) if d['demand'] > GlobalConstants.FineTol else Immediate()
        ne = newE[d['aggEntry']]
        na = Activity(fm, d['aggActivity'], dem).on(nt).bound_to(ne).replies_to(ne)
        for dn, mn in zip(d['callDests'], d['callMeans']):
            na.synch_call(newE[dn], mn)

    info = {}
    info['preservedTasks'] = [inv['tName'][t] for t in np.flatnonzero(PT)]
    info['preservedHosts'] = [inv['hName'][h] for h in np.flatnonzero(PH)]
    info['forcedTasks'] = [inv['tName'][t] for t in np.flatnonzero(inv['forcedT'])]
    info['droppedTasks'] = [inv['tName'][t] for t in np.flatnonzero(gid == -1)]
    info['preservedMask'] = np.concatenate([PT, PH])
    info['taskNames'], info['taskSat'] = list(inv['tName']), sat['ST']
    info['hostNames'], info['hostSat'] = list(inv['hName']), sat['SH']
    info['groups'] = grp
    info['taskMap'] = [(inv['tName'][t], _mapname(gid[t], inv['tName'][t], grp, 'aggTask')) for t in range(nT)]
    info['entryMap'] = [(inv['eName'][e], fmEntry[e]) for e in range(nE)]
    info['activityMap'] = [(inv['aName'][a], _mapname(gid[inv['aTask'][a]], inv['aName'][a], grp, 'aggActivity'))
                           for a in range(nA)]
    hm = []
    for h in range(nH):
        if PH[h]:
            hm.append((inv['hName'][h], inv['hName'][h]))
        else:
            gs = np.unique(gid[(inv['tHost'] == h) & (gid > 0)])
            if len(gs) == 0:
                hm.append((inv['hName'][h], ''))
            for g in gs:
                hm.append((inv['hName'][h], grp[g - 1]['aggHost']))
    info['hostMap'] = hm
    Sout = np.concatenate([sat['ST'][~PT], sat['SH'][~PH]])
    Sall = np.concatenate([sat['ST'], sat['SH']])
    if Sout.size == 0 or Sout.max() <= 0:
        info['SR'] = np.inf
    else:
        info['SR'] = float(Sall.max() / Sout.max())
    info['trustedRange'] = (1.0 / (info['SR'] - 2), info['SR'] - 2) if info['SR'] > 2 else (np.nan, np.nan)
    info['FT'] = PT.sum() / nT
    info['F'] = (PT.sum() + PH.sum() + 2 * ng) / (nT + nH)
    info['err'] = np.nan
    info['errResp'] = np.nan
    refs = np.flatnonzero(inv['tIsRef'])
    info['refTasks'] = [inv['tName'][t] for t in refs]
    info['errRef'] = np.full(len(refs), np.nan)
    info['errRespRef'] = np.full(len(refs), np.nan)
    ret = {k: [] for k in ('names', 'types', 'X_om', 'X_fm', 'R_om', 'R_fm', 'Q_om', 'Q_fm', 'U_om', 'U_fm')}
    if validate:
        s = opt['solver'](fm)
        QN, UN, RN, TN = [_vec(x) for x in s.get_avg()[:4]]
        lfm = fm.get_struct()
        nm = list(lfm.names)

        def find(name, lo, hi):
            for i in range(lo, hi):
                if nm[i] == name:
                    return i
            raise KeyError(name)

        def add(name, typ, xo, xf, ro, rf, qo, qf, uo, uf):
            for k, v in zip(('names', 'types', 'X_om', 'X_fm', 'R_om', 'R_fm', 'Q_om', 'Q_fm', 'U_om', 'U_fm'),
                            (name, typ, xo, xf, ro, rf, qo, qf, uo, uf)):
                ret[k].append(v)
        for t in np.flatnonzero(PT):
            i = find(inv['tName'][t], lfm.tshift, lfm.eshift)
            add(inv['tName'][t], 'task', om['tX'][t], TN[i], np.nan, np.nan, om['tQ'][t], QN[i], om['tU'][t], UN[i])
        for e in np.flatnonzero(PT[inv['eTask']]):
            i = find(inv['eName'][e], lfm.eshift, lfm.ashift)
            add(inv['eName'][e], 'entry', om['eX'][e], TN[i], om['eR'][e], RN[i], om['eQ'][e], QN[i],
                om['eU'][e], UN[i])
        for h in np.flatnonzero(PH):
            i = find(inv['hName'][h], 0, lfm.nhosts)
            add(inv['hName'][h], 'host', np.nan, np.nan, np.nan, np.nan, om['hQ'][h], QN[i], om['hU'][h], UN[i])
        for k, t in enumerate(refs):
            i = [j for j in range(len(ret['names'])) if ret['names'][j] == inv['tName'][t] and ret['types'][j] == 'task'][0]
            xo, xf = ret['X_om'][i], ret['X_fm'][i]
            z = _dist_mean(T[t].think_time)
            if z <= GlobalConstants.FineTol:
                z = 0.0
            info['errRef'][k] = (xf - xo) / xo
            ro = inv['tMult'][t] / xo - z
            rf = inv['tMult'][t] / xf - z
            info['errRespRef'][k] = (rf - ro) / ro
        if len(refs) > 0:
            info['err'] = float(info['errRef'][np.argmax(np.abs(info['errRef']))])
            info['errResp'] = float(info['errRespRef'][np.argmax(np.abs(info['errRespRef']))])
    info['retained'] = {k: (np.array(v, dtype=float) if k not in ('names', 'types') else v) for k, v in ret.items()}
    return fm, info


def lqn_focus(model, strategy='sat', r=3.3, x=0.02, preserve=None, solver=None, validate=True):
    """Focused model of a LayeredNetwork by FSPT aggregation.

    Args:
        model: LayeredNetwork original model (OM).
        strategy: ``'sat'`` (default), ``'acc'`` or ``'manual'``.
        r: SAT saturation ratio threshold (default 3.3).
        x: ACC relative throughput error target (default 0.02).
        preserve: task or host names forced into the focus.
        solver: callable returning a solver for a LayeredNetwork, default
            ``SolverLN(m, verbose=False)``.
        validate: solve the FM and report errors (always on for ``'acc'``).

    Returns:
        ``(fm, info)``: the focused LayeredNetwork and a dict with the
        preserved set, saturations, Smax, SR and trusted range, dependency
        groups, name maps from the OM to the FM, size fractions FT and F,
        errors and OM/FM metrics of the retained elements. Keys follow the
        field names of the MATLAB ``info`` struct.
    """
    if not isinstance(model, LayeredNetwork):
        raise TypeError('lqn_focus requires a LayeredNetwork model.')
    strategy = str(strategy).lower()
    if strategy not in ('sat', 'acc', 'manual'):
        raise ValueError('Unknown strategy "%s": use sat, acc or manual.' % strategy)
    if not r > 1:
        raise ValueError('r must be greater than 1.')
    if preserve is None:
        preserve = []
    elif isinstance(preserve, str):
        preserve = [preserve]
    opt = {'solver': solver if solver is not None else _default_solver}
    inv = _inventory(model)
    om = _solve(model, opt['solver'], inv)
    sat = _saturation(inv, om)
    nH, nT = inv['nH'], inv['nT']
    userT = np.zeros(nT, dtype=bool)
    userH = np.zeros(nH, dtype=bool)
    for nm in preserve:
        nm = getattr(nm, 'name', nm)
        if nm not in inv['tName'] and nm not in inv['hName']:
            raise ValueError('Element "%s" in preserve is neither a task nor a host of the model.' % nm)
        if nm in inv['tName']:
            userT[inv['tName'].index(nm)] = True
        if nm in inv['hName']:
            userH[inv['hName'].index(nm)] = True
    cand = [(1, t, sat['ST'][t]) for t in range(nT)] + [(2, h, sat['SH'][h]) for h in range(nH)]
    cand = [c for c in cand if c[2] > 0]
    # stable sort by decreasing saturation, ties in declaration order (tasks before hosts) as MATLAB sort
    cand.sort(key=lambda c: -c[2])
    Smax = cand[0][2] if cand else 0.0
    baseT = inv['forcedT'] | userT
    baseH = inv['forcedH'] | userH
    history = []

    def select(top):
        selT, selH = baseT.copy(), baseH.copy()
        for (k, i, _) in top:
            if k == 1:
                selT[i] = True
            else:
                selH[i] = True
        return selT, selH

    if strategy == 'sat':
        selT, selH = select([c for c in cand if c[2] > Smax / r] if Smax > 0 else [])
        fm, info = _build(model, inv, om, sat, selT, selH, opt, validate)
    elif strategy == 'manual':
        selT, selH = select(cand[:1])
        fm, info = _build(model, inv, om, sat, selT, selH, opt, validate)
    else:
        last = None
        nc = len(cand)
        fm, info = None, None
        for i in range(1, max(1, nc) + 1):
            selT, selH = _closure(inv, *select(cand[:min(i, nc)]))
            key = np.concatenate([selT, selH]).tobytes()
            if key == last and i < nc:
                continue
            last = key
            fm, info = _build(model, inv, om, sat, selT, selH, opt, True)
            history.append([i, int(info['preservedMask'].sum()), info['F'], info['err']])
            if abs(info['err']) < x:
                break
    info['strategy'] = strategy
    info['r'] = r
    info['x'] = x
    info['accHistory'] = np.array(history, dtype=float).reshape(-1, 4)
    info['Smax'] = float(Smax)
    return fm, info

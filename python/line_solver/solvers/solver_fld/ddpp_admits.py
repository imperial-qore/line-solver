"""
The model class of the refined mean-field method ``'ddpp'``, decided statically.

``methods/ddpp.py`` expands the stationary mean of a density-dependent
population process whose size N is the total CLOSED population. What it admits
is what that family is defined for:

* closed classes only (an open class has no population to scale);
* INF, PS and FCFS stations, the rate of coordinate a being
  ``x_a * min(1, c_i / X_i)``; FCFS only with exponential service at one rate
  for every class, where its stationary counts are those of PS (BCMP);
* renewal phase-type service (any phase count, after sn_nonmarkov_toph);
* steady state only, with an autonomous drift and no load dependence;
* at most ``options.config['moment_maxstate']`` coordinates (default 200).

Native-Python twin of MATLAB ``fluid_ddpp_admits.m``; the refusal ids are the
same ``LINE:<category>:<kind>`` strings.
"""

from typing import Tuple

import numpy as np

from line_solver.api.sn import NodeType, SchedStrategy
from line_solver.constants import GlobalConstants, ProcessType


def _sched_of(sn, i):
    sched = sn.sched
    if isinstance(sched, dict):
        return sched.get(i)
    return sched[i]


def _proc_of(sn, i, r):
    proc = getattr(sn, 'proc', None)
    if proc is None:
        return None
    try:
        if isinstance(proc, dict):
            return proc.get(i, {}).get(r)
        return proc[i][r] if proc[i] is not None and r < len(proc[i]) else None
    except (IndexError, KeyError, TypeError):
        return None


def ddpp_pair_active(sn, i, r) -> bool:
    """A (station, class) pair carries coordinates when it has a PH service process."""
    if _sched_of(sn, i) == SchedStrategy.EXT:
        return False
    rates = np.asarray(sn.rates, dtype=float)
    if np.isnan(rates[i, r]):
        return False
    phases = getattr(sn, 'phases', None)
    if phases is not None and np.asarray(phases)[i, r] == 0:
        return False
    proc = _proc_of(sn, i, r)
    if proc is None or len(proc) < 2:
        return False
    D0 = np.asarray(proc[0], dtype=float)
    D1 = np.asarray(proc[1], dtype=float)
    if D0.size == 0 or np.any(np.isnan(D0)) or np.any(np.isnan(D1)):
        return False
    return True


def fluid_ddpp_admits(sn, options) -> Tuple[bool, str, str]:
    """``(ok, reason, error_id)``; reason and error_id are '' when ok."""
    nodetype = [int(t) for t in np.ravel(np.asarray(sn.nodetype, dtype=int))]
    if int(NodeType.TRANSITION) in nodetype or int(NodeType.PLACE) in nodetype:
        return False, ("The 'ddpp' method has no drift for a stochastic Petri net. "
                       "Use options.method='dae'."), 'LINE:unsupported:Transition'
    if int(NodeType.CACHE) in nodetype:
        return False, ("The 'ddpp' method does not support caching stations. "
                       "Use options.method='rmf'."), 'LINE:unsupported:Cache'
    if int(NodeType.FORK) in nodetype or int(NodeType.JOIN) in nodetype:
        return False, "The 'ddpp' method does not support fork-join models.", \
            'LINE:unsupported:Fork'
    njobs = np.ravel(np.asarray(sn.njobs, dtype=float))
    if np.any(np.isinf(njobs)):
        return False, ("The 'ddpp' method supports closed models only: its system size N is "
                       "the total closed population. Use options.method='minnormal' for open "
                       "or mixed models."), 'LINE:unsupported:OpenClass'
    timespan = getattr(options, 'timespan', None)
    if timespan is not None and len(timespan) > 1 and np.isfinite(float(timespan[1])):
        return False, ("The 'ddpp' method corrects the STATIONARY mean only, so it has no "
                       "transient. Leave options.timespan[1] infinite, or use "
                       "options.method='matrix' for a trajectory."), 'LINE:unsupported:Analysis'
    cfg = getattr(options, 'config', None) or {}
    if not isinstance(cfg, dict):
        cfg = dict(vars(cfg)) if hasattr(cfg, '__dict__') else {}
    for key in ('rate_traj', 'nhpp_sched'):
        val = cfg.get(key)
        if val is not None and not (hasattr(val, '__len__') and len(val) == 0):
            return False, ("The 'ddpp' method needs an autonomous drift, but options.config "
                           "makes the rates time-varying."), 'LINE:unsupported:Analysis'
    lld = getattr(sn, 'lldscaling', None)
    if lld is not None and np.size(lld) > 0 and \
            np.any(np.abs(np.asarray(lld, dtype=float) - 1.0) > GlobalConstants.Zero):
        return False, ("The 'ddpp' method does not evaluate load dependence. "
                       "Use options.method='closing'."), 'LINE:unsupported:LoadDependence'

    procid = getattr(sn, 'procid', None)
    bad = (ProcessType.MAP, ProcessType.MMPP2, ProcessType.NHPP, ProcessType.MAPT,
           ProcessType.PHT)
    rates = np.asarray(sn.rates, dtype=float)
    nstate = 0
    for i in range(sn.nstations):
        sched = _sched_of(sn, i)
        if sched not in (SchedStrategy.INF, SchedStrategy.PS, SchedStrategy.FCFS):
            return False, ("The 'ddpp' method supports INF, PS and FCFS stations only, and "
                           "station %d uses %s." % (i, getattr(sched, 'name', sched))), \
                'LINE:unsupported:' + SchedStrategy.to_feature(sched)
        fcfs_rate = None
        for r in range(sn.nclasses):
            if not ddpp_pair_active(sn, i, r):
                continue
            if procid is not None:
                pid = np.asarray(procid, dtype=object)[i, r]
                if pid in bad:
                    return False, ("The 'ddpp' method needs a renewal phase-type service, and "
                                   "class %d at station %d has a %s process."
                                   % (r, i, getattr(pid, 'name', pid))), \
                        'LINE:unsupported:Distribution'
            nph = np.asarray(_proc_of(sn, i, r)[0]).shape[0]
            nstate += nph
            if sched == SchedStrategy.FCFS:
                if nph > 1:
                    return False, ("The 'ddpp' method takes an FCFS station only with "
                                   "exponential service, where its stationary counts are those "
                                   "of PS, and class %d at station %d has a %d-phase service."
                                   % (r, i, nph)), 'LINE:unsupported:SchedStrategy_FCFS'
                if fcfs_rate is None:
                    fcfs_rate = rates[i, r]
                elif abs(rates[i, r] - fcfs_rate) > 1e-10 * max(1.0, fcfs_rate):
                    return False, ("The 'ddpp' method takes an FCFS station only with one "
                                   "service rate for every class, where its stationary counts "
                                   "are those of PS, and station %d serves at rates %g and %g."
                                   % (i, fcfs_rate, rates[i, r])), \
                        'LINE:unsupported:SchedStrategy_FCFS'
    maxstate = cfg.get('moment_maxstate', None)
    maxstate = 200 if maxstate is None else maxstate
    if nstate > maxstate:
        return False, ("The phase-resolved state has %d coordinates, above the moment_maxstate "
                       "limit of %d that bounds the Lyapunov solve." % (nstate, maxstate)), \
            'LINE:numerical:StateSpace'
    return True, '', ''

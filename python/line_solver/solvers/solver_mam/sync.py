"""
The 'sync.faster' and 'sync.slower' methods of SolverMAM.

Port of matlab/src/solvers/MAM/mam_sync_applicable.m and solver_mam_sync.m:
the synchronous approximation of an M/G/c/K station with dual bounds
(German, EPEW 2025), qsys_mgck_sync, on the shape mam_sync_applicable accepts.
'sync.faster' returns lower bounds on the mean queue length, response time and
loss probability, 'sync.slower' upper ones; options.config['sync_phases']
selects the phase expansion.
"""

from typing import Any, Dict, Tuple

import numpy as np

from line_solver.api.io.errors import LineUnsupportedError

SYNC_METHODS = ('sync.faster', 'sync.slower')

# Markovian laws whose (D0, D1) the embedded chain takes exactly as a PH
_PH_LAWS = ('EXP', 'ERLANG', 'HYPEREXP', 'PH', 'APH', 'COXIAN', 'COX2')


def _name(x) -> str:
    return getattr(x, 'name', str(x))


def _config(options) -> Dict[str, Any]:
    config = getattr(options, 'config', None) if options is not None else None
    if config is None:
        return {}
    if not isinstance(config, dict):
        config = dict(getattr(config, '__dict__', {}))
    return config


def mam_sync_applicable(sn, options=None) -> Tuple[bool, str, Dict[str, Any]]:
    """Can the 'sync.faster' / 'sync.slower' methods answer this model? Returns (ok, reason, par).

    REASON is '' when they can and otherwise names what does not fit. PAR carries
    what qsys_mgck_sync needs: lam, c, K, svc, nphases and the Source and Queue
    station indices.

    THE RULE IS A SHAPE: the synchronous approximation is a model of one M/G/c/K
    station, so the network must be a single open class with one Source (Poisson)
    and one FCFS Queue with a finite capacity and the drop rule, every completion
    leaving the network. The service law must be one the embedded chain can take
    exactly: deterministic, or phase type. The synchronous phase expansion
    (options.config['sync_phases'] >= 1) needs it deterministic.

    ONE PREDICATE, THREE CALLERS: SolverMAM.supportsModelMethod, the analyzer arm
    and solver_mam_sync.
    """
    par: Dict[str, Any] = {}
    nph = _config(options).get('sync_phases', None)
    if nph is None:
        nph = 0
    if not np.isscalar(nph) or isinstance(nph, bool) or nph < 0 or int(nph) != nph:
        return False, 'options.config.sync_phases must be a non-negative integer.', par
    nph = int(nph)
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    if sn.nclasses != 1 or np.isfinite(njobs[0]):
        return False, 'The sync methods require a single open class.', par
    sched = [sn.sched[i] for i in range(sn.nstations)]
    src = [i for i, s in enumerate(sched) if _name(s) == 'EXT']
    qst = [i for i, s in enumerate(sched) if _name(s) != 'EXT']
    if sn.nstations != 2 or len(src) != 1 or len(qst) != 1:
        return False, 'The sync methods require exactly one Source and one Queue station.', par
    src_idx, q_idx = src[0], qst[0]
    if _name(sched[q_idx]) != 'FCFS':
        return False, ('The sync methods require an FCFS queue; the station uses %s. '
                       'The synchronous approximation is a model of the M/G/c/K FIFO queue.'
                       % _name(sched[q_idx])), par
    phases = getattr(sn, 'phases', None)
    if _name(sn.procid[src_idx, 0]) != 'EXP' or (
            phases is not None and np.size(phases) > 0 and np.asarray(phases)[src_idx, 0] > 1):
        return False, 'The sync methods require Poisson (exponential) arrivals.', par
    # every completion at the queue leaves the network: no feedback to the queue
    P = np.asarray(sn.rt, dtype=float)
    qrow = q_idx * sn.nclasses
    if P[qrow, qrow] > 0:
        return False, 'The sync methods do not support feedback: every completion must leave the network.', par
    hassetup = getattr(sn, 'hassetup', None)
    lld = getattr(sn, 'lldscaling', None)
    if (hassetup is not None and np.size(hassetup) > 0 and bool(np.asarray(hassetup).ravel()[q_idx])) or \
            (lld is not None and np.size(lld) > 0 and np.any(np.asarray(lld, dtype=float)[q_idx, :] != 1)):
        return False, 'The sync methods do not support setup times or load dependence.', par
    c = float(np.asarray(sn.nservers, dtype=float).ravel()[q_idx])
    K = float(np.asarray(sn.cap, dtype=float).ravel()[q_idx])
    if not np.isfinite(c) or c < 1:
        return False, 'The sync methods require a finite number of servers.', par
    if not np.isfinite(K):
        return False, ('The sync methods require a finite capacity: the synchronous approximation '
                       'is an M/G/c/K model. Set Queue.setCapacity(K).'), par
    if K < c:
        return False, 'The sync methods require a capacity no smaller than the number of servers.', par
    droprule = getattr(sn, 'droprule', None)
    if droprule is not None and np.size(droprule) > 0:
        dr = int(np.asarray(droprule).reshape(sn.nstations, -1)[q_idx, 0])
        if dr != 1:  # DropStrategy.DROP
            from line_solver.constants import DropStrategy
            return False, ('The sync methods require the drop rule at the finite buffer; the station uses %s.'
                           % DropStrategy(dr).name), par
    # the declared law: sn_nonmarkov_toph retags a non-Markovian fit, only DET survives
    declared = getattr(sn, 'procid_declared', None)
    pid = _name(declared[q_idx, 0] if declared is not None else sn.procid[q_idx, 0])
    if pid == 'DET':
        svc = {'type': 'det', 'd': 1.0 / float(np.asarray(sn.rates, dtype=float)[q_idx, 0])}
    elif pid in _PH_LAWS:
        if nph > 0:
            return False, ('The synchronous phase expansion (options.config.sync_phases >= 1) requires '
                           'a deterministic service time.'), par
        from line_solver.api.mam import map_pie
        proc = sn.proc[q_idx][0]
        svc = {'type': 'ph', 'alpha': np.asarray(map_pie(proc[0], proc[1]), dtype=float).ravel(),
               'T': np.asarray(proc[0], dtype=float)}
    else:
        return False, ('The sync methods take a deterministic or phase-type service time; '
                       'the station declares %s.' % pid), par
    par.update(lam=float(np.asarray(sn.rates, dtype=float)[src_idx, 0]), c=int(c), K=int(K), svc=svc,
               nphases=nph, src_idx=src_idx, q_idx=q_idx)
    return True, '', par


def solver_mam_sync(sn, options):
    """Fill QN, UN, RN, TN, CN, XN from qsys_mgck_sync. Returns a MAMResult."""
    from line_solver.api.qsys.mgck_sync import qsys_mgck_sync
    from .algorithms import MAMResult

    ok, why, par = mam_sync_applicable(sn, options)
    if not ok:
        raise LineUnsupportedError(why, error_id='LINE:unsupported:Structure')
    method = str(options.method).lower()
    variant = method[len('sync.'):]
    r = qsys_mgck_sync(par['lam'], par['c'], par['K'], par['svc'], variant, nphases=par['nphases'])
    if getattr(options, 'verbose', False):
        print('Using %s: Q=%.6g, R=%.6g, ploss=%.4g, %d states' % (
            r['analyzer'], r['meanQueueLength'], r['meanSojournTime'], r['lossProbability'],
            r['stateSpaceSize']))

    M = sn.nstations
    R = sn.nclasses
    QN = np.zeros((M, R))
    UN = np.zeros((M, R))
    RN = np.zeros((M, R))
    TN = np.zeros((M, R))
    CN = np.zeros((1, R))
    XN = np.zeros((1, R))
    s, q = par['src_idx'], par['q_idx']
    TN[s, 0] = r['throughput']
    QN[q, 0] = r['meanQueueLength']
    UN[q, 0] = r['utilization']
    RN[q, 0] = r['meanSojournTime']
    TN[q, 0] = r['throughput']
    XN[0, 0] = r['throughput']
    CN[0, 0] = r['meanSojournTime']
    return MAMResult(QN=QN, UN=UN, RN=RN, TN=TN, CN=CN, XN=XN, totiter=1, method=method)

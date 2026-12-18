"""
Can the state machinery (afterEvent) serve the impatience laws a model declares?

Port of MATLAB solver_ctmc_state_supports.m. The explicit-generator methods of
SolverCTMC and both engines of SolverSSA drive the same afterEvent code, so the
rules a feature name cannot state live here, asked as a predicate: the two
analyzers raise on it and the two supportsModelMethod gates answer from it, so
the report and the run cannot differ.

What it refuses, and why the feature registry cannot: Reneging, Balking and
Retrial are DECLARED by both solvers, and the rules are about the LAW behind
them -- reneging with a non-exponential patience, balking outside QUEUE_LENGTH,
a non-exponential retrial delay, a finite maxAttempts, a retrial station
serving more than one class. Without it a finite maxAttempts was silently run
as an unlimited orbit pinned at the state-space cutoff.
"""

import numpy as np

from ....constants import ProcessType
from ....lang.base import BalkingStrategy


def _served(proc_ir):
    """True when a station-class process cell describes a class the station serves."""
    if proc_ir is None:
        return False
    try:
        first = proc_ir[0]
    except (TypeError, IndexError, KeyError):
        return False
    first = np.asarray(first, dtype=float)
    return first.size > 0 and not np.any(np.isnan(first))


def _finite_attempts_refusal(sn, finite, solver_name):
    """Why a finite-attempt retrial cannot be served, or '' (see retrial_attempts.py)."""
    if solver_name != 'SolverCTMC':
        return ('%s supports only unlimited retrials (maxAttempts=-1). Use SolverCTMC or SolverLDES '
                'for a finite maxAttempts.' % solver_name)
    from ....lang.base import RetrialPolicy
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    rpol = getattr(sn, 'retrialPolicy', None)
    persist = getattr(sn, 'orbitPersistProb', None)
    search = getattr(sn, 'orbitSearchProb', None)
    for ist, r in zip(*np.where(finite)):
        name = sn.nodenames[int(sn.stationToNode[ist])]
        if np.isfinite(njobs[r]):
            return ('%s cannot lose closed-class jobs after their last retrial at %s: the chain would '
                    'empty. A finite maxAttempts needs an open class.' % (solver_name, name))
        if rpol is not None and int(np.asarray(rpol)[ist, r]) == int(RetrialPolicy.CONSTANT):
            return ('%s serves a finite maxAttempts only under the LINEAR retrial policy at %s: the '
                    'CONSTANT policy retries the oldest orbiting job. Use SolverLDES.' % (solver_name, name))
        if persist is not None and float(np.asarray(persist)[ist, r]) < 1:
            return ('%s does not combine a finite maxAttempts with non-persistent customers at %s. '
                    'Use SolverLDES.' % (solver_name, name))
        if search is not None and np.size(search) > 0 and float(np.asarray(search)[ist, r]) > 0:
            return ('%s does not combine a finite maxAttempts with orbital search at %s. Use SolverLDES.'
                    % (solver_name, name))
    return ''


def solver_ctmc_state_supports(sn, solver_name='SolverCTMC'):
    """Return (ok, reason); reason is '' when ok.

    Args:
        sn: NetworkStruct of the model
        solver_name: 'SolverCTMC' or 'SolverSSA', named in the refusal
    """
    exp_id = int(ProcessType.EXP.value)
    # RENEGE fires at (waiting jobs) * impatienceMu with no per-job patience phase,
    # so the law must be EXPONENTIAL, not merely Markovian (sn_patience_exp_refusal)
    # A Matching (FCFM) station is the exception: its word keeps a patience phase
    # per waiting job (after_event_station_matching), so any Markovian law serves.
    from ...sn.patience import sn_patience_exp_refusal, sn_patience_refusal
    why = ''
    ic = getattr(sn, 'impatienceClass', None)
    if ic is not None and np.ndim(ic) == 2:
        for ist in range(np.shape(ic)[0]):
            is_fcfm = getattr(sn.sched[ist], 'name', None) == 'FCFM'
            for r in range(np.shape(ic)[1]):
                why = (sn_patience_refusal(sn, ist, r) if is_fcfm
                       else sn_patience_exp_refusal(sn, ist, r))
                if why:
                    break
            if why:
                break
    if why:
        return False, why + ' Use SolverLDES or SolverJMT for any other patience.'
    # The word of a Matching (FCFM) station is enumerated up to its capacity.
    for ist in range(int(sn.nstations)):
        if getattr(sn.sched[ist], 'name', None) == 'FCFM' and not np.isfinite(float(sn.cap[ist])):
            return False, ('%s needs a finite capacity at Matching node %s (set_cap). Use SolverNC '
                           'for the infinite-buffer product form.'
                           % (solver_name, sn.nodenames[int(sn.stationToNode[ist])]))
    balk = getattr(sn, 'balkingStrategy', None)
    if balk is not None and np.size(balk) > 0:
        balk = np.asarray(balk)
        if np.any((balk != 0) & (balk != int(BalkingStrategy.QUEUE_LENGTH))):
            return False, ('%s supports only QUEUE_LENGTH balking. '
                           'Use SolverLDES or SolverJMT for wait-time-based balking.' % solver_name)
    # A BMAP is declared for its ARRIVAL use (a Source emitting batches). As a
    # SERVICE it is a bulk server (BMSP), which completes several jobs per
    # firing and which the state machinery does not represent.
    procid = getattr(sn, 'procid', None)
    if procid is not None and np.size(procid) > 0:
        pid = np.asarray(procid, dtype=object)
        from ....constants import NodeType
        for ist in range(pid.shape[0]):
            nt = sn.nodetype[int(sn.stationToNode[ist])]
            if int(getattr(nt, 'value', nt)) == int(NodeType.SOURCE.value):
                continue
            for r in range(pid.shape[1]):
                if pid[ist, r] == ProcessType.BMAP:
                    return False, ('%s does not model a BMAP service (a bulk server completing a batch '
                                   'per firing) at %s. Use SolverLDES.'
                                   % (solver_name, sn.nodenames[int(sn.stationToNode[ist])]))
    rproc = getattr(sn, 'retrialProc', None)
    if rproc is not None and len(rproc) > 0:
        M = len(rproc)
        K = len(rproc[0]) if M > 0 else 0
        has = np.array([[rproc[i][r] is not None for r in range(K)] for i in range(M)], dtype=bool)
        if np.any(has):
            rtype = np.asarray(getattr(sn, 'retrialType', np.zeros((M, K))))
            if np.any(has & (rtype != exp_id)):
                return False, ('%s supports only exponential (memoryless) retrial delay. '
                               'Use SolverLDES for a non-exponential retrial delay (SolverMAM requires an exponential one too).' % solver_name)
            rmax = np.asarray(getattr(sn, 'retrialMaxAttempts', -np.ones((M, K))))
            finite = has & (rmax > 0)
            if np.any(finite):
                # A finite maxAttempts is an attempt-level block of the CTMC
                # (state/retrial_attempts.py), served for an OPEN class under
                # the LINEAR policy with persistent customers and no orbital search.
                why = _finite_attempts_refusal(sn, finite, solver_name)
                if why:
                    return False, why
            # The state machinery has no orbit-abandonment event, so an orbit
            # impatience would be dropped and the plain retrial queue answered.
            oimp = getattr(sn, 'orbitImpatience', None)
            if oimp is not None and any(has[i, r] and oimp[i][r] is not None
                                        for i in range(M) for r in range(K)):
                return False, ('%s does not model abandonment from the retrial orbit '
                               '(set_orbit_impatience). Use SolverMAM or SolverLDES.' % solver_name)
            # A retrial orbit is enumerated per single populated class.
            for ii in np.where(np.any(has, axis=1))[0]:
                served = sum(1 for rr in range(int(sn.nclasses)) if _served(sn.proc[ii][rr]))
                if served > 1:
                    return False, ('%s supports retrial only for single-class stations. '
                                   'Use SolverLDES for multi-class retrial.' % solver_name)
    return True, ''
